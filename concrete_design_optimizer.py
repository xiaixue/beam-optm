import numpy as np
import tkinter as tk
from scipy import optimize
from scipy.optimize import brentq
import matplotlib.pyplot as plt

def bisection(f, a, b, error=1e-6):
  if f(a) * f(b) > 0:
      raise ValueError("f(a) and f(b) must have opposite signs.")
  while (b - a) / 2 > error:
      c = (a + b) / 2
      if f(c) == 0:
          return c
      elif f(a) * f(c) < 0:
          b = c
      else:
          a = c
  return (a + b) / 2

class Beam:
  def __init__(self, base, height, rx, duct_f= 0.7, ry= None):
    self.steel_bars = []
    self.base = base
    self.height = height
    self.rx = rx
    self.E_s = 2.1e6
    self.duct_f = duct_f
    self.fy = 4200

    if ry == None:
      self.ry = self.rx
    else:
      self.ry = ry
  
  def add_steel_bar(self, area_cs, b_i, h_i, design= False):
    if not self.rx <= b_i <= self.base - self.rx:
      raise ValueError(f"The location of the steel {b_i} is not within the beam bound of [{self.rx}, {self.base - self.rx}].")
    if not 0 + self.ry <= h_i <= self.height - self.ry:
      raise ValueError(f"The location of the steel {h_i} is not within the beam bound of [{0 + self.ry}, {self.base - self.ry}].")
    
    self.concrete_data_checker()

    if self.steel_bars:
      as_max = self.duct_f * self.fc * 0.85 / self.fy * 6000 / (6000 + self.fy) * self.base * (self.height - self.ry)
      as_min = 0.7 * self.fc ** 0.5 / self.fy * self.base * (self.height - self.ry)
      as_tot = 0
      
      for i in self.steel_bars:
        as_tot += i[0]

      if not as_min < as_tot < as_max:
        raise ValueError(f"The steel area {as_tot} cm2 is not within the bounds of the maximum area {round(as_max,2)} and the minimum {round(as_min,2)}")
      
    self.steel_bars.append((area_cs, b_i, h_i))

  def concrete_data(self, fc, beta_1, Fr):
    self.fc = fc
    self.beta_1 = beta_1
    self.fc_prime = fc * beta_1
    self.Fr = Fr

  def concrete_data_checker(self):
    try:
      self.beta_1 * 0
    except:
      raise ValueError(f"Concrete data has not been input. Resistance data is needed. Use the method \"concrete_data\"")

  def calculate_MF(self, c, typef= None):
    self.concrete_data_checker()

    Moment = 0
    C_f = 0
    C_s = 0
    T_s = 0

    a = self.beta_1 * c

    C_f += a * self.fc_prime * self.base
    
    Moment += C_f * a/2
    
    #beam.concrete_data(250, 0.85, 0.7)
    #beam.add_steel_bar(9.95, 4, 60-2.5)
    #beam.add_steel_bar(5.08, 4, 2.5)

    for i in self.steel_bars:
      d_i = self.height - i[2]
      epsilon = 0.003 * (c - d_i) / c
      stress = epsilon * self.E_s
      
      if stress > 4200:
        stress = 4200
      elif stress < -4200:
        stress = -4200
      else:
        stress = stress

      force_i = stress * i[0]

      if force_i >= 0:
        C_s += force_i
      else:
        T_s += force_i 
      
      Moment += force_i * d_i
   
    if typef == "MR":
      return abs(Moment * self.Fr)
    else:
      return C_f + C_s + T_s

  def solve_beam(self):
    try:
      c = brentq(self.calculate_MF, 1e-6, self.height)
      return self.calculate_MF(c, "MR")
    except ValueError:
      return None

def steel_converter(steel_t, steel_c):
  numbers = np.array([3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 18])
  
  # Bar areas in cm² (US bar numbers)
  areas = (numbers * 2.54 / 8) ** 2 * np.pi / 4

  def best_option(required_area):
    best_diff = np.inf
    best_bar = None
    best_n = None

    for bar, area in zip(numbers, areas):
      n_bars = np.ceil(required_area / area)
      provided_area = n_bars * area
      diff = provided_area - required_area

      if diff >= 0 and diff < best_diff:
        best_diff = diff
        best_bar = bar
        best_n = int(n_bars)

    return best_bar, best_n

  bar_t, n_t = best_option(steel_t)
  bar_c, n_c = best_option(steel_c)

  return (bar_t, n_t), (bar_c, n_c)

def loss_function(var, M_r, concrete_price, steel_price):
    b, h, steel_t, steel_c = var

    steel_sw = 7850
    steel_area = steel_t + steel_c

    cost = (
        b/100 * h/100 * concrete_price +
        steel_price * steel_sw * steel_area * 0.0001
    )

    penalty = 0

    # geometric bounds
    if b < 15:
        penalty += 1e6 * (15 - b)**2
    if h < 15:
        penalty += 1e6 * (15 - h)**2
    if steel_t < 2.54:
        penalty += 1e6 * (2.54 - steel_t)**2
    if steel_c < 2.54:
        penalty += 1e6 * (2.54 - steel_c)**2

    beam = Beam(b, h, 4, duct_f=0.7, ry=4)
    beam.concrete_data(250, 0.85, 0.9)

    try:
        beam.add_steel_bar(steel_c, 4, h-4)
        beam.add_steel_bar(steel_t, 4, 4)
        Mr = beam.solve_beam()
    except:
        return cost + 1e9   # penalize invalid section

    if Mr is None:
        penalty += 1e8
    elif Mr < M_r:
        penalty += 1e4 * ((M_r - Mr)/M_r)**2

    return cost + penalty

def strength_constraint(var, M_r_required):
  b, h, steel_t, steel_c = var

  beam = Beam(b, h, 4, duct_f=0.7, ry=4)
  beam.concrete_data(250, 0.85, 0.9)

  try:
    beam.add_steel_bar(steel_c, 4, h-4)
    beam.add_steel_bar(steel_t, 4, 4)
    Mr = beam.solve_beam()
  except:
    return -1e6  # invalid section
  
  return Mr - M_r_required

def optimizer():
  M_r = 2695971.61
  
  c_price = 1835 # $/m3
  s_price = 22.04 # $/kg

  x_0 = [50, 50, 25, 18]
  
  constraints = {
    'type': 'ineq',
    'fun': strength_constraint,
    'args': (M_r,)
  }

  optm = optimize.minimize(
      loss_function,
      x_0,
      args=(M_r, c_price, s_price),
      bounds=[(15,100), (15,100), (2.54,62), (2.54,62)],
      constraints=constraints,
      method='SLSQP'
  )
  print(optm.x)
  
def optim_suf():
    # -------- 3D LOSS SURFACE --------

  steel_t = 25
  steel_c = 18

  M_r = 6e6
  c_price = 1835
  s_price = 22.04

  b_vals = np.linspace(15, 100, 40)
  h_vals = np.linspace(15, 100, 40)

  B, H = np.meshgrid(b_vals, h_vals)
  Z = np.zeros_like(B)

  for i in range(B.shape[0]):
      for j in range(B.shape[1]):

          b = B[i, j]
          h = H[i, j]

          var = [b, h, steel_t, steel_c]

          Z[i, j] = loss_function(var, M_r, c_price, s_price)

  # Plot
  fig = plt.figure()
  ax = fig.add_subplot(projection='3d')
  ax.plot_surface(B, H, Z, cmap='viridis')

  ax.set_xlabel("Base (cm)")
  ax.set_ylabel("Height (cm)")
  ax.set_zlabel("Cost")
  ax.set_zlim3d(0,10000)

  plt.show()  
  
if "__main__" == __name__:  

  #beam = Beam(25,60,2.5, duct_f= 0.7, ry=2.5)
  #beam.concrete_data(250, 0.85, 0.7)
  #beam.add_steel_bar(9.95, 4, 60-2.5)
  #beam.add_steel_bar(5.08, 4, 2.5)
  #Mr = beam.solve_beam()
  #print(Mr)
  #
  #beam = Beam(29.13041123,37.08783468,2.5, duct_f= 0.7, ry=2.5)
  #beam.concrete_data(250, 0.85, 0.7)
  #beam.add_steel_bar(10.83560244, 4, 2.5)
  #beam.add_steel_bar(2.54, 4, 37.08783468-2.5)
  #Mr = beam.solve_beam()
  #print(Mr)
  #
  #beam = Beam(12*2.54, 24*2.54,2.5*2.54, duct_f= 0.7, ry=2.5*2.54)
  #beam.concrete_data(351, 0.85, 0.7)
  #beam.add_steel_bar(7.94*6, 2.5*2.54, 2.5*2.54)
  #beam.add_steel_bar(5.07*2, 2.5*2.54, 24*2.54-2.5*2.54)
  #Mr = beam.solve_beam()
  #print(Mr)
  #
  optim_suf()
  optimizer()