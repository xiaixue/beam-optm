# Reinforced Concrete Beam Design Optimization

## Overview

This project performs **cost optimization of a reinforced concrete beam section** subject to a required bending moment resistance.

The program:

- Computes nominal moment capacity using strain compatibility
- Solves internal force equilibrium via a root finder
- Applies material nonlinearity (steel yielding)
- Optimizes section geometry and steel areas to minimize cost
- Visualizes the loss surface in 3D

---

## Mechanical Model

The beam capacity is computed using:

- Rectangular stress block for concrete
- Linear strain distribution
- Steel stress limited to ±fy
- Force equilibrium to determine neutral axis depth

### Neutral Axis Solver

The neutral axis depth `c` is found by solving:

C_concrete + C_steel + T_steel = 0

Using:

```python
scipy.optimize.brentq
```

If equilibrium cannot be found, the solution is penalized.

---

## Optimization Problem

### Design Variables

```
b        → section base (cm)
h        → section height (cm)
steel_t  → tensile steel area (cm²)
steel_c  → compression steel area (cm²)
```

### Objective Function

Minimize total cost:

```
Cost = Concrete Cost + Steel Cost + Penalties
```

Concrete cost:

```
b/100 * h/100 * concrete_price
```

Steel cost:

```
steel_price * 7850 * (steel_t + steel_c) * 0.0001
```

### Constraints (handled via penalty)

- b ≥ 15 cm
- h ≥ 15 cm
- steel_t ≥ 2.54 cm²
- steel_c ≥ 2.54 cm²
- Mr ≥ Required_Moment

Penalty formulation:

```
penalty += 1e4 * ((M_required - Mr)/M_required)^2
```

---

## Optimization Method

Uses:

```python
scipy.optimize.minimize(method='SLSQP')
```

Bounds are applied to all variables.

---

## 3D Loss Surface Visualization

The function `optim_suf()`:

- Fixes steel areas
- Sweeps base and height
- Evaluates the same `loss_function`
- Plots cost surface using matplotlib 3D

This ensures consistency between visualization and optimization.

---

## File Structure

```
Beam class
  ├── concrete_data()
  ├── add_steel_bar()
  ├── calculate_MF()
  ├── solve_beam()

loss_function()
optimizer()
optim_suf()
```

---

## Dependencies

- numpy
- scipy
- matplotlib

Install with:

```bash
pip install numpy scipy matplotlib
```

---

## Notes

- Units must remain consistent (cm, kg, system assumed)
- Poor scaling in penalty terms can destabilize optimization
- Brent's method is preferred over bisection for robustness

---

## Future Improvements

- Add discrete bar selection (integer optimization)
- Add shear design constraints
- Add deflection constraint
- Vectorize surface evaluation
- Add contour projection to 3D plot

---

## Author

Emilio | Civil Engineer