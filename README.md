# Computational PDEs

Numerical solution of partial differential equations by classical discretisations (finite differences, finite volumes, finite elements and spectral methods) and by physics-informed neural networks (PINNs).

<p align="center">
  <img src="2D%20Navier-Stokes/karman_vortex_street.gif" width="49%" alt="Kármán vortex street">
  <img src="3D%20Navier-Stokes/taylor_green_vortex.gif" width="49%" alt="Taylor–Green vortex">
</p>

**Figure 1.** Left: vorticity behind a circular cylinder at $Re = 150$. Right: vorticity magnitude in the Taylor–Green vortex at $Re = 1600$.

## Contents

### Classical methods

| Problem | Discretisation | Implementation | Folder |
|---|---|---|---|
| 1D heat equation | explicit finite differences (FTCS) | Python | [`1D Heat Equation`](1D%20Heat%20Equation/) |
| 1D viscous Burgers equation | TVD finite volumes, minmod limiter | Python | [`1D Burgers' Equation`](1D%20Burgers'%20Equation/) |
| 2D Burgers equations: square pulse, exact Cole–Hopf solutions, Burgers turbulence and the adhesion model | upwind, central and WENO5 finite differences (conservative and non-conservative), pseudo-spectral | Python | [`2D Burgers' Equation`](2D%20Burgers'%20Equation/) |
| Poisson and heat equations, adaptive refinement, membrane eigenmodes, double-slit diffraction, plane elasticity, SUPG for convection–diffusion, topology optimization of elastic structures | $P_1$ finite elements | C++20, gnuplot | [`Finite-Element-Method`](Finite-Element-Method/) |
| 1D one-group neutron diffusion | finite differences | C++ | [`Neutron-Transport`](Neutron-Transport/) |
| 2D flow past a cylinder, $Re = 150$ | Fourier pseudo-spectral, Brinkman penalization | NumPy | [`2D Navier-Stokes`](2D%20Navier-Stokes/) |
| 3D Taylor–Green vortex, $Re = 1600$ | Fourier pseudo-spectral | PyTorch | [`3D Navier-Stokes`](3D%20Navier-Stokes/) |

### Physics-informed neural networks

| Problem | Formulation | Framework | Folder |
|---|---|---|---|
| 1D heat equation | forward | DeepXDE | [`1D Heat Equation`](1D%20Heat%20Equation/) |
| 1D wave equation | forward | NVIDIA PhysicsNeMo | [`1D Wave Equation`](1D%20Wave%20Equation/) |
| 1D viscous Burgers equation | forward | PyTorch | [`1D Burgers' Equation`](1D%20Burgers'%20Equation/) |
| 2D heat equation | forward | PyTorch | [`2D Heat Equation`](2D%20Heat%20Equation/) |
| 2D steady channel flow | forward, incompressible Navier–Stokes | DeepXDE | [`2D Navier-Stokes`](2D%20Navier-Stokes/) |

In the PINN formulation a network $u_\theta(x,t)$ is trained to minimise

$$\mathcal{L}(\theta) = \lambda_r \lVert \mathcal{N}[u_\theta] \rVert^2_{\Omega} + \lambda_b \lVert \mathcal{B}[u_\theta] - g \rVert^2_{\partial\Omega} + \lambda_0 \lVert u_\theta(\cdot,0) - u_0 \rVert^2 ,$$

where $\mathcal{N}$ is the differential operator and $\mathcal{B}$ the boundary operator, evaluated at collocation points by automatic differentiation. For inverse problems, unknown coefficients of $\mathcal{N}$ are optimised together with $\theta$ against observed data; `1D Burgers' Equation/Inverse_PINNs_TVD.ipynb` generates the TVD reference data for this case.

## Requirements

Python notebooks: `pip install -r requirements.txt` (PyTorch, DeepXDE, NumPy, Matplotlib, seaborn). Videos are written with FFmpeg. The 1D wave equation requires NVIDIA PhysicsNeMo. The C++ projects require CMake and a C++20 compiler; figures in `Finite-Element-Method` require gnuplot.
