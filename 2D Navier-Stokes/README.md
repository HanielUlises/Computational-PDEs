# 2D Navier–Stokes

## Kármán vortex street

Unsteady incompressible flow past a circular cylinder at $Re = UD/\nu = 150$, solved in vorticity–streamfunction form:

$$
\partial_t \omega + \mathbf{u}\cdot\nabla\omega = \nu\,\nabla^2\omega,
\qquad
\nabla^2\psi = -\omega,
\qquad
u = U + \partial_y\psi,\quad v = -\partial_x\psi .
$$

![Vorticity field and lift coefficient](karman_vortex_street.gif)

| | |
|---|---|
| Domain | $16D \times 8D$, periodic, cylinder centred at $(4D, 4D)$ |
| Grid | $512 \times 256$ (32 points per diameter) |
| Spatial discretisation | Fourier pseudo-spectral, 2/3-rule dealiasing |
| Time integration | SSP-RK3, $\Delta t = 0.01\,D/U$, $t \in [0, 80]\,D/U$ |
| Solid body | Brinkman penalization, $\mathbf{u} \leftarrow (1-\chi)\,\mathbf{u}$ with a smoothed mask $\chi$ |
| Inflow | Fringe region $x \in [12.5D, 16D]$ relaxing the flow to $(U, 0)$ |
| Forces | Momentum removed by the penalization per time step |

### Results

| Quantity | Value |
|---|---|
| Strouhal number $St = fD/U$ | 0.190 |
| Mean drag coefficient $\overline{C_D}$ | 1.815 |
| Lift amplitude $C_L'$ | 0.787 |

$St$ lies within the reference range for $Re = 150$ ($St \approx 0.18$–$0.19$). $\overline{C_D}$ exceeds the unbounded-domain value ($\approx 1.3$–$1.4$) owing to the 12.5 % blockage and the finite width of the penalization mask.

- Notebook: [`karman_vortex_street.ipynb`](karman_vortex_street.ipynb) (NumPy, Matplotlib, ffmpeg; about 5 min)
- Video: [`karman_vortex_street.mp4`](karman_vortex_street.mp4)

## Steady channel flow (PINN)

[`ns_main.ipynb`](ns_main.ipynb): physics-informed neural network (DeepXDE) for steady channel flow on $[-1, 1] \times [-0.5, 0.5]$ with $\rho = \mu = 1$ and uniform inlet velocity $u_{in} = 1$. DeepXDE output: `train.dat`, `test.dat`, `loss.dat`.
