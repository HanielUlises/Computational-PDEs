# 3D Navier–Stokes

## Taylor–Green vortex

Transition to turbulence and decay of the Taylor–Green vortex at $Re = 1600$ in the periodic box $[0, 2\pi)^3$, with initial condition

$$
u = \sin x \cos y \cos z, \qquad v = -\cos x \sin y \cos z, \qquad w = 0 .
$$

The incompressible Navier–Stokes equations are solved in rotational form, with the pressure removed by Leray projection:

$$
\partial_t \mathbf{u} = \mathbb{P}\left[\mathbf{u}\times\boldsymbol{\omega}\right] + \nu\,\nabla^2\mathbf{u},
\qquad
\widehat{\mathbb{P}}(\mathbf{k}) = \mathbf{I} - \mathbf{k}\mathbf{k}^{\mathsf T}/|\mathbf{k}|^2 .
$$

![Volume rendering of the vorticity magnitude with energy and dissipation histories](taylor_green_vortex.gif)

| | |
|---|---|
| Grid | $128^3$ |
| Spatial discretisation | Fourier pseudo-spectral, 2/3-rule dealiasing |
| Time integration | SSP-RK3, $\Delta t = 0.02$, $t \in [0, 20]$ |
| FFT backend | PyTorch (GPU if available, otherwise CPU) |
| Visualisation | Emission–absorption volume rendering of $\lvert\boldsymbol{\omega}\rvert$, orbiting orthographic camera |

### Results

| Quantity | Value | Reference DNS ($512^3$) |
|---|---|---|
| Peak dissipation $\varepsilon_{\max}$ | 0.0137 | 0.0127 |
| Time of peak $t_{\max}$ | 8.9 | $\approx 9$ |
| $\max\lvert -\mathrm{d}E/\mathrm{d}t - \nu\langle\lvert\boldsymbol{\omega}\rvert^2\rangle\rvert / \varepsilon_{\max}$ | 0.43 % | |

The 8 % excess in $\varepsilon_{\max}$ results from under-resolution of the smallest scales near the dissipation peak on the $128^3$ grid. Agreement between $-\mathrm{d}E/\mathrm{d}t$ and $\nu\langle|\boldsymbol{\omega}|^2\rangle$ indicates negligible numerical dissipation.

- Notebook: [`taylor_green_vortex.ipynb`](taylor_green_vortex.ipynb) (PyTorch, NumPy, Matplotlib, ffmpeg; about 15 min on 4 CPU threads)
- Video: [`taylor_green_vortex.mp4`](taylor_green_vortex.mp4)

### References

- M. E. Brachet et al., *Small-scale structure of the Taylor–Green vortex*, J. Fluid Mech. 130, 411–452 (1983).
- W. M. van Rees et al., *A comparison of vortex and pseudo-spectral methods for the simulation of periodic vortical flows at high Reynolds numbers*, J. Comput. Phys. 230, 2794–2805 (2011).
