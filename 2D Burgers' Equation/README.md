# Two-dimensional Burgers equations: shocks, exact solutions and turbulence

This project solves the viscous Burgers equations in two dimensions with finite differences and a pseudo-spectral method in Python (NumPy and Matplotlib only). It has three examples:

- **Square pulse.** The pulse of the original notebook, recomputed with better schemes and checked against an exact inviscid solution.
- **Cole–Hopf convergence.** The schemes' order of accuracy, measured against an exact Cole–Hopf solution in which viscous shocks form.
- **Burgers turbulence.** Decaying turbulence with passive particles: Zel'dovich's adhesion model of the cosmic web.

The original notebook `burgers_2d_main.ipynb` is kept unchanged.

## 1. Equations

The velocity $\mathbf{u} = (u, v)$ obeys

$$u_t + u\,u_x + v\,u_y = \nu\,(u_{xx} + u_{yy}), \qquad v_t + u\,v_x + v\,v_y = \nu\,(v_{xx} + v_{yy}),$$

that is, $\mathbf{u}_t + (\mathbf{u}\cdot\nabla)\mathbf{u} = \nu\Delta\mathbf{u}$. This is the momentum equation of a pressureless fluid. Fluid particles keep their velocity until they collide, so compressive regions steepen into shocks of width $O(\nu/\Delta u)$.

**Irrotational flow.** If $\mathbf{u} = \nabla\Phi$ initially, it stays a gradient, and the two equations reduce to one for the potential:

$$\Phi_t + \tfrac{1}{2}\lvert\nabla\Phi\rvert^2 = \nu\Delta\Phi .$$

With $h = -\Phi$ this is the deterministic Kardar–Parisi–Zhang equation of surface growth.

**Cole–Hopf transform.** The substitution $\Phi = -2\nu\log\theta$ linearizes the potential equation into the heat equation $\theta_t = \nu\Delta\theta$. Hence

$$\theta(\cdot, 0) = e^{-\Phi_0/(2\nu)}, \qquad \mathbf{u} = -2\nu\,\frac{\nabla\theta}{\theta},$$

and any irrotational initial condition has an exact solution. On a periodic domain the heat equation is diagonal in Fourier space, so the exact velocity at any time costs three FFTs (`burgers2d/exact.py`).

**Energy.** The flow is compressible, so the convective term exchanges energy with the field instead of conserving it:

$$\frac{dE}{dt} = \tfrac{1}{2}\big\langle(\nabla\cdot\mathbf{u})\,\lvert\mathbf{u}\rvert^2\big\rangle - \nu\big\langle\lvert\nabla\mathbf{u}\rvert^2\big\rangle, \qquad E = \tfrac{1}{2}\langle\lvert\mathbf{u}\rvert^2\rangle .$$

## 2. Numerical methods

**Finite differences** (`burgers2d/fd.py`). The convective terms are discretized in the non-conservative form above and upwinded by the sign of the advecting velocity, $u\,q_x \approx u\,(D^-q \text{ if } u > 0 \text{ else } D^+q)$. Three choices of one-sided derivative are available:

| scheme | $D^\pm$ | Laplacian | order on smooth solutions |
|---|---|---|---:|
| `upwind1` | $(q_i - q_{i-1})/h$, $(q_{i+1} - q_i)/h$, as in the notebook | 2nd order | 1 |
| `central2` | $(q_{i+1} - q_{i-1})/(2h)$, no upwinding | 2nd order | 2 |
| `weno5` | WENO5 reconstruction of the one-sided derivatives (Jiang and Peng, 2000) | 4th order | 5 |

WENO5 combines three third-order stencils with weights computed from their smoothness. Where the solution is smooth the weights reproduce the fifth-order stencil. At a front they fall onto the stencil that does not cross it, which suppresses oscillations. Time integration uses the three-stage strong-stability-preserving Runge–Kutta method of Shu and Osher. The step is limited by both the convective CFL condition and the diffusive stability limit.

**Conservative WENO5** (`ScalarBurgers2D`). When $u = v$ the system collapses to the scalar conservation law $q_t + (q^2/2)_x + (q^2/2)_y = \nu\Delta q$. It is solved in flux form with Lax–Friedrichs flux splitting and WENO5 reconstruction of the face fluxes. Because the fluxes telescope, the scheme conserves $\int q$ exactly. Exact conservation is what fixes the speed of a discontinuity at the Rankine–Hugoniot value (Section 3.1).

**Pseudo-spectral method** (`burgers2d/spectral.py`). For irrotational periodic flow the scalar potential equation is solved in Fourier space:

- derivatives are exact;
- the quadratic term $\lvert\nabla\Phi\rvert^2$ is formed on the grid and dealiased with the 2/3 rule;
- time integration is integrating-factor RK4, in which viscous decay is exact and only the nonlinear term is explicit.

## 3. Results

### 3.1 The square pulse, revisited

The notebook's problem is set on $[0,2]^2$:

- **Initial data.** $u = v = 5$ on the square $[0.75, 1.25]^2$ and $u = v = 1$ elsewhere.
- **Boundary.** $u = v = 1$ is held on the whole boundary.
- **Viscosity.** $\nu = 0.1$.

The two components start equal and obey the same equation with the same data, so $u = v$ for all time; this holds to the last bit in every run. Along the diagonal coordinate $s = (x+y)/\sqrt2$ the equation reads $q_t + \sqrt2\,q\,q_s = \nu\Delta q$. The pulse therefore travels along the diagonal, with a shock at its front and a rarefaction fan at its back.

![Square pulse](figures/square_pulse.png)

**Figure 1.** (a)–(d) The solution at $\nu = 0.1$ (WENO5, $201^2$ nodes). (e) Profile along the diagonal at $t = 0.5$: the notebook's scheme on its own grid, WENO5 on the same grid, and the $201^2$ reference. (f) Inviscid case at $t = 0.2$ on $201^2$ nodes: two non-conservative schemes and conservative WENO5 against the exact entropy solution. (g) $L^1$ error of the inviscid solutions against grid size.

| $\nu = 0.1$, $t = 0.5$ | RMS difference to reference | max difference |
|---|---:|---:|
| notebook: forward Euler + upwind, $51^2$ | 3.02e-2 | 0.253 |
| WENO5 + RK3, $51^2$ | 6.05e-3 | 0.067 |
| upwind + RK3, $101^2$ | 1.98e-2 | 0.167 |
| WENO5 + RK3, $101^2$ | 5.17e-3 | 0.027 |

At $\nu = 0.1$ the notebook's first-order scheme flattens the peak. WENO5 on the same $51^2$ grid is five times closer to the reference and more accurate than upwind on a grid twice as fine.

**The inviscid limit.** With $\nu = 0$ each line $x - y = c$ evolves on its own as a one-dimensional Burgers problem, so the exact entropy solution is known in closed form:

- a fan $q = (s-a)/(\sqrt2\,t)$ opens at the back edge $a$ of the pulse;
- a shock leaves the front edge $b$ at speed $3\sqrt2$;
- once the fan overtakes the plateau, the shock position $z = s - a$ obeys $\dot z = z/(2t) + 1/\sqrt2$.

The solution is checked by conservation of $\int (q-1)$. On the main diagonal at $t = 0.2$ the exact shock is at $s = 2.616$.

| $\nu = 0$, $t = 0.2$ | $N$ | $L^1$ error | change of $\int q$ | shock on the diagonal |
|---|---:|---:|---:|---:|
| upwind, non-conservative | 51 / 101 / 201 | 0.545 / 0.451 / 0.365 | −0.42 / −0.36 / −0.34 | 2.348 / 2.362 / 2.411 |
| WENO5, non-conservative | 51 / 101 / 201 | 0.530 / 0.471 / 0.431 | −0.45 / −0.42 / −0.43 | 2.291 / 2.333 / 2.355 |
| WENO5, conservative | 51 / 101 / 201 | 0.219 / 0.102 / 0.069 | −2e-5 / −1e-8 / −5e-12 | 2.517 / 2.531 / 2.567 |

The non-conservative schemes do not converge to the right solution. Their shocks lag by 0.2 to 0.26, which is 15 to 18 diagonal cells on the finest grid, and they lose 35–45 % of the excess "mass" $\int(q-1) = 1$. Refining the grid barely helps.

The cause is that for a discontinuity the product $q\,q_x$ has no meaning independent of the scheme (Hou and LeFloch, 1994). Only the flux form fixes the shock speed. Conservative WENO5 conserves $\int q$ to rounding and converges to the exact solution. Its remaining lag on the diagonal, which shrinks as the grid is refined, most likely comes from the corner of the square, where numerical dissipation couples neighbouring lines.

At $\nu > 0$ the shock is smooth, and once it is resolved all forms agree (Section 3.2). In practice the inviscid limit arrives as soon as the shock width $\nu/\Delta q$ falls below the grid spacing.

![Inviscid pulse](figures/square_pulse.gif)

### 3.2 Order of accuracy against an exact Cole–Hopf solution

On the periodic square $[0, 2\pi)^2$ the initial velocity is $\mathbf{u}_0 = \nabla\Phi_0$ with

$$\Phi_0 = \sin x\,\sin y + \tfrac12\cos(x + 2y), \qquad \nu = 0.1 .$$

Compressive regions steepen into curved viscous shocks by $t \approx 0.5$, and the shocks then meet and form a network. The reference uses a $1024^2$ Fourier grid. $e^{-\Phi_0/(2\nu)}$ spans a dynamic range of $5.9\times10^5$, and the exact velocity reproduces $\nabla\Phi_0$ at $t = 0$ to $8\times10^{-9}$.

![Cole-Hopf](figures/cole_hopf.png)

**Figure 2.** (a)–(d) Exact speed and velocity field. (e), (f) Pointwise error at $t = 1$ on $64^2$ nodes for first-order upwind and WENO5. (g) Cut across the strongest shock. (h) RMS error at $t = 1$ against the number of nodes per direction.

| $N$ | upwind | rate | central | rate | WENO5 | rate |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1.26e-1 | – | 5.67e-2 | – | 3.96e-2 | – |
| 64 | 7.69e-2 | 0.71 | 9.94e-3 | 2.51 | 5.33e-3 | 2.89 |
| 128 | 4.37e-2 | 0.81 | 2.35e-3 | 2.08 | 3.03e-4 | 4.14 |
| 256 | 2.36e-2 | 0.89 | 5.80e-4 | 2.02 | 1.35e-5 | 4.49 |

Each scheme approaches its design order once the shocks are resolved: 1 for upwind, 2 for central differences and 5 for WENO5. On the $256^2$ grid WENO5 is 1700 times more accurate than first-order upwind.

The time error does not limit WENO5 here, because the diffusive stability limit forces $\Delta t \propto h^2$, which makes the RK3 error $O(h^6)$. The upwind error, panel (e), is spread over the whole domain: numerical diffusion slows the decay everywhere. WENO5 errs only where the shocks are steepest.

### 3.3 Burgers turbulence and the adhesion model

A random irrotational field evolves on a $512^2$ periodic grid with $\nu = 0.01$. It is Gaussian, with energy spectrum $E(k) \propto k^4 e^{-2(k/k_0)^2}$, $k_0 = 8$, and unit RMS speed. Shocks form within $t \sim 1/(k_0 u_{\text{rms}})$ and organize into a cellular network. The network then coarsens as shocks collide and merge, while the energy decays.

In cosmology the same equation, Zel'dovich's adhesion model, describes how almost uniform matter collects into walls, filaments and clusters: matter follows the velocity field, gets trapped in the shocks and slides along them into the nodes. $512^2$ passive particles, initially uniform, are advected here with Heun's method on the interpolated velocity.

![Burgers turbulence](figures/burgulence.png)

**Figure 3.** (a)–(c) Divergence $\nabla\cdot\mathbf{u}$ in units of its standard deviation. Shocks are the thin lines of strong compression; between them the flow expands uniformly. (d)–(f) Particle density at the same times. (g) Energy spectra. (h) Energy budget, with $E(t)$ in the inset. (i) Probability density of the divergence.

![Adhesion](figures/adhesion.png)

**Figure 4.** The particles themselves, in a quarter of the domain. By $t = 0.6$ most of the matter has left the expanding cells, and it ends up on a network of thin filaments meeting at nodes.

![Adhesion model](figures/adhesion.gif)

The run passes three checks:

- **Energy budget.** It closes: $dE/dt$ from the time series matches $\tfrac12\langle(\nabla\cdot\mathbf{u})\lvert\mathbf{u}\rvert^2\rangle - \nu\langle\lvert\nabla\mathbf{u}\rvert^2\rangle$ to $9\times10^{-5}$ of its peak value. Of the initial energy $E = 0.5$, viscosity removes 0.544 by $t = 3$, while compression and expansion feed in 0.056; 0.012 remains.
- **Resolution.** Near the dealiasing cutoff the spectrum stays below $5\times10^{-5}$ of its peak, even at the most intense time, so the shocks are resolved.
- **Statistics.** The divergence has a strongly skewed distribution, with skewness −4.5, −2.9 and −1.6 at $t = 0.15$, 0.6 and 3. Its long negative tail, down to $-15\sigma$, comes from the shocks, and its sharp cutoff at small positive values from the uniformly expanding cells. A Gaussian field would have zero skewness.

For infinitely thin shocks the spectrum would be $E(k) \propto k^{-2}$ above $k_0$. At this Reynolds number the shocks are only a few hundredths wide, so the spectrum is steeper: a least-squares fit over $20 \le k \le 80$ at $t = 0.15$ gives a slope of −3.1. It steepens further as the shocks weaken and thicken.

## 4. Running

```bash
python examples/square_pulse.py    # about 6 minutes
python examples/cole_hopf.py       # about 3 minutes
python examples/burgulence.py      # about 5 minutes
```

Each script prints the numbers quoted above and writes its figures to `figures/`.

## 5. Code layout

| file | contents |
|---|---|
| `burgers2d/fd.py` | ghost-node boundary conditions; upwind, central and WENO5 one-sided derivatives; 2nd- and 4th-order Laplacians; SSP-RK3; conservative WENO5 for the scalar case |
| `burgers2d/exact.py` | exact periodic solutions by the Cole–Hopf transform |
| `burgers2d/spectral.py` | pseudo-spectral potential solver (2/3 dealiasing, integrating-factor RK4), energy budget and spectra |
| `burgers2d/style.py` | figure style shared by the examples |
| `examples/` | one script per problem |
| `burgers_2d_main.ipynb` | the original notebook: forward Euler with first-order upwind differences |
