# Linear finite elements for elliptic, parabolic, hyperbolic and eigenvalue problems

A C++20 implementation of continuous piecewise-linear ($P_1$) finite elements in one and two dimensions, with no external dependencies. Eight model problems are solved: diffusion, heat conduction, adaptive refinement at a corner singularity, membrane eigenmodes, wave diffraction, linear elasticity and convection-dominated transport. Each is compared against exact or reference values. Figures are produced with gnuplot.

## 1. Method

For $-\nabla\cdot(k\nabla u) = f$ in $\Omega$, with $u = g$ on $\Gamma_D$ and $k\,\partial_n u = 0$ on $\Gamma_N$, the weak form reads: find $u \in g + V$, $V = \lbrace v \in H^1(\Omega) : v|_{\Gamma_D} = 0 \rbrace$, such that

$$\int_\Omega k\,\nabla u\cdot\nabla v \, dx = \int_\Omega f\,v \, dx \qquad \forall\, v \in V .$$

The Neumann condition is natural and needs no explicit treatment. On a triangulation $\mathcal{T}_h$ with nodal basis $\lbrace\varphi_i\rbrace$ this yields

$$K\mathbf{u} = \mathbf{f}, \qquad K_{ij} = \int_\Omega k\,\nabla\varphi_j\cdot\nabla\varphi_i \, dx, \qquad M_{ij} = \int_\Omega \varphi_j\varphi_i \, dx .$$

Element matrices are integrated with Dunavant rules of degree 2 and 5 and assembled into CSR format from summed triplets. Dirichlet values are eliminated symmetrically, and the resulting system is solved by the conjugate gradient method with a Jacobi preconditioner. For the heat equation $u_t = \kappa\Delta u$, backward Euler gives

$$(M + \Delta t\,\kappa K)\,\mathbf{u}^{n+1} = M\,\mathbf{u}^n .$$

For $P_1$ elements and smooth solutions the expected error estimates are $\lVert u-u_h\rVert_{L^2} = O(h^2)$ and $\lvert u-u_h\rvert_{H^1} = O(h)$.

Nonsymmetric systems (Section 3.8) are solved with restarted GMRES. Locally refined meshes (Section 3.4) are produced by newest-vertex bisection.

## 2. Building blocks

![Building blocks](figures/basics.png)

**Figure 2.** (a) Hat functions $\varphi_i$ on a non-uniform 1D mesh and the interpolant $u_h = \sum_i u(x_i)\,\varphi_i$. (b) One 2D basis function on a locally refined triangulation. It equals 1 at its node and 0 at all others, and its support is the patch of triangles around the node. (c) Nonzero pattern of the stiffness matrix of that mesh (114 nodes, 728 nonzeros) in the order in which refinement created the nodes. (d) The same matrix after reverse Cuthill–McKee renumbering. The bandwidth drops from 65 to 15. (e) Relative residual of Jacobi-preconditioned CG for the Poisson problem of Section 3.2.

Since $\kappa(K) = O(h^{-2})$, CG needs $O(h^{-1})$ iterations: 30, 61, 117, 224 and 431 on meshes of 16², 32², 64², 128² and 256² cells. Each halving of $h$ doubles the iteration count.

## 3. Results

### 3.1 One-dimensional diffusion with variable coefficient

$-((1+x)\,u')' = f$ on $(0,1)$, $u(0)=0$, $(1+x)\,u'(1)=0$, with exact solution $u = \sin(3\pi x/2)$.

![1D Poisson](figures/poisson_1d.png)

**Figure 2.** (a) Finite element solutions on $N = 4, 8, 16$ elements and the exact solution. (b) $L^2$ and $H^1$ errors against mesh size $h$.

| $N$ | $h$ | $\lVert e\rVert_{L^2}$ | rate | $\lvert e\rvert_{H^1}$ | rate |
|---:|---:|---:|---:|---:|---:|
| 4 | 2.500e-1 | 9.359e-2 | – | 1.109e+0 | – |
| 16 | 6.250e-2 | 5.984e-3 | 1.99 | 2.829e-1 | 0.99 |
| 64 | 1.563e-2 | 3.745e-4 | 2.00 | 7.082e-2 | 1.00 |
| 256 | 3.906e-3 | 2.341e-5 | 2.00 | 1.771e-2 | 1.00 |
| 1024 | 9.766e-4 | 1.463e-6 | 2.00 | 4.427e-3 | 1.00 |

### 3.2 Poisson equation on the unit square

$-\Delta u = f$ on $(0,1)^2$ with Dirichlet data $g = xy$ and exact solution $u = \sin(\pi x)\sin(2\pi y) + xy$.

![2D Poisson](figures/poisson_2d.png)

**Figure 3.** (a) Solution $u_h$ on a uniform $16\times16$ mesh (512 triangles). (b) Nodal error $u_h - u$ on the same mesh. (c) $L^2$ and $H^1$ errors against $h$.

| mesh | nodes | $\lVert e\rVert_{L^2}$ | rate | $\lvert e\rvert_{H^1}$ | rate |
|---:|---:|---:|---:|---:|---:|
| 4 × 4 | 25 | 1.604e-1 | – | 1.892e+0 | – |
| 16 × 16 | 289 | 1.196e-2 | 1.95 | 5.100e-1 | 0.98 |
| 64 × 64 | 4225 | 7.569e-4 | 2.00 | 1.281e-1 | 1.00 |
| 128 × 128 | 16641 | 1.893e-4 | 2.00 | 6.409e-2 | 1.00 |

### 3.3 Transient heat conduction on an L-shaped domain

$u_t = \Delta u$ on $\Omega = [-1,1]^2 \setminus (0,1]\times[-1,0)$, with $u=1$ on $y=-1$, $u=0$ on $x=1$, $\partial_n u = 0$ on the remaining walls, and $u(\cdot,0)=0$. The mesh has 1825 nodes and 3456 triangles; $\Delta t = 0.02$.

<p align="center"><img src="figures/heat_2d.gif" width="480" alt="Transient temperature field"></p>

**Figure 4.** Temperature field for $0 \le t \le 5$. The open circle marks the probe at $(0.5, 0.5)$.

![Heat equation](figures/heat_2d.png)

**Figure 5.** (a) Steady state $-\Delta u = 0$. (b) Heat content $\int_\Omega u\,dx$ and probe temperature against time. Dashed lines are the steady-state values.

The reflection $(x,y)\mapsto(-y,-x)$ maps $\Omega$ onto itself and exchanges the two Dirichlet edges, so the steady solution satisfies $u = 1 - u\circ R$. Its mean is therefore $1/2$ and $\int_\Omega u\,dx = 3/2$. The computed value is 1.50000. Near the re-entrant corner the steady solution behaves as $r^{2/3}$, and the heat flux is singular there.

### 3.4 Adaptive refinement at a re-entrant corner

$-\Delta u = 0$ on the L-shaped domain of Section 3.3, with Dirichlet data taken from the exact solution $u = r^{2/3}\sin(2\theta/3)$, $0 \le \theta \le 3\pi/2$. This is the leading singular term at a corner of interior angle $3\pi/2$: $\nabla u \sim r^{-1/3}$ is unbounded at the origin, so $u \notin H^2(\Omega)$. On uniform meshes the energy error therefore decays as $h^{2/3} = N^{-1/3}$ in the number of nodes $N$, instead of $N^{-1/2}$.

The adaptive loop SOLVE → ESTIMATE → MARK → REFINE starts from a 4 × 4 mesh. Its components are:

- **Estimate.** The residual estimator. For $f = 0$ and $P_1$ elements only the jumps of the normal flux across interior edges remain:
  $$\eta_T^2 = \tfrac12 \sum_{E\subset\partial T\setminus\partial\Omega} h_E \,\lVert [\partial_n u_h] \rVert_{L^2(E)}^2, \qquad \eta^2 = \sum_T \eta_T^2 .$$
- **Mark.** The Dörfler criterion with $\theta = 0.3$: the smallest set of elements that carries 30 % of $\eta^2$.
- **Refine.** Newest-vertex bisection with a conforming closure, so the mesh never has hanging nodes and its angles stay bounded.

![Adaptive refinement](figures/adaptive.png)

**Figure 6.** (a)–(c) Adapted meshes after 16, 26 and 36 steps; (c) is magnified 10× around the corner. (d) Solution on mesh (b), with contours at $u = 0.25, 0.5, \dots$ (e) Error indicators $\eta_T$ on a uniform 32 × 32 mesh, which are concentrated at the corner. (f) The same quantity on mesh (b), where it is nearly equidistributed. (g) Energy error against the number of nodes.

| mesh | nodes | $\lvert e\rvert_{H^1}$ | $\eta$ | $\eta / \lvert e\rvert_{H^1}$ |
|---|---:|---:|---:|---:|
| uniform | 3201 | 4.849e-2 | 1.657e-1 | 3.42 |
| uniform | 49665 | 1.943e-2 | 6.664e-2 | 3.43 |
| adaptive, step 16 | 310 | 4.982e-2 | 1.706e-1 | 3.43 |
| adaptive, step 26 | 2112 | 1.854e-2 | 6.405e-2 | 3.46 |
| adaptive, step 36 | 12905 | 7.397e-3 | 2.564e-2 | 3.47 |
| adaptive, step 46 | 67791 | 3.212e-3 | 1.113e-2 | 3.46 |

The measured rates are $N^{-0.33}$ for the uniform meshes and $N^{-0.51}$ for the adaptive ones, which is optimal for $P_1$. The adaptive mesh with 2112 nodes matches the accuracy of the uniform mesh with 49665 nodes. The effectivity index $\eta/\lvert e\rvert_{H^1}$ stays near 3.46 throughout, so the estimator is a reliable stopping criterion.

### 3.5 Vibration modes of the L-shaped membrane

$-\Delta u = \lambda u$ on the L-shaped domain, with $u = 0$ on the boundary. The Galerkin method gives the generalized eigenproblem $K\mathbf{x} = \lambda_h M\mathbf{x}$. Its smallest eigenpairs are computed by inverse subspace iteration with Rayleigh–Ritz projection: each sweep solves $K Y = M X$ by CG and then solves a small dense symmetric-definite problem by Cholesky factorization and Jacobi rotations.

![Eigenmodes](figures/eigenmodes.png)

**Figure 7.** The first twelve eigenmodes on a mesh with $h = 1/32$ (3201 nodes), normalized to $\max\lvert u\rvert = 1$. Black curves are nodal lines.

<p align="center"><img src="figures/eigen_convergence.png" width="520" alt="Eigenvalue convergence"></p>

**Figure 8.** Eigenvalue error against $h$ for $\lambda_1$ and $\lambda_3$.

| $h$ | nodes | $\lambda_{1,h}$ | error | rate | $\lambda_{3,h}$ | error | rate |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/4 | 65 | 10.573955 | 9.34e-1 | – | 22.819007 | 3.08e+0 | – |
| 1/16 | 833 | 9.728373 | 8.87e-2 | 1.64 | 19.929585 | 1.90e-1 | 2.00 |
| 1/64 | 12545 | 9.650416 | 1.07e-2 | 1.49 | 19.751100 | 1.19e-2 | 2.00 |
| 1/128 | 49665 | 9.643657 | 3.93e-3 | 1.44 | 19.742182 | 2.97e-3 | 2.00 |

Two exact references are available:

- $\lambda_1 = 9.6397238440219$ (Fox, Henrici and Moler, 1967). Its mode behaves like $r^{2/3}$ at the corner, so the error decays only as $h^{4/3}$. The measured rate approaches this value from above.
- $\lambda_3 = 2\pi^2$. Its mode is $\pm\sin(\pi x)\sin(\pi y)$ on each of the three unit squares and is smooth, so the error decays as $h^2$.

Every computed eigenvalue lies above the exact one, as the min–max principle requires for a conforming method. The pairs $\lambda_8 \approx \lambda_9 \approx 5\pi^2$ are separated only by discretization error.

### 3.6 Diffraction through a double slit

$u_{tt} + \sigma u_t = \Delta u$ in $[0,3]\times[-1.5,1.5]$, padded on the right, top and bottom by an absorbing layer of width 0.4. A wall at $0.5 < x < 0.6$ has two slits of width 0.1 centred at $y = \pm 0.3$. A plane wave of wavelength $\lambda = 0.2$ enters from the left.

No boundary node is pinned; every condition is natural:

| boundary | condition | effect |
|---|---|---|
| wall faces | $\partial_n u = 0$ | hard reflector |
| top and bottom, left of the wall | $\partial_n u = 0$ | exact for a plane wave travelling along $x$ |
| $x = 0$ | $\partial_n u + u_t = 2 f'(t)$ | injects $f(t-x)$ and absorbs the reflected wave |
| outer sides right of the wall | $\partial_n u + u_t = 0$ | first-order absorbing condition |

The absorbing condition is exact only at normal incidence. The layer damping $\sigma$ therefore rises quadratically to 30 inside the layer and removes the residual reflections. In the weak form these conditions add a boundary damping matrix and a load:

$$M\ddot{\mathbf{u}} + C\dot{\mathbf{u}} + K\mathbf{u} = \mathbf{F}(t), \qquad C_{ij} = \int_{\Gamma_\mathrm{abs}} \varphi_i\varphi_j\,ds + \int_\Omega \sigma\,\varphi_i\varphi_j\,dx .$$

The system is integrated by the average-acceleration Newmark scheme ($\beta = 1/4$, $\gamma = 1/2$), which is implicit, unconditionally stable and has no numerical damping. The mesh has 81256 nodes (16 per wavelength) and the time step is $\Delta t = T/40$.

<p align="center"><img src="figures/wave.gif" width="520" alt="Double-slit diffraction"></p>

**Figure 9.** Wave field for $0 \le t \le 4$.

![Double slit intensity](figures/wave.png)

**Figure 10.** (a) Time-averaged intensity $\langle u^2\rangle$ over $4 \le t \le 6$. The dashed curves are the hyperbolae $\lvert r_1 - r_2\rvert = m\lambda$, $m = 0, \pm1, \pm2$, on which waves from the two slits arrive in phase. (b) Intensity on the line $x = 2.5$. Dashed lines mark the predicted maxima.

The slits radiate as two coherent line sources, and the bright fringes follow the hyperbolae. On the screen the predicted first-order maxima are at $y = \pm 0.679$. The computed maxima are at $-0.663$ and $+0.713$, so their mean distance from the axis is $0.688$, within 1.3 %. The whole pattern is shifted upwards by 0.025, two mesh cells. All cell diagonals of the structured mesh point the same way, so the $P_1$ phase error is not symmetric under $y \mapsto -y$.

### 3.7 Linear elasticity: cantilever beam

A beam of length $L = 5$ and depth $D = 1$ is in plane stress, with $E = 1000$ and $\nu = 0.3$. It is clamped at $x = 0$ and loaded at $x = L$ by a parabolic shear traction with resultant $P = -1$. Timoshenko and Goodier give the exact elasticity solution for this load:

$$u_x = -\frac{P y}{6EI}\Big[(6L-3x)x + (2+\nu)\big(y^2 - \tfrac{D^2}{4}\big)\Big], \qquad u_y = \frac{P}{6EI}\Big[3\nu y^2 (L-x) + \tfrac{(4+5\nu)D^2 x}{4} + (3L-x)x^2\Big],$$

with $I = D^3/12$. Its stresses are $\sigma_{xx} = -P(L-x)y/I$, $\sigma_{yy} = 0$ and $\sigma_{xy} = P(D^2/4-y^2)/(2I)$. Imposing this displacement on $x = 0$ and this traction on $x = L$ lets the true error be measured. The unknowns are the two displacement components at each node. On each triangle the strain $\boldsymbol\varepsilon = B\mathbf{u}_T$ is constant, and the element stiffness is $\lvert T\rvert B^{\mathsf T} C B$.

![Cantilever](figures/elasticity.png)

**Figure 11.** (a) Deformed beam on the 40 × 8 mesh, displacements magnified twice, colored by von Mises stress. The dashed line is the undeformed shape. (b) Centreline deflection on that mesh and the exact deflection. (c) $L^2$ and energy errors (left axis) and the ratio of computed to exact tip deflection (right axis) against the number of unknowns.

| mesh | dofs | $\lVert e\rVert_{L^2}$ | rate | energy error | rate | $u_{y,h}/u_y$ at tip |
|---:|---:|---:|---:|---:|---:|---:|
| 10 × 2 | 66 | 2.512e-1 | – | 4.853e-1 | – | 0.552 |
| 20 × 4 | 210 | 9.663e-2 | 1.38 | 2.995e-1 | 0.70 | 0.828 |
| 40 × 8 | 738 | 2.798e-2 | 1.79 | 1.607e-1 | 0.90 | 0.950 |
| 80 × 16 | 2754 | 7.288e-3 | 1.94 | 8.195e-2 | 0.97 | 0.987 |
| 160 × 32 | 10626 | 1.842e-3 | 1.98 | 4.118e-2 | 0.99 | 0.997 |
| 320 × 64 | 41730 | 4.618e-4 | 2.00 | 2.062e-2 | 1.00 | 0.999 |

The exact tip deflection is $-0.51375$. Of this, $-0.5$ is the Euler–Bernoulli value $PL^3/(3EI)$ and $-0.01375$ is the shear correction. Linear triangles represent bending poorly ("shear locking"). With two elements across the depth the beam deflects only 55 % of the true amount, and the asymptotic rates $O(h^2)$ and $O(h)$ appear only once the elements are several times smaller than $D$.

### 3.8 Convection-dominated transport: Galerkin and SUPG

The problem is $-\varepsilon\Delta u + \mathbf{b}\cdot\nabla u = 0$ on $(0,1)^2$, with $\varepsilon = 10^{-4}$ and $\mathbf{b} = (\cos 1, \sin 1)$, skewed to the mesh.

- **Boundary data.** $u = 1$ on the bottom edge and on the left edge below $y = 0.3$, and $u = 0$ elsewhere.
- **Interior layer.** The jump at $(0, 0.3)$ is carried along the streamline through that point, where it forms an interior layer of width $O(\sqrt\varepsilon)$.
- **Boundary layers.** Where the plateau $u = 1$ meets the outflow edges, boundary layers of width $O(\varepsilon)$ form.

On a 64 × 64 mesh the cell Péclet number is $\lvert\mathbf{b}\rvert h/(2\varepsilon) = 78$.

Streamline-upwind Petrov–Galerkin (SUPG; Brooks and Hughes, 1982) adds the element residual, tested against $\mathbf{b}\cdot\nabla v$, to the Galerkin form:

$$\sum_T \tau_T \int_T \big(-\varepsilon\Delta u_h + \mathbf{b}\cdot\nabla u_h\big)\,(\mathbf{b}\cdot\nabla v)\,dx, \qquad \tau_T = \frac{h_T}{2\lvert\mathbf{b}\rvert}\Big(\coth \mathrm{Pe}_T - \frac{1}{\mathrm{Pe}_T}\Big).$$

This term is consistent, because it vanishes for the exact solution. It adds diffusion only along streamlines. For $P_1$ elements $\Delta u_h = 0$ on each triangle.

![SUPG](figures/supg.png)

**Figure 12.** (a) Galerkin solution. (b) SUPG solution. (c) Both solutions along $y = 0.75$, which crosses the interior layer near $x = 0.29$ and the outflow layer at $x = 1$.

| method | $\min u_h$ | $\max u_h$ | GMRES iterations |
|---|---:|---:|---:|
| Galerkin | −1.464 | 3.476 | 937 |
| SUPG | −0.025 | 1.146 | 100 |

The exact solution lies in $[0, 1]$. The Galerkin solution oscillates node to node across the whole downstream region, with errors larger than the solution itself. SUPG resolves the interior layer sharply, with a small overshoot at the outflow layer, which no mesh this coarse can resolve. SUPG also makes the system much better conditioned for GMRES.

## 4. Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target plots
```

The `plots` target runs the nine executables and their gnuplot scripts, writing data and figures to `build/results/`. A full run takes about two minutes, most of it in the eigenvalue convergence study. The images in `figures/` are copies of that output.

## 5. Code layout

| file | contents |
|---|---|
| `include/fem/sparse.hpp` | CSR matrix, Jacobi-preconditioned CG and restarted GMRES, symmetric Dirichlet elimination |
| `include/fem/mesh.hpp` | structured triangulations of predicate-defined domains; edge list with neighbors; boundary detected topologically |
| `include/fem/refine.hpp` | newest-vertex bisection with conforming closure, Dörfler marking |
| `include/fem/p1.hpp` | $P_1$ geometry, quadrature, stiffness, (weighted) mass and load assembly, $L^2$ and $H^1$ error norms |
| `include/fem/eigen.hpp` | inverse subspace iteration for $K\mathbf{x} = \lambda M\mathbf{x}$; dense Cholesky and Jacobi eigensolver |
| `include/fem/gnuplot_io.hpp` | output of nodal fields on triangles for gnuplot `pm3d`, mesh wireframes and regular grids |
| `src/main/` | one executable per problem |
| `plots/` | gnuplot scripts |

Each triangle is written to gnuplot as a degenerate $2\times2$ `pm3d` patch with a repeated vertex, which allows unstructured triangulations to be drawn with `splot ... with pm3d`.
