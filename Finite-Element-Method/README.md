# Linear finite elements for elliptic and parabolic problems

A C++20 implementation of continuous piecewise-linear ($P_1$) finite elements in one and two dimensions, with no external dependencies. Three model problems are solved and compared against exact or symmetry-derived reference values. Figures are produced with gnuplot.

## 1. Method

For $-\nabla\cdot(k\nabla u) = f$ in $\Omega$, with $u = g$ on $\Gamma_D$ and $k\,\partial_n u = 0$ on $\Gamma_N$, the weak form reads: find $u \in g + V$, $V = \lbrace v \in H^1(\Omega) : v|_{\Gamma_D} = 0 \rbrace$, such that

$$\int_\Omega k\,\nabla u\cdot\nabla v \, dx = \int_\Omega f\,v \, dx \qquad \forall\, v \in V .$$

The Neumann condition is natural and needs no explicit treatment. On a triangulation $\mathcal{T}_h$ with nodal basis $\lbrace\varphi_i\rbrace$ this yields

$$K\mathbf{u} = \mathbf{f}, \qquad K_{ij} = \int_\Omega k\,\nabla\varphi_j\cdot\nabla\varphi_i \, dx, \qquad M_{ij} = \int_\Omega \varphi_j\varphi_i \, dx .$$

Element matrices are integrated with Dunavant rules of degree 2 and 5 and assembled into CSR format from summed triplets. Dirichlet values are eliminated symmetrically, and the resulting system is solved by the conjugate gradient method with a Jacobi preconditioner. For the heat equation $u_t = \kappa\Delta u$, backward Euler gives

$$(M + \Delta t\,\kappa K)\,\mathbf{u}^{n+1} = M\,\mathbf{u}^n .$$

For $P_1$ elements and smooth solutions the expected error estimates are $\lVert u-u_h\rVert_{L^2} = O(h^2)$ and $\lvert u-u_h\rvert_{H^1} = O(h)$.

## 2. Results

### 2.1 One-dimensional diffusion with variable coefficient

$-((1+x)\,u')' = f$ on $(0,1)$, $u(0)=0$, $(1+x)\,u'(1)=0$, with exact solution $u = \sin(3\pi x/2)$.

![1D Poisson](figures/poisson_1d.png)

**Figure 1.** (a) Finite element solutions on $N = 4, 8, 16$ elements and the exact solution. (b) $L^2$ and $H^1$ errors against mesh size $h$.

| $N$ | $h$ | $\lVert e\rVert_{L^2}$ | rate | $\lvert e\rvert_{H^1}$ | rate |
|---:|---:|---:|---:|---:|---:|
| 4 | 2.500e-1 | 9.359e-2 | – | 1.109e+0 | – |
| 16 | 6.250e-2 | 5.984e-3 | 1.99 | 2.829e-1 | 0.99 |
| 64 | 1.563e-2 | 3.745e-4 | 2.00 | 7.082e-2 | 1.00 |
| 256 | 3.906e-3 | 2.341e-5 | 2.00 | 1.771e-2 | 1.00 |
| 1024 | 9.766e-4 | 1.463e-6 | 2.00 | 4.427e-3 | 1.00 |

### 2.2 Poisson equation on the unit square

$-\Delta u = f$ on $(0,1)^2$ with Dirichlet data $g = xy$ and exact solution $u = \sin(\pi x)\sin(2\pi y) + xy$.

![2D Poisson](figures/poisson_2d.png)

**Figure 2.** (a) Solution $u_h$ on a uniform $16\times16$ mesh (512 triangles). (b) Nodal error $u_h - u$ on the same mesh. (c) $L^2$ and $H^1$ errors against $h$.

| mesh | nodes | $\lVert e\rVert_{L^2}$ | rate | $\lvert e\rvert_{H^1}$ | rate |
|---:|---:|---:|---:|---:|---:|
| 4 × 4 | 25 | 1.604e-1 | – | 1.892e+0 | – |
| 16 × 16 | 289 | 1.196e-2 | 1.95 | 5.100e-1 | 0.98 |
| 64 × 64 | 4225 | 7.569e-4 | 2.00 | 1.281e-1 | 1.00 |
| 128 × 128 | 16641 | 1.893e-4 | 2.00 | 6.409e-2 | 1.00 |

### 2.3 Transient heat conduction on an L-shaped domain

$u_t = \Delta u$ on $\Omega = [-1,1]^2 \setminus (0,1]\times[-1,0)$, with $u=1$ on $y=-1$, $u=0$ on $x=1$, $\partial_n u = 0$ on the remaining walls, and $u(\cdot,0)=0$. The mesh has 1825 nodes and 3456 triangles; $\Delta t = 0.02$.

<p align="center"><img src="figures/heat_2d.gif" width="480" alt="Transient temperature field"></p>

**Figure 3.** Temperature field for $0 \le t \le 5$. The open circle marks the probe at $(0.5, 0.5)$.

![Heat equation](figures/heat_2d.png)

**Figure 4.** (a) Steady state $-\Delta u = 0$. (b) Heat content $\int_\Omega u\,dx$ and probe temperature against time. Dashed lines are the steady-state values.

The reflection $(x,y)\mapsto(-y,-x)$ maps $\Omega$ onto itself and exchanges the two Dirichlet edges, so the steady solution satisfies $u = 1 - u\circ R$. Its mean is therefore $1/2$ and $\int_\Omega u\,dx = 3/2$. The computed value is 1.50000. Near the re-entrant corner the steady solution behaves as $r^{2/3}$, and the heat flux is singular there.

## 3. Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target plots
```

The `plots` target runs the three solvers and the gnuplot scripts, writing data and figures to `build/results/`. The images in `figures/` are copies of that output.

## 4. Code layout

| file | contents |
|---|---|
| `include/fem/sparse.hpp` | CSR matrix, Jacobi-preconditioned CG, symmetric Dirichlet elimination |
| `include/fem/mesh.hpp` | structured triangulations of predicate-defined domains; boundary edges detected topologically |
| `include/fem/p1.hpp` | $P_1$ geometry, quadrature, stiffness, mass and load assembly, $L^2$ and $H^1$ error norms |
| `include/fem/gnuplot_io.hpp` | output of nodal fields on triangles for gnuplot `pm3d` |
| `src/main/` | one executable per problem |
| `plots/` | gnuplot scripts |

Each triangle is written to gnuplot as a degenerate $2\times2$ `pm3d` patch with a repeated vertex, which allows unstructured triangulations to be drawn with `splot ... with pm3d`.
