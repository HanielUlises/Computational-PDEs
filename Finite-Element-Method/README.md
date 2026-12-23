# Finite Element Method (C++ + gnuplot)

A small, dependency-free finite element code in C++20, with three solvers
that are checked against exact solutions and rendered with gnuplot.

| Program | Problem | What it shows |
|---|---|---|
| `fem_1d_poisson` | `-((1+x) u')' = f` on (0,1), `u(0)=0`, `k u'(1)=0` | Variable coefficients, essential vs. natural boundary conditions, convergence rates |
| `fem_2d_poisson` | `-Δu = f` on the unit square, nonzero Dirichlet data | P1 triangles, Dirichlet lifting, L² = O(h²) and H¹ = O(h) |
| `fem_2d_heat` | `u_t = Δu` on an L-shaped plate | Mass + stiffness matrices, backward Euler, insulated (natural) walls, flow around a re-entrant corner |

## Build and run

```bash
cmake -S . -B build
cmake --build build --target plots   # builds, runs every solver, renders the figures
```

Figures and data are written to `build/results/`:

- `poisson_1d.png`: coarse-mesh solutions vs. exact, and the convergence plot
- `poisson_2d.png`: 3D surface with the triangulation, nodal error map, and convergence plot
- `heat_2d.gif`: animation of the transient
- `heat_2d.png`: steady state, and the heat content and a probe temperature approaching it

You can also run a single solver and script yourself from `build/`:
`./fem_2d_poisson && gnuplot ../plots/poisson_2d.gp`.

## Verification

Both convergence studies hit the theoretical rates for linear elements:

```
1D:  L2 rate 2.00,  H1 rate 1.00   (4 to 1024 elements)
2D:  L2 rate 2.00,  H1 rate 1.00   (4x4 to 128x128 meshes)
```

The heat problem has a built-in check. The L-shaped domain is symmetric under
`(x, y) -> (-y, -x)`, which swaps the heater (`u = 1`) and the sink (`u = 0`).
So the steady temperature satisfies `u = 1 - u∘reflection`, its mean is exactly
1/2, and `∫u dΩ = 1.5` on the area-3 plate. The solver gets `1.50000`.

## Layout

```
include/fem/
  sparse.hpp      CSR matrix from summed triplets, Jacobi-preconditioned CG,
                  symmetric Dirichlet elimination
  mesh.hpp        structured triangulations of any domain carved out by a
                  predicate; boundary found from edges owned by one triangle
  p1.hpp          P1 element geometry, quadrature (degree 2 and 5), stiffness,
                  mass and load assembly, L2/H1 error norms
  gnuplot_io.hpp  writes nodal fields on triangles for gnuplot's pm3d
src/main/         one executable per file
plots/            gnuplot scripts (run from the build directory)
```

### Plotting unstructured triangles in gnuplot

`pm3d` colours quadrilaterals built from two consecutive scan lines. Each
triangle is written as its own 2×2 block with the last vertex repeated, a
degenerate quad that *is* the triangle. Blocks are separated by two blank
lines. That lets plain `splot 'file' with pm3d` draw any triangulation, and
`set pm3d border` draws the mesh edges for free.
