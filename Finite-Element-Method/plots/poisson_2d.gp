# Run from the directory that holds results/ (the build directory).
# The .dat files hold one degenerate pm3d patch per triangle (see gnuplot_io.hpp).

set terminal pngcairo size 1600,1300 enhanced font 'Sans,12'
set output 'results/poisson_2d.png'

# Perceptually uniform palettes.
viridis = "0 '#440154', 1 '#3b528b', 2 '#21918c', 3 '#5ec962', 4 '#fde725'"
diverging = "0 '#2166ac', 1 '#67a9cf', 2 '#f7f7f7', 3 '#ef8a62', 4 '#b2182b'"

set multiplot title "{/:Bold 2D FEM, linear triangles}   -{/Symbol D}u = f on (0,1)^2,   u = sin({/Symbol p}x) sin(2{/Symbol p}y) + xy"

# Top: solution as a surface; pm3d borders draw the triangles themselves.
set origin 0.0, 0.42
set size 1.0, 0.56
set title 'Finite element solution u_h on a 16x16 mesh (512 triangles)'
eval sprintf('set palette defined (%s)', viridis)
set pm3d depthorder border lc rgb '#20202080' lw 0.5 corners2color mean
set view 55, 35, 1, 1.1
set xlabel 'x'
set ylabel 'y'
set zlabel 'u_h' rotate parallel
set xyplane 0
set xrange [0:1]
set yrange [0:1]
set colorbox
unset key
splot 'results/poisson_2d_solution.dat' u 1:2:3 w pm3d

# Bottom left: nodal error u_h - u, which shows where the mesh is too coarse.
set origin 0.0, 0.0
set size 0.5, 0.42
set title 'Nodal error u_h - u'
eval sprintf('set palette defined (%s)', diverging)
set view map
set size ratio -1
set pm3d noborder
unset zlabel
stats 'results/poisson_2d_error.dat' u 3 nooutput
emax = (abs(STATS_min) > abs(STATS_max)) ? abs(STATS_min) : abs(STATS_max)
set cbrange [-emax:emax]
set format cb '%.0e'
splot 'results/poisson_2d_error.dat' u 1:2:3 w pm3d

# Bottom right: convergence study.
set origin 0.5, 0.0
set size 0.5, 0.42
set size noratio
set title 'Convergence under mesh refinement'
set xlabel 'element size h'
set ylabel 'error'
set logscale xy
set format x '10^{%L}'
set format y '10^{%L}'
set xrange [*:*]
set yrange [*:*]
set grid lc rgb '#dddddd'
set key bottom right box opaque
# Reference slopes start at half the coarsest-mesh error so they do not hide the data.
stats 'results/poisson_2d_convergence.dat' every ::0::0 u 1 nooutput; h0 = STATS_max
stats 'results/poisson_2d_convergence.dat' every ::0::0 u 2 nooutput; e0 = STATS_max
stats 'results/poisson_2d_convergence.dat' every ::0::0 u 3 nooutput; g0 = STATS_max
plot 'results/poisson_2d_convergence.dat' u 1:2 w lp lw 2 pt 7 lc rgb '#1f77b4' t 'L^2 error', \
     ''                                   u 1:3 w lp lw 2 pt 5 lc rgb '#d62728' t 'H^1 error', \
     0.5*e0*(x/h0)**2 w l dt 2 lw 1.5 lc rgb '#1f77b4' t 'O(h^2)', \
     0.5*g0*(x/h0)    w l dt 2 lw 1.5 lc rgb '#d62728' t 'O(h)'

unset multiplot
