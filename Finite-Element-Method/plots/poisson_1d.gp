# Run from the directory that holds results/ (the build directory).
set terminal pngcairo size 1400,560 enhanced font 'Sans,12'
set output 'results/poisson_1d.png'

set multiplot layout 1,2 title "{/:Bold 1D FEM}   -((1+x) u')' = f,   u(0) = 0,   k u'(1) = 0"

# Left: piecewise-linear solutions on coarse meshes against the exact solution.
set title 'Linear elements vs exact solution'
set xlabel 'x'
set ylabel 'u(x)'
set key bottom left box opaque
set grid lc rgb '#dddddd'
set xrange [0:1]
plot 'results/poisson_1d_exact.dat' w l lw 3 lc rgb '#222222' t 'exact  sin(3{/Symbol p}x/2)', \
     'results/poisson_1d_n4.dat'  w lp lw 2 pt 7 ps 1.2 lc rgb '#d62728' t '4 elements', \
     'results/poisson_1d_n8.dat'  w lp lw 2 pt 5 ps 1.0 lc rgb '#ff7f0e' t '8 elements', \
     'results/poisson_1d_n16.dat' w lp lw 2 pt 9 ps 1.0 lc rgb '#1f77b4' t '16 elements'

# Right: convergence. Reference lines are anchored at the coarsest mesh.
set title 'Convergence under mesh refinement'
set xlabel 'element size h'
set ylabel 'error'
set logscale xy
set format y '10^{%L}'
set format x '10^{%L}'
set xrange [*:*]
set key top left box opaque
# Reference slopes start at half the coarsest-mesh error so they do not hide the data.
stats 'results/poisson_1d_convergence.dat' every ::0::0 u 1 nooutput; h0 = STATS_max
stats 'results/poisson_1d_convergence.dat' every ::0::0 u 2 nooutput; e0 = STATS_max
stats 'results/poisson_1d_convergence.dat' every ::0::0 u 3 nooutput; g0 = STATS_max
plot 'results/poisson_1d_convergence.dat' u 1:2 w lp lw 2 pt 7 lc rgb '#1f77b4' t 'L^2 error', \
     ''                                   u 1:3 w lp lw 2 pt 5 lc rgb '#d62728' t 'H^1 error', \
     0.5*e0*(x/h0)**2 w l dt 2 lw 1.5 lc rgb '#1f77b4' t 'O(h^2)', \
     0.5*g0*(x/h0)    w l dt 2 lw 1.5 lc rgb '#d62728' t 'O(h)'

unset multiplot
