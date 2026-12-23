# Run from the directory that holds results/ (the build directory).
set encoding utf8
set terminal pngcairo size 1200,470 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/poisson_1d.png'

set border lw 1
set xtics in mirror scale 1.2,0.6
set ytics in mirror scale 1.2,0.6
set tics front
set mxtics
set mytics
set minussign
set key noopaque nobox samplen 2.5 spacing 1.2

set multiplot layout 1,2 margins 0.08,0.98,0.13,0.92 spacing 0.10,0

# (a) Piecewise-linear solutions on coarse meshes against the exact solution.
set label 1 '(a)' at graph -0.14, 1.06
set xlabel '{/:Italic x}'
set ylabel '{/:Italic u}'
set xrange [0:1]
set yrange [-1.1:1.1]
set key top right
plot 'results/poisson_1d_exact.dat' w l lw 1.4 lc rgb 'black' t 'exact', \
     'results/poisson_1d_n4.dat'  w lp lw 0.8 pt 6 ps 1.1 lc rgb '#666666' t '{/:Italic N} = 4', \
     'results/poisson_1d_n8.dat'  w lp lw 0.8 pt 4 ps 0.9 lc rgb '#666666' t '{/:Italic N} = 8', \
     'results/poisson_1d_n16.dat' w lp lw 0.8 pt 8 ps 0.9 lc rgb '#666666' t '{/:Italic N} = 16'

# (b) Convergence. Reference slopes start at half the coarsest-mesh error.
set label 1 '(b)' at graph -0.14, 1.06
set xlabel '{/:Italic h}'
set ylabel 'error'
set logscale xy
set format y '10^{%L}'
set format x '10^{%L}'
set xrange [5e-4:0.5]
set yrange [*:*]
set key top left
stats 'results/poisson_1d_convergence.dat' u 1 nooutput; h0 = STATS_max; h1 = STATS_min
ref(x) = (x >= h1 && x <= h0) ? 1 : 1/0
set samples 400
stats 'results/poisson_1d_convergence.dat' every ::0::0 u 2 nooutput; e0 = STATS_max
stats 'results/poisson_1d_convergence.dat' every ::0::0 u 3 nooutput; g0 = STATS_max
plot 'results/poisson_1d_convergence.dat' u 1:3 w lp lw 1 pt 4 ps 1.0 lc rgb 'black' t '{/:Italic H}^1 error', \
     ''                                   u 1:2 w lp lw 1 pt 7 ps 0.9 lc rgb 'black' t '{/:Italic L}^2 error', \
     ref(x)*0.5*g0*(x/h0)    w l dt (8,5) lw 1.0 lc rgb '#555555' t '{/:Italic O}({/:Italic h})', \
     ref(x)*0.5*e0*(x/h0)**2 w l dt (2,4) lw 1.0 lc rgb '#555555' t '{/:Italic O}({/:Italic h}^2)'

unset multiplot
