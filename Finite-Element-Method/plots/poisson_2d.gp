# Run from the directory that holds results/ (the build directory).
# The .dat files hold one degenerate pm3d patch per triangle (see gnuplot_io.hpp).
set encoding utf8
set terminal pngcairo size 1300,1150 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/poisson_2d.png'

blues = "0 '#eef2f7', 1 '#a9bdd3', 2 '#5f82a8', 3 '#2b4f7a', 4 '#0b1f3a'"
rdbu  = "0 '#2166ac', 1 '#67a9cf', 2 '#f7f7f7', 3 '#ef8a62', 4 '#b2182b'"

set border lw 1
set minussign
set key noopaque nobox samplen 2.5 spacing 1.2

set multiplot

# (a) Solution on a 16 x 16 mesh; pm3d borders draw the triangles.
set label 1 '(a)' at screen 0.03, 0.93
set origin 0.0, 0.43
set size 0.9, 0.64
eval sprintf('set palette defined (%s)', blues)
set pm3d depthorder border lc rgb '#303030' lw 0.4 corners2color mean
set view 58, 35, 1, 1.15
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
set zlabel '{/:Italic u_h}' rotate parallel
set xyplane 0
set xrange [0:1]
set yrange [0:1]
set xtics 0.5 out nomirror
set ytics 0.5 out nomirror
set ztics 0.5 out nomirror
set cbtics 0.5 out
set colorbox vertical user origin 0.90, 0.56 size 0.015, 0.30
unset key
splot 'results/poisson_2d_solution.dat' u 1:2:3 w pm3d

# (b) Nodal error u_h - u.
unset label 1
set label 2 '(b)' at screen 0.03, 0.43
set origin 0.0, 0.0
set size 0.5, 0.43
eval sprintf('set palette defined (%s)', rdbu)
set view map
set size ratio -1
set pm3d noborder
unset zlabel
set tics front
set xtics 0.25 in mirror
set ytics 0.25 in mirror
set mxtics 2
set mytics 2
set colorbox default vertical
stats 'results/poisson_2d_error.dat' u 3 nooutput
emax = 1e3*((abs(STATS_min) > abs(STATS_max)) ? abs(STATS_min) : abs(STATS_max))
set cbrange [-emax:emax]
set cbtics auto in
set format cb '%g'
set cbtics 2
set cblabel '10^3 ({/:Italic u_h} − {/:Italic u})'
splot 'results/poisson_2d_error.dat' u 1:2:(1e3*$3) w pm3d

# (c) Convergence study. Reference slopes start at half the coarsest-mesh error.
unset label 2
set label 3 '(c)' at screen 0.52, 0.43
set origin 0.52, 0.03
set size 0.46, 0.38
set size noratio
set xlabel '{/:Italic h}'
set ylabel 'error'
unset cblabel
set logscale xy
set format x '10^{%L}'
set format y '10^{%L}'
set xtics in mirror (0.01, 0.1)
set for [k=2:9] xtics add ("" k*0.001 1, "" k*0.01 1, "" k*0.1 1)
set ytics 10 in mirror
set mxtics default
set mytics 10
set xrange [5e-3:0.4]
set yrange [*:*]
set key bottom right
stats 'results/poisson_2d_convergence.dat' u 1 nooutput; h0 = STATS_max; h1 = STATS_min
ref(x) = (x >= h1 && x <= h0) ? 1 : 1/0
set samples 400
stats 'results/poisson_2d_convergence.dat' every ::0::0 u 2 nooutput; e0 = STATS_max
stats 'results/poisson_2d_convergence.dat' every ::0::0 u 3 nooutput; g0 = STATS_max
plot 'results/poisson_2d_convergence.dat' u 1:3 w lp lw 1 pt 4 ps 1.0 lc rgb 'black' t '{/:Italic H}^1 error', \
     ''                                   u 1:2 w lp lw 1 pt 7 ps 0.9 lc rgb 'black' t '{/:Italic L}^2 error', \
     ref(x)*0.5*g0*(x/h0)    w l dt (8,5) lw 1.0 lc rgb '#555555' t '{/:Italic O}({/:Italic h})', \
     ref(x)*0.5*e0*(x/h0)**2 w l dt (2,4) lw 1.0 lc rgb '#555555' t '{/:Italic O}({/:Italic h}^2)'

unset multiplot
