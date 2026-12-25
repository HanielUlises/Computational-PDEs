# Run from the directory that holds results/ (the build directory).
set encoding utf8
set terminal pngcairo size 1350,1000 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/supg.png'

blues = "0 '#eef2f7', 1 '#a9bdd3', 2 '#5f82a8', 3 '#2b4f7a', 4 '#0b1f3a'"

set border lw 1
set minussign
set key noopaque nobox samplen 2.5 spacing 1.2

set multiplot

# (a), (b) Galerkin and SUPG solutions as surfaces, same axes.
eval sprintf('set palette defined (%s)', blues)
set pm3d depthorder border lc rgb '#303030' lw 0.25 corners2color mean
set view 52, 235, 1, 1.15
set xyplane 0
set xrange [0:1]
set yrange [0:1]
set zrange [-1.5:3.5]
set cbrange [-1.5:3.5]
set xtics 0.5 out nomirror
set ytics 0.5 out nomirror
set ztics 1 out nomirror
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
set zlabel '{/:Italic u_h}' rotate parallel
unset colorbox
unset key

set label 1 '(a)' at screen 0.02, 0.97
set origin 0.0, 0.47
set size 0.5, 0.53
set title 'Galerkin' font ',13'
splot 'results/supg_galerkin.dat' u 1:2:3 w pm3d
unset label 1

set label 2 '(b)' at screen 0.52, 0.97
set origin 0.5, 0.47
set size 0.5, 0.53
set title 'SUPG' font ',13'
splot 'results/supg_stabilised.dat' u 1:2:3 w pm3d
unset label 2
unset title

# (c) Cross-section y = 0.75: interior layer near x = 0.29, boundary layer at x = 1.
set label 3 '(c)' at screen 0.02, 0.46
set origin 0.0, 0.02
set size 0.98, 0.43
set xrange [0:1]
set autoscale y
set xtics 0.1 in mirror
set ytics 0.5 in mirror
set mxtics 2
set mytics 2
set xlabel '{/:Italic x}'
set ylabel '{/:Italic u_h}({/:Italic x}, 0.75)'
set key top left
x_layer = (0.75 - 0.3)/tan(1.0)
set arrow 1 from x_layer, graph 0 to x_layer, graph 1 nohead dt (4,4) lw 0.8 lc rgb '#888888'
set label 4 'streamline through (0, 0.3)' at x_layer + 0.01, graph 0.92 font ',11' tc rgb '#555555'
plot 'results/supg_profile.dat' u 1:2 w lp lw 1 pt 6 ps 0.6 lc rgb '#b2182b' t 'Galerkin', \
     ''                         u 1:3 w lp lw 1.3 pt 7 ps 0.5 lc rgb '#0b1f3a' t 'SUPG'

unset multiplot
