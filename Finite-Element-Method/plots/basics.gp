# Run from the directory that holds results/ (the build directory).
set encoding utf8
load 'results/basics_meta.gp'
set terminal pngcairo size 1350,1050 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/basics.png'

blues = "0 '#eef2f7', 1 '#a9bdd3', 2 '#5f82a8', 3 '#2b4f7a', 4 '#0b1f3a'"

set border lw 1
set minussign
set tics front
set key noopaque nobox samplen 2.5 spacing 1.2

set multiplot

# (a) Hat functions and the piecewise-linear interpolant.
set label 1 '(a)' at screen 0.02, 0.97
set origin 0.0, 0.52
set size 0.5, 0.45
set lmargin 9
set xlabel '{/:Italic x}'
set ylabel ''
set xrange [0:1]
set yrange [-1.0:1.6]
set xtics 0.25 in mirror
set ytics 0.5 in mirror
set mxtics 2
set mytics 2
set key bottom left
set style line 1 lw 0.8 lc rgb '#9a9a9a'
plot for [i=2:9] 'results/basics_hats.dat' u 1:i w l ls 1 notitle, \
     NaN w l ls 1 t '{/:Italic φ_i}', \
     'results/basics_interp.dat' u 1:2 w l dt (6,4) lw 1.0 lc rgb 'black' t '{/:Italic u}', \
     ''                          u 1:3 w l lw 1.5 lc rgb '#2b4f7a' t '{/:Italic u_h} = Σ {/:Italic u}({/:Italic x_i}) {/:Italic φ_i}', \
     'results/basics_nodes.dat'  u 1:2 w p pt 7 ps 0.9 lc rgb '#2b4f7a' notitle
unset label 1
set lmargin -1

# (b) One 2D basis function on a locally refined mesh.
set label 2 '(b)' at screen 0.52, 0.97
set origin 0.5, 0.50
set size 0.5, 0.50
eval sprintf('set palette defined (%s)', blues)
set pm3d depthorder border lc rgb '#303030' lw 0.5 corners2color mean
set view 55, 30, 1, 1.1
unset colorbox
set xyplane 0
set xrange [0:1]
set yrange [0:1]
set zrange [0:1]
set xtics 0.5 out nomirror offset 0,-0.3
set ytics 0.5 out nomirror
set ztics 0.5 out nomirror
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
set zlabel '{/:Italic φ_i}' rotate parallel
unset key
splot 'results/basics_phi.dat' u 1:2:3 w pm3d
unset label 2
unset zlabel

# (c), (d) Sparsity pattern before and after reverse Cuthill-McKee.
set view map
set size ratio -1
set xrange [-0.5:nn-0.5]
set yrange [nn-0.5:-0.5]
set xtics 20 in mirror offset 0,0
set ytics 20 in mirror
set mxtics 2
set mytics 2
set xlabel 'column'
set ylabel 'row'
set size noratio

set label 3 '(c)' at screen 0.02, 0.47
set origin 0.0, 0.0
set size 0.33, 0.47
set size ratio -1
set title sprintf('creation order, bandwidth %d', band_natural) font ',12'
plot 'results/basics_spy_natural.dat' u 1:2 w p pt 5 ps 0.35 lc rgb '#0b1f3a'
unset label 3

set label 4 '(d)' at screen 0.35, 0.47
set origin 0.33, 0.0
set size 0.33, 0.47
set size ratio -1
set title sprintf('reverse Cuthill–McKee, bandwidth %d', band_rcm) font ',12'
plot 'results/basics_spy_rcm.dat' u 1:2 w p pt 5 ps 0.35 lc rgb '#0b1f3a'
unset label 4
unset title

# (e) PCG residual histories.
set label 5 '(e)' at screen 0.68, 0.47
set origin 0.66, 0.03
set size 0.34, 0.42
set size noratio
set autoscale xy
set xrange [0:*]
set yrange [1e-10:10]
set logscale y
set format y '10^{%L}'
set xtics 100
set ytics () 
do for [k=-10:0:2] { set ytics add (10.0**k) }
set for [k=-10:0] ytics add ('' 10.0**k 1)
set mxtics 2
set xlabel 'CG iteration'
set ylabel '‖{/:Italic r_k}‖ / ‖{/:Italic b}‖'
set key top right spacing 1.1
array sizes[5] = ["16", "32", "64", "128", "256"]
array shades[5] = ["#a9bdd3", "#7f9cbd", "#5f82a8", "#2b4f7a", "#0b1f3a"]
plot for [k=1:5] sprintf('results/basics_cg_n%s.dat', sizes[k]) u 1:2 w l lw 1.3 lc rgb shades[k] \
     t sprintf('%s × %s', sizes[k], sizes[k])

unset multiplot
