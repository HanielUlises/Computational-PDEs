# Run from the directory that holds results/ (the build directory).
set encoding utf8
load 'results/elasticity_meta.gp'
set terminal pngcairo size 1300,980 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/elasticity.png'

heat = "0 '#fff7ec', 1 '#fdd49e', 2 '#fc8d59', 3 '#d7301f', 4 '#7f0000'"

set border lw 1
set minussign
set tics front
set key noopaque nobox samplen 2.5 spacing 1.2

set multiplot

# (a) Deformed beam coloured by von Mises stress, over the undeformed outline.
set label 1 '(a)' at screen 0.02, 0.97
set origin 0.0, 0.50
set size 1.0, 0.48
eval sprintf('set palette defined (%s)', heat)
set view map
set size ratio -1
set pm3d corners2color mean border lc rgb '#303030' lw 0.35
set xrange [-0.3:L+0.3]
set yrange [-1.5:0.7]
set xtics 1 in mirror
set ytics 0.5 in mirror
set mxtics 2
set mytics 2
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
set cbrange [0:*]
set cbtics auto
set cblabel '{/:Italic σ}_{vM}' offset -0.5,0
set colorbox vertical user origin 0.91, 0.58 size 0.012, 0.32
# Hatching for the clamped end.
set object 2 rect from -0.25, -0.8 to 0, 0.8 behind fc rgb '#bdbdbd' fs pattern 4 border lc rgb '#555555'
set label 2 sprintf('displacements × %.0f', scale) at graph 0.03, 0.08 font ',12'
unset key
set print $outline
print sprintf("0 %g 0\n%g %g 0\n%g %g 0\n0 %g 0", -D/2.0, L, -D/2.0, L, D/2.0, D/2.0)
unset print
splot 'results/elasticity_deformed.dat' u 1:2:3 w pm3d, \
      $outline u 1:2:3 w l dt (4,4) lw 0.9 lc rgb '#6a6a6a'
unset object 2
unset label 1
unset label 2

# (b) Centreline deflection: computed (24 nodes per unit, 40 x 8 mesh) and exact.
set label 3 '(b)' at screen 0.02, 0.48
set origin 0.0, 0.03
set size 0.5, 0.44
set size noratio
unset colorbox
set xrange [0:L]
set yrange [*:0.02]
set autoscale ymin
set xtics 1
set ytics auto
set xlabel '{/:Italic x}'
set ylabel '{/:Italic u_y}({/:Italic x}, 0)'
set key bottom left
plot 'results/elasticity_centreline.dat' u 1:5 w l lw 1.3 lc rgb 'black' t 'exact', \
     ''                                  u 1:4 w p pt 6 ps 0.8 lc rgb '#d7301f' t 'P1, 40 × 8'
unset label 3

# (c) Errors and tip deflection against the number of unknowns.
set label 4 '(c)' at screen 0.52, 0.48
set origin 0.52, 0.03
set size 0.46, 0.44
set logscale x
set logscale y
set xrange [40:7e4]
set yrange [1e-4:1]
set format x '10^{%L}'
set format y '10^{%L}'
set xtics in mirror ()
do for [k=1:4] { set xtics add (10.0**k); do for [m=2:9] { set xtics add ('' m*10.0**k 1) } }
set ytics in nomirror ()
do for [k=-4:-1] { set ytics add (10.0**k); do for [m=2:9] { set ytics add ('' m*10.0**k 1) } }
set ytics add (1)
set xlabel 'degrees of freedom'
set ylabel 'error'
set y2label '{/:Italic u_{y,h}} / {/:Italic u_y} at the tip'
set y2range [0:1.05]
set y2tics 0.25
set my2tics 2
set key bottom left
plot 'results/elasticity_convergence.dat' u 2:4 w lp lw 1 pt 4 ps 1.0 lc rgb 'black' t 'energy error', \
     ''                                   u 2:3 w lp lw 1 pt 7 ps 0.9 lc rgb 'black' t '{/:Italic L}^2 error', \
     ''                                   u 2:6 axes x1y2 w lp lw 1 pt 6 ps 1.0 lc rgb '#d7301f' t 'tip deflection ratio'

unset multiplot
