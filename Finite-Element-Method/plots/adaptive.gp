# Run from the directory that holds results/ (the build directory).
set encoding utf8
load 'results/adaptive_meta.gp'
set terminal pngcairo size 1600,950 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/adaptive.png'

blues = "0 '#eef2f7', 1 '#a9bdd3', 2 '#5f82a8', 3 '#2b4f7a', 4 '#0b1f3a'"
reds  = "0 '#fff5ee', 1 '#f6dccd', 2 '#e0a084', 3 '#b65a45', 4 '#7a2121', 5 '#3d0c0f'"

set border lw 1
set minussign
set tics front
set key noopaque nobox samplen 2.5 spacing 1.2
set size ratio -1
set xtics in mirror
set ytics in mirror
unset key

set multiplot

# Top row: adapted meshes. The third panel zooms in on the re-entrant corner.
set xrange [-1:1]
set yrange [-1:1]
set xtics 1
set ytics 1
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
do for [k=0:1] {
    set label 1 sprintf('(%s)', k == 0 ? 'a' : 'b') at screen 0.02 + 0.33*k, 0.97
    set origin 0.33*k, 0.50
    set size 0.33, 0.47
    set title sprintf('%d nodes', value(sprintf('mesh_nodes_%d', k))) font ',12'
    plot sprintf('results/adaptive_mesh_%d.dat', k) w l lw 0.5 lc rgb '#0b1f3a'
}
set label 1 '(c)' at screen 0.68, 0.97
set origin 0.66, 0.50
set size 0.33, 0.47
set xrange [-0.1:0.1]
set yrange [-0.1:0.1]
set xtics 0.1
set ytics 0.1
set title sprintf('%d nodes, near the corner', mesh_nodes_2) font ',12'
plot 'results/adaptive_mesh_2.dat' w l lw 0.4 lc rgb '#0b1f3a'
unset title
unset label 1

# (d) Solution on the mesh of (b), with contours u = 0.25, 0.5, ...
set label 2 '(d)' at screen 0.015, 0.47
set origin 0.0, 0.0
set size 0.25, 0.47
set view map
set xrange [-1:1]
set yrange [-1:1]
set xtics 1
set ytics 1
set mxtics 2
set mytics 2
eval sprintf('set palette defined (%s)', blues)
set pm3d corners2color mean border retrace
set cbrange [0:1.25]
set cbtics 0.25
set cblabel '{/:Italic u_h}' offset -0.5,0
set colorbox vertical user origin 0.212, 0.10 size 0.008, 0.30
# Contour lines are traced once into a table, then drawn over the colour map.
set contour base
set cntrparam levels incremental 0.25,0.25,1.25
unset surface
set table 'results/adaptive_contours.dat'
splot 'results/adaptive_solution.dat' u 1:2:3 w l
unset table
unset contour
set surface
splot 'results/adaptive_solution.dat' u 1:2:3 w pm3d, \
      'results/adaptive_contours.dat' u 1:2:(0) w l lw 0.7 lc rgb '#303030'
unset label 2

# (e), (f) Error indicators on a uniform mesh and on the adapted mesh of (b),
# same logarithmic colour scale.
eval sprintf('set palette defined (%s)', reds)
set logscale cb
set cbrange [1e-4:1e-1]
set format cb '10^{%L}'
set cbtics 10
set cblabel '{/:Italic η_T}' offset -0.5,0
set label 3 '(e)' at screen 0.265, 0.47
set origin 0.25, 0.0
set size 0.25, 0.47
set title 'uniform, 32 × 32' font ',12'
unset colorbox
splot 'results/adaptive_eta_uniform.dat' u 1:2:3 w pm3d
unset label 3
set label 4 '(f)' at screen 0.515, 0.47
set origin 0.50, 0.0
set size 0.25, 0.47
set title sprintf('adaptive, %d nodes', mesh_nodes_1) font ',12'
set colorbox vertical user origin 0.712, 0.10 size 0.008, 0.30
splot 'results/adaptive_eta.dat' u 1:2:3 w pm3d
unset title
unset logscale cb
set format cb '%g'
unset label 4

# (g) Energy error against the number of unknowns.
set label 5 '(g)' at screen 0.765, 0.47
set origin 0.76, 0.03
set size 0.24, 0.42
set size noratio
set logscale xy
set xrange [10:2e5]
set yrange [3e-4:2]
set format x '10^{%L}'
set format y '10^{%L}'
set xtics in mirror ()
do for [k=1:5] { set xtics add (10.0**k); do for [m=2:9] { set xtics add ('' m*10.0**k 1) } }
set ytics in mirror ()
do for [k=-4:0] { set ytics add (10.0**k); do for [m=2:9] { set ytics add ('' m*10.0**k 1) } }
set xlabel 'nodes {/:Italic N}'
set ylabel ''
set key bottom left spacing 1.15
ref(x) = (x >= 300 && x <= 7e4) ? 1 : 1/0
set samples 400
plot 'results/adaptive_uniform.dat' u 1:2 w lp lw 1 pt 4 ps 0.9 lc rgb '#7a2121' t 'uniform  |{/:Italic e}|_{{/:Italic H}^1}', \
     'results/adaptive_history.dat' u 2:3 w lp lw 1 pt 7 ps 0.5 lc rgb '#0b1f3a' t 'adaptive |{/:Italic e}|_{{/:Italic H}^1}', \
     ''                             u 2:5 w l lw 1.2 lc rgb '#8aa0bb' t 'adaptive {/:Italic η}', \
     ref(x)*0.5*x**(-1.0/3) w l dt (2,4) lw 1 lc rgb '#555555' t '{/:Italic N}^{−1/3}', \
     ref(x)*0.6*x**(-0.5)   w l dt (8,5) lw 1 lc rgb '#555555' t '{/:Italic N}^{−1/2}'

unset multiplot
