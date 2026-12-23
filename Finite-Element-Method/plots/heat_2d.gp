# Run from the directory that holds results/ (the build directory).
# Produces an animated GIF of the transient and a PNG with the steady state and
# the approach to it.
set encoding utf8
load 'results/heat_2d/frames.gp'

reds = "0 '#ffffff', 1 '#f6dccd', 2 '#e0a084', 3 '#b65a45', 4 '#7a2121', 5 '#3d0c0f'"
eval sprintf('set palette defined (%s)', reds)

set minussign
set border lw 1
set xtics in mirror
set ytics in mirror
set tics front
set mxtics 2
set mytics 2
set view map
set size ratio -1
set pm3d corners2color mean border retrace
set xrange [-1:1]
set yrange [-1:1]
set cbrange [0:1]
set xtics 0.5
set ytics 0.5
set cbtics 0.25
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
set cblabel '{/:Italic u}'
unset key

# Probe location.
set object 1 circle at probe_x, probe_y, 1 size 0.025 front fc rgb 'white' fs solid border lc rgb 'black' lw 1

# Animation.
set terminal gif animate delay 5 loop 0 size 640,600 font 'CMU Serif,13'
set output 'results/heat_2d.gif'
do for [i=0:nframes-1] {
    set title sprintf('{/:Italic t} = %.2f', i*frame_dt)
    splot sprintf('results/heat_2d/frame_%04d.dat', i) u 1:2:3 w pm3d
}
set output
unset title

# Steady state and history.
set terminal pngcairo size 1250,520 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/heat_2d.png'
set multiplot

set label 1 '(a)' at screen 0.02, 0.95
set origin 0.0, 0.0
set size 0.5, 1.0
splot 'results/heat_2d_steady.dat' u 1:2:3 w pm3d

unset object 1
unset label 1
set label 2 '(b)' at screen 0.53, 0.95
set origin 0.53, 0.05
set size 0.45, 0.88
set size noratio
set xrange [0:*]
set yrange [0:1.6]
set xtics auto
set ytics 0.5
set mxtics default
set mytics default
set xlabel '{/:Italic t}'
set ylabel ''
unset key
set label 3 '∫_Ω {/:Italic u} d{/:Italic x}' at 2.6, 1.30
set label 4 sprintf('{/:Italic u}(%.1f, %.1f, {/:Italic t})', probe_x, probe_y) at 2.6, 0.30
plot 'results/heat_2d_history.dat' u 1:2 w l lw 1.2 lc rgb 'black', \
     q_steady w l dt (8,5) lw 0.9 lc rgb '#555555', \
     'results/heat_2d_history.dat' u 1:3 w l lw 1.2 lc rgb 'black', \
     probe_steady w l dt (8,5) lw 0.9 lc rgb '#555555'

unset multiplot
