# Run from the directory that holds results/ (the build directory).
# Produces an animated GIF of the transient and a PNG with the steady state and
# the approach to it.

load 'results/heat_2d/frames.gp'

inferno = "0 '#000004', 1 '#420a68', 2 '#932667', 3 '#dd513a', 4 '#fca50a', 5 '#fcffa4'"
eval sprintf('set palette defined (%s)', inferno)

set view map
set size ratio -1
set pm3d corners2color mean border retrace
set xrange [-1:1]
set yrange [-1:1]
set cbrange [0:1]
set cblabel 'temperature'
set xlabel 'x'
set ylabel 'y'
unset key

# Probe marker, drawn on top of the colour map.
set object 1 circle at probe_x, probe_y, 1 size 0.03 front fc rgb '#00e5ff' fs solid border lc rgb 'black'

# ---- Animation -------------------------------------------------------------
set terminal gif animate delay 5 loop 0 size 760,720 font 'Sans,12'
set output 'results/heat_2d.gif'
do for [i=0:nframes-1] {
    set title sprintf("Heat equation on an L-shaped plate,  t = %.2f\nheater u = 1 at y = -1,  sink u = 0 at x = 1,  other walls insulated", i*frame_dt)
    splot sprintf('results/heat_2d/frame_%04d.dat', i) u 1:2:3 w pm3d
}
set output

# ---- Steady state and history ----------------------------------------------
set terminal pngcairo size 1500,640 enhanced font 'Sans,12'
set output 'results/heat_2d.png'
set multiplot layout 1,2

set title 'Steady state  -{/Symbol D}u = 0'
splot 'results/heat_2d_steady.dat' u 1:2:3 w pm3d

unset object 1
set title 'Approach to steady state'
set size noratio
set xrange [0:*]
set yrange [0:1.7]
set xlabel 't'
set ylabel ''
set grid lc rgb '#dddddd'
set key center right box opaque
plot 'results/heat_2d_history.dat' u 1:2 w l lw 2.5 lc rgb '#dd513a' t 'heat content {/Symbol \362} u d{/Symbol W}', \
     q_steady w l dt 2 lw 1.5 lc rgb '#dd513a' t 'steady {/Symbol \362} u d{/Symbol W}', \
     'results/heat_2d_history.dat' u 1:3 w l lw 2.5 lc rgb '#21918c' t sprintf('temperature at probe (%.2f, %.2f)', probe_x, probe_y), \
     probe_steady w l dt 2 lw 1.5 lc rgb '#21918c' t 'steady temperature at probe'

unset multiplot
