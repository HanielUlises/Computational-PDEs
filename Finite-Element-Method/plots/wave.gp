# Run from the directory that holds results/ (the build directory).
# Animated GIF of the wave field and a PNG with the time-averaged intensity.
set encoding utf8
load 'results/wave/frames.gp'

rdbu = "0 '#2166ac', 1 '#67a9cf', 2 '#f7f7f7', 3 '#ef8a62', 4 '#b2182b'"
mono = "0 '#ffffff', 1 '#c6d3e3', 2 '#6d8fb5', 3 '#2b4f7a', 4 '#0b1f3a', 5 '#000000'"

set minussign
set border lw 1
set tics front
set xtics in mirror
set ytics in mirror
set view map
set size ratio -1
set xrange [0:view_x]
set yrange [-view_y:view_y]
set xtics 0.5
set ytics 0.5
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
unset key

# The wall, drawn as three grey blocks around the slits.
lo = slit_c - slit_w/2
hi = slit_c + slit_w/2
set object 1 rect from wall_x0, -view_y to wall_x1, -hi front fc rgb '#7a7a7a' fs solid noborder
set object 2 rect from wall_x0, -lo  to wall_x1,  lo front fc rgb '#7a7a7a' fs solid noborder
set object 3 rect from wall_x0,  hi  to wall_x1, view_y front fc rgb '#7a7a7a' fs solid noborder

# Animation.
eval sprintf('set palette defined (%s)', rdbu)
set cbrange [-1:1]
set cbtics 0.5
set cblabel '{/:Italic u}'
set terminal gif animate delay 6 loop 0 size 680,600 font 'CMU Serif,13'
set output 'results/wave.gif'
do for [i=0:nframes-1] {
    set title sprintf('{/:Italic t} = %.2f', i*frame_dt)
    plot sprintf('results/wave/frame_%04d.dat', i) u 1:2:3 w image
}
set output
unset title

# Time-averaged intensity, with the hyperbolae |r_1 - r_2| = m lambda on which
# two coherent sources interfere constructively, and the profile on a screen.
set terminal pngcairo size 1300,560 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/wave.png'
set multiplot

set label 1 '(a)' at screen 0.02, 0.95
set origin 0.0, 0.0
set size 0.5, 0.93
eval sprintf('set palette defined (%s)', mono)
set logscale cb
set cbrange [1e-3:1]
set format cb '10^{%L}'
set cbtics 10
set cblabel '⟨{/:Italic u}^2⟩'
xs = wall_x1
hyp(m, x) = (a = m*wavelength/2, b2 = slit_c**2 - a**2, sgn(m)*abs(a)*sqrt(1 + (x - xs)**2/b2))
set parametric
set trange [xs:view_x]
set samples 300
set arrow 1 from screen_x, -view_y to screen_x, view_y nohead front dt (4,4) lw 1 lc rgb '#b2182b'
plot 'results/wave_intensity.dat' u 1:2:3 w image, \
     for [m=-2:2] t, (m == 0 ? 0 : hyp(m, t)) w l dt (6,4) lw 0.9 lc rgb '#e08a2c'
unset parametric
unset arrow 1
unset label 1
unset object 1
unset object 2
unset object 3

# (b) Intensity on the screen x = screen_x and the predicted maxima.
set label 2 '(b)' at screen 0.53, 0.95
set origin 0.53, 0.06
set size 0.45, 0.86
set size noratio
unset logscale cb
set format cb '%g'
set xrange [-1.5:1.5]
set yrange [0:*]
set xtics 0.5
set ytics auto
set mxtics 2
set mytics 2
set xlabel '{/:Italic y}'
set ylabel sprintf('⟨{/:Italic u}^2⟩ at {/:Italic x} = %.1f', screen_x)
# Constructive interference on the screen: |r_1 - r_2| = m lambda.
L = screen_x - xs
dr(y) = sqrt(L**2 + (y - slit_c)**2) - sqrt(L**2 + (y + slit_c)**2)
do for [m=-2:2] {
    # Solve dr(y) = -m*lambda by bisection on [-1.5, 1.5] (dr is decreasing).
    a0 = -1.5; b0 = 1.5
    if ((dr(a0) + m*wavelength) * (dr(b0) + m*wavelength) < 0) {
        do for [it=1:60] { c0 = 0.5*(a0 + b0); if ((dr(a0) + m*wavelength)*(dr(c0) + m*wavelength) <= 0) { b0 = c0 } else { a0 = c0 } }
        set arrow 10+m from 0.5*(a0+b0), graph 0 to 0.5*(a0+b0), graph 1 nohead dt (6,4) lw 0.9 lc rgb '#e08a2c'
    }
}
plot 'results/wave_screen.dat' u 1:2 w l lw 1.3 lc rgb '#0b1f3a'

unset multiplot
