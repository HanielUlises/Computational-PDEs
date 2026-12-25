# Run from the directory that holds results/ (the build directory).
set encoding utf8
load 'results/topopt_mbb_meta.gp'
load 'results/topopt_cantilever_meta.gp'
load 'results/topopt_bridge_meta.gp'
load 'results/topopt_mbb_frames.gp'

blues = "0 '#ffffff', 1 '#a9bdd3', 2 '#5f82a8', 3 '#2b4f7a', 4 '#0b1f3a'"
diverging = "-1 '#08306b', -0.5 '#4f8fc0', 0 '#f7f7f7', 0.5 '#e3735a', 1 '#67000d'"
ink = '#303030'

# Supports and loads drawn as objects; the arguments are positions in data units.
pin(n, x, y, s) = sprintf("set object %d polygon from %g,%g to %g,%g to %g,%g to %g,%g front fc rgb '#9e9e9e' fs solid border lc rgb '%s' lw 0.8", \
                          n, x, y, x - s, y - 1.6*s, x + s, y - 1.6*s, x, y, ink)
ground(n, x, y, s) = sprintf("set object %d rect from %g,%g to %g,%g front fc rgb '#9e9e9e' fs pattern 4 border lc rgb '%s' lw 0.6", \
                             n, x - 1.6*s, y - 2.3*s, x + 1.6*s, y - 1.6*s, ink)

# ------------------------------------------------------------------------------
# Figure 1: the three optimized designs and the convergence of the optimizer.
# ------------------------------------------------------------------------------
set terminal pngcairo size 1400,1240 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/topopt.png'

set border lw 1
set minussign
set tics front
set key noopaque nobox samplen 2.5 spacing 1.2
eval sprintf('set palette defined (%s)', blues)
set cbrange [0:1]
unset colorbox

set multiplot

# (a) MBB beam: the computed right half and its mirror image.
set label 1 '(a)' at screen 0.015, 0.975
set origin 0.0, 0.70
set size 1.0, 0.29
set size ratio -1
set xrange [-3.2:3.2]
set yrange [-0.3:1.3]
set xtics 0.5 out nomirror
set ytics 0.5 out nomirror
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
eval pin(1, -3, 0, 0.06)
eval pin(2,  3, 0, 0.06)
eval ground(3, -3, 0, 0.06)
eval ground(4,  3, 0, 0.06)
set arrow 1 from 0, 1.28 to 0, 1.02 front lw 1.6 lc rgb '#c0392b' size 0.06, 25 filled
set label 2 '{/:Italic P}' at 0.06, 1.2 front tc rgb '#c0392b'
set arrow 2 from 0, -0.05 to 0, 1.05 nohead front dt (6,4) lw 0.8 lc rgb '#808080'
set label 3 sprintf('{/:Italic V}^* = %.2f,  {/:Italic c} = %.2f', mbb_vol, mbb_c) at -3.15, 1.2 front
plot 'results/topopt_mbb_density.dat' u 1:2:3 w image notitle, \
     ''                               u (-$1):2:3 w image notitle
unset object 1; unset object 2; unset object 3; unset object 4
unset arrow 1; unset arrow 2
unset label 1; unset label 2; unset label 3

# (b) Cantilever.
set label 1 '(b)' at screen 0.015, 0.685
set origin 0.0, 0.36
set size 0.40, 0.33
set xrange [-0.25:2.25]
set yrange [-0.2:1.2]
set object 1 rect from -0.12, -0.08 to 0, 1.08 front fc rgb '#9e9e9e' fs pattern 4 border lc rgb ink lw 0.6
set arrow 1 from 2, 0.84 to 2, 0.53 front lw 1.6 lc rgb '#c0392b' size 0.05, 25 filled
set label 2 '{/:Italic P}' at 2.05, 0.8 front tc rgb '#c0392b'
set label 3 sprintf('{/:Italic V}^* = %.2f,  {/:Italic c} = %.2f', cantilever_vol, cantilever_c) at -0.2, 1.13 front
plot 'results/topopt_cantilever_density.dat' u 1:2:3 w image notitle
unset object 1; unset arrow 1
unset label 1; unset label 2; unset label 3

# (c) Bridge: solid deck (passive), uniform load, pinned left and roller right.
set label 1 '(c)' at screen 0.415, 0.685
set origin 0.40, 0.36
set size 0.60, 0.33
set xrange [-0.2:4.2]
set yrange [-0.55:1.75]
eval pin(1, 0.05, 0, 0.07)
eval ground(2, 0.05, 0, 0.07)
eval pin(3, 3.95, 0, 0.07)
set object 4 circle at 3.95 - 0.05, -0.135 size 0.022 front fc rgb '#9e9e9e' fs solid border lc rgb ink lw 0.6
set object 5 circle at 3.95 + 0.05, -0.135 size 0.022 front fc rgb '#9e9e9e' fs solid border lc rgb ink lw 0.6
set object 6 rect from 3.95 - 0.112, -0.2 to 3.95 + 0.112, -0.16 front fc rgb '#9e9e9e' fs pattern 4 border lc rgb ink lw 0.6
do for [k=0:14] {
    xk = 0.4 + k*0.229
    eval sprintf("set arrow %d from %g, -0.06 to %g, -0.34 front lw 1 lc rgb '#c0392b' size 0.035, 25 filled", 10 + k, xk, xk)
}
set label 2 '{/:Italic q}' at 2.04, -0.46 front tc rgb '#c0392b'
set label 3 sprintf('{/:Italic V}^* = %.2f,  {/:Italic c} = %.2f', bridge_vol, bridge_c) at -0.15, 1.68 front
set ytics 0.5
plot 'results/topopt_bridge_density.dat' u 1:2:3 w image notitle
do for [k=1:6] { unset object k }
do for [k=10:24] { unset arrow k }
unset label 1; unset label 2; unset label 3

# (d) Compliance relative to the final design, all three problems.
set label 1 '(d)' at screen 0.015, 0.345
set origin 0.0, 0.01
set size 0.5, 0.32
set size noratio
set logscale y
set xrange [0:240]
set yrange [0.95:20]
set xtics 50 in mirror
set mxtics 5
set ytics in mirror (1, 2, 5, 10, 20)
set mytics 10
set format y '%g'
set xlabel 'optimization iteration'
set ylabel '{/:Italic c} / {/:Italic c}_{final}'
set key top right
plot 'results/topopt_mbb_history.dat'        u 1:($2/mbb_c)        w l lw 1.4 lc rgb 'black'   t 'MBB beam', \
     'results/topopt_cantilever_history.dat' u 1:($2/cantilever_c) w l lw 1.4 lc rgb '#2b6cb0' t 'cantilever', \
     'results/topopt_bridge_history.dat'     u 1:($2/bridge_c)     w l lw 1.4 lc rgb '#c0392b' t 'bridge'
unset label 1

# (e) Grey measure 4/N sum rho(1 - rho): every doubling of beta is a step down.
set label 1 '(e)' at screen 0.515, 0.345
set origin 0.5, 0.01
set size 0.48, 0.32
set yrange [2e-3:1.2]
set ytics in mirror ()
do for [k=-3:-1] { set ytics add (sprintf('10^{%d}', k) 10.0**k); do for [m=2:9] { set ytics add ('' m*10.0**k 1) } }
set ytics add ('1' 1)
set ylabel 'grey measure  4{/:Italic N}^{-1} Σ {/:Italic ρ}_e(1 - {/:Italic ρ}_e)'
set key top right
set label 2 '{/:Italic β} = 1' at 18, 0.33 font ',11'
set label 3 '2' at 56, 0.21 font ',11'
set label 4 '4' at 76, 0.15 font ',11'
set label 5 '8' at 104, 0.085 font ',11'
set label 6 '16' at 117, 0.033 font ',11'
set label 7 '32' at 133, 0.011 font ',11'
plot 'results/topopt_mbb_history.dat'        u 1:6 w l lw 1.4 lc rgb 'black'   t 'MBB beam', \
     'results/topopt_cantilever_history.dat' u 1:6 w l lw 1.4 lc rgb '#2b6cb0' t 'cantilever', \
     'results/topopt_bridge_history.dat'     u 1:6 w l lw 1.4 lc rgb '#c0392b' t 'bridge'
unset multiplot

# ------------------------------------------------------------------------------
# Figure 2: how the MBB design forms, six stages of the optimization.
# ------------------------------------------------------------------------------
reset
set encoding utf8
set terminal pngcairo size 1400,560 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/topopt_evolution.png'
eval sprintf('set palette defined (%s)', blues)
set cbrange [0:1]
unset colorbox
set size ratio -1
set xrange [-3:3]
set yrange [0:1]
unset xtics
unset ytics
set border lw 0.8
array wanted[6] = [2, 6, 15, 51, 99, mbb_iter]
array tags[6] = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']
set multiplot layout 3, 2 margins 0.02, 0.98, 0.02, 0.94 spacing 0.03, 0.09
do for [s=1:6] {
    k = 0
    do for [j=1:nframes] { if (fit[j] == wanted[s]) { k = j } }
    set title sprintf('%s  iteration %d,  {/:Italic β} = %g,  {/:Italic c} = %.2f', tags[s], fit[k], fbeta[k], fc[k]) offset 0, -0.4
    plot 'results/topopt_mbb_frames.dat' index (k - 1) u 1:2:3 w image notitle, \
         ''                              index (k - 1) u (-$1):2:3 w image notitle
}
unset multiplot

# ------------------------------------------------------------------------------
# Figure 3: signed principal stress of largest magnitude in the solid material.
# ------------------------------------------------------------------------------
reset
set encoding utf8
set terminal pngcairo size 1400,820 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/topopt_stress.png'
eval sprintf('set palette defined (%s)', diverging)
set cbrange [-1:1]
set view map
set pm3d corners2color c1 border retrace
set minussign
set border lw 1
set tics front
set size ratio -1
set xtics 0.5 in mirror
set ytics 0.5 in mirror
set tics scale 0.5
set xlabel '{/:Italic x}'
set ylabel '{/:Italic y}'
unset key
unset colorbox

set multiplot

set label 1 '(a)' at screen 0.015, 0.965
set origin 0.0, 0.52
set size 0.9, 0.47
set xrange [-3.05:3.05]
set yrange [-0.05:1.05]
splot 'results/topopt_mbb_stress.dat' u 1:2:($3/mbb_smax) w pm3d, \
      ''                              u (-$1):2:($3/mbb_smax) w pm3d
unset label 1

set label 1 '(b)' at screen 0.015, 0.50
set origin 0.0, 0.0
set size 0.40, 0.54
set xrange [-0.05:2.05]
set yrange [-0.05:1.05]
splot 'results/topopt_cantilever_stress.dat' u 1:2:($3/cantilever_smax) w pm3d
unset label 1

set label 1 '(c)' at screen 0.395, 0.50
set origin 0.38, 0.0
set size 0.55, 0.54
set xrange [-0.05:4.05]
set yrange [-0.05:1.65]
set colorbox vertical user origin 0.93, 0.15 size 0.014, 0.66
set cbtics ('−1' -1, '−0.5' -0.5, '0' 0, '0.5' 0.5, '1' 1) scale 0.6
set cblabel '{/:Italic σ}_{p} / {/:Italic σ}_{98}    (compression < 0 < tension)' offset 0.5, 0
splot 'results/topopt_bridge_stress.dat' u 1:2:($3/bridge_smax) w pm3d
unset multiplot

# ------------------------------------------------------------------------------
# Animation: the MBB beam taking shape.
# ------------------------------------------------------------------------------
reset
set encoding utf8
set terminal gif animate delay 9 loop 0 size 960,260 enhanced font 'CMU Serif,13'
set output 'results/topopt.gif'
eval sprintf('set palette defined (%s)', blues)
set cbrange [0:1]
unset colorbox
set size ratio -1
set xrange [-3:3]
set yrange [0:1]
unset xtics
unset ytics
set border lw 0.8
set lmargin 2
set rmargin 2
set tmargin 2.2
set bmargin 0.8
do for [k=1:nframes] {
    set title sprintf('MBB beam: iteration %d,  {/:Italic β} = %g,  compliance %.2f', fit[k], fbeta[k], fc[k])
    plot 'results/topopt_mbb_frames.dat' index (k - 1) u 1:2:3 w image notitle, \
         ''                              index (k - 1) u (0.006 - $1):2:3 w image notitle
}
# Hold the final design for a moment before the loop restarts.
do for [r=1:20] { replot }
