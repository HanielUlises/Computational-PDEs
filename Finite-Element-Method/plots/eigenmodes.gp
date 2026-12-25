# Run from the directory that holds results/ (the build directory).
# Two figures: the first twelve modes, and the convergence of lambda_1, lambda_3.
set encoding utf8
set minussign
set border lw 1
set tics front

rdbu = "0 '#2166ac', 1 '#67a9cf', 2 '#f7f7f7', 3 '#ef8a62', 4 '#b2182b'"
eval sprintf('set palette defined (%s)', rdbu)

# Nodal lines u = 0 of every mode, traced once into tables.
set contour base
set cntrparam levels discrete 0
unset surface
set view map
do for [k=1:12] {
    set table sprintf('results/eigen_nodal_%02d.dat', k)
    splot sprintf('results/eigen_mode_%02d.dat', k) u 1:2:3 w l
    unset table
}
unset contour
set surface

array lam[12]
do for [k=1:12] {
    stats 'results/eigen_values.dat' every ::k-1::k-1 u 2 nooutput
    lam[k] = STATS_max
}

set terminal pngcairo size 1300,1000 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/eigenmodes.png'
set multiplot layout 3,4 margins 0.03,0.90,0.03,0.95 spacing 0.02,0.06
set size ratio -1
set xrange [-1:1]
set yrange [-1:1]
unset xtics
unset ytics
unset colorbox
unset key
set cbrange [-1:1]
set pm3d corners2color mean border retrace
do for [k=1:12] {
    set title sprintf('{/:Italic λ}_{%d} = %.3f', k, lam[k]) font ',13'
    if (k == 12) {
        set colorbox vertical user origin 0.925, 0.25 size 0.012, 0.5
        set cbtics 0.5 out
    }
    splot sprintf('results/eigen_mode_%02d.dat', k) u 1:2:3 w pm3d, \
          sprintf('results/eigen_nodal_%02d.dat', k) u 1:2:(0) w l lw 0.8 lc rgb '#202020'
}
unset multiplot

# Convergence of the eigenvalue errors.
reset
set minussign
set border lw 1
set tics front
set terminal pngcairo size 700,520 enhanced font 'CMU Serif,13' linewidth 1.2
set output 'results/eigen_convergence.png'
set logscale xy
set xrange [5e-3:0.4]
set yrange [1e-3:10]
set format x '10^{%L}'
set format y '10^{%L}'
set xtics in mirror (0.01, 0.1)
set for [k=2:9] xtics add ("" k*0.001 1, "" k*0.01 1, "" k*0.1 1)
set ytics in mirror ()
do for [k=-3:0] { set ytics add (10.0**k); do for [m=2:9] { set ytics add ('' m*10.0**k 1) } }
set ytics add (10)
set xlabel '{/:Italic h}'
set ylabel '{/:Italic λ_h} − {/:Italic λ}'
set key top left spacing 1.2 samplen 2.5
stats 'results/eigen_convergence.dat' u 1 nooutput; h0 = STATS_max; h1 = STATS_min
# Reference slopes are anchored below the finest-mesh errors, where the
# asymptotic rates hold.
stats 'results/eigen_convergence.dat' u 4 nooutput; a1 = STATS_min
stats 'results/eigen_convergence.dat' u 6 nooutput; b1 = STATS_min
ref(x) = (x >= h1 && x <= h0) ? 1 : 1/0
set samples 400
plot 'results/eigen_convergence.dat' u 1:4 w lp lw 1 pt 7 ps 0.9 lc rgb '#b2182b' t '{/:Italic λ}_1 (singular mode)', \
     ''                              u 1:6 w lp lw 1 pt 4 ps 1.0 lc rgb '#2166ac' t '{/:Italic λ}_3 = 2{/:Italic π}^2 (smooth mode)', \
     ref(x)*0.6*a1*(x/h1)**(4.0/3) w l dt (8,5) lw 1 lc rgb '#555555' t '{/:Italic O}({/:Italic h}^{4/3})', \
     ref(x)*0.6*b1*(x/h1)**2       w l dt (2,4) lw 1 lc rgb '#555555' t '{/:Italic O}({/:Italic h}^2)'
