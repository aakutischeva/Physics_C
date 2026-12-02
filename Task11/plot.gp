# Run from the directory containing output.dat: gnuplot -persist plot.gp
set multiplot layout 1,2 title "Stiff linear ODE: explicit and implicit methods"
set grid
set xlabel "time"
set key top right
set title "Stable numerical solutions (first component)"
set ylabel "y1(t)"
plot 'output.dat' using 1:3 with lines title 'BDF1', \
     'output.dat' using 1:4 with lines title 'BDF2', \
     'output.dat' using 1:5 with lines title 'Exact'
set title "Magnitude of explicit Euler (log scale)"
set ylabel "|y1(t)|"
set logscale y
plot 'output.dat' using 1:(abs($2)) with lines title 'Euler |y1|'
unset logscale y
unset multiplot
