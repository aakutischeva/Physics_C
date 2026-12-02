# Run: gnuplot -persist plot.gp
set title "y' = a*y + b: Euler vs midpoint vs exact"
set xlabel "x"
set ylabel "y"
set grid
set key bottom right
plot "output.dat" using 1:2 with lines title "Euler", \
     "output.dat" using 1:3 with lines title "Midpoint", \
     "output.dat" using 1:4 with lines title "Exact"
