reset
set datafile separator ','
set term pdf enhanced lw 1.0
set output './resultados/anticorposPython.pdf'
set xlabel '{/*1.4 tempo (dias)}'
set ylabel '{/*1.4 Concentration}'
set style data lines
set key left top
set key horizontal
set grid
set xtics 10

set style line 1 lt 2 lc rgb "black" lw 2
set style line 1 lc rgb 'red' pt 7 ps 0.1   # red filled circle

plot 'output_python.csv' u 1:($13) title "IgM", '../dados/IgMpcv2a_joao.csv' u 1:2 w p ls 1 title 'dados experimentais IgM'

plot 'output_python.csv' u 1:($14) title "IgG", '../dados/IgGPVC2a.csv' u 1:2 w p ls 1 title 'dados experimentais IgG'

