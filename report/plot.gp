# Графики для отчёта: solution.pdf и errors.pdf.
#
# Исходные данные --- файлы shoot_left.dat, shoot_right.dat и grid.dat,
# которые программа bvp_solve записывает в корень проекта; каждая строка
# файла содержит t, x(t), y(t). Скрипт запускается из каталога report/.
#
# Точное решение X_*(t) = (cos 2t, sin 2t) и отклонение от него
# |X - X_*| = max(|x - cos 2t|, |y - sin 2t|) вычисляются прямо в gnuplot.

d_left  = '../shoot_left.dat'
d_right = '../shoot_right.dat'
d_grid  = '../grid.dat'

exact_x(t) = cos(2 * t)
exact_y(t) = sin(2 * t)
max(a, b) = (a > b) ? a : b
err(t, x, y) = max(abs(x - exact_x(t)), abs(y - exact_y(t)))

font = 'PT Serif, 11'

# Маркеры метода сеток ставятся в каждый n_marks-й узел
n_marks = 10

set grid
set xtics ('0' 0, 'π/16' pi/16, 'π/8' pi/8, '3π/16' 3 * pi / 16, 'π/4' pi/4)
set xrange [0 : pi / 4]
set lmargin 12

# Компоненты решения, полученного тремя методами
set terminal pdfcairo size 17cm, 7cm font font
set output 'solution.pdf'
set multiplot layout 1, 2
set xlabel 't'
set yrange [-0.1 : 1.15]
set key bottom left box lw 0.5 spacing 1.3 font ', 10'
set ylabel 'x(t)'
plot exact_x(x) with lines lc '#bdbdbd' lw 5 title 'точное решение', \
     d_left  using 1:2 with lines lc '#1f77b4' dt 2 lw 1.6 title 'пристрелка слева', \
     d_right using 1:2 with lines lc '#2ca02c' dt 4 lw 1.6 title 'пристрелка справа', \
     d_grid  every n_marks using 1:2 with points lc '#d62728' pt 6 ps 0.8 title 'метод сеток'
unset key
set ylabel 'y(t)'
plot exact_y(x) with lines lc '#bdbdbd' lw 5 notitle, \
     d_left  using 1:3 with lines lc '#1f77b4' dt 2 lw 1.6 notitle, \
     d_right using 1:3 with lines lc '#2ca02c' dt 4 lw 1.6 notitle, \
     d_grid  every n_marks using 1:3 with points lc '#d62728' pt 6 ps 0.8 notitle
unset multiplot

# Отклонения численных решений от точного
set terminal pdfcairo size 11cm, 7.5cm font font
set output 'errors.pdf'
set logscale y
set format y '10^{%L}'
set yrange [1e-17 : 3e-5]
set key bottom left box lw 0.5 spacing 1.3
set xlabel 't'
set ylabel '|X − X*|'
plot d_left  using 1:(err($1, $2, $3)) with lines lc '#1f77b4' dt 2 lw 1.6 title 'пристрелка слева', \
     d_right using 1:(err($1, $2, $3)) with lines lc '#2ca02c' dt 4 lw 1.6 title 'пристрелка справа', \
     d_grid  using 1:(err($1, $2, $3)) with lines lc '#d62728' lw 1.6 title 'метод сеток'
