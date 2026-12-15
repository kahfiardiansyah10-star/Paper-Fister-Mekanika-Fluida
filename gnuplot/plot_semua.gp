# ==============================================================================
# plot_semua.gp
# Skrip Visualisasi Gnuplot untuk Proyek Karakterisasi Aliran Siphon
# Menghasilkan 4 grafik PNG resolusi tinggi ke dalam folder figures/
# Jalankan dari root proyek:
#   "C:\Program Files\gnuplot\bin\gnuplot.exe" gnuplot/plot_semua.gp
# ==============================================================================

set encoding utf8
set datafile separator whitespace

# Palet warna profesional (okabe-ito / teknik)
# Biru tua: #0B3C5D, Oranye: #D95F02, Hijau: #1B9E77, Merah: #B2182B, Ungu: #7570B3

# ------------------------------------------------------------------------------
# GRAFIK 1: Validasi Kurva Pengosongan h(t) — Ideal vs Analitik vs RK4 vs HC-SR04
# ------------------------------------------------------------------------------
set terminal pngcairo size 1200,720 enhanced font "Segoe UI,13" linewidth 2
set output "figures/fig1_h_vs_t_validasi.png"

set title "Validasi Pengosongan Siphon: Model Bernoulli Ideal, Model Nyata (Darcy-Weisbach), dan Sensor HC-SR04" font ",14"
set xlabel "Waktu t (s)"
set ylabel "Tinggi Muka Air h (mm)"
set grid lc rgb "#DDDDDD" lt 1 lw 1
set key top right box opaque samplen 3 spacing 1.2
set xrange [0:245]
set yrange [0:300]

plot \
    "data/kurva_validasi.dat" using 1:4 with lines lw 2.2 dt 2 lc rgb "#B2182B" title "Bernoulli Ideal (Cd = 1,00; t_{selesai} = 79,6 s)", \
    "data/kurva_validasi.dat" using 1:5 with lines lw 2.6 lc rgb "#0B3C5D" title "Model Analitik (Cd = 0,3464)", \
    "data/kurva_validasi.dat" using 1:6 with lines lw 2.0 dt 4 lc rgb "#1B9E77" title "Simulasi RK4 (f(Re) dinamis)", \
    "data/kurva_validasi.dat" using 1:2:3 every 2 with yerrorbars pt 7 ps 0.85 lw 1.2 lc rgb "#D95F02" title "Data Sensor HC-SR04 (±1,5 mm)"

unset output

# ------------------------------------------------------------------------------
# GRAFIK 2: Linearisasi sqrt(H_eff) vs t untuk Ekstraksi Cd dan Plot Residual
# ------------------------------------------------------------------------------
set terminal pngcairo size 1200,820 enhanced font "Segoe UI,13" linewidth 2
set output "figures/fig2_linearisasi_cd_residual.png"

set multiplot layout 2,1 title "Ekstraksi Koefisien Debit Cd via Linearisasi dan Analisis Sisa Regresi" font ",14"

# Panel Atas: Linearisasi
set lmargin 11
set rmargin 4
set title "(a) Regresi Linear sqrt(H_{eff}) terhadap Waktu (R^2 = 0,9996)" font ",12"
set xlabel ""
set ylabel "sqrt(H_{eff}) (m^{1/2})"
set grid lc rgb "#DDDDDD"
set key top right box opaque
set xrange [0:230]
set yrange [0.55:0.78]

plot \
    "data/linearisasi_residual.dat" using 1:2 with points pt 7 ps 0.75 lc rgb "#D95F02" title "Data HC-SR04 (terlinearisasi)", \
    "data/linearisasi_residual.dat" using 1:3 with lines lw 2.4 lc rgb "#0B3C5D" title "Garis Regresi: k = 1,705e-3 m^{1/2}/s (Cd = 0,3464)"

# Panel Bawah: Residual
set title "(b) Sisa Regresi (Terukur - Model) terhadap Waktu" font ",12"
set xlabel "Waktu t (s)"
set ylabel "Sisa Regresi (10^{-3} m^{1/2})"
set yrange [-4:4]
set key top right box opaque

plot \
    0 with lines lw 1.5 dt 2 lc rgb "#555555" notitle, \
    "data/linearisasi_residual.dat" using 1:5 with points pt 7 ps 0.75 lc rgb "#7570B3" title "Sisa sqrt(H_{eff}) (acak di sekitar nol)"

unset multiplot
unset output

# ------------------------------------------------------------------------------
# GRAFIK 3: Eksperimen Numerik — Pengaruh Diameter Selang & Elevasi Keluar
# ------------------------------------------------------------------------------
set terminal pngcairo size 1350,620 enhanced font "Segoe UI,13" linewidth 2
set output "figures/fig3_variasi_parameter.png"

set multiplot layout 1,2 title "Eksperimen Numerik Terkontrol: Pengaruh Diameter Selang dan Beda Elevasi Keluar" font ",14"

# Panel Kiri: Variasi Diameter d
set lmargin 9
set rmargin 3
set title "(a) Pengaruh Diameter Selang d (dz_{out} = 300 mm)" font ",12"
set xlabel "Waktu t (s)"
set ylabel "Tinggi Muka Air h (mm)"
set grid lc rgb "#DDDDDD"
set key top right box opaque
set xrange [0:490]
set yrange [0:300]

plot \
    "data/variasi_diameter.dat" using 1:2 with lines lw 2.4 lc rgb "#7570B3" title "d = 6 mm (t = 477,6 s)", \
    "data/variasi_diameter.dat" using 1:3 with lines lw 2.4 lc rgb "#0B3C5D" title "d = 8 mm (t = 229,8 s)", \
    "data/variasi_diameter.dat" using 1:4 with lines lw 2.4 lc rgb "#1B9E77" title "d = 10 mm (t = 131,8 s)", \
    "data/variasi_diameter.dat" using 1:5 with lines lw 2.4 lc rgb "#D95F02" title "d = 12 mm (t = 84,3 s)"

# Panel Kanan: Variasi Elevasi dz_out (Debit & Tekanan Puncak)
set title "(b) Pengaruh Beda Elevasi Keluar terhadap Debit (d = 8 mm)" font ",12"
set xlabel "Waktu t (s)"
set ylabel "Debit Aliran Q (L/menit)"
set xrange [0:260]
set yrange [0:5.5]
set key top right box opaque

plot \
    "data/variasi_elevasi.dat" using 1:2 with lines lw 2.4 lc rgb "#1B9E77" title "dz_{out} = 0,10 m", \
    "data/variasi_elevasi.dat" using 1:3 with lines lw 2.4 lc rgb "#0B3C5D" title "dz_{out} = 0,30 m (baseline)", \
    "data/variasi_elevasi.dat" using 1:4 with lines lw 2.4 lc rgb "#D95F02" title "dz_{out} = 0,50 m"

unset multiplot
unset output

# ------------------------------------------------------------------------------
# GRAFIK 4: Uji Konvergensi Numerik (Euler vs RK4) & Anggaran Varians GUM
# ------------------------------------------------------------------------------
set terminal pngcairo size 1350,620 enhanced font "Segoe UI,13" linewidth 2
set output "figures/fig4_konvergensi_dan_ketidakpastian.png"

set multiplot layout 1,2 title "Verifikasi Numerik dan Anggaran Ketidakpastian GUM" font ",14"

# Panel Kiri: Log-log konvergensi dt
set lmargin 10
set rmargin 3
set title "(a) Uji Konvergensi Galat Maksimum (Log-Log)" font ",12"
set xlabel "Langkah Waktu dt (s)"
set ylabel "Galat Maksimum terhadap Analitik (mm)"
set logscale xy
set format y "10^{%T}"
set grid lc rgb "#DDDDDD"
set key bottom right box opaque
set xrange [0.5:12]
set yrange [1e-13:5]
set xtics ("0.625" 0.625, "1.25" 1.25, "2.5" 2.5, "5" 5, "10" 10)

plot \
    "data/konvergensi_dt.dat" using 1:2 with linespoints pt 7 ps 1.1 lw 2.4 lc rgb "#B2182B" title "Euler (orde 1)", \
    "data/konvergensi_dt.dat" using 1:3 with linespoints pt 9 ps 1.2 lw 2.4 lc rgb "#0B3C5D" title "Runge-Kutta Orde 4 (RK4)"

unset logscale xy
set format y "%g"

# Panel Kanan: Diagram batang kontribusi varians GUM
set lmargin 10
set title "(b) Kontribusi Varians Ketidakpastian Debit Q" font ",12"
set xlabel "Komponen Masukan Model"
set ylabel "Kontribusi Varians (%)"
set style data histograms
set style fill solid 0.85 border -1
set boxwidth 0.55
set xrange [-0.6:2.6]
set yrange [0:65]
set grid y lc rgb "#DDDDDD"
set xtics ("Koef. Debit Cd" 0, "Diameter d" 1, "Tinggi H_{eff}" 2)
unset key

plot \
    "data/anggaran_varians.dat" using 1:3 with boxes lc rgb "#0B3C5D", \
    "data/anggaran_varians.dat" using 1:($3+2.8):(sprintf("%.1f%%", $3)) with labels font ",12"

unset multiplot
unset output
