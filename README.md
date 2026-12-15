# Pemindahan Cairan Tanpa Pompa dalam Skala Rumah Tangga: Karakterisasi Aliran Siphon Menggunakan Sensor HC-SR04 dan Validasi Model Bernoulli

Proyek studi kasus **Fisika Terapan (Part 2: Mekanika Fluida)** untuk memodelkan dan mengkarakterisasi aliran siphon menggunakan **Arduino + HC-SR04** (akuisisi level air $h(t)$), **Python** (integrasi ODE Euler & RK4, regresi $C_d$, uji $C_d(\text{Re})$, propagasi ketidakpastian GUM & Monte Carlo), **MATLAB** (validasi lintas-*solver* `ode45`), **Gnuplot** (visualisasi grafik), dan **LaTeX** (laporan paper IEEE dua kolom).

> **Catatan Data (`DATA_SINTETIS = True`):**
> Berkas `data/siphon_eksperimen.csv` (beserta tiga ulangan gravimetri pembanding pada skrip Python) saat ini berisi **data uji sintetis** untuk memvalidasi prosedur analisis, **bukan** data pengukuran fisik aktual. Untuk memakai data pengukuran nyata, letakkan CSV berawalan `nyata_*.csv` di `data/` atau jalankan `--csv <path> --data-nyata`.

## Anggota Kelompok
- **Muhammad Kahfi Ardiansyah** (NRP: 2042261075) — *Instrumentasi:* rangkaian Arduino + HC-SR04, kalibrasi $H_{\text{pasang}}$, pengambilan data CSV & gravimetri
- **Arsyad Imam Tantowi** (NRP: 2042261001) — *Pemodelan:* penurunan Bernoulli–Darcy, skrip Python RK4/GUM/Monte Carlo, Gnuplot, dan dokumen IEEE LaTeX
- *Dosen Pengampu:* Ahmad Radhy, S.Si., M.Si. — Departemen Teknik Instrumentasi, Fakultas Vokasi, ITS

## Struktur Proyek
- `arduino/siphon_hcsr04_logger/siphon_hcsr04_logger.ino` — Sketsa Arduino untuk akuisisi jarak HC-SR04 terkompensasi suhu ke format Serial CSV.
- `python/simulasi_siphon.py` — Skrip utama Python untuk solver ODE (Euler & RK4), regresi $C_d$, uji $C_d(\text{Re})$, simulasi Monte Carlo, ketidakpastian GUM, dan ekspor `.dat`.
- `python/bandingkan_matlab.py` — Pembanding galat $h(t)$ dan $t_{\text{selesai}}$ antara RK4 Python dan `ode45` MATLAB.
- `matlab/validasi_siphon.m` — Skrip MATLAB/Octave untuk validasi lintas-*solver* independen (`ode45` + `fzero`).
- `gnuplot/plot_semua.gp` — Skrip Gnuplot untuk menghasilkan 4 grafik PNG (`fig1`–`fig4`) ke folder `figures/`.
- `data/` — Data eksperimen CSV, keluaran `.dat`, `matlab_hasil.csv`, dan `ringkasan_hasil.txt`.
- `figures/` — Keempat grafik hasil simulasi dan analisis dalam format PNG.
- `laporan/laporan_siphon_ieee.tex` & `laporan/laporan_siphon_ieee.pdf` — Sumber LaTeX dan PDF laporan paper format IEEE.
- `requirements.txt` — Daftar pustaka Python yang diperlukan (`numpy`).

## Cara Menjalankan Ulang dari Awal
Jalankan secara berurutan dari direktori utama proyek:

1. **Instalasi Dependensi & Simulasi Python:**
   ```powershell
   pip install -r requirements.txt
   python python/simulasi_siphon.py
   ```
2. **Validasi Lintas-Solver MATLAB / Octave *(opsional)*:**
   ```powershell
   matlab -batch "run('matlab/validasi_siphon.m')"
   python python/bandingkan_matlab.py
   ```
3. **Visualisasi Grafik Gnuplot:**
   ```powershell
   gnuplot gnuplot/plot_semua.gp
   ```
4. **Kompilasi Laporan IEEE LaTeX:**
   ```powershell
   cd laporan
   pdflatex -interaction=nonstopmode laporan_siphon_ieee.tex
   pdflatex -interaction=nonstopmode laporan_siphon_ieee.tex
   cd ..
   ```

*(Untuk pengambilan data fisik, unggah `arduino/siphon_hcsr04_logger/siphon_hcsr04_logger.ino` via Arduino IDE dan rekam keluaran serial 115200 baud ke `data/nyata_percobaan1.csv`.)*
