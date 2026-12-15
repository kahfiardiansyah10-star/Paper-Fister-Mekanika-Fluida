# Pemindahan Cairan Tanpa Pompa dalam Skala Rumah Tangga: Karakterisasi Aliran Siphon Menggunakan Sensor HC-SR04 dan Validasi Model Bernoulli

Repositori ini berisi kode sumber, data uji, grafik, dan naskah laporan IEEE LaTeX untuk studi kasus **Mata Kuliah Fisika Terapan (Part 2: Mekanika Fluida)** — Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS), Surabaya.

> [!WARNING]
> **Status Data Saat Ini (`DATA_SINTETIS = True`):**
> Berkas [`data/siphon_eksperimen.csv`](data/siphon_eksperimen.csv) (serta tiga ulangan gravimetri pembanding di kode Python) saat ini berisi **data uji sintetis** ($\sigma_h = 1{,}4\text{ mm}$, bias $+0{,}8\text{ mm}$) yang dibangkitkan dari model Darcy–Weisbach untuk memvalidasi prosedur analisis, **bukan** hasil pengukuran fisik aktual.
> Untuk beralih ke data nyata tanpa mengubah kode, letakkan berkas rekaman berawalan `nyata_*.csv` atau `aktual_*.csv` di folder `data/`, atau jalankan `python python/simulasi_siphon.py --csv <path> --data-nyata`.

---

## Anggota Kelompok & Pembagian Kontribusi

- **Institusi:** Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS)
- **Dosen Pengampu:** Ahmad Radhy, S.Si., M.Si.

| Nama Anggota | NRP | Peran | Kontribusi Utama |
| :--- | :---: | :--- | :--- |
| **Muhammad Kahfi Ardiansyah** | `2042261075` | Instrumentasi | Rangkaian Arduino + sensor HC-SR04, kalibrasi $H_{\text{pasang}}$, pengambilan data CSV & gravimetri |
| **Arsyad Imam Tantowi** | `2042261001` | Pemodelan | Penurunan Bernoulli–Darcy, skrip Python RK4/GUM/Monte Carlo, visualisasi Gnuplot, dan dokumen IEEE LaTeX |

---

## Dokumen Laporan

- **PDF Laporan (Format IEEE 2-Kolom):** [`laporan/laporan_siphon_ieee.pdf`](laporan/laporan_siphon_ieee.pdf)
- **Sumber LaTeX:** [`laporan/laporan_siphon_ieee.tex`](laporan/laporan_siphon_ieee.tex)

---

## Struktur Folder

```text
Paper-Fister-Mekanika-Fluida/
├── README.md
├── requirements.txt
├── .gitignore
├── CHANGELOG_REVISI.md
├── RUBRIK_ADAPTASI_FLUIDA.md
├── arduino/
│   └── siphon_hcsr04_logger/
│       └── siphon_hcsr04_logger.ino      # Akuisisi HC-SR04 -> Serial CSV (interval 2,0 s)
├── data/
│   ├── siphon_eksperimen.csv             # Data uji CSV (saat ini sintetis)
│   ├── matlab_hasil.csv                  # Keluaran verifikasi ode45 MATLAB/Octave
│   ├── kurva_validasi.dat                # Data Grafik 1 (Ideal vs Analitik vs RK4 vs HC-SR04)
│   ├── linearisasi_residual.dat          # Data Grafik 2 (sqrt(H_eff) vs t & residual)
│   ├── variasi_diameter.dat              # Data Grafik 3a (variasi d = 6, 8, 10, 12 mm)
│   ├── variasi_elevasi.dat               # Data Grafik 3b (variasi dz_out = 0,10; 0,30; 0,50 m)
│   ├── konvergensi_dt.dat                # Data Grafik 4a (uji konvergensi Euler vs RK4)
│   ├── anggaran_varians.dat              # Data Grafik 4b (kontribusi varians GUM independen)
│   └── ringkasan_hasil.txt               # Ringkasan angka verifikasi, Monte Carlo, Cd(Re), & En
├── figures/
│   ├── fig1_h_vs_t_validasi.png
│   ├── fig2_linearisasi_cd_residual.png
│   ├── fig3_variasi_parameter.png
│   └── fig4_konvergensi_dan_ketidakpastian.png
├── gnuplot/
│   └── plot_semua.gp                     # Skrip Gnuplot pembuat 4 grafik PNG
├── laporan/
│   ├── laporan_siphon_ieee.tex           # Dokumen utama LaTeX IEEE 2-kolom
│   └── laporan_siphon_ieee.pdf           # PDF laporan IEEE terkompilasi
├── matlab/
│   └── validasi_siphon.m                 # Verifikasi silang independen ode45 + fzero
└── python/
    ├── simulasi_siphon.py                # Solver ODE, regresi Cd, uji Cd(Re), MC, GUM, ekspor .dat
    └── bandingkan_matlab.py              # Pembanding galat Python RK4 vs MATLAB ode45
```

---

## Prasyarat Perangkat Lunak

| Komponen | Versi / Pustaka | Fungsi |
| :--- | :--- | :--- |
| **Python** | `3.10+` (`numpy >= 1.24.0`, lihat `requirements.txt`) | Simulasi ODE Euler/RK4, regresi kovarians, uji $C_d(\text{Re})$, Monte Carlo ($N = 2\times 10^5$), GUM |
| **Gnuplot** | `5.x / 6.x` dengan terminal `pngcairo` | Render 4 grafik PNG resolusi tinggi ke `figures/` |
| **LaTeX** | MiKTeX atau TeX Live (`pdflatex` + `IEEEtran`, `tikz`, `booktabs`, `amsmath`, `hyperref`) | Kompilasi laporan IEEE 2-kolom (`laporan/laporan_siphon_ieee.pdf`) |
| **MATLAB / GNU Octave** *(opsional)* | MATLAB atau GNU Octave (`ode45`, `odeset`, `fzero`) | Verifikasi numerik independen solver RK4 (`matlab/validasi_siphon.m`) |
| **Arduino IDE** *(pengambilan data fisik)* | Arduino IDE `1.8+ / 2.x` (`115200 baud`, sensor HC-SR04) | Mengunggah `arduino/siphon_hcsr04_logger/siphon_hcsr04_logger.ino` |

---

## Cara Menjalankan

Jalankan seluruh perintah berikut dari **root proyek** (`Paper-Fister-Mekanika-Fluida/`):

### 1. Instalasi Dependensi Python
```bash
pip install -r requirements.txt
```

### 2. Menjalankan Simulasi & Analisis Python
```bash
# Simulasi utama, regresi, uji Cd(Re), Monte Carlo, dan ekspor data/*.dat
python python/simulasi_siphon.py

# (Opsional) Membangkitkan ulang CSV contoh sintetis
python python/simulasi_siphon.py --buat-ulang-csv

# (Opsional) Memakai rekaman eksperimen nyata
python python/simulasi_siphon.py --csv data/nyata_percobaan1.csv --data-nyata
```

### 3. Validasi Silang MATLAB / GNU Octave *(Opsional)*
```powershell
# MATLAB
matlab -batch "run('matlab/validasi_siphon.m')"

# Atau GNU Octave
octave --quiet --eval "run('matlab/validasi_siphon.m')"

# Bandingkan keluaran MATLAB ode45 (data/matlab_hasil.csv) terhadap Python RK4
python python/bandingkan_matlab.py
```

### 4. Render Grafik Gnuplot ke `figures/`
```powershell
gnuplot gnuplot/plot_semua.gp
```
*(Di Windows jika Gnuplot tidak ada di `PATH`, gunakan path penuh seperti `& "C:\Program Files\gnuplot\bin\gnuplot.exe" gnuplot/plot_semua.gp`)*

### 5. Kompilasi Ulang Laporan IEEE LaTeX
Jalankan `pdflatex` dua kali agar referensi silang mutakhir:
```powershell
cd laporan
pdflatex -interaction=nonstopmode laporan_siphon_ieee.tex
pdflatex -interaction=nonstopmode laporan_siphon_ieee.tex
cd ..
```

---

## Pemetaan Berkas Keluaran ke Laporan

| Hasil / Analisis Utama | Skrip Penghasil | Berkas Keluaran | Rujukan di Laporan |
| :--- | :--- | :--- | :--- |
| Kurva pengosongan $h(t)$ ideal vs analitik vs RK4 vs HC-SR04 | `simulasi_siphon.py` → `plot_semua.gp` | `data/kurva_validasi.dat` → `figures/fig1_h_vs_t_validasi.png` | Bag. V.A, Gambar 4 |
| Regresi $\sqrt{H_{\text{eff}}}$ vs $t$, $C_{d,1}$, $R^2$, sisa regresi | `simulasi_siphon.py` → `plot_semua.gp` | `data/linearisasi_residual.dat` → `figures/fig2_linearisasi_cd_residual.png` | Bag. V.B, Gambar 5 |
| Variasi diameter $d$ & beda elevasi $\Delta z_{\text{out}}$ | `simulasi_siphon.py` → `plot_semua.gp` | `data/variasi_diameter.dat`, `data/variasi_elevasi.dat` → `figures/fig3_variasi_parameter.png` | Bag. V.D, Gambar 6 |
| Uji konvergensi Euler vs RK4 & varians GUM | `simulasi_siphon.py` → `plot_semua.gp` | `data/konvergensi_dt.dat`, `data/anggaran_varians.dat` → `figures/fig4_konvergensi_dan_ketidakpastian.png` | Bag. IV & V.C, Tabel III–IV, Gambar 3 |
| Validasi silang Python RK4 vs MATLAB `ode45` | `matlab/validasi_siphon.m` → `bandingkan_matlab.py` | `data/matlab_hasil.csv` | Bag. IV, Tabel III |
| Ringkasan numerik lengkap | `simulasi_siphon.py` | `data/ringkasan_hasil.txt` | Abstrak, Bag. IV–VI |
