# CHANGELOG_REVISI.md

Catatan revisi teknis proyek **"Pemindahan Cairan Tanpa Pompa dalam Skala Rumah Tangga: Karakterisasi Aliran Siphon Menggunakan Sensor HC-SR04 dan Validasi Model Bernoulli"**.
Cadangan proyek sebelum revisi disimpan pada folder `backup/` (perintah `git` tidak terpasang di lingkungan Windows saat revisi).

---

## Ringkasan Perubahan Per Tugas

### Tugas 1 — Transparansi Data Sintetis
- **`python/simulasi_siphon.py`**:
  - Menambahkan konstanta konfigurasi `DATA_SINTETIS = True` dan `PATH_CSV_DEFAULT = ""` di bagian atas skrip serta fungsi `tentukan_sumber_csv`.
  - Menambahkan dukungan pembacaan data nyata tanpa mengubah kode lewat `--csv <path>`, `--data-nyata`, `--data-sintetis`, atau deteksi otomatis berkas berawalan `nyata_*.csv` / `aktual_*.csv` di `data/`.
  - Menampilkan peringatan eksplisit `[PERINGATAN: DATA SINTETIS]` di terminal dan `data/ringkasan_hasil.txt` saat data sintetis aktif.
- **`laporan/laporan_siphon_ieee.tex`**:
  - Bagian IV: mengubah istilah "data uji terkalibrasi" menjadi pernyataan eksplisit bahwa `data/siphon_eksperimen.csv` dan tiga ulangan gravimetri pembanding bersifat **sintetis** ($\sigma_h = 1{,}4\text{ mm}$, bias $+0{,}8\text{ mm}$), bukan pengukuran fisik aktual.
  - Bagian VI (Kesimpulan): menambahkan satu kalimat keterbatasan bahwa nilai $R^2$, $E_n$, dan $C_d$ memvalidasi prosedur analisis dan rantai pengolahan data, bukan perilaku fisik instalasi nyata, sampai data pengukuran aktual dipakai.
- **Status data nyata di `data/`**: belum ada berkas `nyata_*.csv` atau `aktual_*.csv`, sehingga mode `DATA_SINTETIS = True` tetap aktif.

### Tugas 2 — Penempatan Gambar & Tata Letak LaTeX (Maks. 5 Halaman)
- **`laporan/laporan_siphon_ieee.tex`**:
  - Menambahkan pengatur fraksi float di preamble: `\topfraction=0.9`, `\dbltopfraction=0.9`, `\textfraction=0.1`, `\floatpagefraction=0.8`, `\dblfloatpagefraction=0.8`.
  - Memperbaiki sintaks `\author{ \author{...} }` bersarang menjadi `\author{...}` tunggal (mempertahankan nama anggota, NRP `2042261075` & `2042261001`, serta Dosen Pengampu `Ahmad Radhy, S.Si., M.Si.`).
  - Memindahkan setiap blok `figure`/`figure*` tepat setelah paragraf yang pertama kali merujuknya dengan penempat `[!t]` / `[!tb]` (`fig:rantai_ukur` dibuat 2 baris kompak satu kolom di Bag. III; `fig:konvergensi_gum` dipindahkan setelah rujukan pertamanya di Bag. IV sehingga menjadi Gambar 3; `fig:validasi_h` menjadi Gambar 4; `fig:linearisasi` menjadi Gambar 5; `fig:variasi` tetap setelah Bag. V.D menjadi Gambar 6).
  - Menyesuaikan lebar `fig:konvergensi_gum` (`0.60\textwidth`), `fig:validasi_h` (`0.82\columnwidth`), `fig:linearisasi` (`0.82\columnwidth`), dan `fig:variasi` (`0.68\textwidth`) agar seluruh laporan muat tepat **5 halaman**, tanpa halaman hampir kosong dan tanpa peringatan *Overfull hbox* / *float warning*.
  - Memperbaiki Persamaan (4) (`eq:analitik`) dengan lingkungan `aligned` agar tidak melebihi batas kolom.

### Tugas 3 — Perbaikan Panel 5(a) (`variasi_diameter.dat` & `plot_semua.gp`)
- **`python/simulasi_siphon.py`**: memperluas `t_grid` dan `t_akhir` ekspor `data/variasi_diameter.dat` dari `360 s` menjadi `490 s` agar kurva $d = 6\text{ mm}$ ($t_{\text{kuras}} = 477{,}6\text{ s}$) mencapai $h = 20\text{ mm}$.
- **`gnuplot/plot_semua.gp`**: memperluas rentang sumbu-x Grafik 3 panel `(a)` dari `[0:360]` menjadi `[0:490]` dan meregenerasi seluruh berkas PNG ke `figures/`.

### Tugas 4 — Nama Anggota di Tabel V
- **`laporan/laporan_siphon_ieee.tex` (Tabel V / `tab:kontribusi`)**:
  - Mengganti label `Anggota 1` dan `Anggota 2` menjadi **Muhammad Kahfi Ardiansyah** dan **Arsyad Imam Tantowi**.
  - Mempertahankan kolom `Peran` (`Instrumentasi` / `Pemodelan`) dan `Bukti Kontribusi` apa adanya tanpa menetapkan peran baru, serta menyisipkan komentar LaTeX `% TODO:` untuk pemeriksaan manual tim.

### Tugas 5 — Uji Asumsi $C_d$ Konstan vs $C_d(\text{Re})$ Dinamis
- **`python/simulasi_siphon.py`**:
  - Menambahkan interpolasi linear pada daerah transisi $2300 < \text{Re} < 4000$ di `faktor_gesek_darcy`.
  - Menambahkan fungsi `bandingkan_cd_konstan_vs_dinamis` (RK4 langkah halus $\Delta t = 0{,}05\text{ s}$) untuk membandingkan model $C_d = 0{,}3464$ konstan terhadap $C_d(\text{Re}(h))$ iteratif.
- **`laporan/laporan_siphon_ieee.tex` (Bag. V.A)**: menambahkan ringkasan hasil uji 4 kalimat (menyimpulkan asumsi $C_d$ konstan dapat diterima karena selisih waktu kuras hanya $+0{,}37\text{ s}$ atau $+0{,}16\,\%$).

### Tugas 6 — Kajian Korelasi $C_d$ dan $d$ di Anggaran GUM
- **`python/simulasi_siphon.py`**:
  - Memeriksa sumber ketidakpastian `u(Cd)` Metode 1: skrip sudah memasukkan komponen sistematis `-2*(u_d/d)` dan `2*(u_D_tangki/D_tangki)` ke dalam `u_Cd_transien_gab`.
  - Menambahkan evaluasi korelasi analitik dan simulasi Monte Carlo konsisten ($N = 200\,000$ sampel acak seragam/normal untuk `d`, `D_t`, kemiringan `m` regresi, dan `h_uji`) di dalam `uji_metode_kedua_gravimetri_dan_gum`.
- **`laporan/laporan_siphon_ieee.tex` (Bag. V.C & Tabel IV)**:
  - Menjaga angka Tabel IV (perambatan independen, $u_{\text{rel}}(Q) = 2{,}11\,\%$) sebagai batas konservatif dengan keterangan eksplisit `(Asumsi Independen)` dan menambahkan 2 kalimat di Bag. V.C yang melaporkan korelasi negatif kuat ($r = -0{,}9416$) serta ketidakpastian terkorelasi Monte Carlo ($u_{\text{rel}}(Q) = 0{,}53\,\%$).

### Tugas 7 — Validasi Silang MATLAB (`ode45` & `fzero`)
- **Berkas baru**: `matlab/validasi_siphon.m` (kompatibel MATLAB & GNU Octave, struct `params` di awal berkas, `fzero` untuk $C_{d,\text{teori}}$, `ode45` `RelTol=1e-10` / `AbsTol=1e-12` dengan `Events` pada $h = 0{,}020\text{ m}$, mengekspor `data/matlab_hasil.csv`) dan `python/bandingkan_matlab.py`.
- **`laporan/laporan_siphon_ieee.tex` (Bag. IV & Tabel III)**: menambahkan 2 kalimat hasil pembandingan di Bag. IV serta baris validasi silang MATLAB `ode45` di bawah Tabel III (`tab:konvergensi`).

### Tugas 8 — Pembersihan Laporan & Daftar DOI Referensi `[2]–[4]`
- Memperbaiki typo `"mengarakterisasi"` menjadi `"mengkarakterisasi"` di Abstrak; memeriksa konsistensi istilah (`takmampat`, `kuasi-tunak`), rujukan gambar/tabel di teks, serta label dan satuan sumbu seluruh grafik.
- Isi Daftar Pustaka `[2]–[4]` pada `.tex` **tidak diubah**. Berikut daftar DOI & URL untuk pemeriksaan manual:
  - **`[2]` (`mohindru2023`)**: `10.1016/j.flowmeasinst.2022.102295` -> https://doi.org/10.1016/j.flowmeasinst.2022.102295
  - **`[3]` (`lee2025`)**: `10.1119/5.0172262` -> https://doi.org/10.1119/5.0172262
  - **`[4]` (`tufino2024`)**: `10.1088/1361-6404/ad4fcc` -> https://doi.org/10.1088/1361-6404/ad4fcc

### Tugas 9 — Pembaruan `README.md` & Uji Bangun Ulang dari Awal
- Memperbarui `README.md` dengan struktur folder terbaru, prasyarat, perintah run lengkap (termasuk MATLAB/Octave), peta parameter, format CSV (`2,0 s`), status data sintetis/nyata, dan tabel pemetaan hasil ke berkas keluaran.
- Menguji bangun ulang bersih: menghapus berkas keluaran `data/*.dat`, `data/ringkasan_hasil.txt`, `data/matlab_hasil.csv`, `figures/*.png` lalu menjalankan ulang Python, MATLAB, skrip pembanding, Gnuplot, dan `pdflatex` (2x).

---

## Perbandingan Angka Sebelum & Sesudah Revisi

### 1. Angka Acuan Utama (Tetap Terjaga)
| Besaran | Sebelum Revisi | Sesudah Revisi | Keterangan |
| :--- | :--- | :--- | :--- |
| $t_{\text{ideal}}$ ($C_d=1$) | `79,60 s` | `79,60 s` | Tidak berubah |
| $t_{\text{nyata}}$ (analitik, $C_d=0{,}3464$) | `229,81 s` | `229,81 s` | Tidak berubah |
| $C_{d,\text{teori}}$ | `0,3464` | `0,3464` | `0.34639614` (`Re_acuan = 8201`, `f = 0,03325`) |
| $C_{d,1}$ (Metode 1, gabungan GUM) | `0,3464 ± 0,0053` | `0,3464 ± 0,0053` | `R^2 = 0,999616`, `h0_pulih = 280,4 ± 0,3 mm` |
| $C_{d,2}$ (Metode 2, gravimetri) | `0,3494 ± 0,0054` | `0,3494 ± 0,0054` | Tidak berubah |
| Bilangan kesepakatan $E_n$ | `0,398` | `0,398` | Sepakat ($E_n \le 1$) |
| $Q_{\text{pred}}$ GUM independen (Tabel IV) | `57,20 ± 1,21 mL/s` (`2,11%`) | `57,20 ± 1,21 mL/s` (`2,11%`) | Disimpan di Tabel IV sebagai batas asumsi independen |
| Pangsa varians Tabel IV ($C_d$ / $d$ / $H_{\text{eff}}$) | `52,8% / 46,8% / 0,4%` | `52,8% / 46,8% / 0,4%` | Untuk asumsi independen |

### 2. Angka Pengujian Baru Hasil Revisi
| Pengujian Baru | Hasil Terukur dari Program |
| :--- | :--- |
| **Tugas 5 — Uji $C_d(\text{Re})$ dinamis vs $C_d$ konstan** (`RK4`, $\Delta t = 0{,}05\text{ s}$) | $t_{\text{selesai,konstan}} = 229{,}817\text{ s}$ vs $t_{\text{selesai,dinamis}} = 230{,}184\text{ s}$; selisih $+0{,}366\text{ s}$ (`+0,159%`); $|\Delta h|_{\max} = 0{,}811\text{ mm}$; rentang $\text{Re} = 6795\text{--}9433$ (tidak masuk transisi $2300\text{--}4000$); $C_d(\text{Re}) = 0{,}3403\text{--}0{,}3509$. |
| **Tugas 6 — Korelasi ($C_d, d$) & Monte Carlo** ($N = 200\,000$ sampel) | $r(C_d, d) = -0{,}9416$; $u_{\text{rel}}(Q)$ independen = `2,11%` vs terkorelasi analitik = `0,53%` vs Monte Carlo konsisten = **`0,53%`** ($Q = 57{,}199 \pm 0{,}305\text{ mL/s}$). |
| **Tugas 7 — Validasi silang MATLAB `ode45` vs Python `RK4`** ($C_d = 0{,}3464$) | $|C_{d,\text{fzero}} - C_{d,\text{Py}}| = 3{,}15\times 10^{-9}$; $|\Delta h|_{\max} = 5{,}1130\times 10^{-8}\text{ mm}$ (`RMS = 2,8694e-8 mm`); $t_{\text{selesai,MATLAB}} = 229{,}806108\text{ s}$ vs Python `RK4` (`dt = 0,05 s`) = $229{,}806108\text{ s}$ ($|\Delta t_{\text{selesai}}| = 2{,}0578\times 10^{-7}\text{ s}$). |
| **Tugas 3 — Panjang grid `variasi_diameter.dat`** | Diperpanjang dari `0..360 s` ke `0..490 s` sehingga $d = 6\text{ mm}$ ($t_{\text{kuras}} = 477{,}6\text{ s}$) tampak penuh mencapai $h = 20\text{ mm}$. |

---

## Hasil Uji & Status Tugas yang Belum Dijalankan

| Komponen / Uji | Status | Rincian |
| :--- | :--- | :--- |
| `python python/simulasi_siphon.py` (setelah hapus `data/*.dat`, `ringkasan_hasil.txt`) | **BERHASIL** | Exit code `0`, seluruh `.dat` dan `ringkasan_hasil.txt` terbentuk ulang. |
| `matlab -batch "run('matlab/validasi_siphon.m')"` | **BERHASIL** | Dieksekusi di MATLAB R2026b (`data/matlab_hasil.csv`, `116` baris). |
| `python python/bandingkan_matlab.py` | **BERHASIL** | Exit code `0`, $|\Delta h|_{\max} = 5{,}1130\times 10^{-8}\text{ mm}$. |
| `"C:\Program Files\gnuplot\bin\gnuplot.exe" gnuplot/plot_semua.gp` | **BERHASIL** | Exit code `0`, 4 PNG baru dibuat ke `figures/`. |
| `pdflatex -interaction=nonstopmode laporan_siphon_ieee.tex` (2x pass) | **BERHASIL** | Tepat **5 halaman** (`557 185 bytes`), 0 `Overfull \hbox`, 0 peringatan float. |
| **GNU Octave (`octave`)** | **Belum dijalankan** | `octave` tidak terpasang di mesin ini; kompatibilitas sintaks dijaga di `matlab/validasi_siphon.m` dan kode sudah diuji penuh di MATLAB R2026b. |
| **Akuisisi perangkat keras Arduino + data fisik nyata** | **Belum dijalankan** | Tidak ada perangkat Arduino/CSV nyata di folder `data/`; masih memakai `siphon_eksperimen.csv` sintetis. |
