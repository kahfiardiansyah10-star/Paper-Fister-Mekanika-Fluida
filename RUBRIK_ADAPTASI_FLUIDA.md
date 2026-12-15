# Penyesuaian Rubrik Penilaian Proyek Studi Kasus Terbuka: Mekanika Fluida

Dokumen ini mengadaptasi **Rubrik Penilaian Delapan Kriteria (100 Poin)** yang semula disusun untuk *Modul Fisika Terapan Part 1 — Dinamika Rotasi* menjadi **Part 2 — Mekanika Fluida**, disesuaikan dengan topik studi kasus:

> **Pemindahan Cairan Tanpa Pompa dalam Skala Rumah Tangga: Karakterisasi Aliran Siphon Menggunakan Sensor HC-SR04 dan Validasi Model Bernoulli**

Penyesuaian tetap menjaga bobot, skala tingkat (0–4), rumus konversi nilai akhir, serta semangat evaluasi berbasis bukti dari rancangan penugasan asli [R] dan Lampiran D.4 / Lampiran B.9 Modul Mekanika Fluida [M2].

---

## 1. Ringkasan Kriteria dan Bobot (Total 100 Poin)

| Kode | Kriteria | Bobot | Bukti Utama (Studi Kasus Siphon + HC-SR04) |
| :---: | :--- | :---: | :--- |
| **A** | Rumusan kasus dan sumber | 10 | Konteks pemindahan cairan skala rumah tangga, 3 pertanyaan terukur, $\ge 3$ sumber ($\ge 1$ artikel jurnal), asal parameter fisik terlacak |
| **B** | Model fisika dan penurunan | 25 | Diagram skematik siphon (sumbu $z$, titik 1–2–3), asumsi aliran, penurunan Bernoulli + Kontinuitas + Darcy–Weisbach + persamaan ODE $dh/dt$, syarat kavitasi di puncak siphon, satuan SI konsisten |
| **C** | Python dan keterulangan hasil | 20 | Skrip `simulasi_siphon.py` terstruktur, parameter dapat diubah lewat CLI/konfigurasi, `siphon_hcsr04_logger.ino`, skrip Gnuplot `plot_semua.gp`, dan `README.md` |
| **D** | Verifikasi dan batas validasi | 15 | Pembanding analitik vs numerik (Euler & RK4), uji konvergensi $\Delta t$, pemeriksaan silang $C_d$ (transien HC-SR04 vs gravimetri tunak via bilangan $E_n$), analisis galat model ideal vs nyata, dan batas kavitasi |
| **E** | Eksperimen numerik dan analisis | 15 | Variasi terkontrol $\ge 2$ parameter (diameter selang $d$ dan beda elevasi keluar $\Delta z_{\text{out}}$), masing-masing $\ge 3$ nilai, $\ge 3$ grafik Gnuplot berlabel lengkap, serta tren fisis kuantitatif |
| **F** | Kaitan instrumentasi | 5 | Rantai pengukuran HC-SR04 + Arduino (kompensasi suhu $v_s(T)$, resolusi `pulseIn`, *dead-zone*, bias, ketidakpastian GUM) |
| **G** | Laporan dan komunikasi | 5 | Laporan LaTeX utuh (satu dokumen PDF), grafik Gnuplot tertaut, tabel anggaran ketidakpastian, rekomendasi teknis berbasis data, dan sitasi lengkap |
| **H** | Penguasaan dan kontribusi individu | 5 | Tanya jawab per anggota, kemampuan mengubah parameter saat demo VS Code, serta pembagian kontribusi terdokumentasi |

Rumus nilai akhir tetap identik dengan dokumen rubrik asli:
$$\text{Nilai Akhir} = \sum_{i=A}^{G} \left(\text{Bobot}_i \times \frac{\text{Tingkat}_i}{4}\right) + 5 \times \frac{\text{Tingkat}_H}{4}$$

---

## 2. Penyesuaian Deskriptor Rubrik (Dinamika Rotasi $\rightarrow$ Mekanika Fluida)

Kriteria **A, C, D, E, G, H** secara struktur bersifat umum, sedangkan perubahan substantif utama berada pada kriteria **B (Model Fisika)**, **D (Verifikasi)**, **E (Eksperimen Numerik)**, dan **F (Kaitan Instrumentasi)**:

### Kriteria A — Rumusan Kasus dan Sumber (Bobot 10)
- **Tingkat 4:** Kasus spesifik dan relevan (pengurasan/pemindahan air skala rumah tangga tanpa pompa via siphon); pertanyaan terukur ($Q$, $t_{\text{selesai}}$, $C_d$, dan batas kavitasi); $\ge 3$ sumber dengan $\ge 1$ artikel jurnal primer (mis. Mohindru 2023, Lee 2025, Tufino dkk. 2024); asal seluruh parameter ($d$, $L$, $D_t$, $\rho$, $\mu$, $p_{\text{uap}}$, $K_L$) terlacak.

### Kriteria B — Model Fisika dan Penurunan (Bobot 25) *(Disesuaikan)*
- **Tingkat 4:** Diagram sistem siphon, sumbu vertikal $z$, titik acuan (1: muka air donor, 2: puncak lengkungan, 3: mulut keluaran), asumsi (takmampat, kuasi-tunak, satu garis arus), penurunan lengkap Bernoulli + Kontinuitas + Darcy–Weisbach + solusi analitik pengosongan siphon, dan syarat batas kavitasi ($p_{2,\text{abs}} > p_{\text{uap}}$) konsisten dengan satuan SI yang benar.
- **Tingkat 3:** Model inti Bernoulli dan kontinuitas benar; ada kekurangan kecil pada diagram atau penurunan faktor rugi/kavitasi tanpa mengubah hasil utama.
- **Tingkat 2:** Model sebagian benar; beberapa asumsi, acuan tekanan (mencampur tekanan *gauge* dan mutlak), atau langkah penurunan belum konsisten.
- **Tingkat 1:** *(Pengganti deskriptor Dinamika Rotasi)* **Kesalahan konsep utama pada tekanan hidrostatika (acuan mutlak vs *gauge*), kontinuitas ($A_1 v_1 = A_2 v_2$), persamaan Bernoulli (4 syarat berlaku atau mengabaikan rugi gesekan/minor), atau syarat kavitasi ($p_{\text{abs}} > p_{\text{uap}}$) sehingga mengubah kesimpulan.**

### Kriteria C — Python, Gnuplot, dan Keterulangan Hasil (Bobot 20)
- **Tingkat 4:** Skrip Python (`simulasi_siphon.py`) dan skrip Gnuplot (`plot_semua.gp`) berjalan dari awal tanpa error; parameter mudah diubah lewat argumen CLI/konfigurasi; fungsi terstruktur (RK4, Euler, Darcy–Weisbach, regresi kovarians, GUM); seluruh keluaran tabel dan grafik PNG dapat dihasilkan ulang mengikuti `README.md`.

### Kriteria D — Verifikasi dan Batas Validasi (Bobot 15) *(Disesuaikan)*
- **Tingkat 4:** Tersedia pembanding analitik/manual ($H_{\text{eff}}(t)$ analitik vs RK4 & Euler) dan uji konsistensi ("satu besaran, dua metode bebas": $C_d$ dari regresi $\sqrt{H_{\text{eff}}}$ vs $t$ dibandingkan dengan $C_d$ gravimetri menggunakan bilangan $E_n$); galat numerik vs galat pemodelan (Bernoulli ideal $C_d=1$ vs nyata) ditafsirkan; uji konvergensi $\Delta t$ dilakukan; batas validasi (kavitasi puncak siphon, perubahan $\text{Re}$, dan efek meniskus) dinyatakan tepat.

### Kriteria E — Eksperimen Numerik dan Analisis (Bobot 15) *(Disesuaikan)*
- **Tingkat 4:** Variasi terkontrol $\ge 2$ parameter mekanika fluida (diameter dalam selang $d \in \{6, 8, 12\}\text{ mm}$ dan beda elevasi keluar $\Delta z_{\text{out}} \in \{0{,}10; 0{,}30; 0{,}50\}\text{ m}$), masing-masing $\ge 3$ nilai; menghasilkan $\ge 3$ grafik lewat **Gnuplot** dengan sumbu dan satuan jelas; tren dijelaskan secara fisis ($Q \propto d^2\sqrt{H_{\text{eff}}}$, dominasi rugi gesek $f L/d$, pergeseran menuju kavitasi saat $z_{\text{puncak}}$ naik) dan kuantitatif.

### Kriteria F — Kaitan Instrumentasi (Bobot 5) *(Disesuaikan)*
- **Tingkat 4:** Sensor ultrasonik **HC-SR04** sesuai untuk pengukuran level non-kontak bebas dari rapat massa $\rho$; alur rantai pengukuran (besaran $h$ $\rightarrow$ waktu pantul $t_{\text{echo}}$ $\rightarrow$ kompensasi suhu $v_s(T)$ $\rightarrow$ ADC/timer Arduino $\rightarrow$ CSV $\rightarrow$ Python) dan satuan jelas; resolusi ($\sim 0{,}7\text{ mm}$ dari timer $4\,\mu\text{s}$ / $3\text{ mm}$ akurasi sensor), *dead-zone* ($<2\text{ cm}$), bias nol, sudut kerucut $15^\circ$, serta anggaran ketidakpastian GUM dibahas realistis.

### Kriteria G — Laporan dan Komunikasi (Bobot 5)
- **Tingkat 4:** Laporan disusun dalam **satu dokumen LaTeX** yang terkompilasi menjadi PDF; runtut; grafik Gnuplot berlabel/bersatuan; rekomendasi teknis berbasis angka hasil; sitasi dan berkas proyek lengkap.

### Kriteria H — Penguasaan dan Kontribusi Individu (Bobot 5)
- **Tingkat 4:** Masing-masing anggota mampu menjelaskan model Bernoulli–siphon dan alur kode Python/Gnuplot/Arduino, mengubah parameter simulasi langsung di VS Code serta menafsirkan dampaknya, dengan pembagian kontribusi yang terdokumentasi.
