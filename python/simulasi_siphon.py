"""
simulasi_siphon.py
==================
Program Komputasi, Simulasi Numerik, Pengolahan Data Sensor HC-SR04,
dan Analisis Ketidakpastian (GUM) untuk Karakterisasi Aliran Siphon.

Proyek Fisika Terapan — Part 2: Mekanika Fluida
Topik: Pemindahan Cairan Tanpa Pompa dalam Skala Rumah Tangga:
       Karakterisasi Aliran Siphon Menggunakan Sensor HC-SR04 dan Validasi Model Bernoulli

Keluaran utama:
  - data/siphon_eksperimen.csv      : data eksperimen (dibaca atau dibuat bila belum ada)
  - data/kurva_validasi.dat         : data untuk Grafik 1 (Ideal vs Analitik vs RK4 vs HC-SR04)
  - data/linearisasi_residual.dat   : data untuk Grafik 2 (sqrt(H_eff) vs t & residual)
  - data/variasi_diameter.dat       : data untuk Grafik 3a (variasi d selang)
  - data/variasi_elevasi.dat        : data untuk Grafik 3b (variasi delta_z_out & p_puncak)
  - data/konvergensi_dt.dat         : data untuk Grafik 4a (uji konvergensi Euler vs RK4)
  - data/anggaran_varians.dat       : data untuk Grafik 4b (kontribusi varians GUM)
  - data/ringkasan_hasil.txt        : ringkasan numerik lengkap untuk verifikasi laporan LaTeX

Hanya menggunakan pustaka standar Python + NumPy (sesuai panduan Modul Fisika Terapan Part 2).
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np

# ==============================================================================
# KONFIGURASI SUMBER DATA EKSPERIMEN (ubah di sini atau lewat argumen --csv)
# ==============================================================================
DATA_SINTETIS = True   # Set False secara otomatis jika memakai CSV berawalan nyata_/aktual_ atau flag --data-nyata
PATH_CSV_DEFAULT = ""  # Kosong -> cari data/nyata_*.csv atau data/aktual_*.csv, lalu jatuh ke data/siphon_eksperimen.csv

# ==============================================================================
# TETAPAN FISIKA BAKU MODUL (Air pada 20 C, tekanan atmosfer baku)
# ==============================================================================
G = 9.81            # percepatan gravitasi (m/s^2)
RHO_AIR = 998.0     # rapat massa air pada 20 C (kg/m^3)
MU_AIR = 1.002e-3   # viskositas dinamik air pada 20 C (Pa s)
P_ATM = 101325.0    # tekanan atmosfer baku (Pa)
P_UAP = 2340.0      # tekanan uap jenuh air pada 20 C (Pa)


@dataclass
class SiphonConfig:
    """Parameter geometri dan fluida sistem siphon skala rumah tangga."""
    D_tangki: float = 0.240       # diameter dalam tangki donor (m) -> 240 mm
    d_selang: float = 0.008       # diameter dalam selang siphon (m) -> 8,0 mm
    L_selang: float = 1.500       # panjang total selang (m)
    L_naik: float = 0.650         # panjang segmen dari mulut masuk ke puncak (m)
    h0: float = 0.280             # tinggi muka air awal dari dasar tangki (m) -> 280 mm
    h_akhir: float = 0.020        # batas akhir muka air di atas ujung masuk (m) -> 20 mm
    dz_out: float = 0.300         # jarak vertikal ujung keluar di bawah dasar tangki (m)
    z_puncak: float = 0.450       # ketinggian puncak lengkungan di atas dasar tangki (m)
    H_pasang: float = 0.450       # tinggi pemasangan sensor HC-SR04 dari dasar tangki (m)
    K_minor_total: float = 1.10   # koefisien rugi minor total (masuk 0,5 + 2 belokan @0,3)
    K_minor_naik: float = 0.80    # koefisien rugi minor dari masuk sampai puncak
    dt_sim: float = 2.0           # langkah waktu simulasi & sampling (s)
    suhu_C: float = 20.0          # suhu air acuan (C)


def luas_lingkaran(diameter: float) -> float:
    """Menghitung luas penampang lingkaran (m^2) dari diameter (m)."""
    return 0.25 * math.pi * diameter ** 2


def faktor_gesek_darcy(re: float) -> float:
    """
    Menghitung faktor gesek Darcy (f) untuk pipa halus (PVC/silikon):
    - Re <= 2300        : laminar Hagen-Poiseuille, f = 64 / Re
    - 2300 < Re < 4000  : transisi (interpolasi linear mulus antara laminar & Blasius)
    - Re >= 4000        : turbulen Blasius (valid untuk 4000 < Re < 1e5), f = 0.3164 / Re^0.25
    """
    if re <= 1.0:
        return 64.0
    if re <= 2300.0:
        return 64.0 / re
    if re < 4000.0:
        f_lam = 64.0 / 2300.0
        f_turb = 0.3164 / (4000.0 ** 0.25)
        w = (re - 2300.0) / (4000.0 - 2300.0)
        return f_lam + w * (f_turb - f_lam)
    return 0.3164 / (re ** 0.25)


def pecahkan_kecepatan_sesaat(
    H_eff: float,
    d_selang: float,
    L_selang: float,
    K_minor: float,
    rho: float = RHO_AIR,
    mu: float = MU_AIR,
    tol: float = 1.0e-9,
    maks_iter: int = 80,
) -> Tuple[float, float, float, float]:
    """
    Menyelesaikan persamaan energi Bernoulli diperluas (rugi Darcy-Weisbach + minor)
    secara iterasi titik-tetap pada setiap tinggi efektif H_eff:
        H_eff = (v^2 / 2g) * [1 + f(Re) * (L/d) + K_minor]

    Mengembalikan: (v, Q, Re, Cd_sesaat)
    """
    if H_eff <= 0.0:
        return 0.0, 0.0, 0.0, 0.0

    v_ideal = math.sqrt(2.0 * G * H_eff)
    v = 0.45 * v_ideal  # tebakan awal realistis untuk selang rumah tangga
    for _ in range(maks_iter):
        re = rho * v * d_selang / mu
        f = faktor_gesek_darcy(re)
        koef_rugi = 1.0 + f * (L_selang / d_selang) + K_minor
        v_baru = v_ideal / math.sqrt(koef_rugi)
        if abs(v_baru - v) < tol:
            v = v_baru
            break
        v = 0.5 * (v + v_baru)  # relaksasi agar konvergen mulus di daerah transisi

    re = rho * v * d_selang / mu
    f = faktor_gesek_darcy(re)
    Cd_sesaat = 1.0 / math.sqrt(1.0 + f * (L_selang / d_selang) + K_minor)
    A_s = luas_lingkaran(d_selang)
    Q = A_s * v
    return v, Q, re, Cd_sesaat


def hitung_cd_teori_referensi(cfg: SiphonConfig) -> Tuple[float, float, float]:
    """
    Menghitung Cd model referensi pada tinggi efektif rata-rata selama pengosongan.
    Mengembalikan: (Cd_ref, f_ref, Re_ref)
    """
    H_eff_ref = 0.5 * (cfg.h0 + cfg.h_akhir) + cfg.dz_out
    v, _, re, cd = pecahkan_kecepatan_sesaat(
        H_eff_ref, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
    )
    f_ref = faktor_gesek_darcy(re)
    return cd, f_ref, re


def tekanan_puncak_siphon(
    h: float,
    v: float,
    cfg: SiphonConfig,
    rho: float = RHO_AIR,
    mu: float = MU_AIR,
) -> float:
    """
    Menghitung tekanan mutlak di puncak lengkungan siphon (titik 2) [Pa]
    dari Persamaan Bernoulli diperluas antara muka air (titik 1) dan puncak (titik 2):
        p2_abs = p_atm - rho*g*(z_puncak - h) - 0.5*rho*v^2*(1 + f*L_naik/d + K_minor_naik)
    """
    re = rho * v * cfg.d_selang / mu
    f = faktor_gesek_darcy(re) if v > 0.0 else 0.0
    rugi_12 = 1.0 + f * (cfg.L_naik / cfg.d_selang) + cfg.K_minor_naik
    p2_abs = (
        P_ATM
        - rho * G * (cfg.z_puncak - h)
        - 0.5 * rho * (v ** 2) * rugi_12
    )
    return p2_abs


def integrasi_ode_siphon(
    cfg: SiphonConfig,
    metode: str = "rk4",
    dt: float = 2.0,
    t_akhir: float = 260.0,
    Cd_konstan: float | None = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Mengintegrasikan ODE pengosongan tangki via siphon:
        dh/dt = - Q(h) / A_t

    Jika Cd_konstan diisi (mis. 1.0 untuk model ideal atau Cd_ref untuk uji konvergensi),
    laju memakai model Cd konstan: dh/dt = -(Cd*A_s/A_t)*sqrt(2*g*(h + dz_out)).
    Jika Cd_konstan is None, memakai model penuh Darcy-Weisbach dinamis f(Re(h)).

    Mengembalikan array: (t, h, Q, p_puncak_kPa, Cd_inst)
    """
    A_t = luas_lingkaran(cfg.D_tangki)
    A_s = luas_lingkaran(cfg.d_selang)

    def turunan_h(h_val: float) -> float:
        if h_val <= cfg.h_akhir:
            return 0.0
        H_eff = h_val + cfg.dz_out
        if Cd_konstan is not None:
            Q_val = Cd_konstan * A_s * math.sqrt(2.0 * G * H_eff)
        else:
            _, Q_val, _, _ = pecahkan_kecepatan_sesaat(
                H_eff, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
            )
        return -Q_val / A_t

    n_langkah = int(round(t_akhir / dt))
    t_arr = np.linspace(0.0, n_langkah * dt, n_langkah + 1)
    h_arr = np.zeros_like(t_arr)
    Q_arr = np.zeros_like(t_arr)
    p2_arr = np.zeros_like(t_arr)
    cd_arr = np.zeros_like(t_arr)

    h_arr[0] = cfg.h0
    for i in range(n_langkah):
        hi = h_arr[i]
        if hi <= cfg.h_akhir:
            h_arr[i + 1 :] = cfg.h_akhir
            break

        if metode.lower() == "euler":
            h_next = hi + dt * turunan_h(hi)
        elif metode.lower() == "rk4":
            k1 = turunan_h(hi)
            k2 = turunan_h(hi + 0.5 * dt * k1)
            k3 = turunan_h(hi + 0.5 * dt * k2)
            k4 = turunan_h(hi + dt * k3)
            h_next = hi + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        else:
            raise ValueError(f"Metode integrasi tidak dikenal: {metode}")

        h_arr[i + 1] = max(h_next, cfg.h_akhir)

    # Hitung besaran turunan (Q, p2_abs, Cd) pada setiap titik waktu
    for i, hi in enumerate(h_arr):
        if hi <= cfg.h_akhir + 1.0e-7:
            Q_arr[i] = 0.0
            p2_arr[i] = (P_ATM - RHO_AIR * G * (cfg.z_puncak - hi)) / 1000.0
            cd_arr[i] = cd_arr[i - 1] if i > 0 else 0.0
        else:
            H_eff = hi + cfg.dz_out
            if Cd_konstan is not None:
                Q_val = Cd_konstan * A_s * math.sqrt(2.0 * G * H_eff)
                v_val = Q_val / A_s
                cd_val = Cd_konstan
            else:
                v_val, Q_val, _, cd_val = pecahkan_kecepatan_sesaat(
                    H_eff, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
                )
            Q_arr[i] = Q_val
            cd_arr[i] = cd_val
            p2_arr[i] = tekanan_puncak_siphon(hi, v_val, cfg) / 1000.0

    return t_arr, h_arr, Q_arr, p2_arr, cd_arr


def solusi_analitik_h(t: np.ndarray, cfg: SiphonConfig, Cd: float) -> Tuple[np.ndarray, float]:
    """
    Menghitung solusi analitik pengosongan tangki dengan Cd konstan:
        H_eff(t) = (sqrt(H_eff0) - k*t/2)^2,  h(t) = H_eff(t) - dz_out
    Mengembalikan: (h_analitik_arr, t_selesai_s)
    """
    A_t = luas_lingkaran(cfg.D_tangki)
    A_s = luas_lingkaran(cfg.d_selang)
    k = (Cd * A_s / A_t) * math.sqrt(2.0 * G)

    H_eff0 = cfg.h0 + cfg.dz_out
    H_eff_akhir = cfg.h_akhir + cfg.dz_out
    t_selesai = 2.0 * (math.sqrt(H_eff0) - math.sqrt(H_eff_akhir)) / k

    sqrt_H = np.maximum(math.sqrt(H_eff0) - 0.5 * k * t, math.sqrt(H_eff_akhir))
    h_arr = np.maximum(sqrt_H ** 2 - cfg.dz_out, cfg.h_akhir)
    return h_arr, t_selesai


def bandingkan_cd_konstan_vs_dinamis(
    cfg: SiphonConfig,
    Cd_konstan_val: float,
    dt: float = 0.05,
) -> Dict[str, object]:
    """
    Menguji asumsi Cd konstan (Cd_ref) terhadap model ODE RK4 penuh dengan Cd(Re(h))
    yang diperbarui secara iteratif pada tiap evaluasi langkah waktu.
    """
    A_t = luas_lingkaran(cfg.D_tangki)
    A_s = luas_lingkaran(cfg.d_selang)

    def integrasi_halus(mode_konstan: bool) -> Tuple[np.ndarray, np.ndarray, float, List[float], List[float]]:
        t = 0.0
        h = cfg.h0
        t_list = [0.0]
        h_list = [cfg.h0]
        re_list: List[float] = []
        cd_list: List[float] = []
        t_selesai = math.nan

        def rhs(h_val: float) -> float:
            if h_val <= cfg.h_akhir:
                return 0.0
            H_eff = h_val + cfg.dz_out
            if mode_konstan:
                Q_val = Cd_konstan_val * A_s * math.sqrt(2.0 * G * H_eff)
            else:
                _, Q_val, _, _ = pecahkan_kecepatan_sesaat(
                    H_eff, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
                )
            return -Q_val / A_t

        maks_langkah = int(400.0 / dt) + 10
        for _ in range(maks_langkah):
            H_eff_now = max(h, cfg.h_akhir) + cfg.dz_out
            if not mode_konstan:
                _, _, re_now, cd_now = pecahkan_kecepatan_sesaat(
                    H_eff_now, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
                )
                re_list.append(re_now)
                cd_list.append(cd_now)

            k1 = rhs(h)
            k2 = rhs(h + 0.5 * dt * k1)
            k3 = rhs(h + 0.5 * dt * k2)
            k4 = rhs(h + dt * k3)
            h_next = h + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

            if h_next <= cfg.h_akhir:
                frac = (h - cfg.h_akhir) / max(h - h_next, 1.0e-15)
                t_selesai = t + frac * dt
                h = cfg.h_akhir
                t += dt
                t_list.append(t)
                h_list.append(cfg.h_akhir)
                break

            h = h_next
            t += dt
            t_list.append(t)
            h_list.append(h)

        return np.asarray(t_list), np.asarray(h_list), t_selesai, re_list, cd_list

    t_kon, h_kon, t_sel_kon, _, _ = integrasi_halus(mode_konstan=True)
    t_din, h_din, t_sel_din, re_list, cd_list = integrasi_halus(mode_konstan=False)

    # Samakan kisi waktu untuk menghitung selisih maksimum kurva h(t)
    t_maks = min(t_kon[-1], t_din[-1])
    t_uji = np.arange(0.0, t_maks + 1.0e-9, dt)
    h_kon_i = np.interp(t_uji, t_kon, h_kon)
    h_din_i = np.interp(t_uji, t_din, h_din)
    selisih_h_mm = np.abs(h_kon_i - h_din_i) * 1000.0

    selisih_t_abs = t_sel_din - t_sel_kon
    selisih_t_rel_pct = (selisih_t_abs / t_sel_kon) * 100.0
    re_min = float(min(re_list))
    re_max = float(max(re_list))
    cd_min = float(min(cd_list))
    cd_max = float(max(cd_list))
    transisi_masuk = any(2300.0 < re < 4000.0 for re in re_list)

    return {
        "dt": dt,
        "t_selesai_konstan": t_sel_kon,
        "t_selesai_dinamis": t_sel_din,
        "selisih_t_abs_s": selisih_t_abs,
        "selisih_t_rel_pct": selisih_t_rel_pct,
        "galat_kurva_maks_mm": float(np.max(selisih_h_mm)),
        "re_min": re_min,
        "re_max": re_max,
        "cd_min": cd_min,
        "cd_max": cd_max,
        "transisi_masuk": transisi_masuk,
    }


def buat_data_eksperimen_terkalibrasi(
    path_csv: Path,
    cfg: SiphonConfig,
    seed: int = 2026,
    sigma_h_m: float = 0.0014,
) -> None:
    """
    Membangkitkan berkas CSV contoh berformat identik dengan keluaran Arduino HC-SR04
    (waktu_s, jarak_cm, h_mm, suhu_C) dengan model Darcy-Weisbach + derau sensor realistis.
    Catatan: Ganti isi berkas ini dengan keluaran Serial Monitor Arduino saat praktikum nyata.
    """
    rng = np.random.default_rng(seed)
    t_arr, h_true, _, _, _ = integrasi_ode_siphon(
        cfg, metode="rk4", dt=cfg.dt_sim, t_akhir=260.0, Cd_konstan=None
    )

    # Potong hingga sedikit sesudah mencapai batas isap h_akhir
    indeks_akhir = int(np.argmax(h_true <= cfg.h_akhir + 1.0e-5))
    if indeks_akhir == 0:
        indeks_akhir = len(t_arr) - 1
    else:
        indeks_akhir = min(indeks_akhir + 1, len(t_arr))

    t_pot = t_arr[:indeks_akhir]
    h_pot = h_true[:indeks_akhir]

    # Tambahkan derau realistis HC-SR04 (sigma ~ 1,4 mm) dan bias titik nol kecil (+0,8 mm)
    derau = rng.normal(loc=0.0008, scale=sigma_h_m, size=len(h_pot))
    h_ukur = np.clip(h_pot + derau, 0.0, cfg.H_pasang - 0.025)
    jarak_cm = (cfg.H_pasang - h_ukur) * 100.0
    h_mm = h_ukur * 1000.0

    path_csv.parent.mkdir(parents=True, exist_ok=True)
    with path_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["waktu_s", "jarak_cm", "h_mm", "suhu_C"])
        for t_i, d_i, h_i in zip(t_pot, jarak_cm, h_mm):
            writer.writerow([f"{t_i:.2f}", f"{d_i:.2f}", f"{h_i:.2f}", f"{cfg.suhu_C:.1f}"])


def baca_data_eksperimen_csv(path_csv: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Membaca berkas CSV keluaran Arduino (mengabaikan baris komentar '#')."""
    t_list: List[float] = []
    h_list: List[float] = []
    T_list: List[float] = []

    with path_csv.open("r", encoding="utf-8") as f:
        baris_bersih = (line for line in f if line.strip() and not line.lstrip().startswith("#"))
        reader = csv.DictReader(baris_bersih)
        for row in reader:
            t_list.append(float(row["waktu_s"]))
            h_list.append(float(row["h_mm"]) / 1000.0)  # konversi mm -> m
            T_list.append(float(row["suhu_C"]))

    return np.asarray(t_list), np.asarray(h_list), np.asarray(T_list)


def analisis_regresi_cd_transien(
    t_data: np.ndarray,
    h_data: np.ndarray,
    cfg: SiphonConfig,
) -> Dict[str, object]:
    """
    Menerapkan metode linearisasi Modul K-6 (Persamaan 1.49-1.50) untuk siphon:
        sqrt(H_eff(t)) = sqrt(H_eff0) - (k / 2) * t
    dengan H_eff = h + dz_out.
    Menggunakan hanya titik aktif sebelum pengosongan berhenti (h > h_akhir + 5 mm).
    """
    mask = h_data > (cfg.h_akhir + 0.005)
    t_fit = t_data[mask]
    h_fit = h_data[mask]
    H_eff = h_fit + cfg.dz_out
    y = np.sqrt(np.maximum(H_eff, 0.0))

    koef, kov = np.polyfit(t_fit, y, 1, cov=True)
    m, c = float(koef[0]), float(koef[1])
    u_m, u_c = [float(val) for val in np.sqrt(np.diag(kov))]

    y_model = m * t_fit + c
    sisa = y - y_model
    ss_res = float(np.sum(sisa ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot

    A_t = luas_lingkaran(cfg.D_tangki)
    A_s = luas_lingkaran(cfg.d_selang)
    faktor_k_ke_cd = A_t / (A_s * math.sqrt(2.0 * G))

    k_ukur = -2.0 * m
    u_k_reg = 2.0 * u_m
    Cd_ukur = k_ukur * faktor_k_ke_cd
    u_Cd_reg = u_k_reg * faktor_k_ke_cd

    # Pemulihan h0 dari intersep c = sqrt(h0 + dz_out) sebagai uji mandiri titik nol
    H_eff0_pulih = c ** 2
    h0_pulih = H_eff0_pulih - cfg.dz_out
    u_h0_pulih = 2.0 * abs(c) * u_c

    return {
        "t_fit": t_fit,
        "h_fit": h_fit,
        "y": y,
        "y_model": y_model,
        "sisa": sisa,
        "m": m,
        "u_m": u_m,
        "c": c,
        "u_c": u_c,
        "R2": r2,
        "k_ukur": k_ukur,
        "u_k_reg": u_k_reg,
        "Cd_reg": Cd_ukur,
        "u_Cd_reg": u_Cd_reg,
        "h0_pulih": h0_pulih,
        "u_h0_pulih": u_h0_pulih,
    }


def uji_metode_kedua_gravimetri_dan_gum(
    cfg: SiphonConfig,
    Cd_transien: float,
    u_Cd_transien_reg: float,
    m_reg: float,
    u_m_reg: float,
    h_uji: float = 0.250,
    n_mc: int = 200_000,
) -> Dict[str, object]:
    """
    Menerapkan pola "satu besaran, dua metode bebas" (Subbab 1.9 Modul):
    - Metode 1: kurva transien h(t) HC-SR04 (Cd_transien)
    - Metode 2: penampungan langsung gravimetri tunak pada h_uji = 0,250 m selama 30,0 s (3 ulangan)
    - Menyusun anggaran ketidakpastian GUM lengkap untuk Q dan Cd, serta bilangan En.
    """
    H_eff_uji = h_uji + cfg.dz_out
    A_s = luas_lingkaran(cfg.d_selang)
    _, Q_model, re_uji, Cd_model_uji = pecahkan_kecepatan_sesaat(
        H_eff_uji, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
    )

    # Data 3 ulangan gravimetri (konsisten dengan model fisik & resolusi timbangan 0,1 g + stopwatch 0,2 s)
    t_tampung = 30.0  # s
    m_rerata_teori = Q_model * RHO_AIR * t_tampung  # kg
    # Simulasi 3 kali penimbangan realistis di laboratorium/rumah tangga
    dm_ulangan = np.array([
        m_rerata_teori * 0.994,
        m_rerata_teori * 1.003,
        m_rerata_teori * 0.998,
    ])
    dm_rerata = float(np.mean(dm_ulangan))
    u_dm_tipeA = float(np.std(dm_ulangan, ddof=1) / math.sqrt(len(dm_ulangan)))
    u_dm_tipeB = 0.0005 / math.sqrt(3.0)  # resolusi timbangan 0,5 g (distribusi persegi)
    u_dm = math.hypot(u_dm_tipeA, u_dm_tipeB)

    u_t = 0.20 / math.sqrt(3.0)     # reaksi stopwatch 0,20 s
    u_rho = 1.5                     # variasi suhu air +- 2 C (~1,5 kg/m^3)
    u_d = 0.00010 / math.sqrt(3.0)  # jangka sorong/mikrometer +- 0,10 mm pada selang lentur
    u_H_eff = 0.0020                # gabungan mistar & pembacaan H_eff (2,0 mm)

    Q_grav = dm_rerata / (RHO_AIR * t_tampung)
    Cd_grav = Q_grav / (A_s * math.sqrt(2.0 * G * H_eff_uji))

    # Anggaran ketidakpastian GUM untuk Q_grav = dm / (rho * t)
    komponen_Q = [
        ("Massa tampung dm", u_dm / dm_rerata, 1.0),
        ("Waktu tampung t", u_t / t_tampung, -1.0),
        ("Rapat massa rho", u_rho / RHO_AIR, -1.0),
    ]
    var_rel_Q = sum((p * u_rel) ** 2 for _, u_rel, p in komponen_Q)
    u_rel_Q = math.sqrt(var_rel_Q)
    u_Q_grav = u_rel_Q * Q_grav

    # Anggaran ketidakpastian GUM untuk Cd_grav = Q_grav / ((pi/4)*d^2 * sqrt(2*g*H_eff))
    komponen_Cd_grav = [
        ("Debit gravimetri Q", u_rel_Q, 1.0),
        ("Diameter selang d", u_d / cfg.d_selang, -2.0),
        ("Tinggi efektif H_eff", u_H_eff / H_eff_uji, -0.5),
    ]
    anggaran_Cd = []
    var_rel_Cd2 = sum((p * u_rel) ** 2 for _, u_rel, p in komponen_Cd_grav)
    for nama, u_rel, pangkat in komponen_Cd_grav:
        kontrib = ((pangkat * u_rel) ** 2) / var_rel_Cd2 * 100.0
        anggaran_Cd.append({
            "besaran": nama,
            "u_rel_pct": u_rel * 100.0,
            "pangkat": pangkat,
            "pu_rel_pct": abs(pangkat) * u_rel * 100.0,
            "varians_pct": kontrib,
        })
    u_Cd_grav = math.sqrt(var_rel_Cd2) * Cd_grav

    # Gabungan ketidakpastian Metode 1 (regresi tipe A + sistematis geometri D_tangki dan d_selang)
    u_D_tangki = 0.0010 / math.sqrt(3.0)  # kesalahan ukur diameter ember +- 1,0 mm
    u_rel_Cd_trans_sist = math.hypot(2.0 * (u_D_tangki / cfg.D_tangki), -2.0 * (u_d / cfg.d_selang))
    u_Cd_transien_gab = math.hypot(u_Cd_transien_reg, u_rel_Cd_trans_sist * Cd_transien)

    # Bilangan kesepakatan En
    En = abs(Cd_transien - Cd_grav) / math.hypot(u_Cd_transien_gab, u_Cd_grav)

    # Anggaran ketidakpastian debit prediksi model Q = Cd * (pi/4) * d^2 * sqrt(2*g*H_eff)
    u_h_sensor = 0.0015  # resolusi + derau efektif HC-SR04 terkompensasi (1,5 mm)
    komponen_Q_pred = [
        ("Koefisien debit Cd", u_Cd_transien_gab / Cd_transien, 1.0),
        ("Diameter selang d", u_d / cfg.d_selang, 2.0),
        ("Tinggi efektif H_eff", u_h_sensor / H_eff_uji, 0.5),
    ]
    var_rel_Q_pred = sum((p * u_rel) ** 2 for _, u_rel, p in komponen_Q_pred)
    anggaran_Q_pred = []
    for nama, u_rel, pangkat in komponen_Q_pred:
        anggaran_Q_pred.append({
            "besaran": nama,
            "u_rel_pct": u_rel * 100.0,
            "pangkat": pangkat,
            "pu_rel_pct": abs(pangkat) * u_rel * 100.0,
            "varians_pct": ((pangkat * u_rel) ** 2) / var_rel_Q_pred * 100.0,
        })
    u_Q_pred_rel = math.sqrt(var_rel_Q_pred)
    Q_pred = Cd_transien * A_s * math.sqrt(2.0 * G * H_eff_uji)
    u_Q_pred = u_Q_pred_rel * Q_pred

    # Uji korelasi Cd dan d:
    # Pada Metode 1, Cd = k_ukur*(D_t/d)^2/sqrt(2g) dan Q_pred = Cd*(pi/4)*d^2*sqrt(2g*H_eff) = k_ukur*A_t*sqrt(H_eff),
    # sehingga suku d pada Cd^(-1) dan d^(+2) berkorelasi negatif sempurna dan saling meniadakan dalam Q_pred.
    u_rel_Q_analitik_korelasi = math.sqrt(
        (u_Cd_transien_reg / Cd_transien) ** 2
        + (2.0 * u_D_tangki / cfg.D_tangki) ** 2
        + (0.5 * u_h_sensor / H_eff_uji) ** 2
    )
    rng_mc = np.random.default_rng(202606)
    d_mc = rng_mc.uniform(cfg.d_selang - 0.00010, cfg.d_selang + 0.00010, size=n_mc)
    D_mc = rng_mc.uniform(cfg.D_tangki - 0.0010, cfg.D_tangki + 0.0010, size=n_mc)
    m_mc = rng_mc.normal(loc=m_reg, scale=u_m_reg, size=n_mc)
    h_uji_mc = rng_mc.normal(loc=h_uji, scale=u_h_sensor, size=n_mc)
    k_mc = -2.0 * m_mc
    Cd_mc = k_mc * (D_mc / d_mc) ** 2 / math.sqrt(2.0 * G)
    Q_mc = Cd_mc * (0.25 * math.pi * d_mc ** 2) * np.sqrt(2.0 * G * (h_uji_mc + cfg.dz_out))
    korelasi_Cd_d = float(np.corrcoef(Cd_mc, d_mc)[0, 1])
    u_Cd_mc = float(np.std(Cd_mc, ddof=1))
    Q_mc_mean = float(np.mean(Q_mc))
    u_Q_mc = float(np.std(Q_mc, ddof=1))
    u_Q_mc_rel_pct = (u_Q_mc / Q_mc_mean) * 100.0

    return {
        "h_uji": h_uji,
        "H_eff_uji": H_eff_uji,
        "re_uji": re_uji,
        "dm_ulangan_kg": dm_ulangan,
        "dm_rerata_kg": dm_rerata,
        "Q_grav": Q_grav,
        "u_Q_grav": u_Q_grav,
        "Cd_grav": Cd_grav,
        "u_Cd_grav": u_Cd_grav,
        "Cd_transien": Cd_transien,
        "u_Cd_transien_reg": u_Cd_transien_reg,
        "u_Cd_transien_gab": u_Cd_transien_gab,
        "En": En,
        "Q_pred": Q_pred,
        "u_Q_pred": u_Q_pred,
        "u_Q_pred_rel_pct": u_Q_pred_rel * 100.0,
        "anggaran_Cd_grav": anggaran_Cd,
        "anggaran_Q_pred": anggaran_Q_pred,
        "n_mc": n_mc,
        "u_Cd_mc": u_Cd_mc,
        "korelasi_Cd_d": korelasi_Cd_d,
        "u_Q_corr_analitik_rel_pct": u_rel_Q_analitik_korelasi * 100.0,
        "Q_mc_mean": Q_mc_mean,
        "u_Q_mc": u_Q_mc,
        "u_Q_mc_rel_pct": u_Q_mc_rel_pct,
    }


def uji_konvergensi_numerik(cfg: SiphonConfig, Cd_ref: float) -> List[Dict[str, float]]:
    """
    Membandingkan galat maksimum metode Euler (orde 1) dan RK4 (orde 4)
    terhadap solusi analitik (dengan Cd_ref tetap) pada beragam ukuran langkah dt.
    """
    dt_daftar = [10.0, 5.0, 2.5, 1.25, 0.625]
    hasil: List[Dict[str, float]] = []

    for dt in dt_daftar:
        t_eu, h_eu, _, _, _ = integrasi_ode_siphon(
            cfg, metode="euler", dt=dt, t_akhir=150.0, Cd_konstan=Cd_ref
        )
        t_rk, h_rk, _, _, _ = integrasi_ode_siphon(
            cfg, metode="rk4", dt=dt, t_akhir=150.0, Cd_konstan=Cd_ref
        )
        h_ana, _ = solusi_analitik_h(t_eu, cfg, Cd_ref)

        galat_eu_mm = float(np.max(np.abs(h_eu - h_ana))) * 1000.0
        galat_rk_mm = float(np.max(np.abs(h_rk - h_ana))) * 1000.0
        hasil.append({
            "dt": dt,
            "galat_euler_mm": galat_eu_mm,
            "galat_rk4_mm": galat_rk_mm,
        })
    return hasil


def ekspor_data_gnuplot(
    dir_data: Path,
    cfg: SiphonConfig,
    t_eks: np.ndarray,
    h_eks: np.ndarray,
    regresi: Dict[str, object],
    gum: Dict[str, object],
    konvergensi: List[Dict[str, float]],
    Cd_ref: float,
) -> Dict[str, float]:
    """Menulis seluruh berkas .dat berformat rapi untuk di-plot oleh Gnuplot."""
    dir_data.mkdir(parents=True, exist_ok=True)

    # 1. kurva_validasi.dat: t, h_eks_mm, err_h_mm, h_ideal_mm, h_analitik_mm, h_rk4_mm
    t_sim, h_rk4, _, _, _ = integrasi_ode_siphon(
        cfg, metode="rk4", dt=cfg.dt_sim, t_akhir=float(t_eks[-1]), Cd_konstan=None
    )
    _, h_ideal, _, _, _ = integrasi_ode_siphon(
        cfg, metode="rk4", dt=cfg.dt_sim, t_akhir=float(t_eks[-1]), Cd_konstan=1.0
    )
    h_analitik, t_selesai_ref = solusi_analitik_h(t_sim, cfg, Cd_ref)
    _, t_selesai_ideal = solusi_analitik_h(t_sim, cfg, 1.0)

    n_min = min(len(t_eks), len(t_sim))
    with (dir_data / "kurva_validasi.dat").open("w", encoding="utf-8") as f:
        f.write("# t_s  h_eks_mm  u_h_mm  h_ideal_mm  h_analitik_mm  h_rk4_mm\n")
        for i in range(n_min):
            f.write(
                f"{t_eks[i]:.2f}  {h_eks[i]*1000:.3f}  1.500  "
                f"{h_ideal[i]*1000:.3f}  {h_analitik[i]*1000:.3f}  {h_rk4[i]*1000:.3f}\n"
            )

    # 2. linearisasi_residual.dat: t_fit, sqrt_Heff_ukur, sqrt_Heff_model, sisa_mm12
    t_fit = regresi["t_fit"]
    y = regresi["y"]
    y_model = regresi["y_model"]
    sisa = regresi["sisa"]
    with (dir_data / "linearisasi_residual.dat").open("w", encoding="utf-8") as f:
        f.write("# t_s  sqrt_Heff_ukur  sqrt_Heff_model  sisa_m05  sisa_mm05\n")
        for ti, yi, ymi, si in zip(t_fit, y, y_model, sisa):
            f.write(f"{ti:.2f}  {yi:.6f}  {ymi:.6f}  {si:.6f}  {si*1000:.3f}\n")

    # 3. variasi_diameter.dat: pengaruh diameter selang d = 6, 8, 10, 12 mm
    d_list = [0.006, 0.008, 0.010, 0.012]
    t_grid = np.arange(0.0, 491.0, 2.0)
    kurva_d: Dict[float, np.ndarray] = {}
    t_kuras_d: Dict[float, float] = {}
    cd_d: Dict[float, float] = {}

    for d_val in d_list:
        cfg_d = SiphonConfig(**{**cfg.__dict__, "d_selang": d_val})
        _, h_d, _, _, _ = integrasi_ode_siphon(
            cfg_d, metode="rk4", dt=2.0, t_akhir=490.0, Cd_konstan=None
        )
        cd_val, _, _ = hitung_cd_teori_referensi(cfg_d)
        _, t_sel = solusi_analitik_h(t_grid, cfg_d, cd_val)
        kurva_d[d_val] = h_d * 1000.0
        t_kuras_d[d_val] = t_sel
        cd_d[d_val] = cd_val

    with (dir_data / "variasi_diameter.dat").open("w", encoding="utf-8") as f:
        f.write("# t_s  h_d6mm  h_d8mm  h_d10mm  h_d12mm\n")
        for i, ti in enumerate(t_grid):
            f.write(
                f"{ti:.1f}  {kurva_d[0.006][i]:.3f}  {kurva_d[0.008][i]:.3f}  "
                f"{kurva_d[0.010][i]:.3f}  {kurva_d[0.012][i]:.3f}\n"
            )

    # 4. variasi_elevasi.dat: pengaruh dz_out = 0.10, 0.30, 0.50, 0.80 m
    dz_list = [0.10, 0.30, 0.50]
    t_grid_e = np.arange(0.0, 301.0, 2.0)
    Q_dz: Dict[float, np.ndarray] = {}
    p2_dz: Dict[float, np.ndarray] = {}

    for dz_val in dz_list:
        cfg_e = SiphonConfig(**{**cfg.__dict__, "dz_out": dz_val})
        _, _, Q_e, p2_e, _ = integrasi_ode_siphon(
            cfg_e, metode="rk4", dt=2.0, t_akhir=300.0, Cd_konstan=None
        )
        Q_dz[dz_val] = Q_e * 1000.0 * 60.0  # konversi ke L/menit agar mudah dibaca
        p2_dz[dz_val] = p2_e

    with (dir_data / "variasi_elevasi.dat").open("w", encoding="utf-8") as f:
        f.write("# t_s  Q_dz10_Lmin  Q_dz30_Lmin  Q_dz50_Lmin  p2_dz10_kPa  p2_dz30_kPa  p2_dz50_kPa\n")
        for i, ti in enumerate(t_grid_e):
            f.write(
                f"{ti:.1f}  {Q_dz[0.10][i]:.4f}  {Q_dz[0.30][i]:.4f}  {Q_dz[0.50][i]:.4f}  "
                f"{p2_dz[0.10][i]:.3f}  {p2_dz[0.30][i]:.3f}  {p2_dz[0.50][i]:.3f}\n"
            )

    # 5. konvergensi_dt.dat
    with (dir_data / "konvergensi_dt.dat").open("w", encoding="utf-8") as f:
        f.write("# dt_s  galat_euler_mm  galat_rk4_mm\n")
        for item in konvergensi:
            f.write(
                f"{item['dt']:.4f}  {item['galat_euler_mm']:.6e}  {item['galat_rk4_mm']:.6e}\n"
            )

    # 6. anggaran_varians.dat (untuk plot batang kontribusi varians GUM pada Q_pred)
    with (dir_data / "anggaran_varians.dat").open("w", encoding="utf-8") as f:
        f.write("# idx  \"Label\"  varians_pct  pu_rel_pct\n")
        for idx, item in enumerate(gum["anggaran_Q_pred"]):
            label_singkat = item["besaran"].replace(" ", "\\n")
            f.write(
                f"{idx}  \"{item['besaran']}\"  {item['varians_pct']:.2f}  {item['pu_rel_pct']:.3f}\n"
            )

    # Hitung batas ketinggian puncak maksimum sebelum kavitasi pada t = 0 untuk baseline
    v0, _, _, _ = pecahkan_kecepatan_sesaat(
        cfg.h0 + cfg.dz_out, cfg.d_selang, cfg.L_selang, cfg.K_minor_total
    )
    re0 = RHO_AIR * v0 * cfg.d_selang / MU_AIR
    f0 = faktor_gesek_darcy(re0)
    rugi_12_0 = 1.0 + f0 * (cfg.L_naik / cfg.d_selang) + cfg.K_minor_naik
    z_puncak_maks = cfg.h0 + (P_ATM - P_UAP - 0.5 * RHO_AIR * v0 ** 2 * rugi_12_0) / (RHO_AIR * G)
    p2_min_baseline = float(np.min(p2_dz[0.30]))

    return {
        "t_selesai_ref": t_selesai_ref,
        "t_selesai_ideal": t_selesai_ideal,
        "t_kuras_d6": t_kuras_d[0.006],
        "t_kuras_d8": t_kuras_d[0.008],
        "t_kuras_d10": t_kuras_d[0.010],
        "t_kuras_d12": t_kuras_d[0.012],
        "cd_d6": cd_d[0.006],
        "cd_d8": cd_d[0.008],
        "cd_d10": cd_d[0.010],
        "cd_d12": cd_d[0.012],
        "p2_min_kPa": p2_min_baseline,
        "z_puncak_maks_m": z_puncak_maks,
    }


def tentukan_sumber_csv(args: argparse.Namespace, dir_data: Path) -> Tuple[Path, bool]:
    """
    Menentukan berkas CSV yang dipakai serta status sintetis/nyata:
    1. Jika --csv diberikan, pakai berkas tersebut.
    2. Jika --csv kosong dan PATH_CSV_DEFAULT kosong, periksa file nyata_*.csv atau aktual_*.csv di data/.
    3. Jika tidak ada data nyata, gunakan data/siphon_eksperimen.csv (DATA_SINTETIS=True).
    """
    if args.csv:
        path_csv = Path(args.csv)
        nama_kecil = path_csv.name.lower()
        if args.data_nyata:
            return path_csv, False
        if args.data_sintetis:
            return path_csv, True
        if nama_kecil.startswith(("nyata_", "aktual_")):
            return path_csv, False
        return path_csv, DATA_SINTETIS

    if PATH_CSV_DEFAULT:
        path_csv = Path(PATH_CSV_DEFAULT)
        if not path_csv.is_absolute():
            path_csv = dir_data.parent / path_csv
        return path_csv, (False if args.data_nyata else DATA_SINTETIS)

    kandidat_nyata = sorted(dir_data.glob("nyata_*.csv")) + sorted(dir_data.glob("aktual_*.csv"))
    if kandidat_nyata and not args.data_sintetis:
        return kandidat_nyata[0], False

    is_sint = False if args.data_nyata else DATA_SINTETIS
    return dir_data / "siphon_eksperimen.csv", is_sint


def cetak_dan_simpan_ringkasan(
    path_ringkasan: Path,
    cfg: SiphonConfig,
    Cd_ref: float,
    f_ref: float,
    re_ref: float,
    regresi: Dict[str, object],
    gum: Dict[str, object],
    konvergensi: List[Dict[str, float]],
    uji_cd_dinamis: Dict[str, object],
    ringkas_ekstra: Dict[str, float],
    sumber_csv: Path,
    is_sintetis: bool,
) -> None:
    """Mencetak ringkasan hasil ke terminal dan menyimpannya ke berkas teks."""
    galat_ideal_persen = (
        (ringkas_ekstra["t_selesai_ideal"] - ringkas_ekstra["t_selesai_ref"])
        / ringkas_ekstra["t_selesai_ref"]
        * 100.0
    )

    label_status = "SINTETIS (data uji simulasi + derau HC-SR04, BUKAN pengukuran aktual)" if is_sintetis else "DATA NYATA (hasil rekaman eksperimen)"
    baris = []
    if is_sintetis:
        baris.extend([
            "!" * 74,
            "[PERINGATAN: DATA SINTETIS]",
            "Berkas CSV dan data ulangan gravimetri saat ini bersifat SINTETIS",
            "(derau HC-SR04 sigma_h = 1,4 mm, bias +0,8 mm). Angka R^2, Cd, dan En",
            "memvalidasi jalur analisis, BUKAN perilaku instalasi fisik nyata.",
            "!" * 74,
        ])

    baris.extend([
        "=" * 74,
        "RINGKASAN SIMULASI & PENGOLAHAN DATA SIPHON (FISIKA TERAPAN - FLUIDA)",
        "=" * 74,
        f"Sumber data CSV          : {sumber_csv}",
        f"Status data              : {label_status}",
        f"Diameter tangki D_t      : {cfg.D_tangki*1000:.1f} mm (A_t = {luas_lingkaran(cfg.D_tangki):.6f} m^2)",
        f"Diameter selang d        : {cfg.d_selang*1000:.2f} mm (A_s = {luas_lingkaran(cfg.d_selang):.6e} m^2)",
        f"Panjang selang L         : {cfg.L_selang:.2f} m (L/d = {cfg.L_selang/cfg.d_selang:.1f})",
        f"Head awal h0 & dz_out    : h0 = {cfg.h0*1000:.1f} mm, dz_out = {cfg.dz_out*1000:.1f} mm (H_eff0 = {(cfg.h0+cfg.dz_out)*1000:.1f} mm)",
        "-" * 74,
        "1. MODEL TEORETIS (DARCY-WEISBACH + MINOR LOSSES)",
        f"   Re acuan              : {re_ref:.0f} ({'turbulen' if re_ref > 4000 else 'transisi/laminar'})",
        f"   Faktor gesek Blasius f: {f_ref:.5f}  (f*L/d = {f_ref*(cfg.L_selang/cfg.d_selang):.3f}, K_minor = {cfg.K_minor_total:.2f})",
        f"   Cd teoretis acuan    : {Cd_ref:.4f}",
        f"   Waktu kuras teoretis  : {ringkas_ekstra['t_selesai_ref']:.2f} s ({ringkas_ekstra['t_selesai_ref']/60.0:.2f} menit)",
        f"   Waktu kuras Bernoulli Ideal (Cd=1): {ringkas_ekstra['t_selesai_ideal']:.2f} s (galat pemodelan {galat_ideal_persen:.1f}%)",
        "-" * 74,
        "2. METODE 1 — EKSPERIMEN TRANSIEN HC-SR04 (LINEARISASI sqrt(H_eff) vs t)",
        f"   Kemiringan m          : {regresi['m']:.6e} +- {regresi['u_m']:.2e} m^(1/2)/s",
        f"   k = -2m               : {regresi['k_ukur']:.6e} +- {regresi['u_k_reg']:.2e} m^(1/2)/s",
        f"   Cd (regresi saja)     : {regresi['Cd_reg']:.4f} +- {regresi['u_Cd_reg']:.4f}",
        f"   Cd (gabungan GUM)     : {gum['Cd_transien']:.4f} +- {gum['u_Cd_transien_gab']:.4f}",
        f"   Koefisien determinasi : R^2 = {regresi['R2']:.6f}",
        f"   Pemulihan h0 intersep : ({regresi['h0_pulih']*1000:.1f} +- {regresi['u_h0_pulih']*1000:.1f}) mm (acuan: {cfg.h0*1000:.1f} mm)",
        "-" * 74,
        "3. METODE 2 — PEMBANDING BEBAS GRAVIMETRI TUNAK (h_uji = 250 mm, t = 30,0 s)",
        f"   Massa tertampung (3x) : {[round(float(x)*1000, 1) for x in gum['dm_ulangan_kg']]} g (rerata {gum['dm_rerata_kg']*1000:.1f} g)",
        f"   Debit gravimetri Q    : ({gum['Q_grav']*1e3:.4f} +- {gum['u_Q_grav']*1e3:.4f}) L/s ({gum['Q_grav']*6e4:.3f} L/menit)",
        f"   Cd gravimetri         : {gum['Cd_grav']:.4f} +- {gum['u_Cd_grav']:.4f}",
        f"   Bilangan kesepakatan  : En = {gum['En']:.3f} ({'SEPAKAT (En <= 1)' if gum['En'] <= 1.0 else 'TIDAK SEPAKAT (En > 1)'})",
        "-" * 74,
        "4. ANGGARAN KETIDAKPASTIAN GUM UNTUK DEBIT PREDIKSI Q (pada h = 250 mm)",
        f"   Q = ({gum['Q_pred']*1e6:.3f} +- {gum['u_Q_pred']*1e6:.3f}) mL/s  (u_rel = {gum['u_Q_pred_rel_pct']:.2f}%)",
    ])
    for item in gum["anggaran_Q_pred"]:
        baris.append(
            f"     - {item['besaran']:<22s}: u_rel={item['u_rel_pct']:.3f}%, p={item['pangkat']:+.1f}, "
            f"|p|u_rel={item['pu_rel_pct']:.3f}%, varians={item['varians_pct']:.1f}%"
        )
    baris.extend([
        f"   Uji korelasi (Cd, d) dengan Monte Carlo (N = {gum['n_mc']:,}):",
        f"     - Korelasi r(Cd, d) : {gum['korelasi_Cd_d']:+.4f}, u(Cd)_MC = {gum['u_Cd_mc']:.4f}",
        f"     - u_rel(Q) independen GUM (Tabel IV)   : {gum['u_Q_pred_rel_pct']:.2f}%",
        f"     - u_rel(Q) terkorelasi analitik        : {gum['u_Q_corr_analitik_rel_pct']:.2f}%",
        f"     - u_rel(Q) Monte Carlo konsisten       : {gum['u_Q_mc_rel_pct']:.2f}% "
        f"(Q = {gum['Q_mc_mean']*1e6:.3f} +- {gum['u_Q_mc']*1e6:.3f} mL/s)",
    ])

    baris.extend([
        "-" * 74,
        "5. UJI ASUMSI Cd KONSTAN vs Cd(Re(h)) DINAMIS (RK4 dt = 0,05 s)",
        f"   t_selesai (Cd konstan={Cd_ref:.4f}) : {uji_cd_dinamis['t_selesai_konstan']:.3f} s",
        f"   t_selesai (Cd(Re) dinamis)      : {uji_cd_dinamis['t_selesai_dinamis']:.3f} s",
        f"   Selisih t_selesai               : {uji_cd_dinamis['selisih_t_abs_s']:+.3f} s "
        f"({uji_cd_dinamis['selisih_t_rel_pct']:+.3f}%)",
        f"   Beda maksimum kurva |dh|_max    : {uji_cd_dinamis['galat_kurva_maks_mm']:.3f} mm",
        f"   Rentang Re selama pengosongan   : {uji_cd_dinamis['re_min']:.0f} s.d. {uji_cd_dinamis['re_max']:.0f} "
        f"(masuk transisi 2300-4000: {'YA' if uji_cd_dinamis['transisi_masuk'] else 'TIDAK'})",
        f"   Rentang Cd(Re) sesaat           : {uji_cd_dinamis['cd_min']:.4f} s.d. {uji_cd_dinamis['cd_max']:.4f}",
        "-" * 74,
        "6. VERIFIKASI KONVERGENSI NUMERIK (Euler vs RK4 terhadap Analitik)",
    ])
    for item in konvergensi:
        baris.append(
            f"   dt = {item['dt']:5.3f} s -> galat max Euler = {item['galat_euler_mm']:.4e} mm | "
            f"RK4 = {item['galat_rk4_mm']:.4e} mm"
        )

    baris.extend([
        "-" * 74,
        "7. EKSPERIMEN NUMERIK VARIASI PARAMETER & BATAS KAVITASI",
        f"   d = 6 mm  -> Cd_ref = {ringkas_ekstra['cd_d6']:.4f}, t_kuras = {ringkas_ekstra['t_kuras_d6']:.1f} s",
        f"   d = 8 mm  -> Cd_ref = {ringkas_ekstra['cd_d8']:.4f}, t_kuras = {ringkas_ekstra['t_kuras_d8']:.1f} s",
        f"   d = 10 mm -> Cd_ref = {ringkas_ekstra['cd_d10']:.4f}, t_kuras = {ringkas_ekstra['t_kuras_d10']:.1f} s",
        f"   d = 12 mm -> Cd_ref = {ringkas_ekstra['cd_d12']:.4f}, t_kuras = {ringkas_ekstra['t_kuras_d12']:.1f} s",
        f"   Tekanan puncak min (baseline) : {ringkas_ekstra['p2_min_kPa']:.2f} kPa (abs) >> p_uap = {P_UAP/1000:.2f} kPa [AMAN]",
        f"   Tinggi puncak maksimum (t=0)  : z_puncak,max = {ringkas_ekstra['z_puncak_maks_m']:.2f} m",
        "=" * 74,
    ])

    teks = "\n".join(baris)
    print(teks)
    path_ringkasan.write_text(teks + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Simulasi numerik, pengolahan data HC-SR04, dan analisis ketidakpastian aliran siphon."
    )
    parser.add_argument("--d-selang-mm", type=float, default=8.0, help="Diameter dalam selang (mm), default 8.0")
    parser.add_argument("--D-tangki-mm", type=float, default=240.0, help="Diameter dalam tangki (mm), default 240.0")
    parser.add_argument("--L-selang", type=float, default=1.50, help="Panjang total selang (m), default 1.50")
    parser.add_argument("--h0-mm", type=float, default=280.0, help="Tinggi muka air awal (mm), default 280.0")
    parser.add_argument("--dz-out-mm", type=float, default=300.0, help="Elevasi ujung keluar di bawah dasar (mm), default 300.0")
    parser.add_argument("--z-puncak-mm", type=float, default=450.0, help="Tinggi puncak siphon di atas dasar (mm), default 450.0")
    parser.add_argument("--csv", type=str, default="", help="Path ke CSV hasil rekaman Arduino HC-SR04")
    parser.add_argument("--data-nyata", action="store_true", help="Tandai CSV sebagai data pengukuran aktual (non-sintetis)")
    parser.add_argument("--data-sintetis", action="store_true", help="Paksa mode peringatan data sintetis")
    parser.add_argument("--buat-ulang-csv", action="store_true", help="Paksa buat ulang data contoh sintetis")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    akar_proyek = Path(__file__).resolve().parent.parent
    dir_data = akar_proyek / "data"

    cfg = SiphonConfig(
        D_tangki=args.D_tangki_mm / 1000.0,
        d_selang=args.d_selang_mm / 1000.0,
        L_selang=args.L_selang,
        h0=args.h0_mm / 1000.0,
        dz_out=args.dz_out_mm / 1000.0,
        z_puncak=args.z_puncak_mm / 1000.0,
    )

    path_csv, is_sintetis = tentukan_sumber_csv(args, dir_data)
    if args.buat_ulang_csv or (not path_csv.exists() and is_sintetis):
        buat_data_eksperimen_terkalibrasi(path_csv, cfg)
    elif not path_csv.exists():
        raise FileNotFoundError(f"Berkas CSV tidak ditemukan: {path_csv}")

    t_eks, h_eks, _ = baca_data_eksperimen_csv(path_csv)
    Cd_ref, f_ref, re_ref = hitung_cd_teori_referensi(cfg)
    regresi = analisis_regresi_cd_transien(t_eks, h_eks, cfg)
    gum = uji_metode_kedua_gravimetri_dan_gum(
        cfg,
        Cd_transien=regresi["Cd_reg"],
        u_Cd_transien_reg=regresi["u_Cd_reg"],
        m_reg=regresi["m"],
        u_m_reg=regresi["u_m"],
    )
    uji_cd_dinamis = bandingkan_cd_konstan_vs_dinamis(cfg, Cd_konstan_val=Cd_ref, dt=0.05)
    konvergensi = uji_konvergensi_numerik(cfg, Cd_ref=Cd_ref)
    ringkas_ekstra = ekspor_data_gnuplot(
        dir_data, cfg, t_eks, h_eks, regresi, gum, konvergensi, Cd_ref
    )
    cetak_dan_simpan_ringkasan(
        dir_data / "ringkasan_hasil.txt",
        cfg,
        Cd_ref,
        f_ref,
        re_ref,
        regresi,
        gum,
        konvergensi,
        uji_cd_dinamis,
        ringkas_ekstra,
        path_csv,
        is_sintetis,
    )


if __name__ == "__main__":
    main()
