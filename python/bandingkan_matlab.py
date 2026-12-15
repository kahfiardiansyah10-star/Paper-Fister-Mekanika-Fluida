"""
bandingkan_matlab.py
====================
Membandingkan keluaran solver RK4 Python terhadap solver ode45 MATLAB/GNU Octave
(data/matlab_hasil.csv) untuk verifikasi numerik independen (Cd konstan = 0,3464).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from simulasi_siphon import SiphonConfig, integrasi_ode_siphon, pecahkan_kecepatan_sesaat


def baca_hasil_matlab(path_csv: Path) -> Tuple[Dict[str, float], np.ndarray, np.ndarray]:
    """Membaca metadata komentar (# kunci=nilai) dan tabel (t_s, h_m) dari matlab_hasil.csv."""
    meta: Dict[str, float] = {}
    t_list: List[float] = []
    h_list: List[float] = []

    with path_csv.open("r", encoding="utf-8") as f:
        baris_data = []
        for raw in f:
            s = raw.strip()
            if not s:
                continue
            if s.startswith("#"):
                for token in s.lstrip("#").split(","):
                    if "=" in token:
                        k, v = token.strip().split("=", 1)
                        try:
                            meta[k.strip()] = float(v.strip())
                        except ValueError:
                            pass
                continue
            baris_data.append(s)

    reader = csv.DictReader(baris_data)
    for row in reader:
        t_list.append(float(row["t_s"]))
        h_list.append(float(row["h_m"]))

    return meta, np.asarray(t_list), np.asarray(h_list)


def hitung_t_selesai_rk4_interpolasi(cfg: SiphonConfig, Cd_konstan: float, dt: float = 0.05) -> float:
    """Menghitung waktu pengosongan RK4 Python hingga h_akhir dengan interpolasi linier langkah terakhir."""
    _, h_arr, _, _, _ = integrasi_ode_siphon(
        cfg, metode="rk4", dt=dt, t_akhir=260.0, Cd_konstan=Cd_konstan
    )
    t_arr = np.arange(0.0, 260.0 + 1.0e-9, dt)
    idx = int(np.argmax(h_arr <= cfg.h_akhir + 1.0e-12))
    if idx == 0:
        return 0.0
    h0_step = h_arr[idx - 1]
    h1_step = h_arr[idx]
    if h1_step == cfg.h_akhir:
        # Hitung satu langkah RK4 murni dari h0_step agar tidak terpotong oleh max(..., h_akhir)
        from simulasi_siphon import G, luas_lingkaran
        k_konst = (Cd_konstan * luas_lingkaran(cfg.d_selang) / luas_lingkaran(cfg.D_tangki)) * math.sqrt(2.0 * G)
        rhs = lambda hv: -k_konst * math.sqrt(max(hv + cfg.dz_out, 0.0))
        k1 = rhs(h0_step)
        k2 = rhs(h0_step + 0.5 * dt * k1)
        k3 = rhs(h0_step + 0.5 * dt * k2)
        k4 = rhs(h0_step + dt * k3)
        h_raw = h0_step + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        frac = (h0_step - cfg.h_akhir) / (h0_step - h_raw)
        return float(t_arr[idx - 1] + frac * dt)
    return float(t_arr[idx])


def main() -> None:
    akar = Path(__file__).resolve().parent.parent
    path_matlab = akar / "data" / "matlab_hasil.csv"
    if not path_matlab.exists():
        raise FileNotFoundError(
            f"Berkas {path_matlab} belum ada. Jalankan dulu: matlab -batch \"run('matlab/validasi_siphon.m')\""
        )

    meta, t_mat, h_mat = baca_hasil_matlab(path_matlab)
    cfg = SiphonConfig()
    Cd_konst = meta.get("Cd_ode45", 0.3464)

    # Samakan titik waktu pada grid 2.0 s sebelum h_akhir (exclude baris event bila bukan kelipatan 2 s)
    mask_grid = (t_mat <= meta["t_selesai_s"] - 1e-6) & (np.abs(t_mat - np.round(t_mat / 2.0) * 2.0) < 1e-6)
    t_grid_mat = t_mat[mask_grid]
    h_grid_mat = h_mat[mask_grid]

    t_py, h_py, _, _, _ = integrasi_ode_siphon(
        cfg, metode="rk4", dt=2.0, t_akhir=float(t_grid_mat[-1]), Cd_konstan=Cd_konst
    )
    assert np.allclose(t_py, t_grid_mat, atol=1e-9)

    galat_h_mm = np.abs(h_py - h_grid_mat) * 1000.0
    galat_maks_mm = float(np.max(galat_h_mm))
    galat_rms_mm = float(np.sqrt(np.mean(galat_h_mm ** 2)))

    t_selesai_py_halus = hitung_t_selesai_rk4_interpolasi(cfg, Cd_konst, dt=0.05)
    t_selesai_mat = meta["t_selesai_s"]
    selisih_t_s = t_selesai_py_halus - t_selesai_mat

    # Bandingkan juga Cd_teori dari fzero MATLAB vs iterasi Python
    from simulasi_siphon import hitung_cd_teori_referensi
    Cd_py_teori, _, _ = hitung_cd_teori_referensi(cfg)
    Cd_mat_fzero = meta.get("Cd_teori_fzero", float("nan"))

    print("=== PERBANDINGAN NUMERIK PYTHON RK4 vs MATLAB ode45 ===")
    print(f"Cd_teori (fzero MATLAB vs titik-tetap Python) : {Cd_mat_fzero:.8f} vs {Cd_py_teori:.8f} (|dCd| = {abs(Cd_mat_fzero - Cd_py_teori):.2e})")
    print(f"Galat maksimum kurva h(t) (grid dt=2,0 s)     : {galat_maks_mm:.4e} mm (RMS = {galat_rms_mm:.4e} mm)")
    print(f"Waktu selesai t_selesai (MATLAB ode45)        : {t_selesai_mat:.6f} s")
    print(f"Waktu selesai t_selesai (Python RK4 dt=0,05)  : {t_selesai_py_halus:.6f} s")
    print(f"Selisih |dt_selesai|                          : {abs(selisih_t_s):.4e} s ({abs(selisih_t_s)/t_selesai_mat*100:.4e}%)")


if __name__ == "__main__":
    main()
