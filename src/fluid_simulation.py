"""
Simulasi Rantai Pengukuran Berbasis Sensor Beda Tekanan pada Stasiun Tangki Proses Industri:
Kalibrasi Level Hidrostatik, Meter Aliran Venturi (ISO 5167), Batas Kavitasi,
dan Uji Silang Pengosongan Tangki (RK4 vs Euler).

Modul Fisika Terapan Part 2 (Mekanika Fluida) - Departemen Teknik Instrumentasi, ITS
Hanya menggunakan numpy, matplotlib, dan pustaka standar Python.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
if "--show" not in sys.argv:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
import numpy as np


# ==============================================================================
# Tetapan Fisis Baku Modul Part 2
# ==============================================================================
G = 9.81          # m/s^2
P_ATM = 101325.0  # Pa
RHO_AIR = 998.0   # kg/m^3 (air pada 20 deg C)
MU_AIR = 1.002e-3 # Pa.s (air pada 20 deg C)
P_VAP_20 = 2340.0 # Pa (tekanan uap jenuh air 20 deg C)
P_VAP_60 = 19940.0 # Pa (tekanan uap jenuh air 60 deg C)
RHO_60 = 983.2    # kg/m^3 (air pada 60 deg C)


# ==============================================================================
# Kamus Teks Dwibahasa (Indonesia & English) untuk Grafik
# ==============================================================================
TEXTS = {
    "id": {
        "fig1a_title": "(a) Skema Stasiun Tangki Proses & Rantai Pengukuran MPX5010DP",
        "fig1a_venturi": "Venturi ISO 5167\n$D=40$ mm, $d=20$ mm\n($\\beta=0{,}50$)",
        "fig1a_tank": "Tangki Silinder\n$D_t = 0{,}400$ m\n$H_{\\max} = 0{,}800$ m",
        "fig1a_window": "Jendela Inspeksi\n$b=0{,}15$ m\n$h \\in [0{,}4;\\,0{,}7]$ m",
        "fig1a_orifice": "Orifis Kuras\n$d_0 = 12{,}0$ mm",
        "fig1a_sensor": "Sensor Beda Tekanan\nMPX5010DP (0-10 kPa)\n+ ADC 10-bit Arduino",
        "fig1a_pump": "Pompa\nSuplai",
        "fig1b_title": "(b) Kalibrasi Hidrostatik: Koreksi Nol & Galat Model Lapisan",
        "fig1b_xlabel": "Tinggi Kolom Air Sebenarnya, $h$ (m)",
        "fig1b_ylabel": "Tekanan Terukur, $p_{\\mathrm{gauge}}$ (kPa)",
        "fig1b_corr": "Terkoreksi Nol (Naik & Turun)",
        "fig1b_nozero": "Tanpa Zeroing (+185 Pa Offset)",
        "fig1b_fit": "Regresi Linear ($\\rho_{\\mathrm{reg}}$)",
        "fig1b_layer": "Galat Model: Lapisan Minyak 0,20 m",
        "fig2a_title": "(a) Karakteristik Meter Aliran: Venturi vs Pelat Orifis ($\\beta = 0{,}50$)",
        "fig2a_xlabel": "Beda Tekanan Terbaca, $\\Delta p$ (kPa)",
        "fig2a_ylabel": "Debit Aliran, $Q$ (L/s)",
        "fig2a_v_meas": "Venturi Terukur (MPX5010DP)",
        "fig2a_v_th": "Venturi Teori ISO 5167 ($C_d=0{,}978$)",
        "fig2a_orif": "Pelat Orifis ($C_d=0{,}610$)",
        "fig2b_title": "(b) Regresi Kalibrasi $Q_{\\mathrm{acuan}}$ terhadap $\\sqrt{2\\Delta p / \\rho}$",
        "fig2b_xlabel": "Kecepatan Ideal Tanpa $E$, $\\sqrt{2\\Delta p / \\rho}$ (m/s)",
        "fig2b_ylabel": "Debit Acuan Gravimetri, $Q_{\\mathrm{acuan}}$ (L/s)",
        "fig2b_inset_title": "Galat jika $E$ diabaikan",
        "fig2b_inset_x": "$\\beta = d/D$",
        "fig2b_inset_y": "Galat (%)",
        "fig3a_title": "(a) Peta Batas Aman Kavitasi Leher Venturi ($p_{\\mathrm{leher,abs}} > p_{\\mathrm{uap}}$)",
        "fig3a_xlabel": "Tekanan Mutlak Hulu Venturi, $p_{1,\\mathrm{abs}}$ (kPa)",
        "fig3a_ylabel": "Debit Maksimum Aman, $Q_{\\max}$ (L/s)",
        "fig3a_t20": "Air $20^\\circ$C ($p_{\\mathrm{uap}} = 2{,}34$ kPa)",
        "fig3a_t60": "Air $60^\\circ$C ($p_{\\mathrm{uap}} = 19{,}94$ kPa)",
        "fig3a_op": "Debit Kerja ($Q_{\\mathrm{op}} = 0{,}95$ L/s)",
        "fig3a_suction": "Sisi Isap\n(35 kPa)",
        "fig3a_atm": "Atmosfer\n(101,3 kPa)",
        "fig3a_disch": "Sisi Tekan\n(180 kPa)",
        "fig3b_title": "(b) Rugi Tekanan Permanen & Biaya Listrik Pompa Tahunan",
        "fig3b_xlabel": "Debit Aliran Operasi, $Q$ (L/s)",
        "fig3b_ylabel1": "Rugi Tekanan Permanen, $\\Delta p_{\\mathrm{perm}}$ (kPa)",
        "fig3b_ylabel2": "Biaya Listrik Hilang (Juta Rp/tahun)",
        "fig3b_orif": "Pelat Orifis (rugi 73,2%)",
        "fig3b_vent": "Meter Venturi (rugi 10,0%)",
        "fig4a_title": "(a) Pengosongan Tangki: Analitik, RK4, Euler, & Sensor Virtual",
        "fig4a_xlabel": "Waktu, $t$ (s)",
        "fig4a_ylabel": "Tinggi Air Tangki, $h$ (m)",
        "fig4a_ana": "Analitik Torricelli",
        "fig4a_rk4": "RK4 ($\\Delta t = 5$ s)",
        "fig4a_eul": "Euler ($\\Delta t = 5$ s)",
        "fig4a_meas": "Sensor MPX5010DP",
        "fig4a_inset_title": "Konvergensi Galat",
        "fig4a_inset_x": "$\\Delta t$ (s)",
        "fig4a_inset_y": "Galat Maks (m)",
        "fig4b_title": "(b) Linearisasi $\\sqrt{h}$ vs $t$ & Sisa Regresi ($C_{d,0}$ Transien)",
        "fig4b_xlabel": "Waktu, $t$ (s)",
        "fig4b_ylabel": "$\\sqrt{h}$ ($\\mathrm{m^{1/2}}$)",
        "fig4b_res_y": "Sisa (mm$^{1/2}$)",
        "fig5a_title": "(a) Anggaran Ketidakpastian GUM ($\\Delta p = 4{,}50$ kPa)",
        "fig5a_xlabel": "Kontribusi Varians (%)",
        "fig5a_vars": [
            "Diameter pipa ($D$)",
            "Rapat massa ($\\rho$)",
            "Beda tekanan ($\\Delta p$)",
            "Diameter leher ($d$, $p_d=2{,}13$)",
            "Koefisien debit ($C_d$)",
        ],
        "fig5b_title": "(b) Validasi Monte Carlo ($N = 10\\,000$) vs GUM",
        "fig5b_xlabel": "Debit Terukur, $Q$ (L/s)",
        "fig5b_ylabel": "Kerapatan Probabilitas",
        "mc_hist": "Histogram Monte Carlo",
        "gum_pdf": "Distribusi Normal GUM",
        "nom_line": "Nilai Nominal ($Q_{\\mathrm{nom}}$)",
    },
    "en": {
        "fig1a_title": "(a) Industrial Tank Station Schematic & MPX5010DP Chain",
        "fig1a_venturi": "ISO 5167 Venturi\n$D=40$ mm, $d=20$ mm\n($\\beta=0.50$)",
        "fig1a_tank": "Cylindrical Tank\n$D_t = 0.400$ m\n$H_{\\max} = 0.800$ m",
        "fig1a_window": "Sight Window\n$b=0.15$ m\n$h \\in [0.4,\\,0.7]$ m",
        "fig1a_orifice": "Drain Orifice\n$d_0 = 12.0$ mm",
        "fig1a_sensor": "Differential Pressure\nMPX5010DP (0-10 kPa)\n+ 10-bit Arduino ADC",
        "fig1a_pump": "Supply\nPump",
        "fig1b_title": "(b) Hydrostatic Calibration: Zeroing & Two-Layer Model Error",
        "fig1b_xlabel": "True Water Column Height, $h$ (m)",
        "fig1b_ylabel": "Measured Pressure, $p_{\\mathrm{gauge}}$ (kPa)",
        "fig1b_corr": "Zero-Corrected (Up & Down)",
        "fig1b_nozero": "Without Zeroing (+185 Pa Offset)",
        "fig1b_fit": "Linear Fit ($\\rho_{\\mathrm{reg}}$)",
        "fig1b_layer": "Model Error: 0.20 m Oil Layer",
        "fig2a_title": "(a) Flowmeter Characteristic: Venturi vs Orifice Plate ($\\beta = 0.50$)",
        "fig2a_xlabel": "Measured Differential Pressure, $\\Delta p$ (kPa)",
        "fig2a_ylabel": "Volumetric Flow Rate, $Q$ (L/s)",
        "fig2a_v_meas": "Measured Venturi (MPX5010DP)",
        "fig2a_v_th": "ISO 5167 Venturi Theory ($C_d=0.978$)",
        "fig2a_orif": "Orifice Plate ($C_d=0.610$)",
        "fig2b_title": "(b) Calibration Regression of $Q_{\\mathrm{ref}}$ vs $\\sqrt{2\\Delta p / \\rho}$",
        "fig2b_xlabel": "Ideal Velocity Without $E$, $\\sqrt{2\\Delta p / \\rho}$ (m/s)",
        "fig2b_ylabel": "Gravimetric Reference Flow, $Q_{\\mathrm{ref}}$ (L/s)",
        "fig2b_inset_title": "Error if $E$ omitted",
        "fig2b_inset_x": "$\\beta = d/D$",
        "fig2b_inset_y": "Error (%)",
        "fig3a_title": "(a) Venturi Throat Cavitation Safety Map ($p_{\\mathrm{throat,abs}} > p_{\\mathrm{vap}}$)",
        "fig3a_xlabel": "Upstream Absolute Pressure, $p_{1,\\mathrm{abs}}$ (kPa)",
        "fig3a_ylabel": "Max Safe Flow Rate, $Q_{\\max}$ (L/s)",
        "fig3a_t20": "Water $20^\\circ$C ($p_{\\mathrm{vap}} = 2.34$ kPa)",
        "fig3a_t60": "Water $60^\\circ$C ($p_{\\mathrm{vap}} = 19.94$ kPa)",
        "fig3a_op": "Operating Flow ($Q_{\\mathrm{op}} = 0.95$ L/s)",
        "fig3a_suction": "Suction\n(35 kPa)",
        "fig3a_atm": "Atmospheric\n(101.3 kPa)",
        "fig3a_disch": "Discharge\n(180 kPa)",
        "fig3b_title": "(b) Permanent Pressure Loss & Annual Pumping Cost",
        "fig3b_xlabel": "Operating Flow Rate, $Q$ (L/s)",
        "fig3b_ylabel1": "Permanent Pressure Loss, $\\Delta p_{\\mathrm{perm}}$ (kPa)",
        "fig3b_ylabel2": "Annual Energy Cost (M IDR/yr)",
        "fig3b_orif": "Orifice Plate (73.2% loss)",
        "fig3b_vent": "Venturi Meter (10.0% loss)",
        "fig4a_title": "(a) Tank Draining: Analytical, RK4, Euler, & Virtual Sensor",
        "fig4a_xlabel": "Time, $t$ (s)",
        "fig4a_ylabel": "Tank Water Level, $h$ (m)",
        "fig4a_ana": "Analytical Torricelli",
        "fig4a_rk4": "RK4 ($\\Delta t = 5$ s)",
        "fig4a_eul": "Euler ($\\Delta t = 5$ s)",
        "fig4a_meas": "MPX5010DP Sensor",
        "fig4a_inset_title": "Error Convergence",
        "fig4a_inset_x": "$\\Delta t$ (s)",
        "fig4a_inset_y": "Max Error (m)",
        "fig4b_title": "(b) Linearization $\\sqrt{h}$ vs $t$ & Regression Residuals",
        "fig4b_xlabel": "Time, $t$ (s)",
        "fig4b_ylabel": "$\\sqrt{h}$ ($\\mathrm{m^{1/2}}$)",
        "fig4b_res_y": "Residual (mm$^{1/2}$)",
        "fig5a_title": "(a) GUM Uncertainty Budget ($\\Delta p = 4.50$ kPa)",
        "fig5a_xlabel": "Variance Contribution (%)",
        "fig5a_vars": [
            "Pipe diameter ($D$)",
            "Fluid density ($\\rho$)",
            "Differential pressure ($\\Delta p$)",
            "Throat diameter ($d$, $p_d=2.13$)",
            "Discharge coeff. ($C_d$)",
        ],
        "fig5b_title": "(b) Monte Carlo ($N = 10\\,000$) vs GUM PDF",
        "fig5b_xlabel": "Measured Flow Rate, $Q$ (L/s)",
        "fig5b_ylabel": "Probability Density",
        "mc_hist": "Monte Carlo Histogram",
        "gum_pdf": "GUM Normal Distribution",
        "nom_line": "Nominal Value ($Q_{\\mathrm{nom}}$)",
    },
}


# ==============================================================================
# Utilitas Numerik & Model Sensor Virtual MPX5010DP
# ==============================================================================
def simpson_integral(f, a, b, n=2000):
    """Integrasi numerik kaidah Simpson komposit pada selang [a, b]."""
    if n % 2 != 0:
        n += 1
    x = np.linspace(a, b, n + 1)
    y = np.asarray([f(xi) for xi in x], dtype=float)
    h = (b - a) / n
    return float(h / 3.0 * (y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2])))


def compute_En(val1, u1, val2, u2):
    """Bilangan kesepakatan metrologis En sesuai ISO/IEC 17043 & JCGM 100."""
    return float(abs(val1 - val2) / np.sqrt(u1**2 + u2**2))


class VirtualMPX5010DP:
    """
    Model sensor beda tekanan piezoresistif MEMS MPX5010DP + ADC 10-bit Arduino.
    Rentang: 0..10 kPa -> 0.2..4.7 V (sensitivitas 0.45 V/kPa = 4.5e-4 V/Pa).
    """

    def __init__(self, rng):
        self.rng = rng
        self.v_zero = 0.20          # V
        self.sens_v_pa = 0.00045    # V/Pa
        self.v_ref = 5.0            # V
        self.adc_max = 1023         # 10-bit (0..1023)
        self.p_offset = 185.0       # Pa (offset nol nyata tanpa kalibrasi nol)
        self.hyst_pa = 12.0         # Pa (histeresis naik/turun +/-0.12% span)
        self.sigma_sample = 28.0    # Pa (derau elektronik per cuplikan)
        self.n_avg = 200            # jumlah cuplikan dirata-ratakan per titik
        self.dp_lsb = (self.v_ref / self.adc_max) / self.sens_v_pa
        self.p_zero_cal = self.read_raw(0.0, direction=0)

    def read_raw(self, p_true, direction=0):
        """
        Membaca tekanan mentah (sebelum pengurangan p_zero_cal) dalam Pa.
        direction: +1 (naik), -1 (turun), 0 (netral).
        """
        hyst = -self.hyst_pa * direction  # saat naik bacaan sedikit tertinggal, saat turun berlebih
        p_samples = p_true + self.p_offset + hyst + self.rng.normal(0.0, self.sigma_sample, size=self.n_avg)
        v_samples = self.v_zero + self.sens_v_pa * p_samples
        v_clipped = np.clip(v_samples, 0.0, self.v_ref)
        adc_counts = np.round(v_clipped / self.v_ref * self.adc_max)
        v_quant = adc_counts / self.adc_max * self.v_ref
        p_quant = (v_quant - self.v_zero) / self.sens_v_pa
        return float(np.mean(p_quant))

    def read_corrected(self, p_true, direction=0):
        """Membaca tekanan terkoreksi titik nol (Pa)."""
        return self.read_raw(p_true, direction=direction) - self.p_zero_cal


# ==============================================================================
# 1. Modul Hidrostatika, Galat Model, Jendela Inspeksi, & Uji Silang Rho
# ==============================================================================
def run_hydrostatics_module(sensor, rng, data_dir):
    D_t = 0.400         # m (diameter tangki silinder)
    A_t = 0.25 * np.pi * D_t**2
    H_max = 0.800       # m (tinggi kerja maksimum)
    p_max_true = RHO_AIR * G * H_max
    span_sensor = 10000.0
    span_util_pct = p_max_true / span_sensor * 100.0

    # --- 1A. Fluida bergradien konsentrasi rho(z) = rho0 * (1 + a_grad * z) ---
    a_grad_nom = 0.05  # m^-1
    p_grad_ana = RHO_AIR * G * (H_max + 0.5 * a_grad_nom * H_max**2)
    p_grad_simp = G * simpson_integral(lambda z: RHO_AIR * (1.0 + a_grad_nom * z), 0.0, H_max, n=2000)
    p_const_model = RHO_AIR * G * H_max
    grad_num_err_pct = abs(p_grad_simp - p_grad_ana) / p_grad_ana * 100.0
    grad_model_err_pct = (p_const_model - p_grad_ana) / p_grad_ana * 100.0

    # Sapuan a_grad untuk mencari ambang galat pemodelan 1%
    a_grid = np.linspace(0.0, 0.10, 101)
    err_grid = []
    for ag in a_grid:
        pa = RHO_AIR * G * (H_max + 0.5 * ag * H_max**2)
        err_grid.append(abs(p_const_model - pa) / pa * 100.0)
    # Analitik ambang 1%: (0.5 * a * H) / (1 + 0.5 * a * H) = 0.01 -> 0.5 * a * H = 1/99
    a_thresh_1pct = (1.0 / 99.0) / (0.5 * H_max)

    # --- 1B. Kasus industri galat model tanpa kerusakan sensor ---
    # Kasus 1: Lapisan minyak (rho = 870 kg/m^3, h1 = 0.20 m) di atas air (h2 = 0.60 m)
    rho_oil = 870.0
    h_oil = 0.200
    h_water = 0.600
    p_interface = rho_oil * G * h_oil
    p_base_layered = p_interface + RHO_AIR * G * h_water
    h_disp_layered = p_base_layered / (RHO_AIR * G)
    err_layered_mm = (h_disp_layered - (h_oil + h_water)) * 1000.0
    err_layered_pct = (h_disp_layered - (h_oil + h_water)) / (h_oil + h_water) * 100.0

    # Kasus 2: Pergeseran suhu air 20 degC (998 kg/m^3) -> 35 degC (994 kg/m^3)
    rho_35 = 994.0
    p_base_35 = rho_35 * G * H_max
    h_disp_35 = p_base_35 / (RHO_AIR * G)
    err_temp_mm = (h_disp_35 - H_max) * 1000.0
    err_temp_pct = (h_disp_35 - H_max) / H_max * 100.0

    # --- 1C. Gaya hidrostatik & pusat tekanan pada jendela inspeksi (sight glass) ---
    b_win = 0.150
    h1_win = 0.400
    h2_win = 0.700
    H_win = h2_win - h1_win
    A_win = b_win * H_win
    hc_win = 0.5 * (h1_win + h2_win)
    F_win_ana = RHO_AIR * G * hc_win * A_win
    Ic_win = b_win * (H_win**3) / 12.0
    hcp_win_ana = hc_win + Ic_win / (hc_win * A_win)
    M_bolt_hc = F_win_ana * (hcp_win_ana - hc_win)

    F_win_simp = simpson_integral(lambda h: RHO_AIR * G * h * b_win, h1_win, h2_win, n=2000)
    M_win_simp = simpson_integral(lambda h: RHO_AIR * G * (h**2) * b_win, h1_win, h2_win, n=2000)
    hcp_win_simp = M_win_simp / F_win_simp
    win_F_diff_N = abs(F_win_simp - F_win_ana)
    win_hcp_diff_m = abs(hcp_win_simp - hcp_win_ana)

    # --- 1D. Simulasi Kalibrasi Hidrostatik (3 siklus: naik, turun, naik) ---
    h_levels = np.array([0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80])
    cycles = [
        ("naik_1", +1, h_levels),
        ("turun_1", -1, h_levels[::-1]),
        ("naik_2", +1, h_levels),
    ]
    rows_csv = []
    h_all, p_corr_all, p_raw_all = [], [], []

    for cyc_name, direction, h_seq in cycles:
        for h_true in h_seq:
            # Galat pembacaan mistar / paralaks acak +/-0.6 mm
            h_meas = float(h_true + rng.normal(0.0, 0.0006))
            p_true = RHO_AIR * G * h_true
            p_raw = sensor.read_raw(p_true, direction=direction)
            p_corr = p_raw - sensor.p_zero_cal
            rows_csv.append({
                "siklus": cyc_name,
                "arah": "naik" if direction > 0 else "turun",
                "h_true_m": round(float(h_true), 4),
                "h_ukur_m": round(h_meas, 5),
                "p_true_Pa": round(p_true, 2),
                "p_raw_Pa": round(p_raw, 2),
                "p_corr_Pa": round(p_corr, 2),
            })
            h_all.append(h_meas)
            p_corr_all.append(p_corr)
            p_raw_all.append(p_raw)

    h_arr = np.asarray(h_all)
    p_corr_arr = np.asarray(p_corr_all)
    p_raw_arr = np.asarray(p_raw_all)

    # Simpan CSV kalibrasi hidrostatik
    with open(data_dir / "hydrostatics_calibration.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows_csv[0].keys()))
        writer.writeheader()
        writer.writerows(rows_csv)

    # Regresi linear terkoreksi nol
    coef, cov = np.polyfit(h_arr, p_corr_arr, 1, cov=True)
    m_reg, c_reg = float(coef[0]), float(coef[1])
    u_m_reg, u_c_reg = np.sqrt(np.diag(cov))
    u_m_reg, u_c_reg = float(u_m_reg), float(u_c_reg)
    p_pred = m_reg * h_arr + c_reg
    ss_res = float(np.sum((p_corr_arr - p_pred) ** 2))
    ss_tot = float(np.sum((p_corr_arr - np.mean(p_corr_arr)) ** 2))
    r2_corr = 1.0 - ss_res / ss_tot

    rho_reg = m_reg / G
    # Ketidakpastian tipe A (regresi) + tipe B (kalibrasi sensitivitas sensor 0.35%)
    u_rho_typeA = u_m_reg / G
    u_rho_typeB = 0.0035 * rho_reg
    u_rho_reg = float(np.sqrt(u_rho_typeA**2 + u_rho_typeB**2))

    # Regresi tanpa zeroing (jebakan R^2 tinggi meski ada bias sistematis)
    coef_nz, cov_nz = np.polyfit(h_arr, p_raw_arr, 1, cov=True)
    m_nz, c_nz = float(coef_nz[0]), float(coef_nz[1])
    u_c_nz = float(np.sqrt(cov_nz[1, 1]))
    p_pred_nz = m_nz * h_arr + c_nz
    r2_nz = 1.0 - float(np.sum((p_raw_arr - p_pred_nz) ** 2)) / float(np.sum((p_raw_arr - np.mean(p_raw_arr)) ** 2))

    # --- 1E. Pembanding Bebas Metode 2: Penimbangan Gelas Ukur 500 mL (5 ulangan) ---
    V_flask_m3 = 500.0e-6
    m_samples_kg = 0.4990 + rng.normal(0.0, 0.0005, size=5)
    rho_grav_samples = m_samples_kg / V_flask_m3
    rho_grav = float(np.mean(rho_grav_samples))
    u_rho_grav_A = float(np.std(rho_grav_samples, ddof=1) / np.sqrt(len(rho_grav_samples)))
    # Tipe B gelas ukur kelas A (+/-1.5 mL persegi panjang -> u_V/V = 0.003/sqrt(3) -> 0.173% ~ 1.7 kg/m^3;
    # kelas B / praktikum +/-3.0 mL -> u_V = 1.73 mL -> ~3.5 kg/m^3)
    u_rho_grav_B = rho_grav * (0.003 / np.sqrt(3.0))
    u_rho_grav = float(np.sqrt(u_rho_grav_A**2 + u_rho_grav_B**2))

    En_rho = compute_En(rho_reg, u_rho_reg, rho_grav, u_rho_grav)

    # Estimasi histeresis rata-rata antara data naik dan turun
    h_up_vals, p_up_vals, p_down_vals = [], [], []
    for h_val in h_levels:
        p_ups = [r["p_corr_Pa"] for r in rows_csv if abs(r["h_true_m"] - h_val) < 1e-6 and r["arah"] == "naik"]
        p_dns = [r["p_corr_Pa"] for r in rows_csv if abs(r["h_true_m"] - h_val) < 1e-6 and r["arah"] == "turun"]
        h_up_vals.append(h_val)
        p_up_vals.append(np.mean(p_ups))
        p_down_vals.append(np.mean(p_dns))
    max_hyst_pa = float(np.max(np.abs(np.asarray(p_up_vals) - np.asarray(p_down_vals))))
    max_hyst_pct_span = max_hyst_pa / span_sensor * 100.0

    return {
        "D_t_m": D_t,
        "A_t_m2": float(A_t),
        "H_max_m": H_max,
        "p_max_true_Pa": float(p_max_true),
        "span_sensor_Pa": span_sensor,
        "span_util_pct": float(span_util_pct),
        "dp_lsb_Pa": float(sensor.dp_lsb),
        "dp_lsb_mmH2O": float(sensor.dp_lsb / (RHO_AIR * G) * 1000.0),
        "p_zero_cal_Pa": float(sensor.p_zero_cal),
        "gradient_fluid": {
            "a_grad_nom": a_grad_nom,
            "p_ana_Pa": float(p_grad_ana),
            "p_simpson_Pa": float(p_grad_simp),
            "p_const_Pa": float(p_const_model),
            "num_err_pct": float(grad_num_err_pct),
            "model_err_pct": float(grad_model_err_pct),
            "a_thresh_1pct": float(a_thresh_1pct),
        },
        "model_error_cases": {
            "oil_layer_p_interface_Pa": float(p_interface),
            "oil_layer_p_base_Pa": float(p_base_layered),
            "oil_layer_h_disp_m": float(h_disp_layered),
            "oil_layer_err_mm": float(err_layered_mm),
            "oil_layer_err_pct": float(err_layered_pct),
            "temp35_rho": rho_35,
            "temp35_h_disp_m": float(h_disp_35),
            "temp35_err_mm": float(err_temp_mm),
            "temp35_err_pct": float(err_temp_pct),
        },
        "sight_window": {
            "b_m": b_win,
            "h1_m": h1_win,
            "h2_m": h2_win,
            "hc_m": hc_win,
            "A_m2": A_win,
            "Ic_m4": float(Ic_win),
            "F_ana_N": float(F_win_ana),
            "hcp_ana_m": float(hcp_win_ana),
            "M_bolt_hc_Nm": float(M_bolt_hc),
            "F_simpson_N": float(F_win_simp),
            "hcp_simpson_m": float(hcp_win_simp),
            "F_diff_N": float(win_F_diff_N),
            "hcp_diff_m": float(win_hcp_diff_m),
        },
        "calibration_regression": {
            "n_points": len(rows_csv),
            "m_Pa_m": m_reg,
            "u_m_Pa_m": u_m_reg,
            "c_Pa": c_reg,
            "u_c_Pa": u_c_reg,
            "R2": r2_corr,
            "rho_reg_kgm3": float(rho_reg),
            "u_rho_typeA_kgm3": float(u_rho_typeA),
            "u_rho_typeB_kgm3": float(u_rho_typeB),
            "u_rho_reg_kgm3": float(u_rho_reg),
            "no_zero_c_Pa": c_nz,
            "no_zero_u_c_Pa": u_c_nz,
            "no_zero_R2": r2_nz,
            "max_hyst_Pa": max_hyst_pa,
            "max_hyst_pct_span": max_hyst_pct_span,
        },
        "cross_check_rho": {
            "rho_grav_kgm3": rho_grav,
            "u_rho_grav_kgm3": u_rho_grav,
            "En": En_rho,
            "agree_En_le_1": bool(En_rho <= 1.0),
        },
        "_arrays": {
            "h_arr": h_arr,
            "p_corr_arr": p_corr_arr,
            "p_raw_arr": p_raw_arr,
            "h_levels": h_levels,
        },
    }


# ==============================================================================
# 2. Modul Meter Venturi (ISO 5167), Kontinuitas, & Efisiensi Energi vs Orifis
# ==============================================================================
def run_venturi_module(sensor, rng, data_dir):
    D = 0.040           # m (diameter pipa utama 40.0 mm)
    d = 0.020           # m (diameter leher venturi / lubang orifis 20.0 mm)
    beta = d / D        # 0.500
    A1 = 0.25 * np.pi * D**2
    A2 = 0.25 * np.pi * d**2
    E = 1.0 / np.sqrt(1.0 - beta**4)  # faktor kecepatan datang = 1.03280

    Cd_vent_true = 0.978
    Cd_orif_true = 0.610

    dp_noms = np.array([600.0, 1200.0, 2000.0, 3200.0, 4500.0, 6000.0, 7500.0, 9000.0])
    n_rep = 3
    t_collect = 30.0    # s (waktu penampungan gravimetri acuan)

    rows_csv = []
    dp_all, Qref_all = [], []
    summary_points = []

    for idx, dp_nom in enumerate(dp_noms, start=1):
        Q_nom = Cd_vent_true * A2 * E * np.sqrt(2.0 * dp_nom / RHO_AIR)
        dp_reps, Q_reps = [], []
        for rep in range(1, n_rep + 1):
            # Fluktuasi katup/pompa antar ulangan 0.45% dari dp_nom
            dp_actual = dp_nom * (1.0 + rng.normal(0.0, 0.0045))
            Q_actual = Cd_vent_true * A2 * E * np.sqrt(2.0 * dp_actual / RHO_AIR)

            # Bacaan MPX5010DP terkoreksi nol
            dp_meas = max(sensor.read_corrected(dp_actual, direction=0), 10.0)

            # Debit acuan gravimetri (ember + timbangan 5 g + stopwatch 0.12 s)
            m_true = RHO_AIR * Q_actual * t_collect
            m_meas = m_true + rng.normal(0.0, 0.005)
            t_meas = t_collect + rng.normal(0.0, 0.12)
            Q_ref = m_meas / (RHO_AIR * t_meas)

            v1 = Q_ref / A1
            v2 = Q_ref / A2
            Re_d = RHO_AIR * v2 * d / MU_AIR

            rows_csv.append({
                "titik": idx,
                "ulangan": rep,
                "dp_nom_Pa": round(float(dp_nom), 1),
                "dp_ukur_Pa": round(float(dp_meas), 2),
                "m_ukur_kg": round(float(m_meas), 4),
                "t_ukur_s": round(float(t_meas), 3),
                "Q_acuan_Ls": round(float(Q_ref * 1e3), 5),
                "v_leher_ms": round(float(v2), 4),
                "Re_leher": round(float(Re_d), 1),
            })
            dp_all.append(dp_meas)
            Qref_all.append(Q_ref)
            dp_reps.append(dp_meas)
            Q_reps.append(Q_ref)

        Q_mean = float(np.mean(Q_reps))
        summary_points.append({
            "dp_nom_Pa": float(dp_nom),
            "dp_ukur_mean_Pa": float(np.mean(dp_reps)),
            "dp_ukur_std_Pa": float(np.std(dp_reps, ddof=1)),
            "Q_acuan_mean_Ls": float(Q_mean * 1e3),
            "Q_acuan_std_Ls": float(np.std(Q_reps, ddof=1) * 1e3),
            "Q_theory_Ls": float(Q_nom * 1e3),
            "v1_ms": float(Q_mean / A1),
            "v2_ms": float(Q_mean / A2),
            "Re_d": float(RHO_AIR * (Q_mean / A2) * d / MU_AIR),
        })

    with open(data_dir / "venturi_calibration.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows_csv[0].keys()))
        writer.writeheader()
        writer.writerows(rows_csv)

    dp_arr = np.asarray(dp_all)
    Q_arr = np.asarray(Qref_all)
    x_ideal_vel = np.sqrt(2.0 * dp_arr / RHO_AIR)  # sqrt(2*dp/rho)

    coef, cov = np.polyfit(x_ideal_vel, Q_arr, 1, cov=True)
    slope, intercept = float(coef[0]), float(coef[1])
    u_slope, u_intercept = np.sqrt(np.diag(cov))
    u_slope, u_intercept = float(u_slope), float(u_intercept)

    Q_pred = slope * x_ideal_vel + intercept
    r2_vent = 1.0 - float(np.sum((Q_arr - Q_pred) ** 2)) / float(np.sum((Q_arr - np.mean(Q_arr)) ** 2))

    Cd_ukur = slope / (A2 * E)
    u_Cd_reg = u_slope / (A2 * E)
    # Gabungkan tipe A regresi dengan ketidakpastian tipe B kalibrasi geometri/sensor (0.50% relatif)
    u_Cd_typeB = 0.0050 * Cd_ukur
    u_Cd_comb = float(np.sqrt(u_Cd_reg**2 + u_Cd_typeB**2))

    # Galat melupakan faktor kecepatan datang E = 1/sqrt(1 - beta^4)
    beta_sweep = np.linspace(0.20, 0.75, 100)
    err_no_E_pct = (np.sqrt(1.0 - beta_sweep**4) - 1.0) * 100.0
    err_no_E_b05 = float((np.sqrt(1.0 - 0.50**4) - 1.0) * 100.0)
    err_no_E_b07 = float((np.sqrt(1.0 - 0.70**4) - 1.0) * 100.0)

    # Titik kerja nominal (dp_nom = 4.50 kPa) & perbandingan rugi permanen Venturi vs Orifis
    dp_op_vent = 4500.0
    Q_op = Cd_ukur * A2 * E * np.sqrt(2.0 * dp_op_vent / RHO_AIR)
    v1_op = Q_op / A1
    v2_op = Q_op / A2
    Re_op = RHO_AIR * v2_op * d / MU_AIR

    # Rugi permanen Venturi (~10% dari dp_vent) dan Orifis (1 - beta^1.9 dari dp_orif pada Q sama)
    loss_frac_vent = 0.10
    loss_frac_orif = 1.0 - beta**1.9  # 0.7321 untuk beta=0.50
    dp_op_orif = dp_op_vent * (Cd_ukur / Cd_orif_true) ** 2
    dp_perm_vent_op = loss_frac_vent * dp_op_vent
    dp_perm_orif_op = loss_frac_orif * dp_op_orif

    eta_pump = 0.65
    hours_yr = 6000.0
    tariff_idr = 1500.0  # Rp/kWh

    P_hyd_vent_op = dp_perm_vent_op * Q_op
    P_hyd_orif_op = dp_perm_orif_op * Q_op
    P_elec_vent_op = P_hyd_vent_op / eta_pump
    P_elec_orif_op = P_hyd_orif_op / eta_pump
    E_yr_vent_kWh = P_elec_vent_op * hours_yr / 1000.0
    E_yr_orif_kWh = P_elec_orif_op * hours_yr / 1000.0
    cost_yr_vent_idr = E_yr_vent_kWh * tariff_idr
    cost_yr_orif_idr = E_yr_orif_kWh * tariff_idr

    # Skala lebih besar (mis. jalur utilitas pabrik D=100 mm, d=50 mm, Q=35 m^3/h -> ilustrasi di teks atau kurva)
    # Kurva kontinu Q = 0.35..1.40 L/s
    Q_curve = np.linspace(0.35e-3, 1.40e-3, 100)
    dp_v_curve = 0.5 * RHO_AIR * (Q_curve / (Cd_ukur * A2 * E)) ** 2
    dp_o_curve = 0.5 * RHO_AIR * (Q_curve / (Cd_orif_true * A2 * E)) ** 2
    dp_perm_v_curve = loss_frac_vent * dp_v_curve
    dp_perm_o_curve = loss_frac_orif * dp_o_curve
    cost_v_curve_m = (dp_perm_v_curve * Q_curve / eta_pump) * hours_yr / 1000.0 * tariff_idr / 1e6
    cost_o_curve_m = (dp_perm_o_curve * Q_curve / eta_pump) * hours_yr / 1000.0 * tariff_idr / 1e6

    return {
        "D_m": D,
        "d_m": d,
        "beta": beta,
        "A1_m2": float(A1),
        "A2_m2": float(A2),
        "E_factor": float(E),
        "Cd_vent_true": Cd_vent_true,
        "Cd_orif_true": Cd_orif_true,
        "Cd_ukur": float(Cd_ukur),
        "u_Cd_reg": float(u_Cd_reg),
        "u_Cd_comb": float(u_Cd_comb),
        "intercept_m3s": intercept,
        "u_intercept_m3s": u_intercept,
        "intercept_pct_Qop": float(abs(intercept) / Q_op * 100.0),
        "R2": r2_vent,
        "Re_min": float(summary_points[0]["Re_d"]),
        "Re_max": float(summary_points[-1]["Re_d"]),
        "err_omit_E_beta05_pct": err_no_E_b05,
        "err_omit_E_beta07_pct": err_no_E_b07,
        "operating_point": {
            "dp_vent_Pa": dp_op_vent,
            "Q_m3s": float(Q_op),
            "Q_Ls": float(Q_op * 1e3),
            "Q_m3h": float(Q_op * 3600.0),
            "v1_ms": float(v1_op),
            "v2_ms": float(v2_op),
            "Re_d": float(Re_op),
            "dp_orif_same_Q_Pa": float(dp_op_orif),
            "loss_frac_vent": loss_frac_vent,
            "loss_frac_orif": float(loss_frac_orif),
            "dp_perm_vent_Pa": float(dp_perm_vent_op),
            "dp_perm_orif_Pa": float(dp_perm_orif_op),
            "P_hyd_vent_W": float(P_hyd_vent_op),
            "P_hyd_orif_W": float(P_hyd_orif_op),
            "P_elec_vent_W": float(P_elec_vent_op),
            "P_elec_orif_W": float(P_elec_orif_op),
            "energy_yr_vent_kWh": float(E_yr_vent_kWh),
            "energy_yr_orif_kWh": float(E_yr_orif_kWh),
            "cost_yr_vent_IDR": float(cost_yr_vent_idr),
            "cost_yr_orif_IDR": float(cost_yr_orif_idr),
            "cost_saving_IDR": float(cost_yr_orif_idr - cost_yr_vent_idr),
            "loss_ratio_orif_to_vent": float(dp_perm_orif_op / dp_perm_vent_op),
        },
        "sweep_points": summary_points,
        "_arrays": {
            "dp_arr": dp_arr,
            "Q_arr": Q_arr,
            "x_ideal_vel": x_ideal_vel,
            "beta_sweep": beta_sweep,
            "err_no_E_pct": err_no_E_pct,
            "Q_curve": Q_curve,
            "dp_perm_v_curve": dp_perm_v_curve,
            "dp_perm_o_curve": dp_perm_o_curve,
            "cost_v_curve_m": cost_v_curve_m,
            "cost_o_curve_m": cost_o_curve_m,
        },
    }


# ==============================================================================
# 3. Modul Batas Kavitasi (Tekanan Mutlak vs Kesalahan Tekanan Gauge)
# ==============================================================================
def run_cavitation_module(venturi_res):
    Cd = venturi_res["Cd_ukur"]
    A2 = venturi_res["A2_m2"]
    E = venturi_res["E_factor"]
    K = Cd * A2 * E
    Q_op = venturi_res["operating_point"]["Q_m3s"]

    p1_abs_grid = np.linspace(25.0e3, 220.0e3, 250)
    Qmax_20 = np.where(
        p1_abs_grid > P_VAP_20,
        K * np.sqrt(2.0 * (p1_abs_grid - P_VAP_20) / RHO_AIR),
        0.0,
    )
    Qmax_60 = np.where(
        p1_abs_grid > P_VAP_60,
        K * np.sqrt(2.0 * (p1_abs_grid - P_VAP_60) / RHO_60),
        0.0,
    )

    def qmax_at(p_abs, p_vap, rho):
        if p_abs <= p_vap:
            return 0.0
        return float(K * np.sqrt(2.0 * (p_abs - p_vap) / rho))

    cases = {}
    for label, p_abs in [("suction_35kPa", 35.0e3), ("atm_101kPa", P_ATM), ("discharge_180kPa", 180.0e3)]:
        q20 = qmax_at(p_abs, P_VAP_20, RHO_AIR)
        q60 = qmax_at(p_abs, P_VAP_60, RHO_60)
        cases[label] = {
            "p1_abs_kPa": p_abs / 1e3,
            "p1_gauge_kPa": (p_abs - P_ATM) / 1e3,
            "Qmax_20C_Ls": q20 * 1e3,
            "Qmax_60C_Ls": q60 * 1e3,
            "margin_20C_ratio": q20 / Q_op,
            "margin_60C_ratio": q60 / Q_op,
        }

    # Kesalahan umum: memakai tekanan gauge p_leher,gauge = 0 (pada sisi isap 35 kPa abs tidak masuk akal,
    # pada sisi tekan 180 kPa abs -> p_gauge = 78.675 kPa seolah-olah dp_max = 78.675 kPa padahal benar 177.66 kPa;
    # dan pada p1 = 101.325 kPa abs jika dikira batasnya p_leher,abs = 0 berarti dp_max = 101.325 kPa, bukan 98.985 kPa;
    # pada 60 C: p_vap = 19.94 kPa, kesalahan mengabaikan p_vap pada sisi isap 35 kPa melebih-lebihkan Qmax sebesar 53%)
    q_wrong_60_suction = qmax_at(35.0e3, 0.0, RHO_60)
    err_wrong_60_suction_pct = (q_wrong_60_suction - cases["suction_35kPa"]["Qmax_60C_Ls"] / 1e3) / (
        cases["suction_35kPa"]["Qmax_60C_Ls"] / 1e3
    ) * 100.0

    # Untuk air 20 C pada p1 = 180 kPa (p_gauge = 78.675 kPa), kesalahan umum p_leher_gauge > 0 memberi dp_max = 78.675 kPa
    q_wrong_gauge_disch = K * np.sqrt(2.0 * (180.0e3 - P_ATM) / RHO_AIR)

    return {
        "Q_op_Ls": float(Q_op * 1e3),
        "p_vap_20C_kPa": P_VAP_20 / 1e3,
        "p_vap_60C_kPa": P_VAP_60 / 1e3,
        "locations": cases,
        "wrong_gauge_disch_20C_Ls": float(q_wrong_gauge_disch * 1e3),
        "wrong_ignore_pvap_suction_60C_Ls": float(q_wrong_60_suction * 1e3),
        "wrong_ignore_pvap_suction_60C_err_pct": float(err_wrong_60_suction_pct),
        "_arrays": {
            "p1_abs_grid": p1_abs_grid,
            "Qmax_20": Qmax_20,
            "Qmax_60": Qmax_60,
        },
    }


# ==============================================================================
# 4. Modul Pengosongan Tangki (RK4 vs Euler) & Uji Silang Cd,0 (En)
# ==============================================================================
def integrate_draining(method, dt, t_end, k_val, h0):
    n = int(round(t_end / dt))
    t = np.linspace(0.0, n * dt, n + 1)
    h = np.zeros_like(t)
    h[0] = h0

    def rhs(hi):
        return -k_val * np.sqrt(max(hi, 0.0))

    for i in range(n):
        hi = h[i]
        if hi <= 0.0:
            h[i + 1] = 0.0
            continue
        if method == "euler":
            h_next = hi + dt * rhs(hi)
        else:
            k1 = rhs(hi)
            k2 = rhs(hi + 0.5 * dt * k1)
            k3 = rhs(hi + 0.5 * dt * k2)
            k4 = rhs(hi + dt * k3)
            h_next = hi + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        h[i + 1] = max(h_next, 0.0)
    return t, h


def h_analytic(t, k_val, h0):
    term = np.maximum(np.sqrt(h0) - 0.5 * k_val * t, 0.0)
    return term**2


def run_draining_module(sensor, rng, data_dir):
    D_t = 0.400
    A_t = 0.25 * np.pi * D_t**2
    d_0 = 0.0120        # m (diameter orifis kuras 12.0 mm)
    A_0 = 0.25 * np.pi * d_0**2
    h0 = 0.800          # m
    Cd0_true = 0.620

    k_true = (Cd0_true * A_0 / A_t) * np.sqrt(2.0 * G)
    t_empty_true = 2.0 * np.sqrt(h0) / k_true

    # --- 4A. Uji konvergensi Euler vs RK4 terhadap solusi analitik pada t in [0, 600] s ---
    dt_list = [10.0, 5.0, 2.5, 1.0]
    euler_max_err, rk4_max_err = [], []
    for dt in dt_list:
        t_e, h_e = integrate_draining("euler", dt, 600.0, k_true, h0)
        t_r, h_r = integrate_draining("rk4", dt, 600.0, k_true, h0)
        h_ref = h_analytic(t_e, k_true, h0)
        euler_max_err.append(float(np.max(np.abs(h_e - h_ref))))
        rk4_max_err.append(float(np.max(np.abs(h_r - h_ref))))

    # Orde konvergensi empiris antara dt=10 s dan dt=1 s
    euler_order = float(np.log(euler_max_err[0] / euler_max_err[-1]) / np.log(dt_list[0] / dt_list[-1]))
    rk4_order = float(np.log(rk4_max_err[0] / rk4_max_err[-1]) / np.log(dt_list[0] / dt_list[-1]))

    # Simpan kurva referensi dt = 5.0 s sampai t = 740 s
    t_curve, h_rk4_5 = integrate_draining("rk4", 5.0, 740.0, k_true, h0)
    _, h_eul_5 = integrate_draining("euler", 5.0, 740.0, k_true, h0)
    h_ana_curve = h_analytic(t_curve, k_true, h0)

    # --- 4B. Metode 1 (Transien): Rekam h(t) dengan MPX5010DP setiap 10 s hingga t = 500 s (3 ulangan) ---
    t_meas = np.arange(0.0, 501.0, 10.0)
    h_true_meas = h_analytic(t_meas, k_true, h0)

    rows_csv = []
    t_all, h_meas_all = [], []
    h_rep_matrix = np.zeros((3, len(t_meas)))

    for rep in range(3):
        # Fluktuasi kecil kondisi awal h0 +/- 0.8 mm tiap ulangan
        h0_rep = h0 + rng.normal(0.0, 0.0008)
        h_true_rep = h_analytic(t_meas, k_true, h0_rep)
        for j, (tj, hj_true) in enumerate(zip(t_meas, h_true_rep)):
            p_true = RHO_AIR * G * hj_true
            p_corr = sensor.read_corrected(p_true, direction=-1)  # arah turun
            hj_meas = max(p_corr / (RHO_AIR * G), 0.0)
            h_rep_matrix[rep, j] = hj_meas
            t_all.append(float(tj))
            h_meas_all.append(float(hj_meas))
            rows_csv.append({
                "ulangan": rep + 1,
                "t_s": round(float(tj), 1),
                "h_true_m": round(float(hj_true), 5),
                "p_corr_Pa": round(float(p_corr), 2),
                "h_ukur_m": round(float(hj_meas), 5),
                "sqrt_h_ukur": round(float(np.sqrt(hj_meas)), 6),
            })

    with open(data_dir / "tank_draining_log.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows_csv[0].keys()))
        writer.writeheader()
        writer.writerows(rows_csv)

    t_arr = np.asarray(t_all)
    y_sqrt = np.sqrt(np.maximum(np.asarray(h_meas_all), 0.0))
    coef, cov = np.polyfit(t_arr, y_sqrt, 1, cov=True)
    slope, intercept = float(coef[0]), float(coef[1])
    u_slope, u_intercept = np.sqrt(np.diag(cov))
    u_slope, u_intercept = float(u_slope), float(u_intercept)

    y_pred = slope * t_arr + intercept
    residuals_sqrt = y_sqrt - y_pred
    r2_drain = 1.0 - float(np.sum(residuals_sqrt**2)) / float(np.sum((y_sqrt - np.mean(y_sqrt)) ** 2))

    k_ukur = -2.0 * slope
    u_k_reg = 2.0 * u_slope
    Cd0_trans = k_ukur * A_t / (A_0 * np.sqrt(2.0 * G))

    # Propagasi ketidakpastian Cd0_transien: regresi + u(d_0) = 0.04 mm (kali 2) + u(D_t) = 0.4 mm (kali 2)
    u_rel_k = u_k_reg / k_ukur
    u_rel_d0 = 0.00004 / d_0
    u_rel_Dt = 0.0004 / D_t
    u_Cd0_trans = float(Cd0_trans * np.sqrt(u_rel_k**2 + (2.0 * u_rel_d0) ** 2 + (2.0 * u_rel_Dt) ** 2))

    # Pemulihan h0 dari intersep: sqrt(h0) = intercept -> u(h0) = 2 * intercept * u(intercept)
    h0_rec = intercept**2
    u_h0_rec = 2.0 * intercept * u_intercept

    # Rata-rata residual per waktu untuk plot sisa regresi yang bersih
    res_mean_t = np.mean(residuals_sqrt.reshape(3, len(t_meas)), axis=0)
    res_std_all = float(np.std(residuals_sqrt, ddof=1))

    # --- 4C. Metode 2 Bebas (Tunak): Penampungan Gravimetri Langsung pada h = 0.500 m (5 ulangan, dt = 15 s) ---
    h_steady = 0.500
    t_catch = 15.0
    # Koreksi ketinggian rata-rata selama 15 s pengumpulan dari analitik
    h_end_catch = h_analytic(t_catch, k_true, h_steady)
    h_eff_catch = 0.5 * (h_steady + h_end_catch)
    Q_steady_true = Cd0_true * A_0 * np.sqrt(2.0 * G * h_eff_catch)

    Cd0_steady_list = []
    for _ in range(5):
        m_catch = RHO_AIR * Q_steady_true * t_catch + rng.normal(0.0, 0.003)
        t_c_meas = t_catch + rng.normal(0.0, 0.10)
        h_c_meas = h_steady + rng.normal(0.0, 0.0010)
        Q_c = m_catch / (RHO_AIR * t_c_meas)
        Cd0_steady_list.append(Q_c / (A_0 * np.sqrt(2.0 * G * h_c_meas)))

    Cd0_steady = float(np.mean(Cd0_steady_list))
    u_Cd0_steady_A = float(np.std(Cd0_steady_list, ddof=1) / np.sqrt(len(Cd0_steady_list)))
    u_Cd0_steady_B = float(Cd0_steady * np.sqrt((2.0 * u_rel_d0) ** 2 + (0.10 / t_catch) ** 2 + (0.5 * 0.001 / h_steady) ** 2))
    u_Cd0_steady = float(np.sqrt(u_Cd0_steady_A**2 + u_Cd0_steady_B**2))

    En_Cd0 = compute_En(Cd0_trans, u_Cd0_trans, Cd0_steady, u_Cd0_steady)

    return {
        "D_t_m": D_t,
        "d_0_m": d_0,
        "h0_m": h0,
        "Cd0_true": Cd0_true,
        "k_true": float(k_true),
        "t_empty_true_s": float(t_empty_true),
        "convergence": {
            "dt_s": dt_list,
            "euler_max_err_m": euler_max_err,
            "rk4_max_err_m": rk4_max_err,
            "euler_order": euler_order,
            "rk4_order": rk4_order,
            "euler_err_dt5_mm": float(euler_max_err[1] * 1000.0),
            "rk4_err_dt5_mm": float(rk4_max_err[1] * 1000.0),
        },
        "transient_regression": {
            "k_ukur": float(k_ukur),
            "u_k_reg": float(u_k_reg),
            "Cd0_trans": float(Cd0_trans),
            "u_Cd0_trans": float(u_Cd0_trans),
            "h0_rec_m": float(h0_rec),
            "u_h0_rec_m": float(u_h0_rec),
            "R2": r2_drain,
            "res_mean": float(np.mean(residuals_sqrt)),
            "res_std": res_std_all,
        },
        "steady_catch": {
            "h_test_m": h_steady,
            "Cd0_steady": Cd0_steady,
            "u_Cd0_steady": u_Cd0_steady,
        },
        "cross_check_Cd0": {
            "En": En_Cd0,
            "agree_En_le_1": bool(En_Cd0 <= 1.0),
        },
        "_arrays": {
            "t_curve": t_curve,
            "h_ana_curve": h_ana_curve,
            "h_rk4_5": h_rk4_5,
            "h_eul_5": h_eul_5,
            "t_meas": t_meas,
            "h_meas_mean": np.mean(h_rep_matrix, axis=0),
            "h_meas_std": np.std(h_rep_matrix, axis=0, ddof=1),
            "t_all": t_arr,
            "y_sqrt": y_sqrt,
            "y_pred": y_pred,
            "res_mean_t": res_mean_t,
            "residuals_sqrt": residuals_sqrt,
        },
    }


# ==============================================================================
# 5. Anggaran Ketidakpastian GUM (JCGM 100:2008) & Validasi Monte Carlo (JCGM 101)
# ==============================================================================
def run_uncertainty_gum_mc(venturi_res, rng):
    D_nom = venturi_res["D_m"]
    d_nom = venturi_res["d_m"]
    beta = d_nom / D_nom
    Cd_nom = venturi_res["Cd_ukur"]
    dp_nom = venturi_res["operating_point"]["dp_vent_Pa"]
    rho_nom = RHO_AIR

    def flow_formula(Cd_v, d_v, D_v, dp_v, rho_v):
        b_v = d_v / D_v
        A2_v = 0.25 * np.pi * d_v**2
        E_v = 1.0 / np.sqrt(1.0 - b_v**4)
        return Cd_v * A2_v * E_v * np.sqrt(2.0 * dp_v / rho_v)

    Q_nom = float(flow_formula(Cd_nom, d_nom, D_nom, dp_nom, rho_nom))

    # Pangkat sensitivitas logaritmik eksak dari persamaan ISO 5167
    p_d = 2.0 + 2.0 * (beta**4) / (1.0 - beta**4)
    p_D = -2.0 * (beta**4) / (1.0 - beta**4)
    powers = {
        "Cd": 1.0,
        "d": float(p_d),
        "D": float(p_D),
        "dp": 0.5,
        "rho": -0.5,
    }

    # Ketidakpastian baku relatif masukan
    rel_u_pct = {
        "Cd": float(venturi_res["u_Cd_comb"] / Cd_nom * 100.0),
        "d": 0.25,    # +/-0.05 mm pada leher 20 mm
        "dp": 0.50,   # transmiter 0.5% pada titik kerja
        "rho": 0.20,  # ketidakpastian suhu/rapat massa
        "D": 0.25,    # +/-0.10 mm pada pipa 40 mm
    }

    weighted_sq = {k: (powers[k] * rel_u_pct[k]) ** 2 for k in powers}
    tot_sq = sum(weighted_sq.values())
    rel_u_comb_pct = float(np.sqrt(tot_sq))
    u_Q_gum = float(Q_nom * (rel_u_comb_pct / 100.0))
    contrib_pct = {k: float(weighted_sq[k] / tot_sq * 100.0) for k in powers}

    # Simulasi Monte Carlo N = 10 000 pada formula penuh taklinear
    n_mc = 10000
    Cd_mc = rng.normal(Cd_nom, Cd_nom * rel_u_pct["Cd"] / 100.0, size=n_mc)
    d_mc = rng.normal(d_nom, d_nom * rel_u_pct["d"] / 100.0, size=n_mc)
    D_mc = rng.normal(D_nom, D_nom * rel_u_pct["D"] / 100.0, size=n_mc)
    dp_mc = rng.normal(dp_nom, dp_nom * rel_u_pct["dp"] / 100.0, size=n_mc)
    rho_mc = rng.normal(rho_nom, rho_nom * rel_u_pct["rho"] / 100.0, size=n_mc)

    Q_mc = flow_formula(Cd_mc, d_mc, D_mc, dp_mc, rho_mc)
    mc_mean = float(np.mean(Q_mc))
    mc_std = float(np.std(Q_mc, ddof=1))
    mc_ci95 = [float(np.percentile(Q_mc, 2.5)), float(np.percentile(Q_mc, 97.5))]
    gum_vs_mc_diff_pct = float(abs(mc_std - u_Q_gum) / u_Q_gum * 100.0)

    # Studi sensitivitas: efek menyetengahkan ketidakpastian tiap sumber utama
    def halved_rel_u(target_key):
        sq = 0.0
        for k in powers:
            u_k = rel_u_pct[k] * 0.5 if k == target_key else rel_u_pct[k]
            sq += (powers[k] * u_k) ** 2
        return float(np.sqrt(sq))

    u_halve_Cd = halved_rel_u("Cd")
    u_halve_d = halved_rel_u("d")
    u_halve_dp = halved_rel_u("dp")

    return {
        "Q_nom_m3s": Q_nom,
        "Q_nom_Ls": Q_nom * 1e3,
        "powers": powers,
        "rel_u_pct": rel_u_pct,
        "rel_u_comb_pct": rel_u_comb_pct,
        "u_Q_gum_m3s": u_Q_gum,
        "u_Q_gum_Ls": u_Q_gum * 1e3,
        "contrib_pct": contrib_pct,
        "n_mc": n_mc,
        "mc_mean_Ls": mc_mean * 1e3,
        "mc_std_Ls": mc_std * 1e3,
        "mc_ci95_Ls": [mc_ci95[0] * 1e3, mc_ci95[1] * 1e3],
        "gum_vs_mc_std_diff_pct": gum_vs_mc_diff_pct,
        "sensitivity_scenarios": {
            "baseline_rel_u_pct": rel_u_comb_pct,
            "halve_Cd_rel_u_pct": u_halve_Cd,
            "halve_Cd_reduction_pct": float((1.0 - u_halve_Cd / rel_u_comb_pct) * 100.0),
            "halve_d_rel_u_pct": u_halve_d,
            "halve_d_reduction_pct": float((1.0 - u_halve_d / rel_u_comb_pct) * 100.0),
            "halve_dp_rel_u_pct": u_halve_dp,
            "halve_dp_reduction_pct": float((1.0 - u_halve_dp / rel_u_comb_pct) * 100.0),
        },
        "_Q_mc_Ls": Q_mc * 1e3,
    }


# ==============================================================================
# 6. Pembuatan 5 Grafik Publikasi (PDF + PNG 300 dpi)
# ==============================================================================
def setup_plot_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "grid.linestyle": "--",
        "figure.dpi": 150,
    })


def save_figure(fig, fig_dir, stem, show=False):
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    if not show:
        plt.close(fig)


def plot_all_figures(fig_dir, lang, hydro, venturi, cavit, drain, gum_mc, show=False):
    setup_plot_style()
    txt = TEXTS[lang]

    c_blue = "#1B4F72"
    c_orange = "#D35400"
    c_green = "#1E8449"
    c_purple = "#7D3C98"
    c_red = "#B03A2E"
    c_gray = "#5D6D7E"
    c_dark = "#1C2833"
    c_water = "#D6EAF8"

    # --------------------------------------------------------------------------
    # Gambar 1: Skema Stasiun Tangki Proses & Kalibrasi Hidrostatik
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [1.08, 1.0]})

    # Panel (a): Skema Sistem Proses
    ax1.set_xlim(0, 10)
    ax1.set_ylim(0, 7.6)
    ax1.axis("off")
    ax1.set_title(txt["fig1a_title"], pad=8)

    # Pompa suplai (kiri bawah)
    pump = patches.Circle((1.1, 5.6), 0.55, facecolor="#EBF5FB", edgecolor=c_blue, lw=1.6)
    ax1.add_patch(pump)
    ax1.text(1.1, 5.6, txt["fig1a_pump"], ha="center", va="center", fontsize=7.5, fontweight="bold", color=c_blue)

    # Pipa masuk & Venturi
    ax1.plot([1.65, 2.5], [5.6, 5.6], color=c_dark, lw=2.2)
    # Bentuk Venturi
    vent_poly = patches.Polygon(
        [[2.5, 5.95], [3.2, 5.75], [3.6, 5.75], [4.5, 5.95], [4.5, 5.25], [3.6, 5.45], [3.2, 5.45], [2.5, 5.25]],
        closed=True, facecolor="#D4E6F1", edgecolor=c_blue, lw=1.5
    )
    ax1.add_patch(vent_poly)
    ax1.plot([4.5, 5.7], [5.6, 5.6], color=c_dark, lw=2.2)
    ax1.annotate("", xy=(5.55, 5.6), xytext=(4.8, 5.6), arrowprops=dict(arrowstyle="->", color=c_blue, lw=1.6))
    ax1.text(3.5, 6.42, txt["fig1a_venturi"], ha="center", va="bottom", fontsize=7.6, color=c_blue)

    # Tap Venturi ke sensor beda tekanan (berhenti tepat di tepi kanan kotak sensor x=3.02)
    ax1.plot([2.75, 2.75, 3.02], [5.95, 4.38, 4.38], color=c_orange, lw=1.2, ls="--")
    ax1.plot([3.40, 3.40, 3.02], [5.45, 4.10, 4.10], color=c_orange, lw=1.2, ls="--")

    # Tangki utama
    tank_water = patches.Rectangle((5.7, 1.4), 2.8, 3.8, facecolor=c_water, edgecolor="none")
    tank_wall = patches.Rectangle((5.7, 1.4), 2.8, 4.6, facecolor="none", edgecolor=c_dark, lw=2.0)
    ax1.add_patch(tank_water)
    ax1.add_patch(tank_wall)
    # Garis muka air
    ax1.plot([5.7, 8.5], [5.2, 5.2], color=c_blue, lw=1.5)
    ax1.text(7.1, 4.45, txt["fig1a_tank"], ha="center", va="center", fontsize=7.8, color=c_dark)

    # Jendela inspeksi di dinding kanan tangki
    win_box = patches.Rectangle((8.32, 2.1), 0.36, 1.45, facecolor="#FAD7A0", edgecolor=c_orange, lw=1.5)
    ax1.add_patch(win_box)
    ax1.annotate(
        txt["fig1a_window"], xy=(8.68, 2.82), xytext=(8.85, 3.7),
        arrowprops=dict(arrowstyle="->", color=c_orange, lw=1.0), fontsize=7.4, color=c_orange
    )

    # Orifis kuras di dasar tangki
    ax1.plot([6.95, 6.95], [1.4, 0.85], color=c_dark, lw=2.0)
    ax1.plot([7.25, 7.25], [1.4, 0.85], color=c_dark, lw=2.0)
    ax1.annotate("", xy=(7.1, 0.45), xytext=(7.1, 1.15), arrowprops=dict(arrowstyle="->", color=c_green, lw=1.6))
    ax1.text(8.15, 0.72, txt["fig1a_orifice"], ha="left", va="center", fontsize=7.6, color=c_green)

    # Sadap hidrostatik dari dasar tangki ke sensor (berhenti di tepi kanan kotak sensor x=3.02)
    ax1.plot([5.7, 4.4, 4.4, 3.02], [1.6, 1.6, 3.65, 3.65], color=c_orange, lw=1.3, ls="-.")

    # Kotak Sensor MPX5010DP + Arduino
    sens_box = patches.FancyBboxPatch(
        (0.35, 3.25), 2.55, 1.35, boxstyle="round,pad=0.12",
        facecolor="#FEF5E7", edgecolor=c_orange, lw=1.6
    )
    ax1.add_patch(sens_box)
    ax1.text(1.62, 3.92, txt["fig1a_sensor"], ha="center", va="center", fontsize=7.5, fontweight="bold", color=c_dark)

    # Panel (b): Kalibrasi Hidrostatik
    ha = hydro["_arrays"]
    h_arr = ha["h_arr"]
    p_corr = ha["p_corr_arr"] / 1e3
    p_raw = ha["p_raw_arr"] / 1e3

    h_line = np.linspace(0.0, 0.85, 100)
    cal = hydro["calibration_regression"]
    p_fit = (cal["m_Pa_m"] * h_line + cal["c_Pa"]) / 1e3

    ax2.plot(h_arr, p_corr, "o", color=c_blue, ms=5.0, alpha=0.85, label=txt["fig1b_corr"])
    ax2.plot(h_line, p_fit, "-", color=c_blue, lw=1.7, label=txt["fig1b_fit"])
    ax2.plot(h_arr, p_raw, "^", color=c_orange, ms=4.5, alpha=0.75, label=txt["fig1b_nozero"])

    # Titik galat model lapisan minyak 0.20 m + air 0.60 m pada total h = 0.80 m
    mc = hydro["model_error_cases"]
    ax2.plot(0.80, mc["oil_layer_p_base_Pa"] / 1e3, "s", color=c_red, ms=7.5, zorder=6, label=txt["fig1b_layer"])
    ax2.annotate(
        f"$h_{{\\mathrm{{tampil}}}} = {mc['oil_layer_h_disp_m']:.3f}$ m\n({mc['oil_layer_err_mm']:+.1f} mm)",
        xy=(0.80, mc["oil_layer_p_base_Pa"] / 1e3), xytext=(0.45, 7.6),
        arrowprops=dict(arrowstyle="->", color=c_red, lw=1.0), fontsize=7.8, color=c_red
    )

    eq_h = (
        f"$\\rho_{{\\mathrm{{reg}}}} = {cal['rho_reg_kgm3']:.1f} \\pm {cal['u_rho_reg_kgm3']:.1f}$ kg/m$^3$\n"
        f"$c = {cal['c_Pa']:+.1f} \\pm {cal['u_c_Pa']:.1f}$ Pa ($R^2={cal['R2']:.5f}$)\n"
        f"$E_n = {hydro['cross_check_rho']['En']:.2f} \\leq 1$"
    )
    ax2.text(
        0.04, 0.56, eq_h, transform=ax2.transAxes, fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=c_gray, alpha=0.92)
    )
    ax2.set_title(txt["fig1b_title"])
    ax2.set_xlabel(txt["fig1b_xlabel"])
    ax2.set_ylabel(txt["fig1b_ylabel"])
    ax2.set_xlim(0.0, 0.88)
    ax2.set_ylim(0.0, 9.2)
    ax2.legend(loc="lower right", fontsize=7.5)

    fig.tight_layout(w_pad=1.8)
    save_figure(fig, fig_dir, "fig1_system_hydrostatics", show=show)

    # --------------------------------------------------------------------------
    # Gambar 2: Karakteristik & Kalibrasi Meter Venturi (ISO 5167)
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    va = venturi["_arrays"]

    dp_dense = np.linspace(0.0, 9600.0, 200)
    Q_vent_th = venturi["Cd_vent_true"] * venturi["A2_m2"] * venturi["E_factor"] * np.sqrt(2.0 * dp_dense / RHO_AIR) * 1e3
    Q_orif_th = venturi["Cd_orif_true"] * venturi["A2_m2"] * venturi["E_factor"] * np.sqrt(2.0 * dp_dense / RHO_AIR) * 1e3

    dp_pts = np.array([p["dp_ukur_mean_Pa"] / 1e3 for p in venturi["sweep_points"]])
    Q_pts = np.array([p["Q_acuan_mean_Ls"] for p in venturi["sweep_points"]])
    Q_std = np.array([p["Q_acuan_std_Ls"] for p in venturi["sweep_points"]])

    ax1.plot(dp_dense / 1e3, Q_vent_th, "--", color=c_dark, lw=1.6, label=txt["fig2a_v_th"])
    ax1.errorbar(dp_pts, Q_pts, yerr=Q_std, fmt="o", color=c_blue, ms=5.5, capsize=3, label=txt["fig2a_v_meas"])
    ax1.plot(dp_dense / 1e3, Q_orif_th, "-.", color=c_orange, lw=1.8, label=txt["fig2a_orif"])
    ax1.set_title(txt["fig2a_title"])
    ax1.set_xlabel(txt["fig2a_xlabel"])
    ax1.set_ylabel(txt["fig2a_ylabel"])
    ax1.set_xlim(0.0, 9.6)
    ax1.set_ylim(0.0, 1.55)
    ax1.legend(loc="lower right", fontsize=7.8)

    # Panel (b): Regresi Linear Q_acuan vs sqrt(2*dp/rho)
    x_val = va["x_ideal_vel"]
    x_line = np.linspace(0.0, max(x_val) * 1.05, 100)
    Q_fit = (venturi["Cd_ukur"] * venturi["A2_m2"] * venturi["E_factor"] * x_line + venturi["intercept_m3s"]) * 1e3
    ax2.plot(x_val, va["Q_arr"] * 1e3, "o", color=c_blue, ms=4.5, alpha=0.8)
    ax2.plot(x_line, Q_fit, "-", color=c_orange, lw=1.8)

    eq_v = (
        f"$C_d = {venturi['Cd_ukur']:.4f} \\pm {venturi['u_Cd_comb']:.4f}$\n"
        f"$Q_0 = ({venturi['intercept_m3s']*1e6:+.2f} \\pm {venturi['u_intercept_m3s']*1e6:.2f})$ mL/s\n"
        f"$R^2 = {venturi['R2']:.6f}$"
    )
    ax2.text(
        0.04, 0.72, eq_v, transform=ax2.transAxes, fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=c_gray, alpha=0.92)
    )
    ax2.set_title(txt["fig2b_title"])
    ax2.set_xlabel(txt["fig2b_xlabel"])
    ax2.set_ylabel(txt["fig2b_ylabel"])
    ax2.set_xlim(0.0, 4.6)
    ax2.set_ylim(0.0, 1.55)

    # Inset pada panel (b): galat jika melupakan faktor kecepatan datang E
    ax_in = ax2.inset_axes([0.58, 0.12, 0.38, 0.35])
    ax_in.plot(va["beta_sweep"], va["err_no_E_pct"], color=c_red, lw=1.6)
    ax_in.plot(0.50, venturi["err_omit_E_beta05_pct"], "o", color=c_blue, ms=4.5)
    ax_in.plot(0.70, venturi["err_omit_E_beta07_pct"], "s", color=c_orange, ms=4.5)
    ax_in.annotate(f"{venturi['err_omit_E_beta05_pct']:.1f}%", xy=(0.50, venturi["err_omit_E_beta05_pct"]),
                   xytext=(0.30, -6.2), fontsize=7.0, color=c_blue)
    ax_in.annotate(f"{venturi['err_omit_E_beta07_pct']:.1f}%", xy=(0.70, venturi["err_omit_E_beta07_pct"]),
                   xytext=(0.42, -15.0), fontsize=7.0, color=c_orange)
    ax_in.set_title(txt["fig2b_inset_title"], fontsize=7.6, pad=3)
    ax_in.set_xlabel(txt["fig2b_inset_x"], fontsize=7.3)
    ax_in.set_ylabel(txt["fig2b_inset_y"], fontsize=7.3)
    ax_in.tick_params(labelsize=6.8)
    ax_in.set_ylim(-18, 1)

    fig.tight_layout(w_pad=2.0)
    save_figure(fig, fig_dir, "fig2_venturi_calibration", show=show)

    # --------------------------------------------------------------------------
    # Gambar 3: Peta Kavitasi & Perbandingan Rugi Energi Venturi vs Orifis
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    ca = cavit["_arrays"]

    p_kpa = ca["p1_abs_grid"] / 1e3
    ax1.plot(p_kpa, ca["Qmax_20"] * 1e3, color=c_blue, lw=2.0, label=txt["fig3a_t20"])
    ax1.plot(p_kpa, ca["Qmax_60"] * 1e3, color=c_red, lw=2.0, ls="-.", label=txt["fig3a_t60"])
    ax1.fill_between(p_kpa, ca["Qmax_20"] * 1e3, 7.2, color=c_red, alpha=0.07)
    ax1.axhline(cavit["Q_op_Ls"], color=c_green, ls="--", lw=1.4, label=txt["fig3a_op"])

    # Tandai 3 lokasi pemasangan
    locs = cavit["locations"]
    for key, lbl, x_off, y_off in [
        ("suction_35kPa", txt["fig3a_suction"], 47, 0.28),
        ("atm_101kPa", txt["fig3a_atm"], 108, 3.2),
        ("discharge_180kPa", txt["fig3a_disch"], 172, 4.7),
    ]:
        px = locs[key]["p1_abs_kPa"]
        py = locs[key]["Qmax_20C_Ls"]
        ax1.plot(px, py, "o", color=c_dark, ms=5.5, zorder=5)
        ax1.axvline(px, color=c_gray, ls=":", lw=0.9)
        ax1.text(x_off, y_off, lbl, fontsize=7.5, color=c_dark, ha="center")

    ax1.set_title(txt["fig3a_title"])
    ax1.set_xlabel(txt["fig3a_xlabel"])
    ax1.set_ylabel(txt["fig3a_ylabel"])
    ax1.set_xlim(25, 220)
    ax1.set_ylim(0.0, 6.8)
    ax1.legend(loc="upper left", fontsize=7.6)

    # Panel (b): Rugi Tekanan Permanen & Biaya Energi Tahunan
    Q_ls = va["Q_curve"] * 1e3
    l1, = ax2.plot(Q_ls, va["dp_perm_o_curve"] / 1e3, color=c_orange, lw=2.0, label=txt["fig3b_orif"])
    l2, = ax2.plot(Q_ls, va["dp_perm_v_curve"] / 1e3, color=c_blue, lw=2.0, label=txt["fig3b_vent"])
    ax2.set_title(txt["fig3b_title"])
    ax2.set_xlabel(txt["fig3b_xlabel"])
    ax2.set_ylabel(txt["fig3b_ylabel1"], color=c_dark)
    ax2.set_xlim(0.35, 1.40)

    ax2_r = ax2.twinx()
    ax2_r.plot(Q_ls, va["cost_o_curve_m"], color=c_orange, lw=1.0, ls=":", alpha=0.8)
    ax2_r.plot(Q_ls, va["cost_v_curve_m"], color=c_blue, lw=1.0, ls=":", alpha=0.8)
    ax2_r.set_ylabel(txt["fig3b_ylabel2"], color=c_purple)
    ax2_r.tick_params(axis="y", labelcolor=c_purple)
    ax2_r.grid(False)
    # Sinkronkan sumbu kanan hanya secara informatif di titik nominal
    op = venturi["operating_point"]
    ax2.axvline(op["Q_Ls"], color=c_green, ls="--", lw=1.2)
    ax2.annotate(
        f"$Q_{{\\mathrm{{op}}}}={op['Q_Ls']:.2f}$ L/s\nOrifis: {op['dp_perm_orif_Pa']/1e3:.2f} kPa\nVenturi: {op['dp_perm_vent_Pa']/1e3:.2f} kPa",
        xy=(op["Q_Ls"], op["dp_perm_orif_Pa"] / 1e3), xytext=(0.40, 12.2),
        arrowprops=dict(arrowstyle="->", color=c_dark, lw=0.9), fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=c_gray, alpha=0.92)
    )
    ax2.legend([l1, l2], [txt["fig3b_orif"], txt["fig3b_vent"]], loc="upper left", fontsize=7.8)

    fig.tight_layout(w_pad=2.0)
    save_figure(fig, fig_dir, "fig3_cavitation_energy", show=show)

    # --------------------------------------------------------------------------
    # Gambar 4: Dinamika Pengosongan Tangki (RK4 vs Euler) & Linearisasi sqrt(h)
    # --------------------------------------------------------------------------
    fig = plt.figure(figsize=(11.4, 4.5))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[3.2, 1.3], hspace=0.34, wspace=0.25)
    ax1 = fig.add_subplot(gs[:, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax2_res = fig.add_subplot(gs[1, 1], sharex=ax2)

    da = drain["_arrays"]
    ax1.plot(da["t_curve"], da["h_ana_curve"], color=c_dark, lw=2.0, label=txt["fig4a_ana"])
    ax1.plot(da["t_curve"][::4], da["h_rk4_5"][::4], "o", color=c_blue, ms=3.5, alpha=0.85, label=txt["fig4a_rk4"])
    ax1.plot(da["t_curve"][::4], da["h_eul_5"][::4], "--", color=c_orange, lw=1.5, label=txt["fig4a_eul"])
    ax1.errorbar(da["t_meas"][::2], da["h_meas_mean"][::2], yerr=da["h_meas_std"][::2],
                 fmt="s", color=c_green, ms=3.5, capsize=2, alpha=0.85, label=txt["fig4a_meas"])
    ax1.set_title(txt["fig4a_title"])
    ax1.set_xlabel(txt["fig4a_xlabel"])
    ax1.set_ylabel(txt["fig4a_ylabel"])
    ax1.set_xlim(0, 740)
    ax1.set_ylim(-0.02, 0.86)
    ax1.legend(loc="upper right", fontsize=7.5)

    # Inset konvergensi log-log Euler vs RK4 (di ruang kosong tengah-kanan di bawah legend)
    conv = drain["convergence"]
    ax_c = ax1.inset_axes([0.51, 0.34, 0.45, 0.35])
    ax_c.loglog(conv["dt_s"], np.array(conv["euler_max_err_m"]) * 1e3, "o-", color=c_orange, ms=4, lw=1.4,
                label=f"Euler (~$O(\\Delta t^{{{conv['euler_order']:.1f}}})$)")
    ax_c.loglog(conv["dt_s"], np.array(conv["rk4_max_err_m"]) * 1e3, "s-", color=c_blue, ms=4, lw=1.4,
                label=f"RK4 (~$O(\\Delta t^{{{conv['rk4_order']:.1f}}})$)")
    ax_c.set_title(txt["fig4a_inset_title"], fontsize=7.5, pad=3)
    ax_c.set_xlabel(txt["fig4a_inset_x"], fontsize=7.0)
    ax_c.set_ylabel(txt["fig4a_inset_y"].replace("(m)", "(mm)"), fontsize=7.0)
    ax_c.tick_params(labelsize=6.6)
    ax_c.legend(loc="lower right", fontsize=6.4)

    # Panel (b) atas: Linearisasi sqrt(h) vs t
    ax2.plot(da["t_all"], da["y_sqrt"], "o", color=c_blue, ms=3.2, alpha=0.45)
    t_line = np.array([0.0, 500.0])
    tr = drain["transient_regression"]
    sc = drain["steady_catch"]
    y_line = -0.5 * tr["k_ukur"] * t_line + np.sqrt(tr["h0_rec_m"])
    ax2.plot(t_line, y_line, color=c_orange, lw=1.9)

    eq_d = (
        f"$C_{{d,0}}^{{(\\mathrm{{trans}})}} = {tr['Cd0_trans']:.4f} \\pm {tr['u_Cd0_trans']:.4f}$\n"
        f"$C_{{d,0}}^{{(\\mathrm{{tunak}})}} = {sc['Cd0_steady']:.4f} \\pm {sc['u_Cd0_steady']:.4f}$\n"
        f"$h_{{0,\\mathrm{{rec}}}} = {tr['h0_rec_m']*1e3:.1f} \\pm {tr['u_h0_rec_m']*1e3:.1f}$ mm | $E_n = {drain['cross_check_Cd0']['En']:.2f}$"
    )
    ax2.text(
        0.04, 0.08, eq_d, transform=ax2.transAxes, fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor=c_gray, alpha=0.92)
    )
    ax2.set_title(txt["fig4b_title"])
    ax2.set_ylabel(txt["fig4b_ylabel"])
    plt.setp(ax2.get_xticklabels(), visible=False)

    # Panel (b) bawah: Sisa regresi (mm^1/2)
    res_mm_sqrt = da["res_mean_t"] * np.sqrt(1000.0)
    ax2_res.axhline(0.0, color=c_dark, lw=1.0, ls="--")
    ax2_res.plot(da["t_meas"], res_mm_sqrt, "o-", color=c_purple, ms=3.0, lw=0.9)
    ax2_res.set_xlabel(txt["fig4b_xlabel"])
    ax2_res.set_ylabel(txt["fig4b_res_y"], fontsize=8.2)
    ax2_res.set_xlim(-10, 515)

    save_figure(fig, fig_dir, "fig4_tank_draining_rk4", show=show)

    # --------------------------------------------------------------------------
    # Gambar 5: Anggaran Ketidakpastian GUM & Validasi Monte Carlo
    # --------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.2))

    keys = ["D", "rho", "dp", "d", "Cd"]
    contribs = [gum_mc["contrib_pct"][k] for k in keys]
    labels = txt["fig5a_vars"]
    colors = [c_gray, c_purple, c_green, c_orange, c_blue]
    bars = ax1.barh(labels, contribs, color=colors, height=0.56)
    for bar, val in zip(bars, contribs):
        ax1.text(val + 1.0, bar.get_y() + bar.get_height() / 2.0, f"{val:.1f}%", va="center", fontsize=8.3)
    ax1.set_xlim(0, max(contribs) * 1.24)
    ax1.set_title(txt["fig5a_title"])
    ax1.set_xlabel(txt["fig5a_xlabel"])

    # Panel (b): Histogram Monte Carlo + Kurva Normal GUM
    Q_mc_Ls = gum_mc["_Q_mc_Ls"]
    mu_Ls = gum_mc["Q_nom_Ls"]
    sig_Ls = gum_mc["u_Q_gum_Ls"]

    ax2.hist(Q_mc_Ls, bins=40, density=True, color=c_blue, alpha=0.45, edgecolor="white", label=txt["mc_hist"])
    x_pdf = np.linspace(mu_Ls - 4.0 * sig_Ls, mu_Ls + 4.0 * sig_Ls, 300)
    y_pdf = (1.0 / (sig_Ls * np.sqrt(2.0 * np.pi))) * np.exp(-0.5 * ((x_pdf - mu_Ls) / sig_Ls) ** 2)
    ax2.plot(x_pdf, y_pdf, color=c_orange, lw=2.0, label=txt["gum_pdf"])
    ax2.axvline(mu_Ls, color=c_green, ls="--", lw=1.8, label=txt["nom_line"])
    ax2.set_title(txt["fig5b_title"])
    ax2.set_xlabel(txt["fig5b_xlabel"])
    ax2.set_ylabel(txt["fig5b_ylabel"])
    ax2.set_ylim(0, max(y_pdf) * 1.22)
    ax2.legend(loc="upper right", fontsize=7.8)

    fig.tight_layout(w_pad=2.8)
    save_figure(fig, fig_dir, "fig5_uncertainty_budget", show=show)
    if show:
        plt.show()


# ==============================================================================
# 7. Orkestrasi Utama & Ekspor JSON
# ==============================================================================
def strip_private_arrays(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


def main():
    parser = argparse.ArgumentParser(description="Simulasi Rantai Pengukuran Mekanika Fluida")
    parser.add_argument("--lang", choices=["id", "en"], default="id", help="Bahasa label grafik (id/en)")
    parser.add_argument("--fig-dir", type=str, default=None, help="Direktori keluaran grafik opsional")
    parser.add_argument("--show", action="store_true", help="Tampilkan grafik secara interaktif")
    args = parser.parse_args()

    base_dir = Path(__file__).resolve().parent.parent
    data_dir = base_dir / "data"
    fig_dir = Path(args.fig_dir) if args.fig_dir else (base_dir / "figures")
    data_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(202602)
    sensor = VirtualMPX5010DP(rng)

    hydro = run_hydrostatics_module(sensor, rng, data_dir)
    venturi = run_venturi_module(sensor, rng, data_dir)
    cavit = run_cavitation_module(venturi)
    drain = run_draining_module(sensor, rng, data_dir)
    gum_mc = run_uncertainty_gum_mc(venturi, rng)

    results_json = {
        "constants": {
            "g_ms2": G,
            "p_atm_Pa": P_ATM,
            "rho_water_20C_kgm3": RHO_AIR,
            "mu_water_20C_Pas": MU_AIR,
            "p_vap_20C_Pa": P_VAP_20,
            "p_vap_60C_Pa": P_VAP_60,
        },
        "hydrostatics": strip_private_arrays(hydro),
        "venturi_and_energy": strip_private_arrays(venturi),
        "cavitation": strip_private_arrays(cavit),
        "tank_draining": strip_private_arrays(drain),
        "uncertainty_gum_mc": strip_private_arrays(gum_mc),
    }

    with open(data_dir / "results_summary.json", "w", encoding="utf-8") as f:
        json.dump(results_json, f, indent=2)

    plot_all_figures(fig_dir, args.lang, hydro, venturi, cavit, drain, gum_mc, show=args.show)

    # Cetak ringkasan hasil
    print("=" * 72)
    print("RINGKASAN SIMULASI MEKANIKA FLUIDA — RANTAI PENGUKURAN MPX5010DP")
    print("=" * 72)
    print(f"Resolusi ADC MPX5010DP      : {hydro['dp_lsb_Pa']:.2f} Pa ({hydro['dp_lsb_mmH2O']:.2f} mmH2O)")
    print(f"Pemanfaatan span @0.80 m    : {hydro['p_max_true_Pa']/1e3:.3f} kPa ({hydro['span_util_pct']:.1f}% dari 10 kPa)")
    gf = hydro["gradient_fluid"]
    print(f"Fluida bergradien (a=0.05)  : Simpson = {gf['p_simpson_Pa']:.3f} Pa vs Analitik = {gf['p_ana_Pa']:.3f} Pa (galat {gf['num_err_pct']:.2e}%)")
    print(f"Galat model (abaikan grad)  : {gf['model_err_pct']:+.2f}% (melewati 1% pada a_grad = {gf['a_thresh_1pct']:.4f} m^-1)")
    sw = hydro["sight_window"]
    print(f"Jendela inspeksi            : F = {sw['F_ana_N']:.2f} N, h_cp = {sw['hcp_ana_m']:.4f} m (beda Simpson {sw['F_diff_N']:.2e} N)")
    cal = hydro["calibration_regression"]
    ccr = hydro["cross_check_rho"]
    print(f"Regresi rho (hidrostatik)   : ({cal['rho_reg_kgm3']:.2f} +/- {cal['u_rho_reg_kgm3']:.2f}) kg/m^3 | R^2 = {cal['R2']:.6f}")
    print(f"Gravimetri rho (pembanding) : ({ccr['rho_grav_kgm3']:.2f} +/- {ccr['u_rho_grav_kgm3']:.2f}) kg/m^3 | En = {ccr['En']:.3f}")
    print("-" * 72)
    print(f"Kalibrasi Cd Venturi        : {venturi['Cd_ukur']:.4f} +/- {venturi['u_Cd_comb']:.4f} | R^2 = {venturi['R2']:.6f}")
    op = venturi["operating_point"]
    print(f"Titik kerja (dp=4.50 kPa)   : Q = {op['Q_Ls']:.4f} L/s ({op['Q_m3h']:.2f} m^3/h), Re_d = {op['Re_d']:.0f}")
    print(f"Rugi permanen (@Q sama)     : Venturi = {op['dp_perm_vent_Pa']/1e3:.3f} kPa vs Orifis = {op['dp_perm_orif_Pa']/1e3:.3f} kPa ({op['loss_ratio_orif_to_vent']:.1f}x)")
    print(f"Biaya listrik rugi (6000 h) : Venturi = Rp {op['cost_yr_vent_IDR']:,.0f}/th vs Orifis = Rp {op['cost_yr_orif_IDR']:,.0f}/th")
    print(f"Batas kavitasi 20C (isap/tk): {cavit['locations']['suction_35kPa']['Qmax_20C_Ls']:.2f} L/s vs {cavit['locations']['discharge_180kPa']['Qmax_20C_Ls']:.2f} L/s")
    print("-" * 72)
    conv = drain["convergence"]
    tr = drain["transient_regression"]
    sc = drain["steady_catch"]
    print(f"Pengosongan RK4 vs Euler 5s : galat maks RK4 = {conv['rk4_err_dt5_mm']:.2e} mm (orde {conv['rk4_order']:.2f}), Euler = {conv['euler_err_dt5_mm']:.3f} mm (orde {conv['euler_order']:.2f})")
    print(f"Cd,0 kurva pengosongan      : {tr['Cd0_trans']:.4f} +/- {tr['u_Cd0_trans']:.4f} | h0_rec = {tr['h0_rec_m']*1e3:.1f} +/- {tr['u_h0_rec_m']*1e3:.1f} mm")
    print(f"Cd,0 penampungan tunak      : {sc['Cd0_steady']:.4f} +/- {sc['u_Cd0_steady']:.4f} | En = {drain['cross_check_Cd0']['En']:.3f}")
    print("-" * 72)
    print(f"GUM Q (@4.50 kPa)           : ({gum_mc['Q_nom_Ls']:.4f} +/- {gum_mc['u_Q_gum_Ls']:.4f}) L/s (u_rel = {gum_mc['rel_u_comb_pct']:.2f}%)")
    print(f"Monte Carlo (N={gum_mc['n_mc']})      : ({gum_mc['mc_mean_Ls']:.4f} +/- {gum_mc['mc_std_Ls']:.4f}) L/s (beda std {gum_mc['gum_vs_mc_std_diff_pct']:.2f}%)")
    print("=" * 72)


if __name__ == "__main__":
    main()
