# Rantai Pengukuran Sensor Beda Tekanan pada Stasiun Tangki Proses Industri

Proyek simulasi komputasi Python dan laporan ilmiah (*format IEEEtran*) untuk mata kuliah **Fisika Terapan — Part 2: Mekanika Fluida**, Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS).

- **Dosen Pengampu:** Ahmad Radhy, S.Si., M.Si.
- **Anggota Kelompok:** Muhammad Daviq Atthoirohman (`2042251012`) & Higmatiar Maulana Sakti (`2042251128`)

---

### Mengapa Studi Kasus Ini Diambil?

Di pabrik kimia, instalasi pengolahan air, maupun kilang minyak, hampir semua besaran proses fluida—mulai dari tinggi permukaan air tangki (*level*), rapat massa cairan ($\rho$), hingga kecepatan aliran di dalam pipa ($Q$)—pada akhirnya dibaca lewat **satu besaran yang sama: tekanan**.

Proyek ini mengajak mahasiswa semester 1 melihat bagaimana rumus-rumus dasar mekanika fluida di kelas bekerja nyata di dalam satu sistem terpadu: **stasiun tangki air proses skala pilot** (diameter tangki `40 cm`, tinggi kerja `80 cm`, pipa suplai `40 mm` dengan meter **Venturi** berleher `20 mm`, jendela kaca inspeksi di dinding, dan lubang kuras `12 mm` di dasar tangki). Seluruh besaran prosesnya dipantau menggunakan satu model sensor beda tekanan MEMS virtual (**MPX5010DP**, rentang `0–10 kPa`, ADC 10-bit Arduino, lengkap dengan *offset* nol, histeresis, dan derau elektronik).

---

### Cuplikan Hasil Simulasi

![Skema stasiun tangki proses dan kalibrasi hidrostatik](figures/fig1_system_hydrostatics.png)

1. **Sensor Sehat Belum Tentu Pembacaan Benar (Galat Model vs Galat Numerik):**
   Integrasi numerik kaidah Simpson untuk fluida bergradien cocok dengan solusi analitik hingga galat `2,28e-14%`. Namun jika rumus pembacaan level tetap memakai rapat massa air murni (`998 kg/m³`) padahal ada lapisan minyak `0,20 m` di permukaan tangki, sensor membaca level **`-25,7 mm`** lebih rendah dari aslinya—padahal sensornya tidak rusak sama sekali. Demikian pula jika lupa melakukan *zeroing* di awal, grafik regresi tetap menghasilkan $R^2 = 0{,}99997$ yang tampak sempurna, tetapi seluruh data bergeser **`+18,3 mm`** akibat *offset* bawaan sensor (`+185 Pa`).
2. **Uji Silang Dua Metode Bebas ($E_n$):**
   Dalam instrumentasi, satu besaran sebaiknya diuji silang dengan cara ukur lain yang bebas. Rapat massa air yang diperoleh dari kemiringan garis kalibrasi hidrostatik `(998,4 ± 3,7) kg/m³` dibandingkan dengan penimbangan langsung gelas ukur `500 mL` `(998,2 ± 1,8) kg/m³`, dan keduanya dinyatakan sepakat secara metrologis dengan bilangan **$E_n = 0{,}06 \le 1$**.
3. **Kenapa Industri Memilih Venturi dan Memasangnya di Sisi Tekan?**
   Kalibrasi meter Venturi ISO 5167 ($\beta = 0{,}500$) menghasilkan koefisien debit $C_d = 0{,}9805 \pm 0{,}0053$ ($R^2 = 0{,}99990$). Pada debit kerja yang sama (`0,9554 L/s`), **pelat orifis** membuang tekanan permanen **`18,9` kali lebih besar** dibanding Venturi (`8,512 kPa` vs `0,450 kPa`) sehingga pompa bekerja jauh lebih boros listrik. Selain itu, bila meter dipasang di sisi isap pompa (`35 kPa` mutlak) pada air bersuhu `60 °C`, batas aman sebelum air mendidih dingin (*kavitasi*) anjlok menjadi hanya **`1,76 L/s`** (dibanding `6,00 L/s` di sisi tekan `180 kPa` pada `20 °C`).
4. **Pengosongan Tangki (RK4 vs Euler) & Uji Silang $C_{d,0}$:**
   Pada simulasi pengosongan tangki lewat lubang dasar `12 mm` ($\Delta t = 5\text{ s}$), metode **Runge–Kutta orde-4 (RK4)** jauh lebih teliti dengan galat maksimum `1,11e-6 mm` (orde `4,02`), sementara metode **Euler** meleset `2,043 mm` (orde `1,00`). Koefisien debit orifis dari kurva transien $h(t)$ (`0,6187 ± 0,0043`) juga sepakat dengan metode penampungan langsung `15 s` (`0,6143 ± 0,0059`) dengan **$E_n = 0{,}60 \le 1$**.
5. **Mengapa Ketelitian Lubang Leher Lebih Penting daripada Membeli Transmiter Mahal?**
   Anggaran ketidakpastian **GUM** pada titik kerja `4,50 kPa` menghasilkan $Q = (0{,}9554 \pm 0{,}0077)\text{ L/s}$ ($u_{\text{rel}} = 0{,}81\%$), tervalidasi oleh simulasi **Monte Carlo** `10.000` iterasi (selisih simpangan baku hanya `1,06%`). Meskipun diameter leher $d$ diukur sangat teliti (`0,25%`), pangkat sensitivitasnya $p_d = 2{,}13$ membuat $d$ menyumbang **`43,48%`** varians total bersama $C_d$ (`45,27%`), sedangkan transmiter $\Delta p$ hanya menyumbang **`9,55%`**.

![Peta batas aman kavitasi dan rugi energi Venturi vs Orifis](figures/fig3_cavitation_energy.png)

---

### Ringkasan Angka Kunci

| Pengujian / Parameter | Nilai Hasil Simulasi |
| :--- | :--- |
| Resolusi ADC 10-bit **MPX5010DP** (`0–10 kPa`) | `10,86 Pa` (`1,11 mmH2O`), span terpakai `78,3%` di `0,800 m` |
| Gaya & pusat tekanan jendela inspeksi (`b = 0,15 m`) | `F = 242,31 N` pada `h_cp = 0,5636 m` (`13,6 mm` di bawah titik berat) |
| Uji silang rapat massa $\rho$ (Hidrostatik vs Gravimetri) | `(998,4 ± 3,7)` vs `(998,2 ± 1,8) kg/m³`, $E_n = 0{,}06 \le 1$ |
| Koefisien debit Venturi ISO 5167 ($\beta = 0{,}500$) | `0,9805 ± 0,0053` ($R^2 = 0{,}99990$, intersep `-0,70 ± 1,99 mL/s`) |
| Rugi tekanan permanen (`Q = 0,9554 L/s`) | Venturi `0,450 kPa` (`10%`) vs Orifis `8,512 kPa` (`73,2%`, `18,9x`) |
| Galat ODE pengosongan tangki ($\Delta t = 5\text{ s}$) | RK4 `1,11e-6 mm` (orde `4,02`) vs Euler `2,043 mm` (orde `1,00`) |
| Uji silang $C_{d,0}$ orifis kuras (Transien vs Tunak) | `0,6187 ± 0,0043` vs `0,6143 ± 0,0059`, $E_n = 0{,}60 \le 1$ |
| Ketidakpastian GUM vs Monte Carlo (`N = 10.000`) | `(0,9554 ± 0,0077) L/s` ($u_{\text{rel}} = 0{,}81\%$), beda std `1,06%` |

---

### Isi Repositori

```text
.
├── README.md
├── requirements.txt
├── src/
│   └── fluid_simulation.py                # Simulasi penuh (MPX5010DP, Simpson, ISO 5167, Kavitasi, RK4, En, GUM, MC)
├── data/
│   ├── hydrostatics_calibration.csv       # Data kalibrasi level hidrostatik (3 siklus naik–turun–naik)
│   ├── venturi_calibration.csv            # Data kalibrasi meter Venturi ISO 5167 vs gravimetri
│   ├── tank_draining_log.csv              # Rekaman h(t) pengosongan tangki via sensor virtual
│   └── results_summary.json               # Seluruh hasil numerik, galat model, En, GUM, & Monte Carlo
├── figures/                               # 5 grafik publikasi (.png 300 DPI dan .pdf vektor)
└── paper/
    ├── main.tex                           # Naskah jurnal IEEEtran 2-kolom (Bahasa Indonesia)
    └── references.bib                     # Daftar pustaka BibTeX (16 rujukan jurnal & standar)
```

---

### Menjalankan Simulasi & Kompilasi Laporan

Semua perhitungan numerik ditulis murni memakai `numpy` dan `matplotlib`.

```bash
pip install -r requirements.txt

# Menyimpan data CSV/JSON dan 5 grafik ke figures/
python src/fluid_simulation.py --lang id

# Tambahkan --show jika ingin membuka jendela grafik langsung di layar
python src/fluid_simulation.py --lang id --show

# Gunakan --lang en untuk mengubah label seluruh grafik ke Bahasa Inggris
python src/fluid_simulation.py --lang en
```

Untuk menghasilkan PDF laporan jurnal, unggah `paper/main.tex`, `paper/references.bib`, dan seluruh berkas `figures/*.pdf` ke **Overleaf**, lalu kompilasi dengan **pdfLaTeX**.
