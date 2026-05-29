# Logbook Eksperimen: Conical_2 — Microneedle Polimer Konik

**Direktori:** `/EKSPERIMEN/LAMMPS/simulasi_pva_pla/Conical_2/`  
**Tujuan:** Simulasi microneedle berbentuk kerucut (conical) dari campuran PVP + PLA + Leuprolide + Trehalose + Air TIP3P, mulai dari pembentukan (*curing*) hingga disolusi.

---

## Komposisi Sistem

| Komponen | Tipe | Jumlah | Keterangan |
|---|---|---|---|
| PVP 30-mer | Polimer matriks | 10 molekul | Polivinilpirolidon, hidrifilik |
| PLA 30-mer | Polimer matriks | 10 molekul | Asam polilaktat, biodegradabel |
| Leuprolide | Oligopeptida (obat) | 20 molekul | Agonis GnRH, diambil dari PubChem |
| Trehalose | Oligosakarida (eksipien) | 20 molekul | Pelindung molekul obat |
| Air TIP3P (dalam kerucut) | Pelarut | 3000 molekul | Diinjeksi langsung ke dalam kerucut |
| Air TIP3P (luar kerucut) | Pelarut (solvasi) | 5000 molekul | Dipak oleh `pack_hydration.py` |

**Total sistem akhir:** ~27,170 atom

---

## Geometri Kerucut

| Parameter | Nilai |
|---|---|
| Pusat XY | (50, 50) Å |
| Z bawah (ujung) | 10 Å |
| Z atas (alas) | 90 Å |
| Radius bawah | 15 Å |
| Radius atas | 45 Å |
| Volume kerucut | ~245,000 Å³ |
| Box simulasi | 100 × 100 × 100 Å |

> **Catatan desain:** Air hanya mengekspos sisi konik, **bukan bagian alas** (z = 90 Å ke atas). Pembatasan dilakukan di `pack_hydration.py` dengan `inside box 0 0 0 100 100 90.0`.

---

## Pipeline Simulasi

```
[1] pack_curing.py       → microneedle_dry_with_water.data
[2] in.curing (LAMMPS)   → microneedle_cured.data + microneedle_cured.pdb
[3] pack_hydration.py    → microneedle_solvated.data
[4] in.dissolution (LAMMPS) → trajektori disolusi
[5] analyze_dissolution.py  → plot & CSV analisis
```

---

## Catatan Harian

---

### 2026-05-24 — Inisialisasi & Desain Sistem

**Status:** 🟡 Sedang berjalan

#### Keputusan Arsitektur

- **Masalah Conical (sebelumnya):** Pendekatan pertama (`Conical/`) mencoba memotong molekul secara matematis untuk membentuk kerucut → merusak ikatan kovalen. Dihentikan.
- **Solusi Conical_2:** Gunakan **silinder bertumpuk** (Packmol) yang mengisi volume kerucut, lalu kompres dengan `wall/region cone` di LAMMPS. Molekul tetap utuh.

#### Mengapa Penambahan Air ke Sistem Kering?

User meminta 3000 molekul TIP3P **dimasukkan ke dalam kerucut** (bukan hanya di luar). Ini memodelkan microneedle yang sudah mengabsorpsi air dari kulit — lebih realistis secara fisiologis. Air di luar (5000 mol) dari `pack_hydration.py` tetap ditambahkan untuk lingkungan solvasi.

#### Masalah Konvergensi Packmol

| Percobaan | Strategi | Hasil |
|---|---|---|
| Run 1 | Polimer + Air 3000 dalam 1 Packmol | ❌ Tidak konvergen setelah >39 menit |
| Run 2 | Polimer saja, air via Packmol silinder kecil | ❌ Masih terlalu padat |
| Run 3 ✓ | **2 tahap:** Polimer via Packmol, air via Python injection | ✅ Berjalan |

#### Strategi Injeksi Air (Python)

- Fungsi `inject_water_into_cone()` dalam `pack_curing.py`
- Posisi O acak dalam kerucut (seed=42, reproducible)
- Clash check: jarak minimum > 2.5 Å dari semua atom yang ada
- Tidak bergantung pada Packmol → estimasi waktu < 60 detik
- Output: `molekul/pdb/microneedle_dry_with_water.pdb`

#### Parameter Force Field (CHARMM-like, simplified)

- `bond_style harmonic`: K=300 (C-C), K=400 (C-H)
- `pair_style lj/cut/coul/long 10.0`: TIP3P O: ε=0.1521, σ=3.1507 Å
- Muatan parsial: Gasteiger (Open Babel)
- Elektrostatik jangka panjang: PPPM (1e-4)

---

#### File yang Telah Dibuat

| File | Status | Keterangan |
|---|---|---|
| `pack_curing.py` | ✅ Selesai | Pack kering + injeksi air |
| `in.curing` | ✅ Selesai | 5 fase: minimize → NVE/lim → heat → anneal → eq |
| `pack_hydration.py` | ✅ Selesai | Solvasi luar kerucut (5000 air) |
| `in.dissolution` | ✅ Selesai | Disolusi NVT 300K, 20,000 step |
| `analyze_dissolution.py` | ✅ Selesai | 7 parameter analisis, output PNG+CSV |

#### Eksekusi Aktif

| Waktu | Command | Status |
|---|---|---|
| 20:09 | `python3 Conical_2/pack_curing.py` | 🟡 Running (Packmol dry ~2 mnt) |

---

### TODO — Langkah Berikutnya

- [ ] Tunggu `pack_curing.py` selesai → cek log konvergensi
- [ ] Jalankan `in.curing` (LAMMPS, ~30 mnt):
  ```bash
  mpirun -np 4 lmp -in Conical_2/in.curing -log Conical_2/log_curing.txt
  ```
- [ ] Jalankan `pack_hydration.py` (setelah curing):
  ```bash
  python3 Conical_2/pack_hydration.py
  ```
- [ ] Jalankan `in.dissolution` (LAMMPS, ~60 mnt):
  ```bash
  mpirun -np 4 lmp -in Conical_2/in.dissolution -log Conical_2/log_dissolution.txt
  ```
- [ ] Jalankan analisis:
  ```bash
  python3 Conical_2/analyze_dissolution.py \
      --traj outputs/trajectories/microneedle_dissolution.lammpstrj \
      --data molekul/data/microneedle_solvated.data \
      --out Conical_2/analysis_results/
  ```
- [ ] Visualisasi VMD setiap tahap
- [ ] Update `Methods.md` dengan parameter final

---

## Konfigurasi Sistem Lengkap

```python
# Cone geometry
XC, YC = 50.0, 50.0      # Å
Z_START, Z_END = 10.0, 90.0  # Å
R_START, R_END = 15.0, 45.0  # Å

# Komposisi
PVP_30mer    = 10 mol
PLA_30mer    = 10 mol
Leuprolide   = 20 mol
Trehalose    = 20 mol
Water_inside = 3000 mol (TIP3P, di dalam kerucut)
Water_outside= 5000 mol (TIP3P, di luar kerucut)

# Protokol curing (in.curing)
# Fase 1: NVE/limit 2000 step (relaksasi)
# Fase 2: NVT 50→500K, 10000 step (heating + kompresi)
# Fase 3: NVT 500K, 5000 step (equilibrasi panas)
# Fase 4: NVT 500→300K, 10000 step (annealing)
# Fase 5: NVT 300K, 5000 step (equilibrasi akhir)
# Cone shrink: r_low 15→12, r_high 45→36 Å

# Protokol dissolution (in.dissolution)
# Timestep: 0.5 fs
# Equilibrasi air (jarum beku): 5000 step
# Equilibrasi sistem utuh: 5000 step
# Produksi NVT 300K: 20000 step = 10 ps
# Dump setiap 100 step (100 frame total)
```

---

*Logbook ini diperbarui secara manual. Catat setiap hasil run dan keputusan penting.*
