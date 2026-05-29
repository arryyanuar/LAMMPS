# Logbook Simulasi Dinamika Molekuler LAMMPS
**Tanggal:** 24 Mei 2026  
**Project:** Simulasi PVA-PLA / PVP / Campuran Multi-Molekul  
**Status:** ✅ Packing Selesai — Sistem Besar 14.810 Atom (10 PLA 20-mer + 10 PVP 20-mer + 4 Pep + 4 Gula + 3000 Air, Box 80Å)

---

## 📌 Aktivitas & Pemecahan Masalah Baru

### 1. Instalasi Packmol & Open Babel
* **Aktivitas:** Menginstal package **Packmol** dan **Open Babel** langsung di sistem Ubuntu lokal pengguna agar dapat diakses dari command line.
* **Tujuan:** 
  * Open Babel digunakan untuk men-generate koordinat 3D realistis molekul polimer/oligomer baru secara otomatis dari string SMILES kimia.
  * Packmol digunakan untuk mencampur dan mengemas molekul-molekul tersebut ke dalam satu kotak simulasi.

### 2. Pembuatan Struktur 3D Molekul Baru (Mengganti Placeholder)
Menggunakan Open Babel (`obabel`) dengan optimasi gaya medan 3D (`--gen3d`) untuk membuat file PDB/XYZ dari masing-masing molekul:
* **PVA 20-mer** (20 unit Polyvinyl alcohol):
  * SMILES: `CC(O)CC(O)...` (20 unit)
  * File output: [pva_20mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pva_20mer.pdb) (142 atom)
* **Oligopeptida** (Penta-alanine / 5 unit Alanin):
  * SMILES: `CC(N)C(=O)NC(C)C(=O)...` (5 unit)
  * File output: [oligopeptida.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/oligopeptida.pdb) (53 atom)
* **Oligosakarida** (Maltotetraose / 4 unit Glukosa):
  * SMILES: `OC1C(O)C(OC2C(O)C(O)...` (4 unit)
  * File output: [gula_oligo.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/gula_oligo.pdb) (87 atom)

### 3. Konversi ke Format LAMMPS & Uji Coba Mandiri (Individual Validation)
Semua file PDB yang di-generate memiliki rekaman `CONECT` lengkap. Menggunakan script `xyz2lammps.py`, ketiganya berhasil dikonversi ke format `.data` LAMMPS:
* [pva_20mer.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/pva_20mer.data)
* [oligopeptida.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/oligopeptida.data)
* [gula_oligo.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/gula_oligo.data)

Masing-masing molekul diuji secara individual di LAMMPS selama 10.000 langkah (NVT, 300K, timestep 1.0 fs dengan SHAKE C-H) dan **semuanya berhasil berjalan dengan sangat stabil**:
* **PVP 10-mer**: Sukses (`pvp_traj.lammpstrj` dibuat).
* **PVA 20-mer**: Sukses (`pva_traj.lammpstrj` dibuat).
* **Oligopeptida**: Sukses (`oligopeptida_traj.lammpstrj` dibuat).
* **Oligosakarida**: Sukses (`gula_oligo_traj.lammpstrj` dibuat).

### 4. Pengemasan Campuran 4 Molekul dengan Packmol
* **Metode:** Membuat file input Packmol [pack.inp](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pack.inp) untuk mencampur **5 molekul dari masing-masing 4 tipe molekul** (Total: 20 rantai molekul, **2270 atom**) ke dalam satu kotak kubus berukuran **45 Å**.
* **Eksekusi:** Menjalankan Packmol berhasil merapatkan sistem dengan toleransi jarak minimal 2.0 Å.
* **Output:** Menghasilkan file struktur campuran [packed_mixture.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/packed_mixture.pdb) yang kemudian dikonversi menjadi [packed_mixture.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_mixture.data) (2270 atom, 2320 bonds, 4380 angles, 6845 dihedrals).

### 5. Running Simulasi Campuran (Packed Mixture) di LAMMPS
* **Eksekusi:** Simulasi dijalankan selama 10.000 langkah menggunakan CPU dengan skema stabilitas NVT dan SHAKE.
* **Hasil:** 
  * Berhasil disimulasikan 100% tanpa error dalam **`27.01` detik**.
  * Nilai temperatur rata-rata stabil pada **300 K**.
  * File output trajektori resolusi tinggi **[packed_mixture_traj.lammpstrj](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/packed_mixture_traj.lammpstrj)** (34.4 MB) berhasil dibuat dan siap divisualisasikan di OVITO.

### 6. Script Otomatisasi Pembuatan Struktur 3D & Konversi LAMMPS
Telah dibuat script [generate_molecule.py](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/generate_molecule.py) untuk mengotomatiskan seluruh proses:
1. Membaca/menerima SMILES kimia (dari preset atau input custom).
2. Menjalankan Open Babel (`obabel`) untuk optimasi geometri 3D (output PDB & XYZ).
3. Mengonversi hasilnya menjadi file data LAMMPS `.data` secara otomatis (memanfaatkan script `xyz2lammps.py`).

**Contoh Penggunaan:**
* Untuk men-generate dari preset (contoh: mengganti placeholder `pla_monomer`):
  ```bash
  python generate_molecule.py --name pla_monomer
  ```
* Untuk melihat semua preset yang tersedia:
  ```bash
  python generate_molecule.py --list-presets
  ```
* Untuk men-generate molekul kustom dari SMILES:
  ```bash
  python generate_molecule.py --name nama_kustom --smiles "SMILES_STRING"
  *Status:* Sukses dijalankan untuk mengganti seluruh placeholder (`pva_monomer`, `pla_monomer`, dan `tip3p_water`). File PDB, XYZ, dan `.data` LAMMPS untuk ketiga molekul ini sekarang telah ter-generate dengan benar dan siap digunakan dalam simulasi!

### 7. Penambahan Molekul Air (Solvasi Campuran 4 Molekul & Penerapan Force Field)
* **Metode:** Membuat file input Packmol baru [pack_solvated.inp](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pack_solvated.inp) untuk mencampur **5 rantai dari masing-masing 4 tipe molekul polimer/oligomer** bersama **1500 molekul air TIP3P** ke dalam kotak kubik berukuran **45 Å** (Total: **6770 atom**).
* **Eksekusi:** Menjalankan Packmol berhasil merapatkan sistem campuran terlarut ini.
* **Force Field Realistis (LJ & Elektrostatik):**
  * Tipe atom menggunakan parameter Lennard-Jones spesifik (C, N, O, H) di [charmm_ff.params](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/topologi/charmm_ff.params) dan potensial interaksi `lj/cut/coul/long`.
  * Muatan parsial polimer dihitung dengan metode **Gasteiger** menggunakan Open Babel, sedangkan air TIP3P dipaksa menggunakan muatan parsial standar model ($q_O = -0.834$, $q_H = +0.417$).
  * Grouping ID Molekul untuk air di-handle secara dinamis di `xyz2lammps.py` agar kompatibel dengan `fix shake`.
* **Output & Konversi:** 
  * File PDB [packed_solvated.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/packed_solvated.pdb) di-generate oleh Packmol.
  * Diubah menjadi `.mol2` untuk kalkulasi muatan, lalu dikonversi menjadi file data LAMMPS baru **[packed_solvated.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_solvated.data)** dengan partial charges yang lengkap dan valid.
* **File Input Simulasi Baru:** File input LAMMPS **[in.solvated](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/in.solvated)** menggunakan solver elektrostatik jangka panjang **PPPM** (`kspace_style pppm`).
* **Hasil Simulasi Uji Coba (NVT, 300K):** Berhasil dijalankan di LAMMPS selama 10.000 langkah (56.85 detik menggunakan 4 core CPU). Sistem sangat stabil, dengan suhu stabil di ~300 K dan tanpa error *shake* / *coulomb*.

---

## 🚀 Ringkasan File & Folder Project Saat Ini:
* **Script & File Input Utama**:
  * [generate_molecule.py](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/generate_molecule.py) (Generator 3D molekul & LAMMPS data otomatis)
  * [xyz2lammps.py](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/xyz2lammps.py) (Konverter XYZ/PDB ke data LAMMPS dengan Molecule ID & Muatan)
  * [in.pvp](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/in.pvp) (File input simulasi PVP 10-mer)
  * [in.solvated](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/in.solvated) (File input simulasi campuran terlarut air dengan PPPM)
* **`molekul/pdb/`**:
  * [pvp_10mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pvp_10mer.pdb) (PVP 10-mer)
  * [pva_20mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pva_20mer.pdb) (PVA 20-mer)
  * [oligopeptida.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/oligopeptida.pdb) (Oligopeptide)
  * [gula_oligo.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/gula_oligo.pdb) (Oligosaccharide)
  * [pla_monomer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pla_monomer.pdb) (PLA Monomer - Hasil Real 3D)
  * [pva_monomer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pva_monomer.pdb) (PVA Monomer - Hasil Real 3D)
  * [tip3p_water.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/tip3p_water.pdb) (TIP3P Water - Hasil Real 3D)
  * [packed_mixture.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/packed_mixture.pdb) (Campuran 4 polimer tanpa air)
  * [packed_solvated.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/packed_solvated.pdb) (Campuran 4 polimer + 1500 air)
* **`molekul/data/`**:
  * File `.data` LAMMPS untuk masing-masing molekul dan file campuran ([packed_mixture.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_mixture.data), [packed_solvated.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_solvated.data)).
* **Root Folder (File Trajektori untuk OVITO)**:
  * [packed_mixture_traj.lammpstrj](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/packed_mixture_traj.lammpstrj) (Animasi campuran 4 molekul - 500 frame).
  * [packed_solvated_traj.lammpstrj](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/packed_solvated_traj.lammpstrj) (Animasi campuran 4 molekul + 1500 air - 500 frame).
  * Trajektori individual masing-masing molekul.
  * [packed_custom_solvated_traj.lammpstrj](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/packed_custom_solvated_traj.lammpstrj) (Animasi campuran kustom baru - 20 frame).

### 8. Packing & Simulasi Sistem Campuran Kustom Baru (2 PLA, 4 PVP, 1 Oligopeptida, 1 Oligosakarida, 1000 Air)
* **Aktivitas:** Berhasil membuat konfigurasi packing campuran kustom dengan program otomatis `pack_and_convert.py` dan melakukan uji coba run LAMMPS.
* **Jumlah Molekul & Atom:**
  * PLA Monomer = 2
  * PVP 10-mer = 4
  * Oligopeptida = 1
  * Oligosakarida = 1
  * Air (TIP3P) = 1000
  * Total Atom = 3852
* **Proses Pengepakan (Packing) & Konversi:**
  * Packmol sukses memasukkan semua molekul ke dalam box $45 \times 45 \times 45$ Å³.
  * Open Babel berhasil menghitung muatan parsial Gasteiger untuk polimer organik, dan script `xyz2lammps.py` berhasil menerapkan muatan TIP3P ($q_O = -0.834$, $q_H = +0.417$) serta mengelompokkan ID Molekul air secara dinamis.
  * Menghasilkan berkas data LAMMPS yang valid: [packed_custom_solvated.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_custom_solvated.data).
* **Hasil Simulasi Uji Coba LAMMPS:**
  * Simulasi dijalankan menggunakan input script baru [in.custom_solvated](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/in.custom_solvated) dengan PPPM (`kspace_style pppm`) dan SHAKE.
  * Minimisasi energi berhasil mengonvergensikan sistem dengan lancar (Energi akhir: -14524.67 kcal/mol).
  * Run dinamika molekuler NVT pada 300 K selama 1000 langkah berhasil diselesaikan tanpa ada *unstable behavior*, *shake error*, maupun masalah Coulomb.
  * Temperatur sistem sangat stabil pada nilai target (~300 K).
  * Menghasilkan file trajektori [packed_custom_solvated_traj.lammpstrj](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/packed_custom_solvated_traj.lammpstrj) yang siap divisualisasikan di OVITO.

### 9. Pembuatan Molekul PLA 20-mer & PVP 20-mer (Rantai Panjang)
* **Aktivitas:** Membuat struktur 3D monomer baru dengan rantai polimer lebih panjang (20-mer) menggunakan `generate_molecule.py` berbasis SMILES dan Open Babel `--gen3d`.
* **PLA 20-mer:**
  * SMILES: Rantai poli(asam laktat) 20 unit (`CC(OC(=O)...)`)
  * File output: [pla_20mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pla_20mer.pdb) (~180 atom, 27.9 KB)
* **PVP 20-mer:**
  * SMILES: Rantai polivinilpirolidon 20 unit
  * File output: [pvp_20mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pvp_20mer.pdb) (~360 atom, 52.1 KB)
* **Catatan:** File PDB 20-mer ini ditambahkan ke mapping `MOL_PATHS` di dalam `pack_and_convert.py` (argumen `--pla_20mer` dan `--pvp_20mer`).

---

### 10. Permintaan Komposisi Sistem Besar & Bug Ditemukan
* **Komposisi yang diminta:**

  | Molekul | Jumlah |
  |---------|--------|
  | PLA 20-mer | 10 molekul |
  | PVP 20-mer | 10 molekul |
  | Oligopeptida | 4 molekul |
  | Oligosakarida | 4 molekul |
  | Air (TIP3P) | 3000 molekul |
  | **Total estimasi** | **~30.000+ atom** |

* **Bug #1 – `check_dependencies()` hang:** Script awalnya memanggil `subprocess.run(["packmol", "--help"])` untuk memeriksa instalasi, namun Packmol tidak mendukung flag `--help` dan menunggu *stdin* tanpa batas — menyebabkan script *hang* permanen.
  * **Perbaikan:** Diganti dengan `shutil.which("packmol")` yang hanya mengecek keberadaan binary di `PATH` tanpa menjalankan program.

* **Bug #2 – `pkill` interrupt konversi obabel:** Saat proses Packmol dihentikan paksa dengan `pkill`, sinyal `Ctrl+C` juga ter-*propagate* ke proses `obabel` yang sedang berjalan di langkah berikutnya, menyebabkan file `packed_custom_solvated.xyz` **kosong (0 byte)**.
  * **Perbaikan:** Konversi dijalankan ulang secara manual step-by-step setelah proses bersih.

* **Bug #3 – Box terlalu kecil (52Å → overtime):** Box 52Å memberikan packing density ~90% untuk sistem sebesar ini — terlalu padat sehingga Packmol tidak dapat menemukan solusi valid dalam waktu wajar (berjalan >7 menit tanpa selesai).
  * **Analisis:** Volume total molekul ~126.500 Å³. Untuk density ideal 25–40%, dibutuhkan box minimal 68–80 Å.
  * **Perbaikan:** Box diperbesar ke **80 × 80 × 80 Å** (volume 512.000 Å³, density ~25%). Packmol berhasil selesai dalam **hitungan detik**.

---

### 11. Packing Sistem Besar — Box 80Å (🔄 Dalam Proses)
* **Perintah yang dijalankan:**
  ```bash
  ./pack_and_convert.py --pla_20mer 10 --pvp_20mer 10 --pep 4 --gula 4 --water 3000 --box 80.0 --tolerance 2.0 --out packed_custom_solvated
  ```
* **Input Packmol:** [packed_custom_solvated.inp](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/packed_custom_solvated.inp)
* **Progress:**
  * ✅ `[1/4]` Packmol selesai — PDB 1.5MB dihasilkan (box 80×80×80 Å)
  * ✅ `[2/4]` Konversi PDB → XYZ selesai (709 KB, 14.810 atom)
  * ✅ `[3/4]` Konversi PDB → MOL2 + muatan Gasteiger selesai (1.4 MB)
  * ✅ `[4/4]` Konversi XYZ+PDB → LAMMPS `.data` selesai

* **Verifikasi File Data LAMMPS** (`packed_custom_solvated.data`, 1.5 MB, 53.522 baris):

  | Parameter | Nilai |
  |-----------|-------|
  | Total atom | **14.810** |
  | Bonds | 8.790 |
  | Angles | 12.830 |
  | Dihedrals | 17.058 |
  | Tipe atom | 4 (C, N, O, H) |
  | Dimensi box | −10 → 90 Å (semua sumbu) |
  | Muatan Gasteiger | ✅ Ter-assign (contoh: C=-0.0285, O=-0.3809, C=+0.3365) |

* **Catatan Bug `awk` verifikasi:** Skrip awk awal memeriksa kolom `$5` (bukan `$4`) untuk muatan, menyebabkan laporan "muatan semua nol" yang keliru. Muatan sebenarnya ada di kolom ke-4 (format: `atom_id mol_id atom_type charge x y z`).

* **File output yang diharapkan:**
  * [packed_custom_solvated.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/packed_custom_solvated.pdb)
  * [packed_custom_solvated.xyz](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/xyz/packed_custom_solvated.xyz)
  * [packed_custom_solvated.mol2](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/mol2/packed_custom_solvated.mol2)
  * [packed_custom_solvated.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_custom_solvated.data) (LAMMPS — akan diupdate setelah selesai)

---

## 🚀 Ringkasan File & Folder Project (Update 24 Mei 2026)
* **Script Otomasi Packing:**
  * [pack_and_convert.py](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/pack_and_convert.py) — packing + konversi LAMMPS satu langkah. Mendukung argumen: `--pla`, `--pla_20mer`, `--pvp`, `--pvp_20mer`, `--pep`, `--gula`, `--water`, `--pva`, `--box`, `--tolerance`, `--out`.
* **File PDB Molekul Dasar (Baru):**
  * [pla_20mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pla_20mer.pdb) (PLA 20-mer)
  * [pvp_20mer.pdb](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/pdb/pvp_20mer.pdb) (PVP 20-mer)
* **File Simulasi:**
  * [in.custom_solvated](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/in.custom_solvated) — Input LAMMPS untuk sistem campuran kustom besar (PPPM + SHAKE + NVT)

---

## 12. Simulasi LAMMPS Berhasil — 24 Mei 2026

**Status: ✅ SELESAI**

### Error yang Ditemui & Diperbaiki

| # | Error | Penyebab | Solusi |
|---|-------|----------|--------|
| 1 | `Lost atoms` (step 300) | Timestep 1.0fs + NVT 300K langsung | Protokol multi-fase + `nve/limit` |
| 2 | `Bond atoms missing` (step 243) | Ghost atom comm zone < panjang bond polimer di MPI | `comm_modify cutoff 20.0` |

### Protokol Akhir (v3) yang Berhasil
1. **Minimisasi 1** — CG 5000 iterasi (konvergensi energi 1e-4)
2. **Minimisasi 2** — CG lebih ketat 5000 iterasi (konvergensi 1e-6)
3. **NVE/limit** — 2000 step, max-move 0.05 Å/step (relaksasi pelan)
4. **Pemanasan** — NVT 50K→300K, 10.000 step, Δt=0.5 fs
5. **Equilibrasi** — NVT 300K, 10.000 step, Δt=0.5 fs
6. **Produksi** — NVT 300K, 10.000 step, dump setiap 20 step

### Hasil Simulasi Produksi

| Parameter | Nilai |
|-----------|-------|
| Total wall time | **5 menit 46 detik** (4 core MPI) |
| Performance | 3.74 ns/day (86.6 step/s) |
| Suhu rata-rata | ~300 K (stabil, fluktuasi ±5K) |
| Energi pair akhir | −384.167 kcal/mol |
| Energi total akhir | −352.194 kcal/mol |
| Total frame trajektori | 500 frame (10.000 step / dump 20) |
| Dangerous neighbor builds | 0 ✅ |

### File Output

* [packed_custom_solvated_traj.lammpstrj](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/packed_custom_solvated_traj.lammpstrj) — Trajektori 500 frame
* [packed_custom_solvated_final.data](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/molekul/data/packed_custom_solvated_final.data) — Konfigurasi akhir
* [log_custom_solvated_v3.txt](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/log_custom_solvated_v3.txt) — Log lengkap simulasi

### Folder output_VMD (untuk Visualisasi)

Folder [`output_VMD/`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/output_VMD/) berisi pasangan file siap dibuka di VMD:

* `packed_custom_solvated.pdb` — Struktur referensi (topologi)
* `packed_custom_solvated_traj.lammpstrj` — Trajektori LAMMPS
* `README_VMD.md` — Panduan cara membuka di VMD

**Cara buka di VMD:**
```
cd output_VMD
vmd packed_custom_solvated.pdb -lammpstrj packed_custom_solvated_traj.lammpstrj
```

---

## 13. Perbaikan Visualisasi VMD (Garis Periodik & Box Simulasi) — 24 Mei 2026

### Masalah Visual & Solusi

1. **Garis-Garis Panjang Melintasi Kotak (Periodic Bond Artifacts)**
   * **Penyebab:** Koordinat atom yang disimpan adalah *wrapped* (`x y z`). Ketika molekul/atom melintasi batas periodik, VMD tetap menggambar ikatan antara atom di dalam box dengan atom yang menyeberang, menghasilkan garis lurus yang panjang.
   * **Solusi Permanen:** Mengubah opsi `dump` di file input LAMMPS [`in.custom_solvated`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/inputs/in.custom_solvated) agar menyimpan koordinat *unwrapped* (`xu yu zu`).
   * **Solusi Cepat di VMD:** Jalankan perintah `pbc unwrap -all` di Tk Console.

2. **Kotak Simulasi Tidak Terlihat**
   * **Solusi:** Menjalankan perintah `pbc set` untuk menentukan ukuran box dan `pbc box -on` untuk menampilkannya.

3. **Warna Tk Console Sulit Dibaca (Teks Biru di Latar Gelap)**
   * **Solusi:** Menyesuaikan warna teks konsol menjadi putih dengan latar hitam menggunakan konfigurasi Tk widget.

### Script Setup Visualisasi VMD
Telah dibuat skrip pembantu [`outputs/vmd/setup_vmd.tcl`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/outputs/vmd/setup_vmd.tcl) yang secara otomatis melakukan hal berikut:
1. Mengubah skema warna Tk Console agar nyaman dibaca (teks putih, latar hitam, font Courier).
2. Menghilangkan efek garis periodik (`pbc unwrap -all`).
3. Mengatur dan menggambar box simulasi 100×100×100 Å berwarna kuning (`pbc set` & `pbc box -on`).
4. Mengubah representasi default ke `Lines` dengan pewarnaan berdasarkan `Name`.
5. Mereset dan memposisikan kamera ke tengah sistem (`display resetview`).

**Cara Menggunakan Skrip TCL di VMD:**
* **Metode 1 (Tk Console):** Jalankan perintah `source setup_vmd.tcl`
* **Metode 2 (Menu GUI):** Buka menu **File → Load Visualization State**, lalu pilih `setup_vmd.tcl`.
* **Metode 3 (Terminal):** Buka VMD dengan argumen script:
  ```bash
  vmd packed_custom_solvated.pdb -lammpstrj packed_custom_solvated_traj.lammpstrj -e setup_vmd.tcl
  ```

---

## 14. Reorganisasi & Perapihan Direktori Proyek — 24 Mei 2026

**Status: ✅ SELESAI**

Untuk membuat repositori mudah dipahami, dibagikan, dan digunakan kembali oleh peneliti lain, struktur proyek dirapikan sebagai berikut:

### Struktur Direktori Baru
- `scripts/`: Semua skrip pembantu Python (`generate_molecule.py`, `pack_and_convert.py`, `xyz2lammps.py`).
- `inputs/`: Semua berkas input kontrol LAMMPS (`in.custom_solvated`, `in.solvated`, `in.pvp`, `test_run.in`, `master.in`).
- `outputs/`: Folder keluaran simulasi, dibagi menjadi:
  - `logs/`: Berkas log simulasi (`log_custom_solvated_v*.txt`, `log.lammps`, dsb.).
  - `trajectories/`: Semua berkas lintasan gerak atom (`*.lammpstrj`).
  - `vmd/`: Berkas siap visualisasi VMD (`setup_vmd.tcl`, `packed_custom_solvated.pdb`, `packed_custom_solvated_traj.lammpstrj`).
- `README.md`: Dibuat dari nol sebagai panduan lengkap alur kerja (prasyarat, langkah running, visualisasi).

### Perubahan Kode Terkait Jalur File (Paths)
1. **Input LAMMPS (`inputs/in.*`):**
   * Baris perintah `dump` telah dialihkan untuk menyimpan file langsung ke folder output yang rapi:
     ```
     dump traj all custom 20 outputs/trajectories/packed_custom_solvated_traj.lammpstrj id mol type xu yu zu
     ```
2. **File README Visualisasi VMD (`outputs/vmd/README_VMD.md`):**
   * Diperbarui dan dikelompokkan bersama berkas visualisasi.
3. **Pembersihan Root:**
   * Menghapus file sampah profil compiler (`default.profraw`, `ReadMe.txt`) dan memindahkan file log/trajectory yang mengotori root directory.
4. **Pembuatan `.gitignore`:**
   * Ditambahkan berkas [`.gitignore`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/.gitignore) di root direktori untuk mem-bypass pelacakan otomatis seluruh berkas output besar (`*.lammpstrj`, `outputs/trajectories/`, `outputs/logs/`), folder uji coba sementara (`scratch/`), berkas cache Python (`__pycache__/`), serta **seluruh isi direktori `molekul/`** (termasuk molekul tunggal dasar dan hasil packing). Hal ini memungkinkan pengguna lain untuk men-generate dan mengustomisasi database struktur molekul mereka sendiri dari awal menggunakan skrip Python yang telah disediakan.
5. **Dokumentasi Kustomisasi & Keterbatasan:**
   * Berkas dokumentasi detail sebelumnya dipindahkan ke [`README_OLD.md`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/README_OLD.md). Berkas [`README.md`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/README.md) diisi dengan panduan singkat (Quick Start) versi 0.1 untuk menjalankan simulasi secara cepat. Petunjuk kustomisasi unsur kimia baru (seperti Sulfur `S`, Fosfor `P`, atau ion) dan konfigurasi BFS ID molekul didokumentasikan di berkas `README_OLD.md`.

---

## 15. Pembuatan Skrip Generator Polimer Dinamis (generate_polymer.py) — 24 Mei 2026

**Status: ✅ SELESAI**

Untuk mengatasi kesulitan penulisan representasi SMILES secara manual untuk rantai polimer yang panjang (misalnya 30-mer, 50-mer, dsb.), telah dibuat alat otomatisasi baru:

### Skrip Generator Polimer Dinamis
* **File:** [`scripts/generate_polymer.py`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/scripts/generate_polymer.py) (telah dikonfigurasi agar executable via `chmod +x`).
* **Fitur Utama:**
  1. Menerima argumen tipe polimer (`pla`, `pva`, `pvp`, atau `pep` untuk polyalanine peptide).
  2. Menerima parameter panjang monomer secara dinamis (`-n` atau `--length`).
  3. Membangun string SMILES yang valid dengan struktur unit berulang yang akurat dan auto-capping di ujung rantai.
  4. Terintegrasi langsung dengan modul `generate_molecule.py` untuk mengoptimalkan geometri 3D (MMFF94 force field) dan mengonversinya langsung ke format koordinat PDB, XYZ, dan file data LAMMPS `.data`.

### Contoh Uji Coba Berhasil
Telah dicoba pembuatan rantai polimer PLA 5-mer dengan perintah:
```bash
python3 scripts/generate_polymer.py --type pla -n 5
```
*Hasil berhasil dioptimalkan dan menghasilkan `molekul/pdb/pla_5mer.pdb` serta `molekul/data/pla_5mer.data` tanpa galat.*

### Pembaruan Panduan Pengguna
Langkah-langkah penggunaan generator polimer dinamis ini telah ditambahkan secara rapi di dalam [`README.md`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/README.md) dan [`README_OLD.md`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/README_OLD.md).



