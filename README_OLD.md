# Simulasi Campuran PVA-PLA / PVP / Biomolekul dengan LAMMPS

Repositori ini berisi alur kerja lengkap untuk mensimulasikan campuran polimer (**PLA 20-mer**, **PVP 20-mer**), biomolekul (**Oligopeptida**, **Oligosakarida**), dan pelarut (**Air TIP3P**) menggunakan kombinasi **Packmol**, **Open Babel**, dan **LAMMPS**.

---

## 📂 Struktur Direktori

Struktur proyek telah dirapikan untuk memudahkan penggunaan dan pemahaman:

```
simulasi_pva_pla/
├── scripts/                  # Skrip Python untuk persiapan sistem
│   ├── generate_molecule.py  # Membuat koordinat 3D molekul tunggal dari SMILES
│   ├── generate_polymer.py   # Skrip dinamis generator polimer N-mer
│   ├── pack_and_convert.py   # Pipeline otomatis: Packing -> Muatan -> LAMMPS .data
│   └── xyz2lammps.py         # Mengonversi koordinat XYZ+PDB ke format LAMMPS
├── inputs/                   # Berkas input kontrol LAMMPS (.in)
│   ├── in.custom_solvated    # Input utama sistem campuran besar (14.810 atom)
│   ├── in.solvated           # Input pengujian campuran terlarut medium
│   ├── in.pvp                # Input pengujian sistem PVP 10-mer murni
│   └── test_run.in           # Uji coba fungsionalitas gaya dihedral CHARMM
├── molekul/                  # Database struktur molekul (intermediat)
│   ├── pdb/                  # Struktur PDB molekul dasar & hasil packing
│   ├── xyz/                  # Koordinat geometri Cartesian (.xyz)
│   ├── mol2/                 # Struktur dengan muatan parsial Gasteiger (.mol2)
│   └── data/                 # File data masukan LAMMPS (.data)
├── topologi/                 # Parameter gaya (force field)
│   └── charmm_ff.params      # Parameter CHARMM untuk tipe-tipe atom
├── outputs/                  # Seluruh hasil keluaran simulasi
│   ├── logs/                 # Berkas log eksekusi LAMMPS (.txt)
│   ├── trajectories/         # Berkas lintasan gerak atom (.lammpstrj)
│   └── vmd/                  # Paket siap visualisasi menggunakan VMD
│       ├── packed_custom_solvated.pdb
│       ├── packed_custom_solvated_traj.lammpstrj
│       └── setup_vmd.tcl     # Skrip otomatisasi visualisasi VMD
├── logbook.md                # Catatan harian perkembangan simulasi
└── README.md                 # Petunjuk penggunaan ini
```

---

## 🛠️ Prasyarat (Dependencies)

Pastikan program berikut sudah terinstall di sistem Anda (Linux/WSL):
1. **Python 3** (dengan modul standar)
2. **Open Babel** (untuk konversi format & kalkulasi muatan Gasteiger):
   ```bash
   sudo apt install openbabel
   ```
3. **Packmol** (untuk merancang kerapatan campuran):
   ```bash
   sudo apt install packmol
   ```
4. **LAMMPS** (kompilasi mpi dengan package `KSPACE`, `MOLECULE`, dan `RIGID` aktif)
5. **VMD** (untuk visualisasi trajektori)

---

## 🚀 Alur Kerja Simulasi (Langkah demi Langkah)

### 1. Pembuatan Koordinat 3D Molekul Tunggal atau Rantai Polimer

* **Untuk Molekul Tunggal / Preset:**
  Jika Anda ingin membuat/memperbarui struktur dasar molekul tunggal dari representasi SMILES, jalankan `generate_molecule.py`:
  ```bash
  # Membuat struktur PVP 10-mer dari preset SMILES
  python3 scripts/generate_molecule.py --name pvp_10mer --preset
  
  # Tampilkan seluruh daftar preset yang didukung
  python3 scripts/generate_molecule.py --list-presets
  ```
  *Hasil akan disimpan di `molekul/pdb/`, `molekul/xyz/`, dan `molekul/data/`.*

* **Untuk Rantai Polimer Panjang (Dinamis N-mer):**
  Gunakan skrip generator polimer untuk merangkai monomer secara dinamis dengan panjang bebas:
  ```bash
  # Membuat rantai PVP 50-mer secara dinamis
  python3 scripts/generate_polymer.py --type pvp -n 50
  
  # Membuat rantai PLA 30-mer secara dinamis
  python3 scripts/generate_polymer.py --type pla -n 30
  ```
  *Hasil akan disimpan di `molekul/pdb/`, `molekul/xyz/`, dan `molekul/data/`.*


### 2. Pengepakan Sistem (Packing) & Konversi ke LAMMPS
Jalankan skrip orkestrasi `pack_and_convert.py` untuk mengumpulkan molekul ke dalam box kubik dan menghitung muatan parsial Gasteiger secara otomatis:
```bash
python3 scripts/pack_and_convert.py \
  --pla_20mer 10 \
  --pvp_20mer 10 \
  --pep 4 \
  --gula 4 \
  --water 3000 \
  --box 80.0 \
  --tolerance 2.0 \
  --out packed_custom_solvated
```
*Proses ini menghasilkan file topologi bermuatan penuh di `molekul/data/packed_custom_solvated.data`.*

### 3. Menjalankan Simulasi Dinamika Molekuler
Jalankan simulasi dengan LAMMPS menggunakan MPI (contoh 4 core):
```bash
mpirun -np 4 lmp -in inputs/in.custom_solvated -log outputs/logs/log_custom_solvated.txt
```
*Catatan: Parameter simulasi telah dilengkapi dengan comm_modify cutoff dan multi-stage relaxation untuk memastikan kestabilan rantai polimer.*

### 4. Visualisasi Hasil di VMD (Windows atau Linux)
Untuk melihat animasi trajektori tanpa garis-garis periodik yang mengganggu, masuk ke direktori visualisasi:
```bash
cd outputs/vmd/
```

Jalankan VMD dengan memuat skrip otomatisasi visualisasi `setup_vmd.tcl`:
* **Linux/WSL:**
  ```bash
  vmd packed_custom_solvated.pdb -lammpstrj packed_custom_solvated_traj.lammpstrj -e setup_vmd.tcl
  ```
* **Windows VMD GUI:**
  1. Muat `packed_custom_solvated.pdb` (File -> New Molecule).
  2. Muat `packed_custom_solvated_traj.lammpstrj` sebagai tipe *LAMMPS Trajectory* (File -> Load Data Into Molecule).
  3. Buka menu **File -> Load Visualization State**, lalu pilih file `setup_vmd.tcl` untuk merapikan garis periodik, menampilkan box kuning, dan mewarnai atom secara otomatis.

---

## ⚙️ Kustomisasi & Keterbatasan Alur Kerja (Customization & Limitations)

Alur kerja ini dirancang sefleksibel mungkin untuk memungkinkan pengguna lain menyesuaikan simulasi mereka. Berikut penjelasan fitur dinamis serta batasannya:

### 1. Komposisi Campuran yang Dinamis
Skrip [`scripts/pack_and_convert.py`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/scripts/pack_and_convert.py) otomatis memfilter komponen dengan jumlah 0. Pengguna dapat merancang campuran dengan jumlah komponen yang bervariasi secara bebas (misalnya hanya air, hanya polimer, atau kombinasi parsial lainnya).

### 2. ID Molekul Otomatis (Connectivity Graph BFS)
Di dalam [`scripts/xyz2lammps.py`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/scripts/xyz2lammps.py), pembagian ID molekul (`mol_id`) yang penting untuk analisis di LAMMPS/OVITO tidak di-hardcode. Skrip menggunakan penelusuran graf **Breadth-First Search (BFS)** pada data ikatan kimia (`bonds`) untuk mendeteksi batas-batas molekul secara mandiri dan akurat.

### 3. Keterbatasan Unsur Kimia (Atom Types)
Saat ini, pemetaan tipe atom di [`scripts/xyz2lammps.py`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/scripts/xyz2lammps.py) dikonfigurasi khusus untuk unsur organik standar dalam studi ini: **C, N, O, dan H** (tipe 1, 2, 3, dan 4).

Jika ingin mensimulasikan senyawa dengan unsur lain (seperti Sulfur `S`, Fosfor `P`, atau ion seperti Natrium `Na`):
1. **Perbarui Pemetaan Tipe Atom:** Buka [`scripts/xyz2lammps.py`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/scripts/xyz2lammps.py) lalu tambahkan unsur tersebut pada baris `atom_type_mapping` (sekitar baris 134):
   ```python
   atom_type_mapping = {"C": 1, "N": 2, "O": 3, "H": 4, "S": 5}
   ```
2. **Tambahkan Massa Atom Baru:** Di fungsi `write_lammps_data` pada bagian `Masses` (sekitar baris 160), tambahkan penulisan massa untuk tipe atom baru tersebut:
   ```python
   f.write("5 32.06  # S\n")
   ```
3. **Sesuaikan Jumlah Tipe Atom:** Ubah jumlah tipe atom di berkas input LAMMPS Anda jika diperlukan.

### 4. Menambahkan Preset SMILES Baru
Untuk menambahkan struktur polimer atau biomolekul baru agar siap di-generate, tambahkan string SMILES-nya ke kamus `SMILES_PRESETS` di dalam [`scripts/generate_molecule.py`](file:///home/arry/EKSPERIMEN/LAMMPS/simulasi_pva_pla/scripts/generate_molecule.py).

