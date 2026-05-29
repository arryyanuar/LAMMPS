# Simulasi Campuran Polimer & Air (LAMMPS Workflow) - v0.1

Repositori ini menyediakan skrip untuk membuat, melakukan packing, dan menyimulasikan sistem campuran polimer (PLA, PVA, PVP), biomolekul, dan air menggunakan **Packmol**, **Open Babel**, dan **LAMMPS**.

---

## 🚀 Cara Cepat Menjalankan (Quick Start)

### 1. Buat Struktur Molekul Tunggal atau Rantai Polimer

* **Untuk Molekul Tunggal / Preset:**
  Gunakan skrip generator untuk membuat koordinat 3D dari preset SMILES:
  ```bash
  python3 scripts/generate_molecule.py --name pvp_10mer --preset
  ```

* **Untuk Rantai Polimer Panjang (Dinamis N-mer):**
  Gunakan skrip generator polimer untuk menyambung unit monomer secara otomatis (mendukung `pla`, `pva`, `pvp`, dan `pep`):
  ```bash
  # Membuat rantai PVP 50-mer secara dinamis
  python3 scripts/generate_polymer.py --type pvp -n 50
  
  # Membuat rantai PLA 30-mer secara dinamis
  python3 scripts/generate_polymer.py --type pla -n 30
  ```


### 2. Packing & Konversi ke LAMMPS
Lakukan packing campuran molekul ke dalam box simulasi dan hitung muatan parsial secara otomatis:
```bash
python3 scripts/pack_and_convert.py \
  --pla_20mer 10 \
  --pvp_20mer 10 \
  --pep 4 \
  --gula 4 \
  --water 3000 \
  --box 80.0 \
  --out packed_custom_solvated
```
*File topologi input LAMMPS akan dihasilkan di: `molekul/data/packed_custom_solvated.data`*

### 3. Jalankan Simulasi di LAMMPS
Jalankan simulasi dynamics dengan MPI (contoh 4 core):
```bash
mpirun -np 4 lmp -in inputs/in.custom_solvated -log outputs/logs/log_custom_solvated.txt
```

### 4. Visualisasi di VMD
Masuk ke folder VMD dan muat file visualisasi:
```bash
cd outputs/vmd/
vmd packed_custom_solvated.pdb -lammpstrj packed_custom_solvated_traj.lammpstrj -e setup_vmd.tcl
```

---

## 📖 Dokumentasi Lengkap
* Panduan kustomisasi tipe atom, parameter graf BFS, dan detail struktur folder dapat dibaca di: **[README_OLD.md](README_OLD.md)**.
* Riwayat perkembangan simulasi dan perbaikan bug tercatat di: **[logbook.md](logbook.md)**.
