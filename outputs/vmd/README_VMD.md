## Cara Buka di VMD

### Metode 1: Drag & Drop (paling mudah)
1. Buka VMD
2. Drag `packed_custom_solvated.pdb` ke jendela VMD
3. Pergi ke **File → Load Data Into Molecule**
4. Pilih `packed_custom_solvated_traj.lammpstrj`
5. Set "File Type" = **LAMMPS Trajectory**

---

### Metode 2: Lewat Terminal VMD
```
vmd packed_custom_solvated.pdb -lammpstrj packed_custom_solvated_traj.lammpstrj
```

---

### Metode 3: Script TCL (jalankan di VMD TkConsole)
```tcl
mol new packed_custom_solvated.pdb type pdb waitfor all
mol addfile packed_custom_solvated_traj.lammpstrj type lammpstrj waitfor all
```

---

## Visualisasi yang Direkomendasikan di VMD

### Warnai per Molekul (untuk membedakan PLA / PVP / Peptida / Air):
- **Graphics → Representations**
- Drawing Method: **VDW** atau **Licorice**
- Coloring Method: **ResName** atau **Molecule**

### Tampilkan Ikatan Hidrogen (H-bond):
- **Extensions → Analysis → Hydrogen Bonds**
- Donor-Acceptor distance: **3.5 Å**
- Angle cutoff: **30°**

---

## Informasi Sistem
| Parameter | Nilai |
|-----------|-------|
| Total Atom | 14.810 |
| PLA 20-mer | 10 molekul |
| PVP 20-mer | 10 molekul |
| Oligopeptida | 4 molekul |
| Oligosakarida | 4 molekul |
| Air TIP3P | 3000 molekul |
| Box | 80 × 80 × 80 Å |
| Timestep dump | setiap 20 step × 0.5 fs = 10 fs/frame |
| Total frame trajektori | 500 frame |
