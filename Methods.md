# Methods / Metodologi Simulasi Dinamika Molekuler (MD)

This document provides a detailed description of the molecular modeling and molecular dynamics (MD) simulation methodology used in this study, formatted for publication in scientific journals.

Dokumen ini menyediakan deskripsi detail mengenai metodologi pemodelan molekul dan simulasi dinamika molekuler (MD) yang digunakan dalam penelitian ini, diformat untuk pelaporan pada jurnal ilmiah.

---

## 1. English Version (For International Journal Publication)

### 1.1 System Construction and Molecular Modeling
In this study, a multicomponent polymer-biomolecule-water system was constructed to investigate the behavior and interactions of Polylactic Acid (PLA), Polyvinyl Alcohol (PVA), and Polyvinylpyrrolidone (PVP) in the presence of oligopeptides and oligosaccharides in an aqueous environment. 

1. **Single Molecule and Polymer Generation**:
   The 3D molecular structures of the individual components were generated from their Simplified Molecular Input Line Entry System (SMILES) representations.
   * **PLA 20-mer** (Polylactic acid oligomer with 20 repeating units): Generated dynamically with terminal capping group.
   * **PVA 20-mer** (Polyvinyl alcohol oligomer with 20 repeating units).
   * **PVP 20-mer** (Polyvinylpyrrolidone oligomer with 20 repeating units).
   * **Oligopeptide**: Penta-alanine (5 alanine residues, SMILES: `CC(N)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)O`).
   * **Oligosaccharide**: Maltotetraose (4 glucose units, SMILES: `OC1C(O)C(OC2C(O)C(O)C(OC3C(O)C(O)C(OC4C(O)C(O)C(O)OB4)OB3)OB2)OB1` or equivalent isomer).
   * **Water**: Explicit TIP3P water model.
   
   Initial 3D coordinates for each molecule were optimized via the Open Babel package using the Merck Molecular Force Field (MMFF94) with a conjugate gradient geometry optimization scheme (`--gen3d` flag) to obtain realistic starting conformations.

2. **System Packing and Solvation**:
   The individual optimized structures were packed into a cubic simulation box of dimensions $80 \times 80 \times 80 \text{ \AA}^3$ using the **Packmol** package. A minimum interatomic distance tolerance of $2.0 \text{ \AA}$ was enforced during packing to prevent initial steric clashes. The final packed system comprised:
   * 10 chains of PLA 20-mer
   * 10 chains of PVP 20-mer
   * 4 molecules of oligopeptide (penta-alanine)
   * 4 molecules of oligosaccharide (maltotetraose)
   * 3000 water molecules
   * **Total System Size**: 14,810 atoms.

### 1.2 Force Field Parameterization and Charge Assignment
The potential energy of the system was described using a hybrid CHARMM-like harmonic force field.

1. **Intramolecular Interactions**:
   Bond stretching and angle bending potentials were modeled using harmonic functions:
   $$V_{\text{bond}}(r) = K_b (r - r_0)^2$$
   $$V_{\text{angle}}(\theta) = K_\theta (\theta - \theta_0)^2$$
   where $K_b$ and $K_\theta$ are the force constants, and $r_0$ and $\theta_0$ are the equilibrium bond length and angle, respectively. 
   * **Heavy-Heavy bonds (Type 1)**: $K_b = 300.0 \text{ kcal/mol/\AA}^2$, $r_0 = 1.50 \text{ \AA}$.
   * **Heavy-Hydrogen bonds (Type 2)**: $K_b = 400.0 \text{ kcal/mol/\AA}^2$, $r_0 = 1.09 \text{ \AA}$.
   * **Angles (Type 1)**: $K_\theta = 100.0 \text{ kcal/mol/rad}^2$, $\theta_0 = 109.5^\circ$.
   
   Dihedral torsions were represented using the CHARMM dihedral function:
   $$V_{\text{dihedral}}(\phi) = K_d [1 + \cos(n\phi - d)]$$
   * **Dihedrals (Type 1)**: $K_d = 1.0 \text{ kcal/mol}$, multiplicity $n = 2$, phase shift $d = 180^\circ$, weighting factor $d_{\text{weight}} = 0.0$.

2. **Non-bonded Interactions**:
   Non-bonded interactions consisted of Lennard-Jones (LJ) 12-6 potentials for van der Waals interactions and Coulombic potentials for electrostatic interactions:
   $$V_{ij}(r_{ij}) = 4\epsilon_{ij} \left[ \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} - \left(\frac{\sigma_{ij}}{r_{ij}}\right)^6 \right] + \frac{q_i q_j}{4\pi\epsilon_0 r_{ij}}$$
   A cutoff radius of $10.0 \text{ \AA}$ was applied to both LJ and short-range Coulombic interactions. Long-range electrostatic interactions were computed using the **Particle-Particle Particle-Mesh (PPPM)** solver with a grid accuracy threshold of $1.0 \times 10^{-4}$.
   
   The Lennard-Jones parameters for the atom types were:
   * **Carbon (Type 1)**: $\epsilon = 0.070 \text{ kcal/mol}$, $\sigma = 3.55 \text{ \AA}$.
   * **Nitrogen (Type 2)**: $\epsilon = 0.200 \text{ kcal/mol}$, $\sigma = 3.25 \text{ \AA}$.
   * **Oxygen (Type 3)**: $\epsilon = 0.1521 \text{ kcal/mol}$, $\sigma = 3.1507 \text{ \AA}$ (TIP3P oxygen).
   * **Hydrogen (Type 4)**: $\epsilon = 0.046 \text{ kcal/mol}$, $\sigma = 0.40 \text{ \AA}$.

3. **Charge Assignment**:
   Partial atomic charges for the polymer chains and biomolecules were calculated using the **Gasteiger-Marsili (PBE)** charge calculation method implemented in Open Babel. The TIP3P water model charges were explicitly enforced: oxygen atoms carried a partial charge of $-0.834 e$, and hydrogen atoms carried $+0.417 e$.

4. **Constraints**:
   The **SHAKE** algorithm was applied to constrain all bonds involving hydrogen atoms (bond type 2, including C-H, O-H, and N-H bonds) with a tolerance of $1.0 \times 10^{-4}$ and a maximum of 20 iterations.

### 1.3 Molecular Dynamics Simulation Protocol
All simulations were performed using the **LAMMPS (Large-scale Atomic/Molecular Massively Parallel Simulator)** engine. Periodic boundary conditions ($p p p$) were applied in all three spatial dimensions. To ensure stability during parallel domain decomposition of long polymer chains, the ghost atom communication cutoff was modified to $20.0 \text{ \AA}$ (`comm_modify cutoff 20.0`).

The MD simulation protocol was executed in five sequential phases:
1. **Energy Minimization**: 
   The initial packed system underwent a two-stage Conjugate Gradient (CG) energy minimization. The first stage used an energy tolerance of $1.0 \times 10^{-4}$ and force tolerance of $1.0 \times 10^{-6}$ kcal/mol/\AA. The second stage applied a stricter energy tolerance of $1.0 \times 10^{-6}$ and force tolerance of $1.0 \times 10^{-8}$ kcal/mol/\AA. Each stage ran for a maximum of 5,000 iterations and 50,000 force evaluations.
   
2. **Initial Relaxation (NVE/limit)**:
   To prevent instability from high local forces or initial overlaps, a microcanonical ensemble (NVE) with a displacement limit of $0.05 \text{ \AA}$ per step (`nve/limit`) was performed for 2,000 steps (1.0 ps) with a timestep of $0.5 \text{ fs}$.
   
3. **Gradual Heating**:
   The system was heated from $50 \text{ K}$ to $300 \text{ K}$ under the canonical (NVT) ensemble over 10,000 steps ($5.0 \text{ ps}$) using a timestep of $0.5 \text{ fs}$. A Nose-Hoover thermostat with a temperature damping parameter of $100.0 \text{ fs}$ was used. Initial velocities were assigned from a Gaussian distribution at $50 \text{ K}$, and net system momentum was zeroed every 100 steps.
   
4. **Equilibration**:
   An equilibration run was performed under the NVT ensemble at a constant temperature of $300 \text{ K}$ for 10,000 steps ($5.0 \text{ ps}$) with a timestep of $0.5 \text{ fs}$.
   
5. **Production Run**:
   The production phase was conducted under the NVT ensemble at $300 \text{ K}$ for 10,000 steps ($5.0 \text{ ps}$) using a timestep of $0.5 \text{ fs}$. Atomic trajectories were recorded every 20 steps ($10.0 \text{ fs}$) by exporting the unwrapped coordinates (`xu`, `yu`, `zu`) to eliminate periodic boundary visual artifacts during subsequent analysis in VMD/OVITO.

---

## 2. Bahasa Indonesia (Untuk Jurnal Nasional / Skripsi / Tesis)

### 2.1 Konstruksi Sistem dan Pemodelan Molekul
Pada penelitian ini, sistem multikomponen polimer-biomolekul-air dibangun untuk menyelidiki perilaku dan interaksi antara Poli(asam laktat) (PLA), Polivinil Alkohol (PVA), dan Polivinilpirolidon (PVP) dengan adanya oligopeptida dan oligosakarida dalam lingkungan air.

1. **Pembuatan Struktur Rantai Tunggal dan Polimer**:
   Struktur molekul 3D dari masing-masing komponen dibuat berdasarkan representasi Simplified Molecular Input Line Entry System (SMILES).
   * **PLA 20-mer** (oligomer PLA dengan 20 unit berulang): Dibuat secara dinamis dengan gugus pelindung (*capping*) di ujung rantai.
   * **PVA 20-mer** (oligomer PVA dengan 20 unit berulang).
   * **PVP 20-mer** (oligomer PVP dengan 20 unit berulang).
   * **Oligopeptida**: Penta-alanin (5 residu alanin, SMILES: `CC(N)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)O`).
   * **Oligosakarida**: Maltotetraosa (4 unit glukosa, SMILES: `OC1C(O)C(OC2C(O)C(O)C(OC3C(O)C(O)C(OC4C(O)C(O)C(O)OB4)OB3)OB2)OB1`).
   * **Air**: Model air eksplisit TIP3P.
   
   Koordinat 3D awal untuk setiap molekul dioptimasi menggunakan paket Open Babel dengan gaya medan Merck Molecular Force Field (MMFF94) melalui skema optimasi geometri conjugate gradient (flag `--gen3d`) untuk menghasilkan konformasi awal yang realistis.

2. **Pengepakan Sistem dan Solvasi**:
   Struktur molekul tunggal yang telah dioptimasi dimasukkan ke dalam kotak simulasi kubik berukuran $80 \times 80 \times 80 \text{ \AA}^3$ menggunakan paket **Packmol**. Toleransi jarak interatomik minimum sebesar $2.0 \text{ \AA}$ diterapkan selama proses pengepakan untuk mencegah adanya tumpang-tindih atom (*steric clash*) di awal. Sistem akhir terdiri atas:
   * 10 rantai PLA 20-mer
   * 10 rantai PVP 20-mer
   * 4 molekul oligopeptida (penta-alanin)
   * 4 molekul oligosakarida (maltotetraosa)
   * 3000 molekul air
   * **Ukuran Total Sistem**: 14.810 atom.

### 2.2 Parameter Gaya Medan dan Penentuan Muatan
Energi potensial sistem dideskripsikan menggunakan gaya medan harmonik hibrida berbasis CHARMM.

1. **Interaksi Intramolekuler**:
   Potensial regangan ikatan (*bond stretching*) dan pembengkokan sudut (*angle bending*) dimodelkan dengan fungsi harmonik:
   $$V_{\text{bond}}(r) = K_b (r - r_0)^2$$
   $$V_{\text{angle}}(\theta) = K_\theta (\theta - \theta_0)^2$$
   di mana $K_b$ dan $K_\theta$ adalah konstanta gaya, sedangkan $r_0$ dan $\theta_0$ berturut-turut adalah panjang ikatan dan besar sudut kesetimbangan.
   * **Ikatan Atom Berat-Atom Berat (Tipe 1)**: $K_b = 300,0 \text{ kcal/mol/\AA}^2$, $r_0 = 1,50 \text{ \AA}$.
   * **Ikatan Atom Berat-Hidrogen (Tipe 2)**: $K_b = 400,0 \text{ kcal/mol/\AA}^2$, $r_0 = 1,09 \text{ \AA}$.
   * **Sudut (Tipe 1)**: $K_\theta = 100,0 \text{ kcal/mol/rad}^2$, $\theta_0 = 109,5^\circ$.
   
   Torsi dihedral direpresentasikan menggunakan fungsi dihedral CHARMM:
   $$V_{\text{dihedral}}(\phi) = K_d [1 + \cos(n\phi - d)]$$
   * **Dihedral (Tipe 1)**: $K_d = 1,0 \text{ kcal/mol}$, multiplisitas $n = 2$, pergeseran fase $d = 180^\circ$, faktor bobot $d_{\text{weight}} = 0,0$.

2. **Interaksi Non-ikatan**:
   Interaksi non-ikatan terdiri atas potensial Lennard-Jones (LJ) 12-6 untuk interaksi van der Waals dan potensial Coulomb untuk interaksi elektrostatik:
   $$V_{ij}(r_{ij}) = 4\epsilon_{ij} \left[ \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} - \left(\frac{\sigma_{ij}}{r_{ij}}\right)^6 \right] + \frac{q_i q_j}{4\pi\epsilon_0 r_{ij}}$$
   Radius cutoff sebesar $10,0 \text{ \AA}$ diterapkan pada interaksi LJ maupun interaksi Coulomb jangka pendek. Interaksi elektrostatik jangka panjang dihitung menggunakan solver **Particle-Particle Particle-Mesh (PPPM)** dengan batas akurasi grid sebesar $1,0 \times 10^{-4}$.
   
   Parameter Lennard-Jones untuk tipe atom yang digunakan adalah:
   * **Karbon (Tipe 1)**: $\epsilon = 0,070 \text{ kcal/mol}$, $\sigma = 3,55 \text{ \AA}$.
   * **Nitrogen (Tipe 2)**: $\epsilon = 0,200 \text{ kcal/mol}$, $\sigma = 3,25 \text{ \AA}$.
   * **Oksigen (Tipe 3)**: $\epsilon = 0,1521 \text{ kcal/mol}$, $\sigma = 3,1507 \text{ \AA}$ (oksigen TIP3P).
   * **Hidrogen (Tipe 4)**: $\epsilon = 0,046 \text{ kcal/mol}$, $\sigma = 0,40 \text{ \AA}$.

3. **Penentuan Muatan**:
   Muatan parsial atom untuk rantai polimer dan biomolekul dihitung dengan metode kalkulasi muatan **Gasteiger-Marsili (PBE)** yang diimplementasikan pada Open Babel. Untuk model air TIP3P, muatan standar dipaksakan secara eksplisit: atom oksigen membawa muatan parsial $-0,834 e$, dan atom hidrogen membawa muatan $+0,417 e$.

4. **Batasan (Constraints)**:
   Algoritma **SHAKE** diterapkan untuk membatasi getaran semua ikatan yang melibatkan atom hidrogen (tipe ikatan 2, mencakup ikatan C-H, O-H, dan N-H) dengan nilai toleransi sebesar $1,0 \times 10^{-4}$ dan iterasi maksimum sebanyak 20 kali.

### 2.3 Protokol Simulasi Dinamika Molekuler
Seluruh simulasi dijalankan menggunakan program **LAMMPS (Large-scale Atomic/Molecular Massively Parallel Simulator)**. Kondisi batas periodik (*periodic boundary conditions*, $p p p$) diterapkan pada ketiga dimensi ruang. Untuk menjaga stabilitas saat dekomposisi domain paralel MPI pada rantai polimer panjang, cutoff komunikasi *ghost atom* disesuaikan menjadi $20,0 \text{ \AA}$ (`comm_modify cutoff 20.0`).

Protokol simulasi dinamika molekuler dijalankan dalam lima fase berurutan:
1. **Minimisasi Energi**:
   Sistem pengepakan awal diminimisasi energinya menggunakan metode Conjugate Gradient (CG) dalam dua tahap. Tahap pertama menggunakan toleransi energi $1,0 \times 10^{-4}$ dan toleransi gaya $1,0 \times 10^{-6}$ kcal/mol/\AA. Tahap kedua menggunakan toleransi energi yang lebih ketat sebesar $1,0 \times 10^{-6}$ dan toleransi gaya $1,0 \times 10^{-8}$ kcal/mol/\AA. Masing-masing tahap dibatasi hingga maksimum 5.000 iterasi dan 50.000 evaluasi gaya.
   
2. **Relaksasi Awal (NVE/limit)**:
   Untuk menghindari ketidakstabilan akibat gaya lokal ekstrem atau tumpang-tindih awal, dilakukan simulasi ansambel mikrokanonikal (NVE) dengan pembatasan perpindahan atom maksimum sebesar $0,05 \text{ \AA}$ per langkah (`nve/limit`) selama 2.000 langkah (1,0 ps) dengan *timestep* $0,5 \text{ fs}$.
   
3. **Pemanasan Bertahap**:
   Sistem dipanaskan secara bertahap dari temperatur $50 \text{ K}$ ke $300 \text{ K}$ di bawah ansambel kanonikal (NVT) selama 10.000 langkah ($5,0 \text{ ps}$) dengan *timestep* $0,5 \text{ fs}$. Termostat Nose-Hoover digunakan dengan parameter peredaman temperatur (*damping parameter*) sebesar $100,0 \text{ fs}$. Kecepatan awal atom diatur menggunakan distribusi Gaussian pada temperatur $50 \text{ K}$, dan momentum bersih sistem dinolkan setiap 100 langkah simulasi.
   
4. **Ekuilibrasi**:
   Fase ekuilibrasi dilakukan di bawah ansambel NVT pada temperatur konstan $300 \text{ K}$ selama 10.000 langkah ($5,0 \text{ ps}$) dengan *timestep* $0,5 \text{ fs}$.
   
5. **Fase Produksi**:
   Fase produksi dijalankan di bawah ansambel NVT pada temperatur $300 \text{ K}$ selama 10.000 langkah ($5,0 \text{ ps}$) dengan *timestep* $0,5 \text{ fs}$. Trajektori koordinat atom disimpan setiap 20 langkah ($10,0 \text{ fs}$) dengan mengekspor koordinat *unwrapped* (`xu`, `yu`, `zu`) untuk menghilangkan artefak visual batas periodik ketika divisualisasikan di VMD/OVITO.
