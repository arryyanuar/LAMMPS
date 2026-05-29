# Simulasi Dinamika Molekuler dengan Batas Kerucut (Conical Boundary)

Folder ini berisi konfigurasi eksperimen untuk menyimulasikan campuran polimer dan biomolekul yang terkurung (*confined*) di dalam batas berbentuk **kerucut (conical boundary)**.

---

## 1. Konsep Batas Kerucut di LAMMPS

Di LAMMPS, kurungan geometris dapat dicapai dengan mendefinisikan sebuah wilayah (**region**) berbentuk kerucut, kemudian menerapkan potensial dinding batas (**wall/region**) pada region tersebut.

### A. Persamaan Matematika Kerucut
Sebuah kerucut yang sejajar dengan sumbu-$Z$ diatur oleh persamaan jari-jari $r$ sebagai fungsi dari koordinat $z$:
$$r(z) = r_{\text{low}} + (r_{\text{high}} - r_{\text{low}}) \times \frac{z - z_{\text{low}}}{z_{\text{high}} - z_{\text{low}}}$$

Di mana:
* $(x_c, y_c)$ adalah posisi pusat sumbu kerucut.
* $z_{\text{low}}$ dan $z_{\text{high}}$ adalah batas bawah dan batas atas koordinat sepanjang sumbu-$Z$.
* $r_{\text{low}}$ adalah jari-jari kerucut pada koordinat $z_{\text{low}}$.
* $r_{\text{high}}$ adalah jari-jari kerucut pada koordinat $z_{\text{high}}$.

Agar suatu atom berada di dalam kerucut, posisinya $(x, y, z)$ harus memenuhi ketidaksamaan berikut:
$$(x - x_c)^2 + (y - y_c)^2 \leq [r(z)]^2 \quad \text{dan} \quad z_{\text{low}} \leq z \leq z_{\text{high}}$$

### B. Implementasi Region dan Wall di LAMMPS
Di dalam berkas input LAMMPS, wilayah kerucut didefinisikan menggunakan perintah:
```lammps
region conereg cone z 50.0 50.0 15.0 45.0 10.0 90.0
```
* Sumbu kerucut sejajar sumbu $Z$, berpusat di $X_c = 50,0 \text{ \AA}$, $Y_c = 50,0 \text{ \AA}$.
* Jari-jari bawah ($Z = 10,0 \text{ \AA}$) adalah $15,0 \text{ \AA}$.
* Jari-jari atas ($Z = 90,0 \text{ \AA}$) adalah $45,0 \text{ \AA}$.

Untuk menahan atom agar tidak menembus batas ini, diterapkan gaya penolak menggunakan Lennard-Jones 12-6 wall:
```lammps
fix conewall all wall/region conereg lj126 1.0 3.0 3.367
```
* Potensial dinding menggunakan parameter $\epsilon = 1,0 \text{ kcal/mol}$ dan $\sigma = 3,0 \text{ \AA}$.
* Cutoff disetel pada $3,367 \text{ \AA}$ (yaitu $2^{1/6} \sigma \approx 1,12246 \sigma$) untuk menghasilkan **dinding yang murni menolak** (*purely repulsive hard wall*) tanpa gaya tarik-menarik.

---

## 2. Alur Kerja Pengepakan (Conical Packing Workflow)

Karena program **Packmol** tidak mendukung batas kerucut secara langsung (*native*), kita menerapkan metode penyaringan pasca-pengepakan (*post-packing filtering*):

```mermaid
graph TD
    A[Mulai] --> B[Packmol: Pengepakan dalam Silinder Berjejari Maksimum R=35 Å]
    B --> C[Hasil: Koordinat Silinder Kasar .pdb]
    C --> D[Skrip Python: Filter Matematika Kerucut]
    D --> E[Buang molekul yang memiliki atom di luar batas r_z]
    E --> F[Hasil: Struktur PDB Kerucut Bersih]
    F --> G[Open Babel: Hitung Muatan Gasteiger .mol2]
    G --> H[xyz2lammps: Konversi ke Data LAMMPS .data]
    H --> I[LAMMPS: Simulasi dengan fix wall/region]
```

### Cara Menjalankan Pengepakan
Jalankan skrip otomasi yang disediakan untuk membuat koordinat kerucut baru:
```bash
python3 Conical/pack_conical.py
```
Skrip ini akan men-generate berkas data LAMMPS yang bersih di `molekul/data/packed_conical.data`.

---

## 3. Menjalankan Simulasi di LAMMPS

Setelah berkas data terbuat, jalankan simulasi menggunakan kontrol input kerucut:
```bash
mpirun -np 4 lmp -in Conical/in.conical -log Conical/log_conical.txt
```
