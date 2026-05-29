#!/usr/bin/env python3
"""
analyze_dissolution.py
======================
Analisis pasca-simulasi LAMMPS untuk sistem microneedle conical.
Membaca trajektori LAMMPS dan menghitung parameter fisika-kimia yang relevan
untuk publikasi jurnal internasional.

Parameter yang dihitung:
  1. MSD & Koefisien Difusi (air, leuprolide, trehalose, polimer)
  2. Radius of Gyration (Rg) rantai PVP dan PLA
  3. Radial Distribution Function / g(r)
  4. Profil Drug Release (jumlah obat keluar kerucut vs. waktu)
  5. Profil Densitas Air sepanjang sumbu-Z (water penetration)
  6. Ikatan Hidrogen (H-bonds) antar spesies
  7. Coordination Number Air di sekitar obat

Penggunaan:
  python3 Conical_2/analyze_dissolution.py \
      --traj outputs/trajectories/microneedle_dissolution.lammpstrj \
      --data molekul/data/microneedle_solvated.data \
      --out  Conical_2/analysis_results/

Dependencies: numpy, matplotlib, scipy, MDAnalysis
"""

import os
import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy.stats import linregress
from scipy.signal import savgol_filter

# =============================================================================
# Argumen command-line
# =============================================================================
def parse_args():
    parser = argparse.ArgumentParser(description="Analisis Disolusi Microneedle MD")
    parser.add_argument("--traj", default="outputs/trajectories/microneedle_dissolution.lammpstrj",
                        help="Path ke file trajektori LAMMPS (.lammpstrj)")
    parser.add_argument("--data", default="molekul/data/microneedle_solvated.data",
                        help="Path ke file data LAMMPS awal")
    parser.add_argument("--out",  default="Conical_2/analysis_results",
                        help="Direktori output untuk plot dan data")
    parser.add_argument("--dt",   type=float, default=0.5e-3,
                        help="Timestep simulasi dalam ps (default: 0.5 fs = 0.0005 ps)")
    parser.add_argument("--dump_every", type=int, default=100,
                        help="Interval dump trajektori dalam step (default: 100)")
    parser.add_argument("--temp", type=float, default=300.0,
                        help="Suhu simulasi dalam Kelvin (default: 300 K)")
    return parser.parse_args()


# =============================================================================
# 1. PEMBACAAN TRAJEKTORI LAMMPS
# =============================================================================
class LAMMPSTrajectory:
    """Parser untuk file trajektori LAMMPS custom dump."""

    # Atom type mapping (sesuai xyz2lammps.py):
    # 1=C, 2=N, 3=O, 4=H
    ATOM_TYPE_MAP = {1: "C", 2: "N", 3: "O", 4: "H"}

    def __init__(self, traj_file, data_file=None):
        self.traj_file = traj_file
        self.frames = []      # list of dicts: {step, natoms, box, atoms}
        self.mol_ids = {}     # mol_id -> list of atom indices (0-based)
        self.atom_types = []  # per-atom type (1-indexed LAMMPS types)

        print(f"  Membaca trajektori: {traj_file}")
        self._parse_trajectory()

        if data_file and os.path.exists(data_file):
            print(f"  Membaca topologi dari: {data_file}")
            self._parse_data_file(data_file)
        
        print(f"  Total frame: {len(self.frames)}")

    def _parse_trajectory(self):
        """Parse file lammpstrj frame by frame."""
        with open(self.traj_file, 'r') as f:
            while True:
                line = f.readline()
                if not line:
                    break
                if "ITEM: TIMESTEP" in line:
                    step = int(f.readline().strip())
                    f.readline()  # ITEM: NUMBER OF ATOMS
                    natoms = int(f.readline().strip())
                    f.readline()  # ITEM: BOX BOUNDS
                    box = []
                    for _ in range(3):
                        lo, hi = map(float, f.readline().split())
                        box.append((lo, hi))
                    header_line = f.readline()  # ITEM: ATOMS id mol type xu yu zu

                    atoms = []
                    for _ in range(natoms):
                        parts = f.readline().split()
                        atoms.append({
                            "id":   int(parts[0]),
                            "mol":  int(parts[1]),
                            "type": int(parts[2]),
                            "x":    float(parts[3]),
                            "y":    float(parts[4]),
                            "z":    float(parts[5]),
                        })

                    # Sort by atom ID
                    atoms.sort(key=lambda a: a["id"])
                    self.frames.append({
                        "step":   step,
                        "natoms": natoms,
                        "box":    box,
                        "atoms":  atoms
                    })

    def _parse_data_file(self, data_file):
        """Parse LAMMPS data file untuk mendapatkan mol_id dan atom_type."""
        in_atoms = False
        with open(data_file, 'r') as f:
            for line in f:
                stripped = line.strip()
                if not stripped:
                    continue
                if stripped.startswith("Atoms"):
                    in_atoms = True
                    continue
                elif in_atoms and stripped[0].isdigit():
                    parts = stripped.split()
                    atom_id  = int(parts[0])
                    mol_id   = int(parts[1])
                    atype    = int(parts[2])
                    idx = atom_id - 1
                    if idx >= len(self.atom_types):
                        self.atom_types.extend([0] * (idx - len(self.atom_types) + 1))
                    self.atom_types[idx] = atype

                    if mol_id not in self.mol_ids:
                        self.mol_ids[mol_id] = []
                    self.mol_ids[mol_id].append(idx)
                elif in_atoms and not stripped[0].isdigit():
                    if stripped[0].isalpha():
                        in_atoms = False

    def get_coords(self, frame_idx, atom_indices=None):
        """Kembalikan koordinat (N, 3) untuk frame tertentu."""
        atoms = self.frames[frame_idx]["atoms"]
        if atom_indices is None:
            return np.array([[a["x"], a["y"], a["z"]] for a in atoms])
        return np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in atom_indices])

    def get_mol_coords(self, frame_idx, mol_ids_list):
        """Kembalikan koordinat semua atom milik mol_ids_list."""
        atoms = self.frames[frame_idx]["atoms"]
        idx_set = set()
        for mol_id in mol_ids_list:
            for i in self.mol_ids.get(mol_id, []):
                idx_set.add(i)
        return np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in sorted(idx_set)])


# =============================================================================
# 2. IDENTIFIKASI KELOMPOK MOLEKUL
# =============================================================================
def identify_molecule_groups(traj, composition):
    """
    Identifikasi mol_id berdasarkan komposisi sistem.

    Urutan mol_id di LAMMPS (sesuai pack_curing.py):
      - PLA 30-mer  : 10 molekul
      - PVP 30-mer  : 10 molekul
      - Leuprolide  : 20 molekul
      - Trehalose   : 20 molekul
      - TIP3P Water : 3000 molekul (dalam kerucut) + 5000 (luar) = 8000
    """
    groups = {}
    mol_sorted = sorted(traj.mol_ids.keys())

    n_pla       = composition.get("pla",       10)
    n_pvp       = composition.get("pvp",       10)
    n_leupro    = composition.get("leuprolide", 20)
    n_trehalose = composition.get("trehalose",  20)
    n_water     = len(mol_sorted) - n_pla - n_pvp - n_leupro - n_trehalose

    idx = 0
    groups["pla"]        = mol_sorted[idx : idx + n_pla];       idx += n_pla
    groups["pvp"]        = mol_sorted[idx : idx + n_pvp];       idx += n_pvp
    groups["leuprolide"] = mol_sorted[idx : idx + n_leupro];    idx += n_leupro
    groups["trehalose"]  = mol_sorted[idx : idx + n_trehalose]; idx += n_trehalose
    groups["water"]      = mol_sorted[idx : idx + n_water]

    print(f"  Kelompok molekul teridentifikasi:")
    for name, mols in groups.items():
        print(f"    {name}: {len(mols)} molekul")

    return groups


# =============================================================================
# 3. MEAN SQUARED DISPLACEMENT & DIFUSI
# =============================================================================
def compute_msd(traj, mol_ids_list, max_lag=None):
    """
    Hitung MSD menggunakan metode origin averaging (Einstein relation).
    MSD(t) = <|r(t) - r(0)|^2>
    """
    n_frames = len(traj.frames)
    if max_lag is None:
        max_lag = n_frames // 2

    # Ambil koordinat pusat massa setiap molekul per frame
    com_per_frame = []
    for fi in range(n_frames):
        coms = []
        for mol_id in mol_ids_list:
            idx_list = traj.mol_ids.get(mol_id, [])
            if not idx_list:
                continue
            atoms = traj.frames[fi]["atoms"]
            coords = np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in idx_list])
            coms.append(coords.mean(axis=0))
        com_per_frame.append(np.array(coms))  # shape: (n_mols, 3)

    msd = np.zeros(max_lag)
    counts = np.zeros(max_lag)

    for origin in range(n_frames - 1):
        for lag in range(1, min(max_lag, n_frames - origin)):
            dr = com_per_frame[origin + lag] - com_per_frame[origin]
            msd[lag] += np.mean(np.sum(dr**2, axis=1))
            counts[lag] += 1

    msd[1:] /= counts[1:]
    msd[0] = 0.0
    return msd


def compute_diffusion(msd, dt_ps, start_frac=0.2, end_frac=0.8):
    """
    Hitung D dari slope MSD linear region.
    D = MSD / (6 * t)  [cm²/s]
    """
    n = len(msd)
    t_start = int(n * start_frac)
    t_end   = int(n * end_frac)
    times   = np.arange(n) * dt_ps  # picoseconds

    slope, intercept, r, p, se = linregress(times[t_start:t_end], msd[t_start:t_end])
    D_angstrom2_ps = slope / 6.0
    # Konversi Å²/ps → cm²/s:  1 Å²/ps = 1e-16 cm²/1e-12 s = 1e-4 cm²/s
    D_cm2_s = D_angstrom2_ps * 1e-4
    return D_cm2_s, slope, r**2, times


# =============================================================================
# 4. RADIUS OF GYRATION
# =============================================================================
def compute_rg(traj, mol_ids_list):
    """Hitung Rg per frame untuk daftar molekul (rata-rata atas molekul)."""
    rg_per_frame = []
    for fi in range(len(traj.frames)):
        rg_vals = []
        for mol_id in mol_ids_list:
            idx_list = traj.mol_ids.get(mol_id, [])
            if len(idx_list) < 2:
                continue
            atoms  = traj.frames[fi]["atoms"]
            coords = np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in idx_list])
            com    = coords.mean(axis=0)
            rg2    = np.mean(np.sum((coords - com)**2, axis=1))
            rg_vals.append(np.sqrt(rg2))
        rg_per_frame.append(np.mean(rg_vals) if rg_vals else 0.0)
    return np.array(rg_per_frame)


# =============================================================================
# 5. DRUG RELEASE PROFILE
# =============================================================================
def compute_drug_release(traj, mol_ids_list, cone_params):
    """
    Hitung fraksi molekul obat yang telah keluar dari kerucut per frame.
    Obat dianggap "released" jika pusat massanya berada di luar kerucut.
    """
    XC, YC = cone_params["xc"], cone_params["yc"]
    Z_START, Z_END = cone_params["z_start"], cone_params["z_end"]
    R_START, R_END = cone_params["r_start"], cone_params["r_end"]
    Z_LEN = Z_END - Z_START

    released_fraction = []
    n_total = len(mol_ids_list)

    for fi in range(len(traj.frames)):
        atoms = traj.frames[fi]["atoms"]
        n_released = 0
        for mol_id in mol_ids_list:
            idx_list = traj.mol_ids.get(mol_id, [])
            if not idx_list:
                continue
            coords = np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in idx_list])
            com    = coords.mean(axis=0)
            x, y, z = com

            # Cek apakah di dalam kerucut
            if Z_START <= z <= Z_END:
                r_z = R_START + (R_END - R_START) * (z - Z_START) / Z_LEN
                dist2 = (x - XC)**2 + (y - YC)**2
                if dist2 <= r_z**2:
                    continue  # masih di dalam
            n_released += 1

        released_fraction.append(n_released / n_total)

    return np.array(released_fraction)


# =============================================================================
# 6. PROFIL DENSITAS AIR SEPANJANG SUMBU-Z
# =============================================================================
def compute_water_z_density(traj, water_mol_ids, n_bins=50):
    """
    Hitung profil densitas jumlah oksigen air sepanjang sumbu-Z.
    Hanya ambil atom O (type 3 = O dalam data file).
    """
    all_profiles = []
    z_bins = None

    for fi in range(len(traj.frames)):
        atoms = traj.frames[fi]["atoms"]
        box   = traj.frames[fi]["box"]
        z_lo, z_hi = box[2]

        z_O = []
        for mol_id in water_mol_ids:
            for idx in traj.mol_ids.get(mol_id, []):
                a = atoms[idx]
                if traj.atom_types and idx < len(traj.atom_types):
                    if traj.atom_types[idx] == 3:  # O
                        z_O.append(a["z"])
                else:
                    # fallback: ambil semua atom air (O ≈ setiap 3 atom)
                    if idx % 3 == 0:
                        z_O.append(a["z"])

        counts, bin_edges = np.histogram(z_O, bins=n_bins, range=(z_lo, z_hi))
        if z_bins is None:
            z_bins = 0.5 * (bin_edges[:-1] + bin_edges[1:])
        all_profiles.append(counts.astype(float))

    return z_bins, np.array(all_profiles)


# =============================================================================
# 7. RADIAL DISTRIBUTION FUNCTION (RDF / g(r))
# =============================================================================
def compute_rdf(coords_A, coords_B, box, n_bins=100, r_max=15.0):
    """
    Hitung g(r) antara dua kelompok atom.
    Menggunakan periodic boundary conditions (PBC).
    """
    lx = box[0][1] - box[0][0]
    ly = box[1][1] - box[1][0]
    lz = box[2][1] - box[2][0]
    vol = lx * ly * lz

    r_bins = np.linspace(0, r_max, n_bins + 1)
    counts = np.zeros(n_bins)

    nA = len(coords_A)
    nB = len(coords_B)

    for i in range(nA):
        dr = coords_B - coords_A[i]
        # Minimum image convention
        dr[:, 0] -= np.round(dr[:, 0] / lx) * lx
        dr[:, 1] -= np.round(dr[:, 1] / ly) * ly
        dr[:, 2] -= np.round(dr[:, 2] / lz) * lz
        r = np.sqrt(np.sum(dr**2, axis=1))
        hist, _ = np.histogram(r, bins=r_bins)
        counts += hist

    # Normalisasi ke g(r)
    r_centers = 0.5 * (r_bins[:-1] + r_bins[1:])
    dr = r_bins[1] - r_bins[0]
    rho_B = nB / vol
    shell_vol = 4 * np.pi * r_centers**2 * dr
    g_r = counts / (nA * shell_vol * rho_B)
    return r_centers, g_r


# =============================================================================
# 8. IKATAN HIDROGEN
# =============================================================================
def compute_hbonds(traj, donor_mol_ids, acceptor_mol_ids,
                   d_cutoff=3.5, angle_cutoff=30.0):
    """
    Hitung rata-rata jumlah ikatan H per frame.
    Kriteria: jarak D-A < 3.5 Å, sudut D-H···A < 30°.
    (Simplified: hanya hitung pasangan D-A dalam jarak cutoff)
    """
    hbond_counts = []
    for fi in range(len(traj.frames)):
        atoms = traj.frames[fi]["atoms"]

        donor_O = []
        for mol_id in donor_mol_ids:
            for idx in traj.mol_ids.get(mol_id, []):
                if traj.atom_types and idx < len(traj.atom_types):
                    if traj.atom_types[idx] == 3:  # O
                        donor_O.append([atoms[idx]["x"], atoms[idx]["y"], atoms[idx]["z"]])

        accept_O = []
        for mol_id in acceptor_mol_ids:
            for idx in traj.mol_ids.get(mol_id, []):
                if traj.atom_types and idx < len(traj.atom_types):
                    if traj.atom_types[idx] == 3:  # O
                        accept_O.append([atoms[idx]["x"], atoms[idx]["y"], atoms[idx]["z"]])

        if not donor_O or not accept_O:
            hbond_counts.append(0)
            continue

        dO = np.array(donor_O)
        aO = np.array(accept_O)
        count = 0
        for d in dO:
            dist = np.sqrt(np.sum((aO - d)**2, axis=1))
            count += np.sum(dist < d_cutoff)
        hbond_counts.append(count)

    return np.array(hbond_counts, dtype=float)


# =============================================================================
# 9. KOORDINASI AIR SEKITAR OBAT
# =============================================================================
def compute_solvation_number(traj, drug_mol_ids, water_mol_ids, r_cutoff=5.0):
    """
    Hitung rata-rata jumlah molekul air di sekitar masing-masing obat (per frame).
    """
    solvation = []
    for fi in range(len(traj.frames)):
        atoms = traj.frames[fi]["atoms"]

        # Pusat massa obat
        drug_coms = []
        for mol_id in drug_mol_ids:
            idx_list = traj.mol_ids.get(mol_id, [])
            if not idx_list:
                continue
            coords = np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in idx_list])
            drug_coms.append(coords.mean(axis=0))

        # Pusat massa air
        water_coms = []
        for mol_id in water_mol_ids:
            idx_list = traj.mol_ids.get(mol_id, [])
            if not idx_list:
                continue
            coords = np.array([[atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]] for i in idx_list])
            water_coms.append(coords.mean(axis=0))

        if not drug_coms or not water_coms:
            solvation.append(0.0)
            continue

        drug_arr  = np.array(drug_coms)
        water_arr = np.array(water_coms)

        total = 0
        for d in drug_arr:
            dist = np.sqrt(np.sum((water_arr - d)**2, axis=1))
            total += np.sum(dist < r_cutoff)
        solvation.append(total / len(drug_coms))

    return np.array(solvation)


# =============================================================================
# 10. PLOTTING & EKSPOR
# =============================================================================
def setup_style():
    """Gaya plot premium untuk jurnal."""
    plt.rcParams.update({
        "font.family":      "DejaVu Sans",
        "font.size":        11,
        "axes.labelsize":   12,
        "axes.titlesize":   13,
        "axes.linewidth":   1.2,
        "xtick.direction":  "in",
        "ytick.direction":  "in",
        "xtick.major.size": 4,
        "ytick.major.size": 4,
        "legend.framealpha": 0.9,
        "legend.fontsize":   10,
        "figure.dpi":       150,
        "savefig.dpi":      300,
        "savefig.bbox":     "tight",
    })

def plot_msd_diffusion(times, msd_dict, D_dict, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    colors = {"water": "#2196F3", "leuprolide": "#E91E63",
              "trehalose": "#4CAF50", "pvp": "#FF9800", "pla": "#9C27B0"}

    ax = axes[0]
    for name, msd in msd_dict.items():
        t = times[:len(msd)]
        ax.plot(t, msd, label=name, color=colors.get(name, "gray"), linewidth=1.5)
    ax.set_xlabel("Time (ps)")
    ax.set_ylabel("MSD (Å²)")
    ax.set_title("Mean Squared Displacement")
    ax.legend()
    ax.yaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))

    ax = axes[1]
    names = list(D_dict.keys())
    D_vals = [D_dict[n] * 1e5 for n in names]  # cm²/s × 1e5 untuk tampilan
    bar_colors = [colors.get(n, "gray") for n in names]
    bars = ax.bar(names, D_vals, color=bar_colors, edgecolor="black", linewidth=0.8)
    ax.set_ylabel("Diffusion Coefficient (×10⁻⁵ cm²/s)")
    ax.set_title("Diffusion Coefficients")
    for bar, val in zip(bars, D_vals):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() * 1.02,
                f"{val:.2f}", ha="center", va="bottom", fontsize=9)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "1_msd_diffusion.png"))
    plt.close()
    print("  ✓ Plot MSD & Difusi disimpan")

def plot_rg(times_rg, rg_dict, out_dir):
    fig, ax = plt.subplots(figsize=(8, 5))
    colors = {"pvp": "#FF9800", "pla": "#9C27B0"}
    for name, rg in rg_dict.items():
        t = times_rg[:len(rg)]
        smoothed = savgol_filter(rg, min(21, len(rg)//5*2+1), 3)
        ax.plot(t, rg, alpha=0.3, color=colors.get(name, "gray"))
        ax.plot(t, smoothed, label=f"{name} (smoothed)", color=colors.get(name, "gray"), linewidth=2)
    ax.set_xlabel("Time (ps)")
    ax.set_ylabel("Radius of Gyration Rg (Å)")
    ax.set_title("Polymer Chain Swelling (Rg over time)")
    ax.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "2_radius_of_gyration.png"))
    plt.close()
    print("  ✓ Plot Rg disimpan")

def plot_drug_release(times_dr, release_dict, out_dir):
    fig, ax = plt.subplots(figsize=(8, 5))
    colors = {"leuprolide": "#E91E63", "trehalose": "#4CAF50"}
    for name, frac in release_dict.items():
        t = times_dr[:len(frac)]
        ax.plot(t, frac * 100, label=name, color=colors.get(name, "gray"),
                linewidth=2, marker="o", markersize=3)
    ax.set_xlabel("Time (ps)")
    ax.set_ylabel("Drug Released (%)")
    ax.set_title("Cumulative Drug Release from Microneedle Cone")
    ax.set_ylim(0, 110)
    ax.axhline(100, color="gray", linestyle="--", linewidth=0.8, alpha=0.5)
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "3_drug_release.png"))
    plt.close()
    print("  ✓ Plot Drug Release disimpan")

def plot_water_density(z_bins, profiles, times_wd, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    ax = axes[0]
    # Pilih 5 frame terdistribusi merata
    n_frames = len(profiles)
    sel = np.linspace(0, n_frames-1, 5, dtype=int)
    cmap = plt.cm.Blues
    for i, fi in enumerate(sel):
        color = cmap(0.3 + 0.7 * i / len(sel))
        ax.plot(z_bins, profiles[fi], color=color,
                label=f"t = {times_wd[fi]:.0f} ps", linewidth=1.5)
    ax.axvline(10, color="red", linestyle=":", linewidth=1, label="Cone boundary")
    ax.axvline(90, color="red", linestyle=":", linewidth=1)
    ax.set_xlabel("Z (Å)")
    ax.set_ylabel("Water Oxygen Count")
    ax.set_title("Water Penetration Profile (z-axis)")
    ax.legend(fontsize=8)

    ax = axes[1]
    mean_profile = profiles.mean(axis=0)
    std_profile  = profiles.std(axis=0)
    ax.fill_between(z_bins, mean_profile - std_profile, mean_profile + std_profile,
                    alpha=0.3, color="#2196F3")
    ax.plot(z_bins, mean_profile, color="#2196F3", linewidth=2, label="Mean")
    ax.axvline(10, color="red", linestyle=":", linewidth=1, label="Cone boundary")
    ax.axvline(90, color="red", linestyle=":", linewidth=1)
    ax.set_xlabel("Z (Å)")
    ax.set_ylabel("Water Oxygen Count")
    ax.set_title("Mean Water Density ± Std Dev")
    ax.legend()

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "4_water_density_z.png"))
    plt.close()
    print("  ✓ Plot Water Density disimpan")

def plot_rdf(r, g_r_dict, out_dir):
    fig, ax = plt.subplots(figsize=(8, 5))
    colors = {"water-leuprolide": "#E91E63", "water-trehalose": "#4CAF50",
              "water-pvp": "#FF9800", "water-pla": "#9C27B0"}
    for label, g_r in g_r_dict.items():
        ax.plot(r, g_r, label=label, color=colors.get(label, "gray"), linewidth=1.8)
    ax.axhline(1.0, color="gray", linestyle="--", linewidth=0.8, alpha=0.6)
    ax.set_xlabel("r (Å)")
    ax.set_ylabel("g(r)")
    ax.set_title("Radial Distribution Functions")
    ax.set_xlim(0, 15)
    ax.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "5_rdf.png"))
    plt.close()
    print("  ✓ Plot RDF disimpan")

def plot_hbonds_solvation(times_h, hbond_dict, solvation_dict, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    ax = axes[0]
    colors = {"water-leuprolide": "#E91E63", "water-trehalose": "#4CAF50",
              "water-pvp": "#FF9800"}
    for label, counts in hbond_dict.items():
        t = times_h[:len(counts)]
        ax.plot(t, counts, label=label, color=colors.get(label, "gray"), linewidth=1.5, alpha=0.7)
    ax.set_xlabel("Time (ps)")
    ax.set_ylabel("Number of H-bonds")
    ax.set_title("Hydrogen Bonds over Time")
    ax.legend()

    ax = axes[1]
    solv_colors = {"leuprolide": "#E91E63", "trehalose": "#4CAF50"}
    for label, solv in solvation_dict.items():
        t = times_h[:len(solv)]
        ax.plot(t, solv, label=label, color=solv_colors.get(label, "gray"),
                linewidth=2)
    ax.set_xlabel("Time (ps)")
    ax.set_ylabel("Water molecules within 5 Å")
    ax.set_title("Solvation Number of Drug Molecules")
    ax.legend()

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "6_hbonds_solvation.png"))
    plt.close()
    print("  ✓ Plot H-bonds & Solvation disimpan")

def export_data(out_dir, **datasets):
    """Ekspor semua data mentah ke CSV untuk pelaporan."""
    for name, (header, data) in datasets.items():
        path = os.path.join(out_dir, f"{name}.csv")
        np.savetxt(path, data, delimiter=",",
                   header=header, comments="", fmt="%.6f")
        print(f"  ✓ Data {name} disimpan ke {path}")


# =============================================================================
# 11. MAIN
# =============================================================================
def main():
    args = parse_args()
    os.makedirs(args.out, exist_ok=True)
    setup_style()

    print("\n" + "="*60)
    print("  ANALISIS PASCA-SIMULASI: Microneedle Dissolution")
    print("="*60)

    # Validasi file input
    if not os.path.exists(args.traj):
        print(f"\n[ERROR] File trajektori tidak ditemukan: {args.traj}")
        print("Pastikan simulasi disolusi telah selesai dijalankan.")
        sys.exit(1)

    dt_ps = args.dt * args.dump_every  # waktu per frame dalam ps

    # --- Baca trajektori ---
    print("\n[1/7] Membaca trajektori...")
    traj = LAMMPSTrajectory(args.traj, args.data)
    n_frames = len(traj.frames)
    times = np.arange(n_frames) * dt_ps  # ps

    # --- Identifikasi kelompok ---
    print("\n[2/7] Identifikasi kelompok molekul...")
    composition = {"pla": 10, "pvp": 10, "leuprolide": 20, "trehalose": 20}
    if traj.mol_ids:
        groups = identify_molecule_groups(traj, composition)
    else:
        print("  [!] Data file tidak dibaca — menggunakan range mol_id perkiraan")
        all_mids = sorted(set(a["mol"] for frame in traj.frames for a in frame["atoms"]))
        groups = {
            "pla":        all_mids[0:10],
            "pvp":        all_mids[10:20],
            "leuprolide": all_mids[20:40],
            "trehalose":  all_mids[40:60],
            "water":      all_mids[60:],
        }

    # --- MSD & Difusi ---
    print("\n[3/7] Menghitung MSD & Koefisien Difusi...")
    msd_results = {}
    D_results   = {}
    max_lag = max(5, n_frames // 2)

    for name in ["water", "leuprolide", "trehalose", "pvp", "pla"]:
        mol_list = groups.get(name, [])
        if not mol_list:
            continue
        # Batasi sampel untuk efisiensi
        sample = mol_list[:min(50, len(mol_list))]
        print(f"  Menghitung MSD {name} ({len(sample)} mol)...")
        msd = compute_msd(traj, sample, max_lag=max_lag)
        D, slope, r2, t_msd = compute_diffusion(msd, dt_ps)
        msd_results[name] = msd
        D_results[name]   = D
        print(f"    D({name}) = {D:.4e} cm²/s  (R² = {r2:.4f})")

    plot_msd_diffusion(np.arange(max_lag) * dt_ps, msd_results, D_results, args.out)

    # --- Radius of Gyration ---
    print("\n[4/7] Menghitung Radius of Gyration rantai polimer...")
    rg_results = {}
    for name in ["pvp", "pla"]:
        mol_list = groups.get(name, [])
        if mol_list:
            print(f"  Menghitung Rg {name}...")
            rg_results[name] = compute_rg(traj, mol_list)
    if rg_results:
        plot_rg(times, rg_results, args.out)

    # --- Drug Release ---
    print("\n[5/7] Menghitung profil Drug Release...")
    cone_params = {
        "xc": 50.0, "yc": 50.0,
        "z_start": 10.0, "z_end": 90.0,
        "r_start": 15.0, "r_end": 45.0
    }
    release_results = {}
    for name in ["leuprolide", "trehalose"]:
        mol_list = groups.get(name, [])
        if mol_list:
            print(f"  Menghitung drug release {name}...")
            release_results[name] = compute_drug_release(traj, mol_list, cone_params)
    if release_results:
        plot_drug_release(times, release_results, args.out)
        # Print statistik akhir
        for name, frac in release_results.items():
            print(f"  Fraksi {name} released pada akhir simulasi: {frac[-1]*100:.1f}%")

    # --- Water Density ---
    print("\n[6/7] Menghitung profil densitas air (z-axis)...")
    water_list = groups.get("water", [])
    if water_list:
        z_bins, profiles = compute_water_z_density(traj, water_list)
        plot_water_density(z_bins, profiles, times, args.out)

    # --- RDF (frame tengah) ---
    print("\n[7/7] Menghitung RDF...")
    mid_frame = n_frames // 2
    box = traj.frames[mid_frame]["box"]
    atoms_mid = traj.frames[mid_frame]["atoms"]

    def get_O_coords(mol_ids_list):
        """Ambil koordinat oksigen dari daftar mol_id."""
        coords = []
        for mol_id in mol_ids_list:
            for idx in traj.mol_ids.get(mol_id, []):
                atype = traj.atom_types[idx] if traj.atom_types and idx < len(traj.atom_types) else 0
                if atype == 3:  # O
                    a = atoms_mid[idx]
                    coords.append([a["x"], a["y"], a["z"]])
        return np.array(coords) if coords else np.zeros((1, 3))

    water_O   = get_O_coords(water_list[:100])  # subsample 100 mol
    rdf_dict  = {}
    for name in ["leuprolide", "trehalose", "pvp", "pla"]:
        mol_list = groups.get(name, [])
        if not mol_list:
            continue
        target_O = get_O_coords(mol_list)
        if len(target_O) > 1:
            r, g = compute_rdf(water_O, target_O, box)
            rdf_dict[f"water-{name}"] = g
    if rdf_dict and len(r) > 0:
        plot_rdf(r, rdf_dict, args.out)

    # --- H-bonds & Solvation ---
    print("\n[+] Menghitung H-bonds & Koordinasi Air...")
    hbond_dict = {}
    solvation_dict = {}

    for name in ["leuprolide", "trehalose", "pvp"]:
        mol_list = groups.get(name, [])
        if mol_list and water_list:
            hbond_dict[f"water-{name}"] = compute_hbonds(traj, water_list[:50], mol_list)

    for name in ["leuprolide", "trehalose"]:
        mol_list = groups.get(name, [])
        if mol_list and water_list:
            solvation_dict[name] = compute_solvation_number(traj, mol_list, water_list[:200])

    if hbond_dict or solvation_dict:
        plot_hbonds_solvation(times, hbond_dict, solvation_dict, args.out)

    # --- Ekspor CSV ---
    print("\n[+] Mengekspor data CSV...")
    csv_data = {}
    for name, msd in msd_results.items():
        t = np.arange(len(msd)) * dt_ps
        csv_data[f"msd_{name}"] = (f"time_ps,msd_angstrom2",
                                    np.column_stack([t, msd]))
    for name, rg in rg_results.items():
        csv_data[f"rg_{name}"] = ("time_ps,rg_angstrom",
                                   np.column_stack([times[:len(rg)], rg]))
    for name, frac in release_results.items():
        csv_data[f"release_{name}"] = ("time_ps,fraction_released",
                                        np.column_stack([times[:len(frac)], frac]))
    export_data(args.out, **csv_data)

    # Ekspor koefisien difusi
    d_path = os.path.join(args.out, "diffusion_coefficients.csv")
    with open(d_path, 'w') as f:
        f.write("species,D_cm2_s\n")
        for name, D in D_results.items():
            f.write(f"{name},{D:.6e}\n")
    print(f"  ✓ Koefisien difusi disimpan ke {d_path}")

    print("\n" + "="*60)
    print(f"  ✅ Analisis selesai! Hasil tersimpan di: {args.out}/")
    print("="*60)
    print("\n  File yang dihasilkan:")
    print("    1_msd_diffusion.png     — MSD & koefisien difusi")
    print("    2_radius_of_gyration.png — Swelling rantai polimer")
    print("    3_drug_release.png      — Kinetika pelepasan obat")
    print("    4_water_density_z.png   — Penetrasi air ke kerucut")
    print("    5_rdf.png               — RDF antar spesies")
    print("    6_hbonds_solvation.png  — H-bonds & koordinasi air")
    print("    *.csv                   — Data mentah untuk publikasi\n")


if __name__ == "__main__":
    main()
