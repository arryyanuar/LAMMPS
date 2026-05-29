#!/usr/bin/env python3
import os
import sys
import subprocess
import numpy as np

# Import LAMMPS conversion module
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
try:
    from scripts.xyz2lammps import convert_xyz_pdb_to_lammps
except ImportError:
    sys.path.append("scripts")
    from xyz2lammps import convert_xyz_pdb_to_lammps

# Cone boundary parameters
XC = 50.0
YC = 50.0
Z_START = 10.0
Z_END = 90.0
Z_LEN = Z_END - Z_START
R_START = 15.0
R_END = 45.0

# Target composition inside cone (dry needle only — air di-inject terpisah)
TARGETS = {
    "pla_30mer":  {"count": 10, "pdb": "molekul/pdb/pla_30mer.pdb"},
    "pvp_30mer":  {"count": 10, "pdb": "molekul/pdb/pvp_30mer.pdb"},
    "leuprolide": {"count": 20, "pdb": "molekul/pdb/leuprolide.pdb"},
    "trehalose":  {"count": 20, "pdb": "molekul/pdb/trehalose.pdb"},
}

# Air TIP3P yang akan di-inject ke dalam kerucut setelah packing polimer
N_WATER_INSIDE_CONE = 3000
WATER_PDB = "molekul/pdb/tip3p_water.pdb"


def check_coords_exist():
    for name, info in TARGETS.items():
        if not os.path.exists(info["pdb"]):
            print(f"Error: Required coordinate file '{info['pdb']}' not found.")
            sys.exit(1)

def count_atoms_in_pdb(pdb_path):
    count = 0
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                count += 1
    return count

def get_component_bonds(pdb_path):
    bonds = set()
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith("CONECT"):
                parts = []
                for i in range(6, len(line.rstrip()), 5):
                    field = line[i:i+5].strip()
                    if field:
                        try:
                            parts.append(int(field))
                        except ValueError:
                            pass
                if len(parts) < 2:
                    continue
                u = parts[0]
                for v in parts[1:]:
                    bonds.add((min(u, v), max(u, v)))
    return bonds

def is_molecule_inside_cone(coords_list):
    for x, y, z in coords_list:
        if z < Z_START or z > Z_END:
            return False
        r_z = R_START + (R_END - R_START) * (z - Z_START) / Z_LEN
        dist_sq = (x - XC)**2 + (y - YC)**2
        if dist_sq > r_z**2:
            return False
    return True

def pack_dry_system():
    inp_path = "molekul/pdb/microneedle_dry_raw.inp"
    pdb_out = "molekul/pdb/microneedle_dry_raw.pdb"
    
    print("\n[1/4] Preparing Packmol input for dry microneedle...")
    overpack_factor = 1.5
    
    with open(inp_path, 'w') as f:
        f.write("# Packmol input for dry microneedle packing\n")
        f.write("tolerance 2.0\n")
        f.write("filetype pdb\n")
        f.write(f"output {pdb_out}\n\n")
        
        # PLA 30-mer (Z = 50 to 90, radius 35.0)
        f.write(f"structure {TARGETS['pla_30mer']['pdb']}\n")
        f.write(f"  number {int(TARGETS['pla_30mer']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 50.0 0. 0. 1. 35.0 40.0\n")
        f.write("end structure\n\n")
        
        # PVP 30-mer (Z = 50 to 90, radius 35.0)
        f.write(f"structure {TARGETS['pvp_30mer']['pdb']}\n")
        f.write(f"  number {int(TARGETS['pvp_30mer']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 50.0 0. 0. 1. 35.0 40.0\n")
        f.write("end structure\n\n")
        
        # Leuprolide (Z = 40 to 90, radius 30.0)
        f.write(f"structure {TARGETS['leuprolide']['pdb']}\n")
        f.write(f"  number {int(TARGETS['leuprolide']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 40.0 0. 0. 1. 30.0 50.0\n")
        f.write("end structure\n\n")
        
        # Trehalose (Z = 30 to 90, radius 25.0)
        f.write(f"structure {TARGETS['trehalose']['pdb']}\n")
        f.write(f"  number {int(TARGETS['trehalose']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 30.0 0. 0. 1. 25.0 60.0\n")
        f.write("end structure\n\n")
        
    print("      Running Packmol (dry components only)...")
    try:
        with open(inp_path, 'r') as infile:
            subprocess.run(["packmol"], stdin=infile, check=True, capture_output=True, text=True)
        print("      Packmol finished successfully!")
    except subprocess.CalledProcessError as e:
        print(f"Error running Packmol:\n{e.stderr}\n{e.stdout}")
        sys.exit(1)

def filter_dry_pdb():
    raw_pdb = "molekul/pdb/microneedle_dry_raw.pdb"
    filtered_pdb = "molekul/pdb/microneedle_dry.pdb"
    
    print("\n[2/4] Filtering dry molecules mathematically to fit cone...")
    component_info = {}
    for name, info in TARGETS.items():
        atom_count = count_atoms_in_pdb(info["pdb"])
        bonds = get_component_bonds(info["pdb"])
        component_info[name] = {"atom_count": atom_count, "bonds": bonds}

    overpack_factor = 1.5
    expected_sequence = []
    expected_sequence.extend(["pla_30mer"] * int(TARGETS["pla_30mer"]["count"] * overpack_factor))
    expected_sequence.extend(["pvp_30mer"] * int(TARGETS["pvp_30mer"]["count"] * overpack_factor))
    expected_sequence.extend(["leuprolide"] * int(TARGETS["leuprolide"]["count"] * overpack_factor))
    expected_sequence.extend(["trehalose"] * int(TARGETS["trehalose"]["count"] * overpack_factor))
    # Air TIDAK dimasukkan di sini — akan di-inject terpisah oleh inject_water_into_cone()

    atom_lines = []
    with open(raw_pdb, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_lines.append(line)

    molecules = []
    atom_cursor = 0
    for mol_idx, category in enumerate(expected_sequence):
        if atom_cursor >= len(atom_lines):
            break
        atom_count = component_info[category]["atom_count"]
        mol_atoms = atom_lines[atom_cursor : atom_cursor + atom_count]
        atom_cursor += atom_count
        
        coords = []
        for line in mol_atoms:
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append((x, y, z))
            except ValueError:
                pass
                
        molecules.append({
            "category": category,
            "atoms": mol_atoms,
            "coords": coords
        })

    candidates = {name: [] for name in TARGETS}
    for mol in molecules:
        cat = mol["category"]
        if is_molecule_inside_cone(mol["coords"]):
            candidates[cat].append(mol)

    selected_mols = []
    for name, info in TARGETS.items():
        needed = info["count"]
        available = len(candidates[name])
        print(f"  * {name}: Needed {needed}, Found {available} inside cone.")
        if available < needed:
            print(f"Error: Not enough molecules packed inside cone for {name} ({available}/{needed}).")
            sys.exit(1)
        selected_mols.extend(candidates[name][:needed])

    global_bonds = set()
    atom_serial = 1
    with open(filtered_pdb, 'w') as f:
        f.write("REMARK   Dry microneedle system\n")
        f.write("CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1           1\n")
        for mol in selected_mols:
            cat = mol["category"]
            start_serial = atom_serial
            for line in mol["atoms"]:
                new_line = line[:6] + f"{atom_serial:>5}" + line[11:]
                f.write(new_line)
                atom_serial += 1
            for u, v in component_info[cat]["bonds"]:
                global_bonds.add((start_serial + u - 1, start_serial + v - 1))

        global_adj = {}
        for u, v in global_bonds:
            if u not in global_adj: global_adj[u] = set()
            if v not in global_adj: global_adj[v] = set()
            global_adj[u].add(v)
            global_adj[v].add(u)

        for u in sorted(global_adj.keys()):
            neighbors = sorted(list(global_adj[u]))
            for k in range(0, len(neighbors), 4):
                chunk = neighbors[k:k+4]
                f.write(f"CONECT{u:>5}" + "".join(f"{x:>5}" for x in chunk) + "\n")
        f.write("END\n")
    print(f"      Filtered dry PDB written: {filtered_pdb} ({atom_serial - 1} atoms)")

def convert_charges_and_lammps(pdb_path=None):
    if pdb_path is None:
        pdb_path = "molekul/pdb/microneedle_dry.pdb"
    prefix = os.path.splitext(os.path.basename(pdb_path))[0]
    xyz_path      = f"molekul/xyz/{prefix}.xyz"
    mol2_path     = f"molekul/mol2/{prefix}.mol2"
    data_out_path = f"molekul/data/{prefix}.data"
    
    os.makedirs("molekul/xyz", exist_ok=True)
    os.makedirs("molekul/mol2", exist_ok=True)
    os.makedirs("molekul/data", exist_ok=True)
    
    print(f"\n[3/4] Converting PDB to XYZ: {xyz_path}...")
    try:
        subprocess.run(["obabel", pdb_path, "-oxyz", "-O", xyz_path], check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print(f"Error converting XYZ: {e.stderr}")
        sys.exit(1)
        
    print(f"      Calculating Gasteiger charges to MOL2: {mol2_path}...")
    try:
        subprocess.run(["obabel", pdb_path, "-omol2", "-O", mol2_path, "--partialcharge", "gasteiger"], 
                       check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print(f"Error calculating charges: {e.stderr.decode()}")
        sys.exit(1)
        
    print(f"\n[4/4] Converting to LAMMPS data file: {data_out_path}...")
    try:
        convert_xyz_pdb_to_lammps(xyz_path, pdb_path, data_out_path)
    except Exception as e:
        print(f"Error converting to LAMMPS: {e}")
        sys.exit(1)
        
    print(f"\n✨ Success! System packed and converted: {data_out_path}")


def inject_water_into_cone():
    """
    Injeksikan N_WATER_INSIDE_CONE molekul air TIP3P ke dalam kerucut.
    Posisi dipilih secara acak dalam kerucut, dengan cek clash sederhana.
    """
    import random
    filtered_pdb    = "molekul/pdb/microneedle_dry.pdb"
    water_with_pdb  = "molekul/pdb/microneedle_dry_with_water.pdb"

    print(f"\n[2.5/4] Injecting {N_WATER_INSIDE_CONE} water molecules into cone...")

    # 1. Baca geometri atom yang sudah ada (untuk clash check)
    existing_coords = []
    existing_lines  = []
    with open(filtered_pdb, 'r') as f:
        for line in f:
            existing_lines.append(line)
            if line.startswith("ATOM") or line.startswith("HETATM"):
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    existing_coords.append(np.array([x, y, z]))
                except ValueError:
                    pass

    existing_arr = np.array(existing_coords)  # shape (N, 3)
    CLASH_DIST   = 2.5  # Å
    O_H_BOND     = 0.9572  # Å
    H_O_H_ANGLE  = 104.52  # derajat

    def sample_random_in_cone():
        """Sample random point strictly inside the cone."""
        for _ in range(10000):
            z  = random.uniform(Z_START + 1.0, Z_END - 1.0)
            rz = R_START + (R_END - R_START) * (z - Z_START) / Z_LEN
            r  = random.uniform(0, rz * 0.9)  # 10% margin dari dinding
            theta = random.uniform(0, 2 * np.pi)
            x = XC + r * np.cos(theta)
            y = YC + r * np.sin(theta)
            return np.array([x, y, z])
        return None

    def no_clash(pos, existing):
        """True jika pos tidak clash dengan atom yang sudah ada."""
        if len(existing) == 0:
            return True
        dist = np.sqrt(np.sum((existing - pos)**2, axis=1))
        return np.min(dist) > CLASH_DIST

    # 2. Baca koordinat single water molecule dari tip3p_water.pdb
    water_template = []
    if os.path.exists(WATER_PDB):
        with open(WATER_PDB, 'r') as f:
            for line in f:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        water_template.append((line, np.array([x, y, z])))
                    except ValueError:
                        pass
    else:
        # Buat geometri TIP3P default jika file tidak ada
        # O di origin, 2 H di sudut 104.52°
        half = np.radians(H_O_H_ANGLE / 2)
        water_template = [
            ("HETATM    1  OH2 TIP     1       0.000   0.000   0.000  1.00  0.00\n",
             np.array([0.0, 0.0, 0.0])),
            ("HETATM    2  H1  TIP     1       0.957   0.000   0.000  1.00  0.00\n",
             np.array([O_H_BOND * np.sin(half), 0.0, O_H_BOND * np.cos(half)])),
            ("HETATM    3  H2  TIP     1      -0.957   0.000   0.000  1.00  0.00\n",
             np.array([-O_H_BOND * np.sin(half), 0.0, O_H_BOND * np.cos(half)])),
        ]

    # Pusat template air (O adalah atom pertama)
    w_center = water_template[0][1].copy()
    w_coords = np.array([a[1] for a in water_template]) - w_center

    # 3. Lakukan injeksi
    n_placed   = 0
    max_tries  = N_WATER_INSIDE_CONE * 200
    placed_wat = []  # list of (line, coord) untuk water atoms yang berhasil ditempatkan
    all_existing = list(existing_arr)  # mutable list

    print(f"      Mencoba menempatkan {N_WATER_INSIDE_CONE} molekul air...")
    random.seed(42)
    np.random.seed(42)

    for attempt in range(max_tries):
        if n_placed >= N_WATER_INSIDE_CONE:
            break
        pos_O = sample_random_in_cone()
        if pos_O is None:
            continue

        # Posisi semua atom water
        new_coords = w_coords + pos_O

        # Clash check terhadap semua atom yang sudah ada
        all_ok = True
        for nc in new_coords:
            if not no_clash(nc, np.array(all_existing) if all_existing else np.zeros((0, 3))):
                all_ok = False
                break

        if all_ok:
            # Catat atom baru
            for i, (orig_line, rel_coord) in enumerate(water_template):
                abs_coord = new_coords[i]
                placed_wat.append((orig_line, abs_coord))
                all_existing.append(abs_coord)
            n_placed += 1

        if n_placed % 500 == 0 and n_placed > 0 and attempt % 1000 == 0:
            print(f"      {n_placed}/{N_WATER_INSIDE_CONE} molekul air ditempatkan...")

    print(f"      Berhasil menempatkan {n_placed}/{N_WATER_INSIDE_CONE} molekul air.")
    if n_placed < N_WATER_INSIDE_CONE:
        print(f"      [!] Hanya {n_placed} dari {N_WATER_INSIDE_CONE} molekul dapat ditempatkan.")
        print(f"          Ini normal jika kerucut sudah cukup padat.")

    # 4. Tulis PDB gabungan
    atom_serial = len(existing_coords) + 1
    mol_id_water = 1000  # offset mol ID untuk air

    with open(water_with_pdb, 'w') as out:
        # Tulis baris yang bukan END/CONECT
        for line in existing_lines:
            if not line.startswith("END") and not line.startswith("CONECT"):
                out.write(line)
            elif line.startswith("CONECT"):
                out.write(line)

        # Tulis atom air
        atoms_per_mol = len(water_template)
        for i, (orig_line, abs_coord) in enumerate(placed_wat):
            mol_offset = mol_id_water + i // atoms_per_mol
            new_line = (f"HETATM{atom_serial:5d}" +
                        orig_line[11:17] +  # atom name
                        f"HOH W{mol_offset % 9999:4d}    " +
                        f"{abs_coord[0]:8.3f}{abs_coord[1]:8.3f}{abs_coord[2]:8.3f}" +
                        "  1.00  0.00\n")
            out.write(new_line)
            atom_serial += 1

        out.write("END\n")

    print(f"      PDB dengan air disimpan: {water_with_pdb} ({atom_serial-1} atoms)")
    return water_with_pdb


def main():
    check_coords_exist()
    pack_dry_system()
    filter_dry_pdb()
    water_pdb = inject_water_into_cone()
    # Konversi PDB yang sudah berisi polimer + air ke LAMMPS data
    convert_charges_and_lammps(water_pdb)

if __name__ == "__main__":
    main()
