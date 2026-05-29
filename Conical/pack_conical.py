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
    # Try importing directly
    sys.path.append("scripts")
    from xyz2lammps import convert_xyz_pdb_to_lammps

# Cone boundary parameters (Optimized to fit target composition at physical density)
XC = 50.0
YC = 50.0
Z_START = 10.0
Z_END = 90.0
Z_LEN = Z_END - Z_START
R_START = 15.0
R_END = 45.0

# Target composition inside the cone
TARGETS = {
    "pla_30mer": {"count": 10, "pdb": "molekul/pdb/pla_30mer.pdb"},
    "pvp_30mer": {"count": 10, "pdb": "molekul/pdb/pvp_30mer.pdb"},
    "leuprolide": {"count": 20, "pdb": "molekul/pdb/leuprolide.pdb"},
    "trehalose": {"count": 20, "pdb": "molekul/pdb/trehalose.pdb"},
    "tip3p_water": {"count": 5000, "pdb": "molekul/pdb/tip3p_water.pdb"}
}

def check_coords_exist():
    """Checks if the component PDB files exist. If not, alerts user to run pack_and_convert.py first."""
    for name, info in TARGETS.items():
        if not os.path.exists(info["pdb"]):
            print(f"Error: Required coordinate file '{info['pdb']}' not found.")
            print("Please run the main packing script first to generate all base structures:")
            print("  python3 scripts/pack_and_convert.py --pla 10 --pvp 10 --leuprolide 20 --trehalose 20 --water 1")
            sys.exit(1)

def count_atoms_in_pdb(pdb_path):
    """Counts the number of HETATM or ATOM lines in a PDB file."""
    count = 0
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                count += 1
    return count

def get_component_bonds(pdb_path):
    """Parses local bonds from a component's PDB CONECT lines."""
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
    """Returns True if ALL atoms in the molecule are inside the conical boundary."""
    for x, y, z in coords_list:
        if z < Z_START or z > Z_END:
            return False
        # Calculate radius of the cone at this z
        r_z = R_START + (R_END - R_START) * (z - Z_START) / Z_LEN
        # Check radial distance from center (XC, YC)
        dist_sq = (x - XC)**2 + (y - YC)**2
        if dist_sq > r_z**2:
            return False
    return True

def pack_cylinder():
    """Generates Packmol input for cylinder packing and runs Packmol if raw PDB does not exist or is incomplete."""
    inp_path = "molekul/pdb/conical_pack_raw.inp"
    pdb_out = "molekul/pdb/conical_pack_raw.pdb"
    
    # Check if raw PDB already exists and is complete
    if os.path.exists(pdb_out):
        try:
            with open(pdb_out, 'rb') as f:
                # Seek to near the end of the file
                f.seek(-100, os.SEEK_END)
                last_chunk = f.read().decode('utf-8', errors='ignore')
                if "END" in last_chunk:
                    print(f"\n[1/4] Found existing complete raw packed file: {pdb_out}. Skipping Packmol run.")
                    return
        except Exception:
            pass
            
    print("\nPreparing Packmol input with optimized cone-conforming regions...")
    # Overpack slightly (factor of 1.2) to allow small relaxation buffer
    overpack_factor = 1.2
    
    with open(inp_path, 'w') as f:
        f.write("# Packmol input for optimized cylinder packing (to conform to cone)\n")
        f.write("tolerance 2.0\n")
        f.write("filetype pdb\n")
        f.write(f"output {pdb_out}\n\n")
        
        # 1. PLA 30-mer (large polymer): restrict to Z = 50 to 90, radius 28.0 (strictly inside cone)
        f.write(f"structure {TARGETS['pla_30mer']['pdb']}\n")
        f.write(f"  number {int(TARGETS['pla_30mer']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 50.0 0. 0. 1. 28.0 40.0\n")
        f.write("end structure\n\n")
        
        # 2. PVP 30-mer (large polymer): restrict to Z = 50 to 90, radius 28.0 (strictly inside cone)
        f.write(f"structure {TARGETS['pvp_30mer']['pdb']}\n")
        f.write(f"  number {int(TARGETS['pvp_30mer']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 50.0 0. 0. 1. 28.0 40.0\n")
        f.write("end structure\n\n")
        
        # 3. Leuprolide (medium peptide): restrict to Z = 40 to 90, radius 24.0 (strictly inside cone)
        f.write(f"structure {TARGETS['leuprolide']['pdb']}\n")
        f.write(f"  number {int(TARGETS['leuprolide']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 40.0 0. 0. 1. 24.0 50.0\n")
        f.write("end structure\n\n")
        
        # 4. Trehalose (small sugar): restrict to Z = 30 to 90, radius 20.0 (strictly inside cone)
        f.write(f"structure {TARGETS['trehalose']['pdb']}\n")
        f.write(f"  number {int(TARGETS['trehalose']['count'] * overpack_factor)}\n")
        f.write(f"  inside cylinder {XC} {YC} 30.0 0. 0. 1. 20.0 60.0\n")
        f.write("end structure\n\n")
        
        # 5. Water: split into 3 stacked cylinders to conform to the cone
        # Total waters = 5000 * 1.2 = 6000
        # Cylinder 1 (narrow bottom): Z = 10 to 35 (height 25), radius 14.0 -> 600 waters
        f.write(f"structure {TARGETS['tip3p_water']['pdb']}\n")
        f.write(f"  number 600\n")
        f.write(f"  inside cylinder {XC} {YC} 10.0 0. 0. 1. 14.0 25.0\n")
        f.write("end structure\n\n")
        
        # Cylinder 2 (medium middle): Z = 35 to 65 (height 30), radius 22.0 -> 1800 waters
        f.write(f"structure {TARGETS['tip3p_water']['pdb']}\n")
        f.write(f"  number 1800\n")
        f.write(f"  inside cylinder {XC} {YC} 35.0 0. 0. 1. 22.0 30.0\n")
        f.write("end structure\n\n")
        
        # Cylinder 3 (wide top): Z = 65 to 90 (height 25), radius 32.0 -> 3600 waters
        f.write(f"structure {TARGETS['tip3p_water']['pdb']}\n")
        f.write(f"  number 3600\n")
        f.write(f"  inside cylinder {XC} {YC} 65.0 0. 0. 1. 32.0 25.0\n")
        f.write("end structure\n\n")
            
    print(f"[1/4] Running Packmol to pack cylinder (this might take a few minutes)...")
    try:
        with open(inp_path, 'r') as infile:
            subprocess.run(["packmol"], stdin=infile, check=True, capture_output=True, text=True)
        print("      Packmol cylinder packing finished successfully!")
    except subprocess.CalledProcessError as e:
        print(f"Error running Packmol:\n{e.stderr}\n{e.stdout}")
        sys.exit(1)

def filter_conical_pdb():
    """Parses PDB, filters molecules inside the cone, and selects exact target counts."""
    raw_pdb = "molekul/pdb/conical_pack_raw.pdb"
    filtered_pdb = "molekul/pdb/packed_conical.pdb"
    
    print("\n[2/4] Filtering molecules mathematically to fit conical boundary...")
    
    # 1. Determine local atom count and bonds for each component
    component_info = {}
    for name, info in TARGETS.items():
        atom_count = count_atoms_in_pdb(info["pdb"])
        bonds = get_component_bonds(info["pdb"])
        component_info[name] = {
            "atom_count": atom_count,
            "bonds": bonds
        }
        print(f"  * Component '{name}': {atom_count} atoms, {len(bonds)} bonds.")

    # 2. Build expected sequence of molecules in the raw PDB
    overpack_factor = 1.2
    expected_sequence = []
    
    # Large molecules
    expected_sequence.extend(["pla_30mer"] * int(TARGETS["pla_30mer"]["count"] * overpack_factor))
    expected_sequence.extend(["pvp_30mer"] * int(TARGETS["pvp_30mer"]["count"] * overpack_factor))
    expected_sequence.extend(["leuprolide"] * int(TARGETS["leuprolide"]["count"] * overpack_factor))
    expected_sequence.extend(["trehalose"] * int(TARGETS["trehalose"]["count"] * overpack_factor))
    
    # Waters
    expected_sequence.extend(["tip3p_water"] * 6000)

    # 3. Read atom lines from raw packed PDB
    atom_lines = []
    with open(raw_pdb, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_lines.append(line)

    print(f"  Read {len(atom_lines)} atom lines from raw PDB.")

    # 4. Group atom lines into molecules based on expected atom counts
    molecules = []
    atom_cursor = 0
    for mol_idx, category in enumerate(expected_sequence):
        if atom_cursor >= len(atom_lines):
            break
        
        atom_count = component_info[category]["atom_count"]
        mol_atoms = atom_lines[atom_cursor : atom_cursor + atom_count]
        atom_cursor += atom_count
        
        # Parse coordinates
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

    print(f"  Grouped atoms into {len(molecules)} molecules.")

    # 5. Filter molecules inside the cone
    candidates = {name: [] for name in TARGETS}
    for mol in molecules:
        cat = mol["category"]
        if is_molecule_inside_cone(mol["coords"]):
            candidates[cat].append(mol)

    # 6. Select exact target counts and build the filtered system
    selected_mols = []
    print("Conical Filter Results:")
    for name, info in TARGETS.items():
        needed = info["count"]
        available = len(candidates[name])
        print(f"  * {name}: Needed {needed}, Found {available} inside cone.")
        
        if available < needed:
            print(f"Error: Not enough molecules packed inside cone for {name} ({available}/{needed}).")
            print("Please check the density parameters or check the script logic.")
            sys.exit(1)
            
        selected_mols.extend(candidates[name][:needed])

    # 7. Write the filtered PDB with corrected atom serials and shifted CONECT lines
    global_bonds = set()
    atom_serial = 1
    
    with open(filtered_pdb, 'w') as f:
        f.write("REMARK   Conical packed system\n")
        f.write("CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1           1\n")
        
        for mol_idx, mol in enumerate(selected_mols):
            cat = mol["category"]
            start_serial = atom_serial
            
            # Write atom lines with updated serial number
            for idx, line in enumerate(mol["atoms"]):
                # Update serial (cols 7-11)
                new_line = line[:6] + f"{atom_serial:>5}" + line[11:]
                f.write(new_line)
                atom_serial += 1
                
            # Shift and add bonds
            local_bonds = component_info[cat]["bonds"]
            for u, v in local_bonds:
                u_global = start_serial + u - 1
                v_global = start_serial + v - 1
                global_bonds.add((min(u_global, v_global), max(u_global, v_global)))

        # Build global adjacency list for bonds
        global_adj = {}
        for u, v in global_bonds:
            if u not in global_adj: global_adj[u] = set()
            if v not in global_adj: global_adj[v] = set()
            global_adj[u].add(v)
            global_adj[v].add(u)

        # Write CONECT lines
        print(f"  Writing {len(global_bonds)} shifted CONECT lines...")
        for u in sorted(global_adj.keys()):
            neighbors = sorted(list(global_adj[u]))
            for k in range(0, len(neighbors), 4):
                chunk = neighbors[k:k+4]
                conect_line = f"CONECT{u:>5}" + "".join(f"{x:>5}" for x in chunk) + "\n"
                f.write(conect_line)
                
        f.write("END\n")
        
    print(f"      Conical PDB written: {filtered_pdb} (Total atoms: {atom_serial - 1})")

def convert_charges_and_lammps():
    """Calculates Gasteiger charges via Open Babel and converts to LAMMPS .data file."""
    prefix = "packed_conical"
    pdb_path = f"molekul/pdb/{prefix}.pdb"
    xyz_path = f"molekul/xyz/{prefix}.xyz"
    mol2_path = f"molekul/mol2/{prefix}.mol2"
    data_out_path = f"molekul/data/{prefix}.data"
    
    # Create directories if they don't exist
    os.makedirs("molekul/xyz", exist_ok=True)
    os.makedirs("molekul/mol2", exist_ok=True)
    os.makedirs("molekul/data", exist_ok=True)
    
    # 1. PDB to XYZ
    print(f"\n[3/4] Converting PDB to XYZ: {xyz_path}...")
    try:
        subprocess.run(["obabel", pdb_path, "-oxyz", "-O", xyz_path], check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print(f"Error converting XYZ: {e.stderr}")
        sys.exit(1)
        
    # 2. PDB to MOL2 (charges)
    print(f"      Calculating Gasteiger charges to MOL2: {mol2_path} (this might take a few minutes)...")
    try:
        subprocess.run(["obabel", pdb_path, "-omol2", "-O", mol2_path, "--partialcharge", "gasteiger"], 
                       check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print(f"Error calculating charges: {e.stderr.decode()}")
        sys.exit(1)
        
    # 3. XYZ+PDB to LAMMPS .data
    print(f"\n[4/4] Converting to LAMMPS data file: {data_out_path}...")
    try:
        convert_xyz_pdb_to_lammps(xyz_path, pdb_path, data_out_path)
    except Exception as e:
        print(f"Error converting to LAMMPS: {e}")
        sys.exit(1)
        
    print(f"\n✨ Success! Conical system packed and converted.")
    print(f"      * PDB Topology: {pdb_path}")
    print(f"      * DATA LAMMPS: {data_out_path}")

def main():
    check_coords_exist()
    pack_cylinder()
    filter_conical_pdb()
    convert_charges_and_lammps()

if __name__ == "__main__":
    main()
