import numpy as np

# Baca file XYZ
def read_xyz(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    num_atoms = int(lines[0].strip())
    coords = []
    atom_types = []
    for line in lines[2:2+num_atoms]:
        parts = line.split()
        atom_types.append(parts[0])
        coords.append([float(x) for x in parts[1:4]])
    return num_atoms, atom_types, np.array(coords)

# Parse CONECT dari PDB untuk mengekstrak ikatan, sudut, dan dihedral
def parse_pdb_topology(pdb_filename):
    bonds = set()
    with open(pdb_filename, 'r') as f:
        for line in f:
            if line.startswith("CONECT"):
                # Parse by fixed columns of width 5 starting from index 6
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
    
    # Bangun adjacency list
    adj = {}
    for u, v in bonds:
        if u not in adj: adj[u] = set()
        if v not in adj: adj[v] = set()
        adj[u].add(v)
        adj[v].add(u)
        
    angles = set()
    for b in adj:
        neighbors = list(adj[b])
        for i in range(len(neighbors)):
            for j in range(i + 1, len(neighbors)):
                a = neighbors[i]
                c = neighbors[j]
                angles.add((min(a, c), b, max(a, c)))
                
    dihedrals = set()
    for u, v in bonds:
        u_neighbors = adj[u] - {v}
        v_neighbors = adj[v] - {u}
        for a in u_neighbors:
            for d in v_neighbors:
                if a != d:
                    if a < d:
                        dihedrals.add((a, u, v, d))
                    else:
                        dihedrals.add((d, v, u, a))
                        
    return sorted(list(bonds)), sorted(list(angles)), sorted(list(dihedrals))

# Parse molecule/residue IDs dari PDB untuk membedakan molekul di LAMMPS & OVITO
def parse_pdb_molecule_ids(pdb_filename):
    mol_ids = []
    current_mol_id = 0
    last_res_num = None
    last_res_name = None
    
    with open(pdb_filename, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                # Residue name berada di kolom 18-20 (indeks 17-20 di Python)
                res_name = line[17:20].strip()
                # Residue sequence number berada di kolom 23-26 (indeks 22-26 di Python)
                res_num_str = line[22:26].strip()
                try:
                    res_num = int(res_num_str)
                except ValueError:
                    res_num = 1
                
                # Nama atom berada di kolom 13-16 (indeks 12-16 di Python)
                atom_name = line[12:16].strip()
                
                # Logika penentuan ID molekul
                if "HOH" in res_name.upper() or "WAT" in res_name.upper():
                    # Untuk air: setiap melihat Oksigen, buat ID molekul baru
                    if atom_name.upper().startswith("O"):
                        current_mol_id += 1
                else:
                    # Untuk molekul non-air: ganti ID jika residue number atau nama berubah
                    if res_num != last_res_num or res_name != last_res_name:
                        current_mol_id += 1
                
                mol_ids.append(current_mol_id)
                last_res_num = res_num
                last_res_name = res_name
                
    return mol_ids

# Parse muatan parsial (partial charges) dari file .mol2 yang di-generate Open Babel
def parse_mol2_charges(mol2_filename, atom_types):
    charges = []
    in_atoms = False
    idx = 0
    with open(mol2_filename, 'r') as f:
        for line in f:
            if line.startswith("@<TRIPOS>ATOM"):
                in_atoms = True
                continue
            elif line.startswith("@<TRIPOS>"):
                in_atoms = False
                continue
            
            if in_atoms:
                parts = line.split()
                if len(parts) >= 9:
                    charge = float(parts[8])
                    res_name = parts[7] if len(parts) > 7 else ""
                    atom_type = atom_types[idx] if idx < len(atom_types) else parts[1]
                    
                    # Aturan khusus TIP3P water: Paksa muatan standar TIP3P
                    # Oksigen air = -0.834, Hidrogen air = +0.417
                    if "HOH" in res_name.upper() or "WAT" in res_name.upper():
                        if atom_type.upper().startswith("O"):
                            charge = -0.834
                        elif atom_type.upper().startswith("H"):
                            charge = 0.417
                            
                    charges.append(charge)
                    idx += 1
    return charges

# Tulis file data LAMMPS
def write_lammps_data(filename, num_atoms, atom_types, coords, bonds=None, angles=None, dihedrals=None, mol_ids=None, charges=None):
    # Mapping tipe atom
    atom_type_mapping = {"C": 1, "N": 2, "O": 3, "H": 4}
    
    # Hitung ukuran box dengan padding
    padding = 10.0  # Padding 10 Å
    xlo, xhi = min(coords[:, 0]) - padding, max(coords[:, 0]) + padding
    ylo, yhi = min(coords[:, 1]) - padding, max(coords[:, 1]) + padding
    zlo, zhi = min(coords[:, 2]) - padding, max(coords[:, 2]) + padding

    with open(filename, 'w') as f:
        f.write("LAMMPS Data File\n\n")
        f.write(f"{num_atoms} atoms\n")
        f.write(f"{len(bonds) if bonds else 0} bonds\n")
        f.write(f"{len(angles) if angles else 0} angles\n")
        f.write(f"{len(dihedrals) if dihedrals else 0} dihedrals\n")
        f.write("2 bond types\n")  # Dipisah menjadi 2 tipe ikatan: 1=Heavy-Heavy, 2=Heavy-H
        f.write("1 angle types\n")
        f.write("1 dihedral types\n\n")
        f.write(f"{len(set(atom_type_mapping.values()))} atom types\n\n")

        f.write(f"{xlo} {xhi} xlo xhi\n")
        f.write(f"{ylo} {yhi} ylo yhi\n")
        f.write(f"{zlo} {zhi} zlo zhi\n\n")

        f.write("Masses\n\n")
        f.write("1 12.01  # C\n")
        f.write("2 14.01  # N\n")
        f.write("3 16.00  # O\n")
        f.write("4 1.008  # H\n\n")

        f.write("Atoms\n\n")
        for i in range(num_atoms):
            atom_type = atom_type_mapping.get(atom_types[i], 0)  # Default 0 jika atom tidak dikenali
            mol_id = mol_ids[i] if (mol_ids and i < len(mol_ids)) else 1
            charge = charges[i] if (charges and i < len(charges)) else 0.0
            f.write(f"{i+1} {mol_id} {atom_type} {charge:.6f} {coords[i][0]} {coords[i][1]} {coords[i][2]}\n")

        if bonds:
            f.write("\nBonds\n\n")
            for i, bond in enumerate(bonds):
                u, v = bond[0], bond[1]
                t1, t2 = atom_types[u-1], atom_types[v-1]
                # Tipe 2 untuk ikatan yang melibatkan Hidrogen (H), Tipe 1 untuk Heavy-Heavy
                btype = 2 if (t1 == 'H' or t2 == 'H') else 1
                f.write(f"{i+1} {btype} {u} {v}\n")

        if angles:
            f.write("\nAngles\n\n")
            for i, angle in enumerate(angles):
                f.write(f"{i+1} 1 {angle[0]} {angle[1]} {angle[2]}\n")

        if dihedrals:
            f.write("\nDihedrals\n\n")
            for i, dihedral in enumerate(dihedrals):
                f.write(f"{i+1} 1 {dihedral[0]} {dihedral[1]} {dihedral[2]} {dihedral[3]}\n")

def find_molecule_ids_from_bonds(num_atoms, bonds):
    """Menentukan Molecule ID secara akurat berdasarkan grafik konektivitas ikatan (connected components)."""
    adj = {i: [] for i in range(1, num_atoms + 1)}
    for u, v in bonds:
        adj[u].append(v)
        adj[v].append(u)
        
    visited = [False] * (num_atoms + 1)
    mol_ids = [0] * num_atoms
    current_mol_id = 0
    
    for i in range(1, num_atoms + 1):
        if not visited[i]:
            current_mol_id += 1
            # BFS untuk menemukan semua atom dalam satu molekul
            queue = [i]
            visited[i] = True
            while queue:
                curr = queue.pop(0)
                mol_ids[curr - 1] = current_mol_id
                for neighbor in adj[curr]:
                    if not visited[neighbor]:
                        visited[neighbor] = True
                        queue.append(neighbor)
                        
    return mol_ids

def convert_xyz_pdb_to_lammps(xyz_file, pdb_file, data_file):
    import os
    num_atoms, atom_types, coords = read_xyz(xyz_file)
    bonds, angles, dihedrals = parse_pdb_topology(pdb_file)
    mol_ids = find_molecule_ids_from_bonds(num_atoms, bonds)
    
    # Cari file .mol2 yang sepadan untuk mengekstrak muatan parsial
    charges = None
    mol2_dir = "molekul/mol2"
    prefix = os.path.splitext(os.path.basename(xyz_file))[0]
    mol2_file = os.path.join(mol2_dir, f"{prefix}.mol2")
    
    if os.path.exists(mol2_file):
        print(f"      Memuat muatan parsial dari {mol2_file}...")
        charges = parse_mol2_charges(mol2_file, atom_types)
    else:
        print(f"      Peringatan: File muatan {mol2_file} tidak ditemukan. Muatan diset ke 0.0.")
        
    write_lammps_data(data_file, num_atoms, atom_types, coords, bonds, angles, dihedrals, mol_ids, charges)
    print(f"File {data_file} berhasil dibuat!")

# Main program
if __name__ == "__main__":
    import sys
    import os

    if len(sys.argv) > 1:
        name = sys.argv[1]
        # Jika name adalah path lengkap atau hanya nama molekul
        if name.endswith('.xyz') or name.endswith('.pdb') or name.endswith('.data'):
            name = os.path.splitext(os.path.basename(name))[0]
        
        xyz_file = f"molekul/xyz/{name}.xyz"
        pdb_file = f"molekul/pdb/{name}.pdb"
        data_file = f"molekul/data/{name}.data"
    else:
        xyz_file = "molekul/xyz/pvp_10mer.xyz"
        pdb_file = "molekul/pdb/pvp_10mer.pdb"
        data_file = "molekul/data/pvp_10mer.data"

    if not os.path.exists(xyz_file) or not os.path.exists(pdb_file):
        print(f"Error: File {xyz_file} atau {pdb_file} tidak ditemukan!")
        sys.exit(1)

    convert_xyz_pdb_to_lammps(xyz_file, pdb_file, data_file)