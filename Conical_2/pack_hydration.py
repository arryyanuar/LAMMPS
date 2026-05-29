#!/usr/bin/env python3
import os
import sys
import subprocess

# Import LAMMPS conversion module
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
try:
    from scripts.xyz2lammps import convert_xyz_pdb_to_lammps
except ImportError:
    sys.path.append("scripts")
    from xyz2lammps import convert_xyz_pdb_to_lammps

def read_cured_coords_from_data(data_path):
    """Reads atom coordinates from a cured LAMMPS data file, sorted by atom ID."""
    coords_dict = {}
    in_atoms_section = False
    
    with open(data_path, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("Atoms"):
                in_atoms_section = True
                continue
            elif in_atoms_section and stripped[0].isdigit():
                parts = stripped.split()
                # LAMMPS Atoms format: atom_ID molecule_ID atom_type charge x y z ...
                atom_id = int(parts[0])
                x = float(parts[4])
                y = float(parts[5])
                z = float(parts[6])
                coords_dict[atom_id] = (x, y, z)
            elif in_atoms_section and (stripped.startswith("Bonds") or stripped.startswith("Velocities")):
                break
                
    # Sort by atom_id and return coordinate list
    sorted_coords = [coords_dict[i] for i in sorted(coords_dict.keys())]
    return sorted_coords

def update_pdb_coordinates(dry_pdb_path, coords_list, output_pdb_path):
    """Writes a new PDB file with updated coordinates from coords_list, preserving all metadata."""
    coord_idx = 0
    with open(dry_pdb_path, 'r') as infile, open(output_pdb_path, 'w') as outfile:
        for line in infile:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                if coord_idx < len(coords_list):
                    x, y, z = coords_list[coord_idx]
                    # Update coordinates in columns 31-54 (index 30 to 54)
                    new_line = line[:30] + f"{x:>8.3f}{y:>8.3f}{z:>8.3f}" + line[54:]
                    outfile.write(new_line)
                    coord_idx += 1
                else:
                    outfile.write(line)
            else:
                outfile.write(line)
    print(f"      Updated {coord_idx} coordinates in {output_pdb_path}")

def run_packmol_hydration():
    inp_path = "molekul/pdb/microneedle_solvated.inp"
    pdb_out = "molekul/pdb/microneedle_solvated.pdb"
    
    print("\n[2/4] Preparing Packmol input for hydration...")
    with open(inp_path, 'w') as f:
        f.write("# Packmol input for solvating cured microneedle\n")
        f.write("tolerance 2.0\n")
        f.write("filetype pdb\n")
        f.write(f"output {pdb_out}\n\n")
        
        # Cured microneedle as a fixed structure
        f.write("structure molekul/pdb/microneedle_cured_clean.pdb\n")
        f.write("  number 1\n")
        f.write("  fixed 0. 0. 0. 0. 0. 0.\n")
        f.write("end structure\n\n")
        
        # TIP3P Water packed in the box around it (only below z=90.0 so the base is not exposed to water)
        f.write("structure molekul/pdb/tip3p_water.pdb\n")
        f.write("  number 5000\n")
        f.write("  inside box 0. 0. 0. 100. 100. 90.0\n")
        f.write("end structure\n\n")
        
    print("      Running Packmol to solvate microneedle...")
    try:
        with open(inp_path, 'r') as infile:
            subprocess.run(["packmol"], stdin=infile, check=True, capture_output=True, text=True)
        print("      Packmol finished successfully!")
    except subprocess.CalledProcessError as e:
        print(f"Error running Packmol:\n{e.stderr}\n{e.stdout}")
        sys.exit(1)

def convert_charges_and_lammps():
    prefix = "microneedle_solvated"
    pdb_path = f"molekul/pdb/{prefix}.pdb"
    xyz_path = f"molekul/xyz/{prefix}.xyz"
    mol2_path = f"molekul/mol2/{prefix}.mol2"
    data_out_path = f"molekul/data/{prefix}.data"
    
    print(f"\n[3/4] Converting solvated PDB to XYZ: {xyz_path}...")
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
        
    print(f"\n✨ Success! Solvated microneedle packed and converted.")

def main():
    cured_data = "molekul/data/microneedle_cured.data"
    dry_pdb = "molekul/pdb/microneedle_dry.pdb"
    cured_pdb_clean = "molekul/pdb/microneedle_cured_clean.pdb"
    
    if not os.path.exists(cured_data):
        print(f"Error: Cured data file '{cured_data}' not found. Run in.curing first.")
        sys.exit(1)
        
    print("\n[1/4] Extracting cured coordinates and updating PDB...")
    coords = read_cured_coords_from_data(cured_data)
    update_pdb_coordinates(dry_pdb, coords, cured_pdb_clean)
    
    run_packmol_hydration()
    convert_charges_and_lammps()

if __name__ == "__main__":
    main()
