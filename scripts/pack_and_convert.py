#!/usr/bin/env python3
import os
import sys
import argparse
import subprocess
import shutil

# Import LAMMPS conversion module
try:
    from xyz2lammps import convert_xyz_pdb_to_lammps
except ImportError:
    sys.path.append(os.path.dirname(os.path.abspath(__file__)))
    from xyz2lammps import convert_xyz_pdb_to_lammps

# Preset SMILES for new components
LEUPROLIDE_SMILES = "CCNC(=O)[C@@H]1CCCN1C(=O)[C@H](CCCN=C(N)N)NC(=O)[C@H](CC(C)C)NC(=O)[C@@H](CC(C)C)NC(=O)[C@H](CC2=CC=C(C=C2)O)NC(=O)[C@H](CO)NC(=O)[C@H](CC3=CNC4=CC=CC=C34)NC(=O)[C@H](CC5=CN=CN5)NC(=O)[C@@H]6CCC(=O)N6"
TREHALOSE_SMILES = "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O)O)O)O)O"

def check_dependencies():
    """Checks if packmol and obabel are installed."""
    for cmd in ["packmol", "obabel"]:
        if not shutil.which(cmd):
            print(f"Error: Program '{cmd}' not found in system PATH.")
            print("Please install Open Babel and Packmol first.")
            sys.exit(1)

def check_and_generate_structure(mol_name, mol_type, length=None):
    """
    Checks if PDB coordinate file exists in molekul/pdb.
    If not, calls generate_polymer.py or generate_molecule.py to auto-create it.
    """
    pdb_path = f"molekul/pdb/{mol_name}.pdb"
    if os.path.exists(pdb_path):
        print(f"      Found existing coordinates: {pdb_path}")
        return pdb_path

    print(f"      [Auto-Gen] Coordinate file '{pdb_path}' not found. Generating...")
    
    # Check if scripts exist in current directory or relative
    script_dir = os.path.dirname(os.path.abspath(__file__))
    gen_poly_script = os.path.join(script_dir, "generate_polymer.py")
    gen_mol_script = os.path.join(script_dir, "generate_molecule.py")
    
    if mol_type in ["pla", "pvp", "pva"]:
        # Run polymer generator
        cmd = ["python3", gen_poly_script, "--type", mol_type, "-n", str(length), "--out", mol_name]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            print(f"      Successfully generated polymer: {pdb_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error generating polymer: {e.stderr}")
            sys.exit(1)
            
    elif mol_type == "leuprolide":
        # Run molecule generator for leuprolide
        cmd = ["python3", gen_mol_script, "--name", "leuprolide", "--smiles", LEUPROLIDE_SMILES]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            print(f"      Successfully generated Leuprolide: {pdb_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error generating Leuprolide: {e.stderr}")
            sys.exit(1)
            
    elif mol_type == "trehalose":
        # Run molecule generator for trehalose
        cmd = ["python3", gen_mol_script, "--name", "trehalose", "--smiles", TREHALOSE_SMILES]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            print(f"      Successfully generated Trehalose: {pdb_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error generating Trehalose: {e.stderr}")
            sys.exit(1)
            
    elif mol_type == "water":
        cmd = ["python3", gen_mol_script, "--name", "tip3p_water", "--preset"]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            print(f"      Successfully generated Water coordinates: {pdb_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error generating Water: {e.stderr}")
            sys.exit(1)
            
    elif mol_type == "pep":
        cmd = ["python3", gen_mol_script, "--name", "oligopeptida", "--preset"]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            print(f"      Successfully generated Peptide coordinates: {pdb_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error generating Peptide: {e.stderr}")
            sys.exit(1)
            
    elif mol_type == "gula":
        cmd = ["python3", gen_mol_script, "--name", "gula_oligo", "--preset"]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            print(f"      Successfully generated Sugar coordinates: {pdb_path}")
        except subprocess.CalledProcessError as e:
            print(f"Error generating Sugar: {e.stderr}")
            sys.exit(1)
            
    return pdb_path

def run_packmol(inp_path):
    """Runs Packmol with the provided input file."""
    print(f"\n[1/4] Running Packmol with input: {inp_path}...")
    try:
        with open(inp_path, 'r') as infile:
            res = subprocess.run(["packmol"], stdin=infile, capture_output=True, text=True, check=True)
        print("      Packmol completed successfully!")
        for line in res.stdout.split("\n"):
            if "Success!" in line or "Solution written" in line:
                print(f"      {line.strip()}")
    except subprocess.CalledProcessError as e:
        print(f"Error running Packmol:\n{e.stderr}\n{e.stdout}")
        sys.exit(1)

def run_obabel_conversion(prefix):
    """Converts Packmol output PDB to XYZ and MOL2 with partial charges."""
    pdb_path = f"molekul/pdb/{prefix}.pdb"
    xyz_path = f"molekul/xyz/{prefix}.xyz"
    mol2_path = f"molekul/mol2/{prefix}.mol2"
    
    os.makedirs("molekul/xyz", exist_ok=True)
    os.makedirs("molekul/mol2", exist_ok=True)
    
    # 1. Convert PDB to XYZ
    print(f"[2/4] Converting PDB to XYZ: {xyz_path}...")
    try:
        subprocess.run(["obabel", pdb_path, "-oxyz", "-O", xyz_path], check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print(f"Error converting XYZ: {e.stderr}")
        sys.exit(1)
        
    # 2. Convert PDB to MOL2 with Gasteiger charge assignment
    print(f"[3/4] Calculating Gasteiger partial charges to MOL2: {mol2_path}...")
    try:
        subprocess.run(["obabel", pdb_path, "-omol2", "-O", mol2_path, "--partialcharge", "gasteiger"], 
                       check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print(f"Error calculating charges: {e.stderr}")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description="Flexible script to pack custom molecule systems and polymers and convert to charged LAMMPS data files."
    )
    
    # Molecule counts
    parser.add_argument("--pla", type=int, default=0, help="Number of PLA molecules (default: 0)")
    parser.add_argument("--pla_len", type=int, default=30, help="Monomer length of PLA chains (default: 30)")
    
    parser.add_argument("--pvp", type=int, default=0, help="Number of PVP molecules (default: 0)")
    parser.add_argument("--pvp_len", type=int, default=30, help="Monomer length of PVP chains (default: 30)")
    
    parser.add_argument("--pva", type=int, default=0, help="Number of PVA molecules (default: 0)")
    parser.add_argument("--pva_len", type=int, default=30, help="Monomer length of PVA chains (default: 30)")
    
    parser.add_argument("--leuprolide", type=int, default=0, help="Number of Leuprolide molecules (default: 0)")
    parser.add_argument("--trehalose", type=int, default=0, help="Number of Trehalose molecules (default: 0)")
    
    parser.add_argument("--pep", type=int, default=0, help="Number of default oligopeptide molecules (default: 0)")
    parser.add_argument("--gula", type=int, default=0, help="Number of default oligosaccharide molecules (default: 0)")
    parser.add_argument("--water", type=int, default=0, help="Number of TIP3P water molecules (default: 0)")
    
    # Box parameters
    parser.add_argument("--box", type=float, default=80.0, help="Cubic simulation box dimension in Angstrom (default: 80.0)")
    parser.add_argument("--out", default="custom_packed", help="Output filename prefix (default: custom_packed)")
    parser.add_argument("--tolerance", type=float, default=2.0, help="Minimum interatomic spacing in Packmol (default: 2.0)")
    
    args = parser.parse_args()
    check_dependencies()
    
    prefix = args.out
    box_size = args.box
    tolerance = args.tolerance
    
    # Gather requested molecules
    requested = {}
    if args.pla > 0:
        requested[f"pla_{args.pla_len}mer"] = {"count": args.pla, "type": "pla", "len": args.pla_len}
    if args.pvp > 0:
        requested[f"pvp_{args.pvp_len}mer"] = {"count": args.pvp, "type": "pvp", "len": args.pvp_len}
    if args.pva > 0:
        requested[f"pva_{args.pva_len}mer"] = {"count": args.pva, "type": "pva", "len": args.pva_len}
    if args.leuprolide > 0:
        requested["leuprolide"] = {"count": args.leuprolide, "type": "leuprolide"}
    if args.trehalose > 0:
        requested["trehalose"] = {"count": args.trehalose, "type": "trehalose"}
    if args.pep > 0:
        requested["oligopeptida"] = {"count": args.pep, "type": "pep"}
    if args.gula > 0:
        requested["gula_oligo"] = {"count": args.gula, "type": "gula"}
    if args.water > 0:
        requested["tip3p_water"] = {"count": args.water, "type": "water"}
        
    if not requested:
        print("Error: You must specify at least one molecule with count > 0.")
        sys.exit(1)
        
    # Check/Generate coordinates for each component
    print("Verifying and generating coordinates for all components...")
    mol_pdb_paths = {}
    for name, info in requested.items():
        length = info.get("len")
        pdb_path = check_and_generate_structure(name, info["type"], length)
        mol_pdb_paths[name] = pdb_path
        
    # Write Packmol input file (.inp)
    inp_path = f"molekul/pdb/{prefix}.inp"
    pdb_out_path = f"molekul/pdb/{prefix}.pdb"
    os.makedirs("molekul/pdb", exist_ok=True)
    
    print(f"\nPreparing packing configuration: {inp_path}")
    with open(inp_path, 'w') as f:
        f.write(f"# Flexible Packmol input for custom system\n")
        f.write(f"tolerance {tolerance}\n")
        f.write(f"filetype pdb\n")
        f.write(f"output {pdb_out_path}\n\n")
        
        for name, info in requested.items():
            path = mol_pdb_paths[name]
            f.write(f"structure {path}\n")
            f.write(f"  number {info['count']}\n")
            f.write(f"  inside box 0. 0. 0. {box_size} {box_size} {box_size}\n")
            f.write(f"end structure\n\n")
            
    # 1. Run Packmol
    run_packmol(inp_path)
    
    # 2. Run Open Babel charge assignment
    run_obabel_conversion(prefix)
    
    # 3. Convert to LAMMPS data format
    data_out_path = f"molekul/data/{prefix}.data"
    xyz_path = f"molekul/xyz/{prefix}.xyz"
    pdb_path = f"molekul/pdb/{prefix}.pdb"
    os.makedirs("molekul/data", exist_ok=True)
    
    print(f"[4/4] Converting to LAMMPS data file: {data_out_path}...")
    try:
        convert_xyz_pdb_to_lammps(xyz_path, pdb_path, data_out_path)
    except Exception as e:
        print(f"Error converting to LAMMPS: {e}")
        sys.exit(1)
        
    print(f"\n✨ Success! System '{prefix}' packed and converted.")
    print(f"      * PDB Topology: {pdb_out_path}")
    print(f"      * XYZ Coordinates: {xyz_path}")
    print(f"      * DATA LAMMPS: {data_out_path}")
    print(f"\n💡 Configure your LAMMPS script read_data line to use:")
    print(f"      read_data {data_out_path}")

if __name__ == "__main__":
    main()
