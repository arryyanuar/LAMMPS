#!/usr/bin/env python3
import os
import sys
import argparse
import subprocess

# Import modul konversi ke LAMMPS jika ada
try:
    from xyz2lammps import convert_xyz_pdb_to_lammps
except ImportError:
    # Fallback jika dijalankan dari luar directory
    sys.path.append(os.path.dirname(os.path.abspath(__file__)))
    from xyz2lammps import convert_xyz_pdb_to_lammps

# Preset SMILES untuk molekul umum di proyek ini
SMILES_PRESETS = {
    # Monomer & Air (untuk mengganti placeholder)
    "pva_monomer": "CC(O)",
    "pla_monomer": "CC(O)C(=O)O",
    "tip3p_water": "O",
    
    # Polimer & Oligomer yang sudah ada di logbook
    "pvp_10mer": "CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)CC(N1CCCC1=O)",
    "pva_20mer": "CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)CC(O)",
    "oligopeptida": "CC(N)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)O", # Penta-alanine (5 unit Alanin)
    "gula_oligo": "OC1C(O)C(OC2C(O)C(O)C(OC3C(O)C(O)C(OC4C(O)C(O)C(O)OC4CO)OC3CO)OC2CO)OC1CO" # Maltotetraose (4 unit Glukosa)
}

def check_obabel():
    """Memeriksa apakah Open Babel terinstall di sistem."""
    try:
        subprocess.run(["obabel", "-V"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
        return True
    except (subprocess.CalledProcessError, FileNotFoundError):
        return False

def generate_molecule(name, smiles, forcefield="MMFF94", steps=500, skip_lammps=False):
    """
    Men-generate struktur 3D molekul dari SMILES menggunakan obabel 
    dan mengonversinya ke format LAMMPS .data.
    """
    pdb_dir = "molekul/pdb"
    xyz_dir = "molekul/xyz"
    data_dir = "molekul/data"
    
    # Buat directory jika belum ada
    os.makedirs(pdb_dir, exist_ok=True)
    os.makedirs(xyz_dir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)
    
    pdb_path = os.path.join(pdb_dir, f"{name}.pdb")
    xyz_path = os.path.join(xyz_dir, f"{name}.xyz")
    data_path = os.path.join(data_dir, f"{name}.data")
    
    print(f"\n[1/3] Men-generate koordinat 3D untuk '{name}'...")
    print(f"      SMILES: {smiles}")
    print(f"      Force Field: {forcefield} (Optimization: {steps} steps)")
    
    # 1. Jalankan obabel untuk membuat PDB dengan koordinat 3D
    # Perintah: obabel -:"SMILES" -opdb -O molekul/pdb/name.pdb --gen3d --steps steps -ff forcefield
    cmd_pdb = [
        "obabel",
        f"-:{smiles}",
        "-opdb",
        "-O", pdb_path,
        "--gen3d",
        "--steps", str(steps),
        "-ff", forcefield
    ]
    
    try:
        res = subprocess.run(cmd_pdb, capture_output=True, text=True, check=True)
        print(f"      PDB sukses dibuat: {pdb_path}")
    except subprocess.CalledProcessError as e:
        print(f"Error saat menjalankan obabel PDB: {e.stderr}")
        sys.exit(1)
        
    # 2. Konversi PDB ke XYZ (agar koordinat 100% sinkron)
    print(f"[2/3] Mengonversi PDB ke XYZ...")
    cmd_xyz = [
        "obabel",
        pdb_path,
        "-oxyz",
        "-O", xyz_path
    ]
    
    try:
        subprocess.run(cmd_xyz, capture_output=True, text=True, check=True)
        print(f"      XYZ sukses dibuat: {xyz_path}")
    except subprocess.CalledProcessError as e:
        print(f"Error saat mengonversi ke XYZ: {e.stderr}")
        sys.exit(1)
        
    # 3. Konversi ke data LAMMPS
    if not skip_lammps:
        print(f"[3/3] Mengonversi ke file input LAMMPS .data...")
        try:
            convert_xyz_pdb_to_lammps(xyz_path, pdb_path, data_path)
        except Exception as e:
            print(f"Error saat mengonversi ke LAMMPS .data: {e}")
            sys.exit(1)
    else:
        print(f"[3/3] Konversi LAMMPS dilewati (--no-data aktif).")
        
    print(f"\n✨ Selesai! Struktur molekul '{name}' berhasil dibuat.")

def main():
    parser = argparse.ArgumentParser(
        description="Script otomatis generator struktur 3D molekul dari SMILES dan konversi ke data LAMMPS."
    )
    parser.add_argument(
        "--name", 
        required=True, 
        help="Nama molekul/file output (contoh: pva_monomer, pla_monomer, custom_mol)"
    )
    parser.add_argument(
        "--smiles", 
        help="String SMILES dari molekul (opsional jika menggunakan preset)"
    )
    parser.add_argument(
        "--preset", 
        action="store_true",
        help="Gunakan preset SMILES yang terdaftar berdasarkan argumen --name"
    )
    parser.add_argument(
        "--ff", 
        default="MMFF94", 
        choices=["MMFF94", "GAFF", "UFF", "Ghemical"],
        help="Force field untuk optimasi geometri 3D (default: MMFF94)"
    )
    parser.add_argument(
        "--steps", 
        type=int, 
        default=500, 
        help="Jumlah langkah optimasi geometri (default: 500)"
    )
    parser.add_argument(
        "--no-data", 
        action="store_true",
        help="Jangan generate file LAMMPS .data (hanya PDB dan XYZ)"
    )
    parser.add_argument(
        "--list-presets",
        action="store_true",
        help="Tampilkan daftar preset SMILES yang tersedia dan keluar"
    )
    
    args = parser.parse_args()
    
    if args.list_presets:
        print("\nDaftar Preset SMILES Tersedia:")
        print("-" * 60)
        for k, v in SMILES_PRESETS.items():
            print(f"  * {k:<15} : {v}")
        print("-" * 60)
        sys.exit(0)
        
    if not check_obabel():
        print("Error: 'obabel' (Open Babel) tidak ditemukan di sistem Anda.")
        print("Silakan install terlebih dahulu dengan perintah: sudo apt install openbabel")
        sys.exit(1)
        
    name = args.name
    smiles = args.smiles
    
    # Logika penentuan SMILES
    if not smiles:
        if name in SMILES_PRESETS:
            smiles = SMILES_PRESETS[name]
            print(f"Menggunakan preset SMILES untuk '{name}'")
        elif args.preset:
            print(f"Error: Preset dengan nama '{name}' tidak ditemukan.")
            print("Gunakan opsi --list-presets untuk melihat daftar preset.")
            sys.exit(1)
        else:
            print("Error: Harap masukkan --smiles ATAU gunakan --name yang sesuai dengan preset.")
            print("Gunakan opsi --list-presets untuk melihat daftar preset.")
            sys.exit(1)
            
    generate_molecule(
        name=name,
        smiles=smiles,
        forcefield=args.ff,
        steps=args.steps,
        skip_lammps=args.no_data
    )

if __name__ == "__main__":
    main()
