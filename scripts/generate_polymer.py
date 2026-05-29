#!/usr/bin/env python3
import os
import sys
import argparse

# Impor generate_molecule untuk melakukan konversi koordinat & data LAMMPS
try:
    from generate_molecule import generate_molecule
except ImportError:
    sys.path.append(os.path.dirname(os.path.abspath(__file__)))
    from generate_molecule import generate_molecule

def build_polymer_smiles(poly_type, length):
    """
    Membangun string SMILES secara dinamis berdasarkan jenis polimer dan panjang monomer (N).
    """
    if length < 1:
        print("Error: Panjang polimer (N) harus minimal 1.")
        sys.exit(1)

    if poly_type == "pla":
        # Polylactic Acid (PLA)
        # Unit berulang: OC(C)C(=O), diakhiri dengan O (agar ter-cap menjadi COOH di ujung)
        return "OC(C)C(=O)" * length + "O"
        
    elif poly_type == "pva":
        # Polyvinyl Alcohol (PVA)
        # Unit berulang: CC(O)
        return "CC(O)" * length
        
    elif poly_type == "pvp":
        # Polyvinylpyrrolidone (PVP)
        # Unit berulang: CC(N1CCCC1=O)
        return "CC(N1CCCC1=O)" * length
        
    elif poly_type == "pep":
        # Polyalanine Peptide (Protein/Peptida analog)
        # Unit berulang: NC(C)C(=O), diakhiri dengan O (COOH di ujung C-terminus)
        return "NC(C)C(=O)" * length + "O"
        
    else:
        print(f"Error: Jenis polimer '{poly_type}' tidak didukung.")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description="Script dinamis untuk menghasilkan struktur 3D polimer N-mer dari monomer dan konversi ke data LAMMPS."
    )
    parser.add_argument(
        "--type", 
        required=True, 
        choices=["pla", "pva", "pvp", "pep"],
        help="Jenis polimer yang ingin dibuat: pla (polylactic acid), pva (polyvinyl alcohol), pvp (polyvinylpyrrolidone), pep (polyalanine peptide)"
    )
    parser.add_argument(
        "-n", "--length", 
        type=int, 
        required=True,
        help="Jumlah monomer (N-mer) yang akan dihubungkan menjadi rantai"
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
        default=1000, 
        help="Langkah optimasi geometri 3D. Rantai panjang membutuhkan langkah lebih banyak (default: 1000)"
    )
    parser.add_argument(
        "--out", 
        help="Nama output file (default: {type}_{n}mer)"
    )
    parser.add_argument(
        "--no-data", 
        action="store_true",
        help="Hanya simpan PDB dan XYZ, lewatkan pembuatan file LAMMPS .data"
    )
    
    args = parser.parse_args()
    
    poly_name = args.out if args.out else f"{args.type}_{args.length}mer"
    smiles = build_polymer_smiles(args.type, args.length)
    
    print(f"\n==========================================")
    # Gunakan istilah generik model untuk melapor identitas
    print(f"🧬 GENERATOR POLIMER DINAMIS v0.1")
    print(f"==========================================")
    print(f"Polimer: {args.type.upper()}")
    print(f"Panjang : {args.length}-mer")
    print(f"SMILES  : {smiles}")
    
    # Jalankan proses generasi koordinat 3D
    generate_molecule(
        name=poly_name,
        smiles=smiles,
        forcefield=args.ff,
        steps=args.steps,
        skip_lammps=args.no_data
    )

if __name__ == "__main__":
    main()
