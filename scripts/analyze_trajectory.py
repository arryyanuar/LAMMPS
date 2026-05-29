#!/usr/bin/env python3
import os
import sys
import numpy as np

# Atom type masses (C=12.011, N=14.007, O=15.999, H=1.008)
ATOM_MASSES = {
    1: 12.011,  # C
    2: 14.007,  # N
    3: 15.999,  # O
    4: 1.008   # H
}

def parse_trajectory(traj_path, max_frames=None):
    """
    Parses a LAMMPS trajectory file frame by frame.
    Yields timestep, box_lengths, and atom data for each frame.
    """
    if not os.path.exists(traj_path):
        print(f"Error: Trajectory file not found at {traj_path}")
        sys.exit(1)
        
    print(f"Opening trajectory file: {traj_path}...")
    
    with open(traj_path, 'r') as f:
        frame_idx = 0
        timestep = None
        num_atoms = 0
        box_bounds = []
        atom_data = []
        in_atoms = False
        
        for line in f:
            line_str = line.strip()
            
            if line_str.startswith("ITEM: TIMESTEP"):
                if atom_data:
                    yield timestep, np.array(box_bounds), np.array(atom_data)
                    frame_idx += 1
                    if max_frames and frame_idx >= max_frames:
                        return
                timestep = None
                box_bounds = []
                atom_data = []
                in_atoms = False
                
            elif line_str.startswith("ITEM: NUMBER OF ATOMS"):
                pass
            elif line_str.startswith("ITEM: BOX BOUNDS"):
                pass
            elif line_str.startswith("ITEM: ATOMS"):
                in_atoms = True
            elif in_atoms:
                parts = line_str.split()
                # Expected format: id mol type x y z
                atom_data.append([
                    int(parts[0]),    # id
                    int(parts[1]),    # mol_id
                    int(parts[2]),    # type
                    float(parts[3]),  # x
                    float(parts[4]),  # y
                    float(parts[5])   # z
                ])
            else:
                # Parse box bounds or timestep value
                parts = line_str.split()
                if len(parts) == 2:
                    box_bounds.append([float(x) for x in parts])
                elif timestep is None:
                    timestep = int(line_str)
                    
        # Yield the last frame
        if atom_data:
            yield timestep, np.array(box_bounds), np.array(atom_data)

def analyze_system():
    traj_path = "outputs/trajectories/packed_custom_solvated_traj.lammpstrj"
    analysis_dir = "outputs/analysis"
    os.makedirs(analysis_dir, exist_ok=True)
    
    # 1. First Pass: Read first frame to determine system topology (molecule groupings)
    frames_gen = parse_trajectory(traj_path, max_frames=1)
    try:
        first_step, first_box, first_atoms = next(frames_gen)
    except StopIteration:
        print("Error: Trajectory is empty.")
        return
        
    print(f"System has {len(first_atoms)} atoms.")
    
    # Identify molecules
    # atom_data columns: 0:id, 1:mol_id, 2:type, 3:x, 4:y, 5:z
    mol_ids = first_atoms[:, 1].astype(int)
    atom_types = first_atoms[:, 2].astype(int)
    atom_ids = first_atoms[:, 0].astype(int)
    
    unique_mols = np.unique(mol_ids)
    num_mols = len(unique_mols)
    print(f"Identified {num_mols} unique molecules.")
    
    # Classify molecules by size/type (PLA: mol 1-10, PVP: mol 11-20, Pep: 21-24, Gula: 25-28, Water: 29+)
    # We will build mapping for molecule classifications
    mol_info = {}
    for m in unique_mols:
        indices = np.where(mol_ids == m)[0]
        m_types = atom_types[indices]
        m_masses = np.array([ATOM_MASSES.get(t, 12.0) for t in m_types])
        total_mass = np.sum(m_masses)
        num_atoms = len(indices)
        
        # Classification
        if 1 <= m <= 10:
            category = "PLA"
        elif 11 <= m <= 20:
            category = "PVP"
        elif 21 <= m <= 24:
            category = "Peptide"
        elif 25 <= m <= 28:
            category = "Oligosaccharide"
        else:
            category = "Water"
            
        mol_info[m] = {
            "indices": indices,
            "masses": m_masses,
            "total_mass": total_mass,
            "num_atoms": num_atoms,
            "category": category
        }
        
    # Print system composition summary
    categories = ["PLA", "PVP", "Peptide", "Oligosaccharide", "Water"]
    for cat in categories:
        count = sum(1 for m in unique_mols if mol_info[m]["category"] == cat)
        atoms_per_mol = next((mol_info[m]["num_atoms"] for m in unique_mols if mol_info[m]["category"] == cat), 0)
        print(f"  * {cat}: {count} molecules ({atoms_per_mol} atoms/molecule)")

    # 2. Loop through all frames to collect data
    timesteps = []
    avg_rg_pla = []
    avg_rg_pvp = []
    
    # Store COM trajectories for MSD (shape: [num_frames, num_mols, 3])
    com_trajectories = []
    
    # For RDF: we will store coordinates for selected frames (e.g. every 10th frame) to speed up
    rdf_frames = []
    rdf_box_sizes = []
    
    frame_idx = 0
    for timestep, box_bounds, atoms in parse_trajectory(traj_path):
        timesteps.append(timestep)
        box_lengths = box_bounds[:, 1] - box_bounds[:, 0]
        
        # Sort atoms by ID to ensure consistency with first pass
        # LAMMPS trajectories can sometimes have shuffled atom lists, sorting guarantees correct mapping
        sort_idx = np.argsort(atoms[:, 0])
        sorted_atoms = atoms[sort_idx]
        coords = sorted_atoms[:, 3:6]
        
        # Calculate COM and Rg for each molecule
        frame_com = np.zeros((num_mols, 3))
        rg_vals = { "PLA": [], "PVP": [] }
        
        for m_idx, m in enumerate(unique_mols):
            info = mol_info[m]
            idx = info["indices"]
            m_coords = coords[idx]
            masses = info["masses"]
            total_mass = info["total_mass"]
            
            # Center of mass calculation
            com = np.sum(m_coords * masses[:, np.newaxis], axis=0) / total_mass
            frame_com[m_idx] = com
            
            # Rg calculation for polymers
            if info["category"] in ["PLA", "PVP"]:
                diff = m_coords - com
                rg = np.sqrt(np.sum(np.sum(diff**2, axis=1) * masses) / total_mass)
                rg_vals[info["category"]].append(rg)
                
        com_trajectories.append(frame_com)
        avg_rg_pla.append(np.mean(rg_vals["PLA"]))
        avg_rg_pvp.append(np.mean(rg_vals["PVP"]))
        
        # Save frame data for RDF calculation (every 10th frame)
        if frame_idx % 10 == 0:
            rdf_frames.append(coords.copy())
            rdf_box_sizes.append(box_lengths)
            
        frame_idx += 1
        if frame_idx % 100 == 0:
            print(f"  Processed {frame_idx} frames...")
            
    num_frames = len(timesteps)
    print(f"Processing finished. Total frames: {num_frames}")
    
    # 0.5 fs timestep, dump every 20 steps
    time_ps = np.array(timesteps) * 0.5 / 1000.0
    
    # Save Radius of Gyration
    rg_data_path = os.path.join(analysis_dir, "radius_of_gyration.csv")
    with open(rg_data_path, 'w', newline='') as f:
        writer = csv_writer = csv = __import__('csv').writer(f)
        writer.writerow(["Step", "Time (ps)", "PLA Rg (A)", "PVP Rg (A)"])
        for i in range(num_frames):
            writer.writerow([timesteps[i], time_ps[i], avg_rg_pla[i], avg_rg_pvp[i]])
    print(f"Saved Radius of Gyration to {rg_data_path}")
    
    # 3. Calculate MSD (Mean Squared Displacement)
    print("Calculating Mean Squared Displacement (MSD)...")
    com_trajectories = np.array(com_trajectories) # Shape: [num_frames, num_mols, 3]
    
    # Unwrap COM coordinates using PBC minimum image displacement
    unwrapped_com = np.zeros_like(com_trajectories)
    unwrapped_com[0] = com_trajectories[0]
    
    # Estimate average box lengths (since it's constant volume NVT, bounds are constant)
    box_lengths = first_box[:, 1] - first_box[:, 0]
    
    for f in range(1, num_frames):
        disp = com_trajectories[f] - com_trajectories[f-1]
        # Minimum image correction for COM jumps
        disp = disp - box_lengths * np.round(disp / box_lengths)
        unwrapped_com[f] = unwrapped_com[f-1] + disp
        
    # Calculate MSD for each category
    msd_results = {cat: np.zeros(num_frames) for cat in categories}
    
    for cat in categories:
        # Get indices of molecules in this category
        cat_mol_indices = [i for i, m in enumerate(unique_mols) if mol_info[m]["category"] == cat]
        
        # unwrapped_com[:, cat_mol_indices, :] has shape [num_frames, num_mols_in_cat, 3]
        cat_coms = unwrapped_com[:, cat_mol_indices, :]
        
        # Calculate displacement from t=0
        disp_from_zero = cat_coms - cat_coms[0] # Shape: [num_frames, num_mols_in_cat, 3]
        sq_disp = np.sum(disp_from_zero**2, axis=2) # Shape: [num_frames, num_mols_in_cat]
        
        # Average over all molecules in category
        msd_results[cat] = np.mean(sq_disp, axis=1)
        
    # Save MSD
    msd_data_path = os.path.join(analysis_dir, "msd_diffusion.csv")
    with open(msd_data_path, 'w', newline='') as f:
        writer = __import__('csv').writer(f)
        writer.writerow(["Step", "Time (ps)", "PLA MSD (A^2)", "PVP MSD (A^2)", "Peptide MSD (A^2)", "Oligosaccharide MSD (A^2)", "Water MSD (A^2)"])
        for i in range(num_frames):
            writer.writerow([
                timesteps[i], time_ps[i], 
                msd_results["PLA"][i], msd_results["PVP"][i],
                msd_results["Peptide"][i], msd_results["Oligosaccharide"][i],
                msd_results["Water"][i]
            ])
    print(f"Saved MSD data to {msd_data_path}")
    
    # Calculate Diffusion Coefficients (D) by linear fitting MSD = 6Dt
    # We will fit between 1.0 ps and 5.0 ps (excluding initial ballistic regime)
    fit_idx = np.where((time_ps >= 1.0) & (time_ps <= 5.0))[0]
    diffusion_coefs = {}
    
    print("\nEstimated Diffusion Coefficients (D):")
    for cat in categories:
        if len(fit_idx) > 2:
            slope, intercept = np.polyfit(time_ps[fit_idx], msd_results[cat][fit_idx], 1)
            # D = slope / 6 in A^2/ps
            # Convert D from A^2/ps to cm^2/s:
            # 1 A^2/ps = 1e-16 m^2 / 1e-12 s = 1e-4 m^2/s = 1e-0 cm^2/s
            # Wait, 1 A^2/ps = (10^-10 m)^2 / 10^-12 s = 10^-20 m^2 / 10^-12 s = 10^-8 m^2/s = 10^-4 cm^2/s.
            # Let's double check:
            # 1 A = 10^-8 cm. 1 A^2 = 10^-16 cm^2.
            # 1 ps = 10^-12 s.
            # 1 A^2/ps = 10^-16 cm^2 / 10^-12 s = 10^-4 cm^2/s.
            # Yes! D_cm2_s = D_A2_ps * 1e-4.
            d_a2_ps = slope / 6.0
            d_cm2_s = d_a2_ps * 1e-4
            diffusion_coefs[cat] = d_cm2_s
            print(f"  * {cat}: D = {d_cm2_s:.4e} cm^2/s ({d_a2_ps:.4f} A^2/ps)")
        else:
            diffusion_coefs[cat] = 0.0
            print(f"  * {cat}: Not enough frames for linear fitting")
            
    # 4. Calculate RDF of Water Oxygen around Polymers
    print("\nCalculating Radial Distribution Function (RDF) of Water around polymers...")
    
    # Target: Water Oxygen (type 3 in Water molecules)
    water_indices = [i for i, m in enumerate(mol_ids) if mol_info[m]["category"] == "Water"]
    water_oxygens = [idx for idx in water_indices if atom_types[idx] == 3]
    
    # Reference 1: PLA atoms
    pla_atoms = [idx for idx, m in enumerate(mol_ids) if mol_info[m]["category"] == "PLA"]
    
    # Reference 2: PVP atoms
    pvp_atoms = [idx for idx, m in enumerate(mol_ids) if mol_info[m]["category"] == "PVP"]
    
    def compute_rdf(ref_indices, target_indices, rdf_frames, rdf_box_sizes, r_max=15.0, dr=0.1):
        nbins = int(r_max / dr)
        hist = np.zeros(nbins)
        num_rdf_frames = len(rdf_frames)
        
        # Calculate average volume of the box
        avg_vol = np.mean([b[0]*b[1]*b[2] for b in rdf_box_sizes])
        
        for f in range(num_rdf_frames):
            frame_coords = rdf_frames[f]
            box_size = rdf_box_sizes[f]
            
            ref_coords = frame_coords[ref_indices]
            tgt_coords = frame_coords[target_indices]
            
            # Distance matrix calculation with PBC
            # ref_coords: (N1, 3), tgt_coords: (N2, 3)
            delta = ref_coords[:, np.newaxis, :] - tgt_coords[np.newaxis, :, :] # (N1, N2, 3)
            delta = delta - box_size * np.round(delta / box_size)
            dists = np.sqrt(np.sum(delta**2, axis=2)) # (N1, N2)
            
            h, _ = np.histogram(dists, bins=nbins, range=(0.0, r_max))
            hist += h
            
        r = np.arange(nbins) * dr + dr / 2.0
        shell_vol = 4.0 * np.pi * r**2 * dr
        
        N_ref = len(ref_indices)
        N_tgt = len(target_indices)
        rho = N_tgt / avg_vol
        
        rdf = hist / (N_ref * num_rdf_frames * shell_vol * rho)
        return r, rdf

    print("  * Calculating PLA-Water RDF...")
    r_pla, rdf_pla = compute_rdf(pla_atoms, water_oxygens, rdf_frames, rdf_box_sizes)
    
    print("  * Calculating PVP-Water RDF...")
    r_pvp, rdf_pvp = compute_rdf(pvp_atoms, water_oxygens, rdf_frames, rdf_box_sizes)
    
    # Save RDF
    rdf_data_path = os.path.join(analysis_dir, "rdf_water_polymer.csv")
    with open(rdf_data_path, 'w', newline='') as f:
        writer = __import__('csv').writer(f)
        writer.writerow(["r (A)", "PLA-Water g(r)", "PVP-Water g(r)"])
        for i in range(len(r_pla)):
            writer.writerow([r_pla[i], rdf_pla[i], rdf_pvp[i]])
    print(f"Saved RDF data to {rdf_data_path}")
    
    # 5. Plotting
    try:
        import matplotlib.pyplot as plt
        
        # Plot 1: Radius of Gyration
        plt.figure(figsize=(8, 5))
        plt.plot(time_ps, avg_rg_pla, color='#1f77b4', linewidth=2, label='PLA 20-mer')
        plt.plot(time_ps, avg_rg_pvp, color='#ff7f0e', linewidth=2, label='PVP 20-mer')
        plt.xlabel('Time (ps)', fontsize=12)
        plt.ylabel('Radius of Gyration, $R_g$ ($\AA$)', fontsize=12)
        plt.title('Polymer Chain Conformations ($R_g$ over Time)', fontsize=13, fontweight='bold')
        plt.grid(True, linestyle=':', alpha=0.6)
        plt.legend(fontsize=11)
        plt.tight_layout()
        plt.savefig(os.path.join(analysis_dir, "radius_of_gyration.png"), dpi=300)
        plt.close()
        
        # Plot 2: MSD
        plt.figure(figsize=(8, 5))
        colors = {'PLA': '#1f77b4', 'PVP': '#ff7f0e', 'Peptide': '#2ca02c', 'Oligosaccharide': '#d62728', 'Water': '#9467bd'}
        for cat in categories:
            plt.plot(time_ps, msd_results[cat], color=colors[cat], linewidth=2, label=f'{cat} (D={diffusion_coefs[cat]:.2e} $cm^2/s$)')
        plt.xlabel('Time (ps)', fontsize=12)
        plt.ylabel('Mean Squared Displacement, MSD ($\AA^2$)', fontsize=12)
        plt.title('Molecular Diffusion (MSD over Time)', fontsize=13, fontweight='bold')
        plt.grid(True, linestyle=':', alpha=0.6)
        plt.legend(fontsize=10, loc='upper left')
        plt.tight_layout()
        plt.savefig(os.path.join(analysis_dir, "msd_diffusion.png"), dpi=300)
        plt.close()
        
        # Plot 3: RDF
        plt.figure(figsize=(8, 5))
        plt.plot(r_pla, rdf_pla, color='#1f77b4', linewidth=2, label='Water Oxygen around PLA')
        plt.plot(r_pvp, rdf_pvp, color='#ff7f0e', linewidth=2, label='Water Oxygen around PVP')
        plt.xlabel('Distance, $r$ ($\AA$)', fontsize=12)
        plt.ylabel('Radial Distribution Function, $g(r)$', fontsize=12)
        plt.title('Polymer Hydration Shells (Water-Polymer RDF)', fontsize=13, fontweight='bold')
        plt.grid(True, linestyle=':', alpha=0.6)
        plt.legend(fontsize=11)
        plt.tight_layout()
        plt.savefig(os.path.join(analysis_dir, "rdf_water_polymer.png"), dpi=300)
        plt.close()
        
        print("\n✨ Plots generated successfully in outputs/analysis/!")
    except ImportError:
        print("\nWarning: matplotlib not found. Plots were not generated.")

if __name__ == "__main__":
    analyze_system()
