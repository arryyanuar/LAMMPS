#!/usr/bin/env python3
import os
import re
import csv
import sys

def parse_lammps_log(log_path):
    """
    Parses a LAMMPS log file and extracts thermodynamic data blocks.
    Returns a list of dicts, where each dict represents a phase with its metadata and data.
    """
    if not os.path.exists(log_path):
        print(f"Error: Log file not found at {log_path}")
        sys.exit(1)
        
    phases = []
    current_phase_data = []
    headers = None
    in_thermo_block = False
    
    # Names for consecutive thermo blocks in the log
    phase_names = [
        "Minimization 1",
        "Minimization 2",
        "NVE Relaxation",
        "Heating (50K to 300K)",
        "Equilibration (300K)",
        "Production (300K)"
    ]
    phase_counter = 0
    
    print(f"Parsing log file: {log_path}...")
    with open(log_path, 'r') as f:
        for line in f:
            line_str = line.strip()
            
            # Check for header line (starts with Step)
            if re.match(r'^\s*Step\s+Temp', line_str, re.IGNORECASE):
                headers = [h.strip() for h in line_str.split()]
                in_thermo_block = True
                current_phase_data = []
                continue
                
            # Check for end of thermo block
            if in_thermo_block:
                if line_str.startswith("Loop time") or line_str.startswith("WARNING:") or not line_str:
                    # End of block reached
                    if current_phase_data:
                        name = phase_names[phase_counter] if phase_counter < len(phase_names) else f"Phase {phase_counter + 1}"
                        phases.append({
                            "name": name,
                            "headers": headers,
                            "data": current_phase_data
                        })
                        phase_counter += 1
                    in_thermo_block = False
                    headers = None
                    current_phase_data = []
                else:
                    # Parse numerical data row
                    parts = line_str.split()
                    try:
                        # Convert all elements to floats/ints
                        row = []
                        for x in parts:
                            if '.' in x or 'e' in x.lower():
                                row.append(float(x))
                            else:
                                row.append(int(x))
                        if len(row) == len(headers):
                            current_phase_data.append(row)
                    except ValueError:
                        # Not a numeric row, end of block
                        if current_phase_data:
                            name = phase_names[phase_counter] if phase_counter < len(phase_names) else f"Phase {phase_counter + 1}"
                            phases.append({
                                "name": name,
                                "headers": headers,
                                "data": current_phase_data
                            })
                            phase_counter += 1
                        in_thermo_block = False
                        headers = None
                        current_phase_data = []
                        
    return phases

def save_phase_to_csv(phase, output_path):
    """Saves a single phase's data to a CSV file."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(phase["headers"])
        writer.writerows(phase["data"])
    print(f"Saved {phase['name']} data to {output_path}")

def plot_production_thermo(production_phase, output_plot_path):
    """Plots Temperature, Potential Energy, and Pressure for the Production Phase."""
    try:
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("Warning: matplotlib or numpy not found. Skipping plot generation.")
        return False
        
    data = np.array(production_phase["data"])
    headers = production_phase["headers"]
    
    # Map headers to column indices
    col_idx = {h.lower(): i for i, h in enumerate(headers)}
    
    # 0.5 fs timestep
    dt = 0.5 # fs
    steps = data[:, col_idx["step"]]
    time_ps = steps * dt / 1000.0 # Time in picoseconds
    
    temp = data[:, col_idx["temp"]]
    press = data[:, col_idx["press"]]
    
    # Energies
    e_pair = data[:, col_idx["e_pair"]]
    e_mol = data[:, col_idx["e_mol"]]
    tot_eng = data[:, col_idx["toteng"]]
    pot_eng = e_pair + e_mol # Potential Energy
    
    # Create subplots
    fig, axs = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
    
    # Plot Temperature
    axs[0].plot(time_ps, temp, color='#1f77b4', linewidth=2, label='Temperature')
    axs[0].axhline(np.mean(temp), color='red', linestyle='--', label=f'Avg: {np.mean(temp):.2f} K')
    axs[0].set_ylabel('Temperature (K)', fontsize=12)
    axs[0].grid(True, linestyle=':', alpha=0.6)
    axs[0].legend(loc='upper right')
    axs[0].set_title('Production Run Thermodynamic Analysis', fontsize=14, fontweight='bold')
    
    # Plot Energies
    axs[1].plot(time_ps, pot_eng, color='#2ca02c', linewidth=2, label='Potential Energy (E_pair + E_mol)')
    axs[1].plot(time_ps, tot_eng, color='#d62728', linewidth=2, label='Total Energy')
    axs[1].set_ylabel('Energy (kcal/mol)', fontsize=12)
    axs[1].grid(True, linestyle=':', alpha=0.6)
    axs[1].legend(loc='upper right')
    
    # Plot Pressure
    axs[2].plot(time_ps, press, color='#7f7f7f', linewidth=1.5, label='Pressure')
    axs[2].axhline(np.mean(press), color='black', linestyle='--', label=f'Avg: {np.mean(press):.2f} atm')
    axs[2].set_ylabel('Pressure (atm)', fontsize=12)
    axs[2].set_xlabel('Time (ps)', fontsize=12)
    axs[2].grid(True, linestyle=':', alpha=0.6)
    axs[2].legend(loc='upper right')
    
    plt.tight_layout()
    plt.savefig(output_plot_path, dpi=300)
    print(f"Saved thermodynamic plot to {output_plot_path}")
    return True

def main():
    log_path = "outputs/logs/log_custom_solvated_v3.txt"
    analysis_dir = "outputs/analysis"
    os.makedirs(analysis_dir, exist_ok=True)
    
    phases = parse_lammps_log(log_path)
    
    # Save each phase to CSV
    for phase in phases:
        safe_name = phase["name"].lower().replace(" ", "_").replace("(", "").replace(")", "").replace("->", "_")
        csv_path = os.path.join(analysis_dir, f"thermo_{safe_name}.csv")
        save_phase_to_csv(phase, csv_path)
        
    # Specifically analyze the Production Phase (should be the last one, i.e., "Production (300K)")
    production_phase = None
    for phase in phases:
        if "production" in phase["name"].lower():
            production_phase = phase
            break
            
    if production_phase:
        plot_path = os.path.join(analysis_dir, "thermo_production_plots.png")
        plot_production_thermo(production_phase, plot_path)
    else:
        print("Warning: Production phase not found in log file.")

if __name__ == "__main__":
    main()
