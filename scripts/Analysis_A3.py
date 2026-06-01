import os
import json
import numpy as np
import matplotlib.pyplot as plt
import mesa_reader as mr

masses = ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
json_path = os.path.join(base_dir, 'data', 'A2_data.json')

# Load Eddington Luminosity data from A2 analysis
with open(json_path, 'r') as f:
    a2_data = json.load(f)

# Create a dictionary mapping mass to L_edd
L_edd_dict = dict(zip(a2_data['masses'], a2_data['edd_L']))

actual_tau = []
edd_tau = []
mass_vals = []

for m_str in masses:
    m = float(m_str)
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m_str}')
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        continue
        
    h = mr.MesaData(history_file)
    
    # Find ZAMS
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    if len(zams_indices) == 0:
        continue
    zams_idx = zams_indices[0]
    
    # Find TAMS
    tams_indices = np.where(h.center_h1 < 1e-4)[0]
    tams_idx = tams_indices[0] if len(tams_indices) > 0 else -1
    
    # Actual lifetime
    tau_act = h.star_age[tams_idx] - h.star_age[zams_idx]
    
    # Eddington Lifetime using L_edd from A2
    L_edd_lsun = L_edd_dict[m]
    tau_edd = 1e10 * m / L_edd_lsun
    
    actual_tau.append(tau_act)
    edd_tau.append(tau_edd)
    mass_vals.append(m)
    
    print(f"M={m} Msun | tau_act={tau_act:.2e} yr | tau_edd={tau_edd:.2e} yr")

# Plotting
plt.figure(figsize=(10, 8))
plt.plot(mass_vals, actual_tau, marker='o', label='Actual MS Lifetime (MESA)', linewidth=2)
plt.plot(mass_vals, edd_tau, marker='s', linestyle='--', label='Eddington Model Lifetime', linewidth=2)

plt.xscale('log')
plt.yscale('log')
plt.xlabel(r'Initial Mass ($M_\odot$)', fontsize=14)
plt.ylabel(r'Main Sequence Lifetime (yr)', fontsize=14)
plt.title('Mass-Lifetime Relation', fontsize=16)
plt.legend(fontsize=12)
plt.grid(True, which="both", ls="--", alpha=0.5)

output_path = os.path.join(base_dir, 'figures', 'A3_Mass_Lifetime.png')
plt.savefig(output_path, dpi=300)
print(f"\nSaved graph to {output_path}")
