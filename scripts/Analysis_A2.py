import os
import numpy as np
import matplotlib.pyplot as plt
import mesa_reader as mr
import json
# Physical constants in cgs
c = 2.99792458e10
G = 6.6743e-8
Msun = 1.9884e33
Lsun = 3.828e33
sigma_sb = 5.670374419e-5
a = 4 * sigma_sb / c

masses = ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

actual_L = []
edd_L = []
mass_vals = []

for m_str in masses:
    m = float(m_str)
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m_str}')
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        print(f"Skipping {m} Msun: {history_file} not found.")
        continue
        
    try:
        h = mr.MesaData(history_file)
    except Exception as e:
        print(f"Failed to read {history_file} with mesa_reader: {e}")
        continue
    
    # Find ZAMS: |logL/L_sun - logLH/L_sun| < 0.01
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    
    if len(zams_indices) == 0:
        print(f"ZAMS condition not met for {m} Msun")
        continue
        
    idx = zams_indices[0]
    zams_model_number = h.model_number[idx]
    
    # 1. Actual ZAMS L
    L_act = 10 ** h.log_L[idx]
    
    # 2. Eddington model prediction
    # beta: 1 - beta = a * T^4 / (3 * P)
    T_c = 10 ** h.log_cntr_T[idx]
    P_c = 10 ** h.log_cntr_P[idx]
    beta = 1.0 - (a * T_c**4) / (3.0 * P_c)
    
    # mu: from history.data
    mu = h.center_mu[idx]
    
    # kappa: from profile.data closest to ZAMS
    ld = mr.MesaLogDir(log_dir)
    profile_model_numbers = ld.profiles.model_numbers
    closest_profile_idx = np.argmin(np.abs(profile_model_numbers - zams_model_number))
    profile_number = ld.profile_numbers[closest_profile_idx]
    
    profile_file = os.path.join(log_dir, f'profile{profile_number}.data')
    p = mr.MesaData(profile_file)
    
    # Taking central opacity (zone index -1 is the center in MESA)
    kappa = p.opacity[-1]
    
    # Calculate Eddington Luminosity (in cgs, then convert to L_sun)
    L_edd_cgs = 0.003 * (4 * np.pi * c * G * Msun) / kappa * (mu**4) * (beta**4) * (m**3)
    L_edd = L_edd_cgs / Lsun
    
    actual_L.append(L_act)
    edd_L.append(L_edd)
    mass_vals.append(m)
    
    print(f"M={m} Msun | ZAMS model={zams_model_number} | profile={profile_number} | "
          f"kappa={kappa:.4f}, mu={mu:.4f}, beta={beta:.4f} | L_act={L_act:.2e}, L_edd={L_edd:.2e}")

# Plotting
plt.figure(figsize=(10, 8))
plt.plot(mass_vals, actual_L, marker='o', label='Actual ZAMS Luminosity', linewidth=2)
plt.plot(mass_vals, edd_L, marker='s', linestyle='--', label='Eddington Standard Model Prediction', linewidth=2)

plt.xscale('log')
plt.yscale('log')
plt.xlabel(r'Initial Mass ($M_\odot$)', fontsize=14)
plt.ylabel(r'ZAMS Luminosity ($L_\odot$)', fontsize=14)
plt.title('Mass-Luminosity Relation: Actual vs Eddington Standard Model', fontsize=16)
plt.legend(fontsize=12)
plt.grid(True, which="both", ls="--", alpha=0.5)

output_path = os.path.join(base_dir, 'figures', 'A2_Mass_Luminosity.png')
plt.savefig(output_path, dpi=300)
print(f"\nSaved graph to {output_path}")

# Save data for A3
data_out = {
    "masses": mass_vals,
    "actual_L": actual_L,
    "edd_L": edd_L
}
json_path = os.path.join(base_dir, 'data', 'A2_data.json')
with open(json_path, 'w') as f:
    json.dump(data_out, f, indent=4)
print(f"Saved data to {json_path}")
