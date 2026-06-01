import os
import numpy as np
import matplotlib.pyplot as plt
import mesa_reader as mr

masses = ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

plt.figure(figsize=(10, 8))

for m in masses:
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m}')
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        print(f"Skipping {m} Msun: {history_file} not found.")
        continue
        
    try:
        h = mr.MesaData(history_file)
    except Exception as e:
        print(f"Failed to read {history_file} with mesa_reader: {e}")
        continue
    
    log_L = h.log_L
    log_LH = h.log_LH
    log_Teff = h.log_Teff
    
    # Find ZAMS: |logL/L_sun - logLH/L_sun| < 0.01
    zams_indices = np.where(np.abs(log_L - log_LH) < 0.01)[0]
    
    if len(zams_indices) > 0:
        zams_start = zams_indices[0]
        # Plot from ZAMS to TAMS (end of file)
        plt.plot(log_Teff[zams_start:], log_L[zams_start:], label=f'{m} $M_\odot$')
        plt.scatter(log_Teff[zams_start], log_L[zams_start], color='black', marker='o', s=20, zorder=5) # Mark ZAMS
    else:
        print(f"ZAMS condition not met for {m} Msun")

plt.gca().invert_xaxis()
plt.xlabel(r'$\log T_{\mathrm{eff}}$')
plt.ylabel(r'$\log L / L_\odot$')
plt.title('Evolutionary Tracks on HR Diagram (ZAMS to TAMS)')
plt.legend()
plt.grid(True)
output_path = os.path.join(base_dir, 'figures', 'A1_HR_diagram.png')
plt.savefig(output_path, dpi=300)
print(f"Saved {output_path}")