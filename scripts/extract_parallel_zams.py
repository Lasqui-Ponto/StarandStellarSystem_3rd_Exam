import os
import numpy as np
import mesa_reader as mr

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

models = {
    'slower': 'LOGS_100times_slower_1.0',
    'standard': 'LOGS_1.0',
    'faster': 'LOGS_100times_faster_1.0'
}

for key, folder in models.items():
    log_dir = os.path.join(base_dir, 'mesa_data', folder)
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        print(f"Error: {history_file} not found.")
        continue
        
    h = mr.MesaData(history_file)
    
    log_L = h.log_L
    log_LH = h.log_LH
    log_Teff = h.log_Teff
    
    # ZAMS index
    zams_indices = np.where(np.abs(log_L - log_LH) < 0.01)[0]
    if len(zams_indices) > 0:
        zams_idx = zams_indices[0]
    else:
        zams_idx = np.argmin(np.abs(log_L - log_LH))
        
    print(f"=== Model: {key} ({folder}) ===")
    print(f"  Model number at ZAMS: {h.model_number[zams_idx]}")
    print(f"  Age: {h.star_age[zams_idx]:.3e} yr")
    print(f"  log L: {log_L[zams_idx]:.4f}")
    print(f"  L: {10**log_L[zams_idx]:.4f} Lsun")
    print(f"  log Teff: {log_Teff[zams_idx]:.4f}")
    print(f"  Teff: {10**log_Teff[zams_idx]:.1f} K")
    
    # Check for log_center_T, log_center_Rho, log_R
    for name in ['log_center_T', 'log_center_Rho', 'log_R', 'log_center_P', 'center_h1', 'center_he4']:
        if name in h.bulk_names:
            val = h.data(name)[zams_idx]
            if name.startswith('log_'):
                print(f"  {name}: {val:.4f} (value: {10**val:.3e})")
            else:
                print(f"  {name}: {val:.4f}")
        else:
            print(f"  {name} not found in history columns")
            
    # convective core mass if available
    conv_cols = [c for c in h.bulk_names if 'conv' in c.lower() or 'core' in c.lower()]
    for col in conv_cols[:5]: # print first 5 conv-related columns
        print(f"  {col}: {h.data(col)[zams_idx]:.4e}")
    print()
