import os
import numpy as np
import mesa_reader as mr

masses = ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

print(f"{'Mass':<6} | {'Z_Model':<8} | {'Z_Age(yr)':<12} | {'Z_logTeff':<9} | {'Z_logL':<8} | {'T_Model':<8} | {'T_Age(yr)':<12} | {'T_logTeff':<9} | {'T_logL':<8}")
print("-" * 96)

for m in masses:
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m}')
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        continue
        
    h = mr.MesaData(history_file)
    
    # ZAMS
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    if len(zams_indices) == 0:
        continue
    z_idx = zams_indices[0]
    
    z_model = h.model_number[z_idx]
    z_age = h.star_age[z_idx]
    z_logT = h.log_Teff[z_idx]
    z_logL = h.log_L[z_idx]
    
    # TAMS: center_h1 < 1e-4, if not found then -1
    tams_indices = np.where(h.center_h1 < 1e-4)[0]
    if len(tams_indices) > 0:
        t_idx = tams_indices[0]
    else:
        t_idx = -1
    t_model = h.model_number[t_idx]
    t_age = h.star_age[t_idx]
    t_logT = h.log_Teff[t_idx]
    t_logL = h.log_L[t_idx]
        
    print(f"{m:<6} | {z_model:<8} | {z_age:<12.3e} | {z_logT:<9.4f} | {z_logL:<8.4f} | {t_model:<8} | {t_age:<12.3e} | {t_logT:<9.4f} | {t_logL:<8.4f}")
