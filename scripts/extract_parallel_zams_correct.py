import os
import numpy as np
import mesa_reader as mr

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

models = {
    'slower': {
        'folder': 'LOGS_100times_slower_1.0',
        'label': '100x Slower (0.01)'
    },
    'standard': {
        'folder': 'LOGS_1.0',
        'label': 'Standard (1.0)'
    },
    'faster': {
        'folder': 'LOGS_100times_faster_1.0',
        'label': '100x Faster (100.0)'
    }
}

print("| 핵반응 속도 | ZAMS 나이 (yr) | log L/Lsun | log Teff (K) | 반경 R/Rsun | 중심 온도 log Tc (K) | 중심 밀도 log rhoc (g/cm3) | 중심 압력 log Pc (dyn/cm2) | pp 반응도 (Lsun) | CNO 반응도 (Lsun) | 대류핵 질량 (Msun) |")
print("|---|---|---|---|---|---|---|---|---|---|---|")

for key, info in models.items():
    log_dir = os.path.join(base_dir, 'mesa_data', info['folder'])
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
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
        
    age = h.star_age[zams_idx]
    l_log = log_L[zams_idx]
    teff_log = log_Teff[zams_idx]
    r_log = h.log_R[zams_idx]
    tc_log = h.log_cntr_T[zams_idx]
    rhoc_log = h.log_cntr_Rho[zams_idx]
    pc_log = h.log_cntr_P[zams_idx]
    
    pp_val = h.pp[zams_idx] if 'pp' in h.bulk_names else 0.0
    cno_val = h.cno[zams_idx] if 'cno' in h.bulk_names else 0.0
    conv_core = h.mass_conv_core[zams_idx] if 'mass_conv_core' in h.bulk_names else 0.0
    
    print(f"| {info['label']} | {age:.3e} | {l_log:.4f} | {teff_log:.4f} | {10**r_log:.4f} | {tc_log:.4f} ({10**tc_log:.3e}) | {rhoc_log:.4f} ({10**rhoc_log:.3e}) | {pc_log:.4f} ({10**pc_log:.3e}) | {pp_val:.4e} | {cno_val:.4e} | {conv_core:.4f} |")
