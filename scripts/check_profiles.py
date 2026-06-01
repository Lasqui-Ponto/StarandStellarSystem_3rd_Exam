import os
import mesa_reader as mr
import numpy as np

masses = ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

for m in masses:
    print(f'--- {m} Msun ---')
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m}')
    h = mr.MesaData(os.path.join(log_dir, 'history.data'))
    
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    if len(zams_indices) > 0:
        zams_model = h.model_number[zams_indices[0]]
        print(f"ZAMS model_number: {zams_model}")
    else:
        print("ZAMS condition not met")
        zams_model = None
        
    ld = mr.MesaLogDir(log_dir)
    print("Available profile numbers:", ld.profile_numbers)
    print("Available profile model numbers:", ld.profiles.model_numbers)
