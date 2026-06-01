import os
import numpy as np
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

results = {}

for m_str in masses:
    m = float(m_str)
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m_str}')
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        continue
        
    try:
        h = mr.MesaData(history_file)
    except Exception as e:
        print(f"Failed to read {history_file}: {e}")
        continue
    
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    if len(zams_indices) == 0:
        continue
        
    idx = zams_indices[0]
    zams_model_number = h.model_number[idx]
    L_act = 10 ** h.log_L[idx]
    
    # Central beta and mu from history.data
    T_c = 10 ** h.log_cntr_T[idx]
    P_c = 10 ** h.log_cntr_P[idx]
    beta_c = 1.0 - (a * T_c**4) / (3.0 * P_c)
    mu_c = h.center_mu[idx]
    
    # Load profile data closest to ZAMS
    ld = mr.MesaLogDir(log_dir)
    profile_model_numbers = ld.profiles.model_numbers
    closest_profile_idx = np.argmin(np.abs(profile_model_numbers - zams_model_number))
    profile_number = ld.profile_numbers[closest_profile_idx]
    
    profile_file = os.path.join(log_dir, f'profile{profile_number}.data')
    p = mr.MesaData(profile_file)
    
    # Central opacity (last zone in MESA, usually -1)
    kappa_c = p.opacity[-1]
    
    # We want to analyze the profile of opacity and beta
    # In MESA, the zones are ordered from surface (zone 1) to center (zone num_zones)
    # Let's verify this by checking mass or radius
    # mass is mass enclosed within the zone, in solar masses
    # let's compute mass differences for integration: dM = mass[i] - mass[i+1] (since mass decreases with zone index)
    zones = p.zone
    dm_list = []
    # enclosed mass is p.mass
    m_enclosed = p.mass # in solar masses
    
    # Calculate dm (mass of each shell)
    # Since p.mass goes from surface to center (e.g. M_tot to 0):
    # let's compute dm
    m_enclosed_cgs = m_enclosed * Msun
    dm = np.zeros_like(m_enclosed_cgs)
    dm[0] = m_enclosed_cgs[0] - m_enclosed_cgs[1]
    for i in range(1, len(m_enclosed_cgs) - 1):
        dm[i] = m_enclosed_cgs[i] - m_enclosed_cgs[i+1]
    dm[-1] = m_enclosed_cgs[-1] # the innermost shell mass
    
    # Calculate mass-weighted average opacity
    avg_kappa_mass = np.sum(p.opacity * dm) / np.sum(dm)
    
    # Calculate beta profile
    # beta(r) = 1 - a * T^4 / (3 * P)
    # logT and logP are in cgs in MESA profiles
    T_profile = 10 ** p.logT
    P_profile = 10 ** p.logP
    beta_profile = 1.0 - (a * T_profile**4) / (3.0 * P_profile)
    
    # Mass-weighted average beta
    avg_beta_mass = np.sum(beta_profile * dm) / np.sum(dm)
    
    # Let's also check the opacity in the radiative region.
    # Where does convection occur? We can check where pp + cno reactions or we can just look at the envelope opacity.
    # Let's print some key statistics:
    # 1. Central opacity vs average opacity
    # 2. Central beta vs average beta
    # 3. Maximum opacity in the star
    max_kappa = np.max(p.opacity)
    
    # Calculate L_edd using different combinations
    # Original:
    L_edd_orig = 0.003 * (4 * np.pi * c * G * Msun) / kappa_c * (mu_c**4) * (beta_c**4) * (m**3) / Lsun
    
    # Using average opacity
    L_edd_avg_kappa = 0.003 * (4 * np.pi * c * G * Msun) / avg_kappa_mass * (mu_c**4) * (beta_c**4) * (m**3) / Lsun
    
    # Using average opacity and average beta
    L_edd_avg_both = 0.003 * (4 * np.pi * c * G * Msun) / avg_kappa_mass * (mu_c**4) * (avg_beta_mass**4) * (m**3) / Lsun

    results[m_str] = {
        "m": m,
        "L_act": L_act,
        "kappa_c": float(kappa_c),
        "avg_kappa_mass": float(avg_kappa_mass),
        "max_kappa": float(max_kappa),
        "beta_c": float(beta_c),
        "avg_beta_mass": float(avg_beta_mass),
        "L_edd_orig": float(L_edd_orig),
        "L_edd_avg_kappa": float(L_edd_avg_kappa),
        "L_edd_avg_both": float(L_edd_avg_both)
    }
    
    print(f"M={m:4.1f} | L_act={L_act:8.2e} | L_edd_orig={L_edd_orig:8.2e} | L_edd_avg_k={L_edd_avg_kappa:8.2e} | L_edd_both={L_edd_avg_both:8.2e}")
    print(f"       | kappa_c={kappa_c:6.4f}, avg_kappa={avg_kappa_mass:6.4f}, max_kappa={max_kappa:6.4f}")
    print(f"       | beta_c={beta_c:6.4f}, avg_beta={avg_beta_mass:6.4f}\n")

# Save detailed results to a json file
with open(os.path.join(base_dir, 'data', 'discrepancy_analysis.json'), 'w') as f:
    json.dump(results, f, indent=4)
