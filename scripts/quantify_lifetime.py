import os
import numpy as np
import mesa_reader as mr
import json

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Read A2 discrepancy data (to get L_edd_orig and L_edd_avg_kappa)
with open(os.path.join(base_dir, 'data', 'discrepancy_analysis.json'), 'r') as f:
    a2_results = json.load(f)

masses = ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']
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
    
    # 1. ZAMS index and time
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    if len(zams_indices) == 0:
        continue
    zams_idx = zams_indices[0]
    zams_model = h.model_number[zams_idx]
    t_zams = h.star_age[zams_idx]
    L_zams = 10 ** h.log_L[zams_idx]
    
    # 2. TAMS index and time (hydrogen depletion at center)
    tams_indices = np.where(h.center_h1 < 1e-4)[0]
    if len(tams_indices) > 0:
        tams_idx = tams_indices[0]
    else:
        tams_idx = -1
    tams_model = h.model_number[tams_idx]
    t_tams = h.star_age[tams_idx]
    
    # 3. Actual Main Sequence Lifetime
    tau_act = t_tams - t_zams
    
    # 4. Average Luminosity during MS from history
    # We take the mean of L between ZAMS and TAMS
    L_ms_profile = 10 ** h.log_L[zams_idx:tams_idx+1] if tams_idx != -1 else 10 ** h.log_L[zams_idx:]
    L_ms_avg = np.mean(L_ms_profile)
    
    # 5. Load ZAMS and TAMS profiles to calculate hydrogen burned
    ld = mr.MesaLogDir(log_dir)
    
    # ZAMS profile
    zams_prof_idx = np.argmin(np.abs(ld.profiles.model_numbers - zams_model))
    zams_prof_num = ld.profile_numbers[zams_prof_idx]
    pz = mr.MesaData(os.path.join(log_dir, f'profile{zams_prof_num}.data'))
    
    # TAMS profile
    tams_prof_idx = np.argmin(np.abs(ld.profiles.model_numbers - tams_model))
    tams_prof_num = ld.profile_numbers[tams_prof_idx]
    pt = mr.MesaData(os.path.join(log_dir, f'profile{tams_prof_num}.data'))
    
    # Helper to integrate hydrogen mass
    def get_hydrogen_mass(p):
        enclosed_m = p.mass # in solar masses
        dm = np.zeros_like(enclosed_m)
        dm[0] = enclosed_m[0] - enclosed_m[1]
        for i in range(1, len(enclosed_m) - 1):
            dm[i] = enclosed_m[i] - enclosed_m[i+1]
        dm[-1] = enclosed_m[-1]
        
        # total H mass in solar masses
        m_H = np.sum(p.x_mass_fraction_H * dm)
        return m_H
        
    m_H_zams = get_hydrogen_mass(pz)
    m_H_tams = get_hydrogen_mass(pt)
    delta_m_H = m_H_zams - m_H_tams
    
    # Initial hydrogen abundance (from outermost zone of ZAMS)
    X0 = pz.x_mass_fraction_H[0]
    
    # f_nuc: The fraction of the star's total mass that undergoes fusion
    # f_nuc = delta_m_H / M_tot
    f_nuc = delta_m_H / m
    
    # 6. Eddington model predictions
    L_edd_orig = a2_results[m_str]['L_edd_orig']
    L_edd_improved = a2_results[m_str]['L_edd_avg_kappa']
    
    # Eddington lifetime using L_edd_orig: tau_edd = 10^10 * M / L_edd_orig
    tau_edd_orig = 1.0e10 * m / L_edd_orig
    
    # Eddington lifetime using L_edd_improved: tau_edd_imp = 10^10 * M / L_edd_improved
    tau_edd_imp = 1.0e10 * m / L_edd_improved
    
    # Nuclear timescale using actual ZAMS L: tau_nuc_L_act = 10^10 * M / L_zams
    tau_nuc_L_act = 1.0e10 * m / L_zams
    
    # Eddington lifetime with actual fuel fraction:
    # Evaluated with phi = 0.007, this gives: tau_edd_fuel = 1.03e11 * f_nuc * (M/M_sun) * (L_sun/L_edd_improved) yr
    tau_edd_fuel = 1.03e11 * f_nuc * m / L_edd_improved
    
    results[m_str] = {
        "m": m,
        "tau_act": tau_act,
        "tau_edd_orig": tau_edd_orig,
        "tau_edd_imp": tau_edd_imp,
        "tau_nuc_L_act": tau_nuc_L_act,
        "tau_edd_fuel": tau_edd_fuel,
        "f_nuc": f_nuc,
        "L_zams": L_zams,
        "L_ms_avg": L_ms_avg,
        "L_edd_orig": L_edd_orig,
        "L_edd_improved": L_edd_improved
    }
    
    print(f"M={m:4.1f} | tau_act={tau_act:8.2e} | tau_edd_orig={tau_edd_orig:8.2e} | tau_edd_imp={tau_edd_imp:8.2e} | tau_nuc_L_act={tau_nuc_L_act:8.2e} | tau_edd_fuel={tau_edd_fuel:8.2e}")
    print(f"       | f_nuc (fraction of stellar mass burned)={f_nuc:5.3f} | L_zams={L_zams:8.2e} | L_ms_avg={L_ms_avg:8.2e}\n")

# Save detailed results to a json file
with open(os.path.join(base_dir, 'data', 'lifetime_analysis.json'), 'w') as f:
    json.dump(results, f, indent=4)
