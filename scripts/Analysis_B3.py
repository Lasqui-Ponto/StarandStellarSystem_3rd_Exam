import os
import numpy as np
import mesa_reader as mr

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

models = {
    'slower': {
        'folder': 'LOGS_100times_slower_1.0',
        'label': '100x Slower (0.01)',
        'rate_factor': 0.01
    },
    'standard': {
        'folder': 'LOGS_1.0',
        'label': 'Standard (1.0)',
        'rate_factor': 1.0
    },
    'faster': {
        'folder': 'LOGS_100times_faster_1.0',
        'label': '100x Faster (100.0)',
        'rate_factor': 100.0
    }
}

# Physical constants
M_sun = 1.9884e33   # g
L_sun = 3.828e33    # erg/s
c_light = 2.9979e10 # cm/s
G = 6.674e-8        # cgs
a_rad = 7.5657e-15  # radiation constant erg/cm^3/K^4
sigma_sb = 5.6704e-5 # Stefan-Boltzmann constant erg/cm^2/s/K^4

print("=" * 120)
print("B.3 분석: 주계열 수명 계산 및 에딩턴 모델 기반 역설 분석")
print("=" * 120)

results = {}

for key, info in models.items():
    log_dir = os.path.join(base_dir, 'mesa_data', info['folder'])
    history_file = os.path.join(log_dir, 'history.data')
    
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
    
    # TAMS: center_h1 < 1e-4
    center_h1 = h.center_h1
    tams_candidates = np.where(center_h1[zams_idx:] < 1e-4)[0]
    if len(tams_candidates) > 0:
        tams_idx = zams_idx + tams_candidates[0]
    else:
        tams_idx = len(center_h1) - 1
    
    # MS lifetime
    age_zams = h.star_age[zams_idx]
    age_tams = h.star_age[tams_idx]
    ms_lifetime = age_tams - age_zams
    
    # ZAMS physical quantities
    L_zams = 10**log_L[zams_idx]  # L_sun
    Teff_zams = 10**log_Teff[zams_idx]  # K
    R_zams = 10**h.log_R[zams_idx]  # R_sun
    Tc_zams = 10**h.log_cntr_T[zams_idx]  # K
    rhoc_zams = 10**h.log_cntr_Rho[zams_idx]  # g/cm^3
    Pc_zams = 10**h.log_cntr_P[zams_idx]  # dyn/cm^2
    mu_zams = h.center_mu[zams_idx]
    
    # PP and CNO contributions at ZAMS
    pp_zams = h.pp[zams_idx]
    cno_zams = h.cno[zams_idx]
    
    # Average luminosity during MS
    ms_slice = slice(zams_idx, tams_idx + 1)
    L_arr = 10**log_L[ms_slice]
    ages = h.star_age[ms_slice]
    
    # Time-weighted average luminosity
    if len(ages) > 1:
        dt = np.diff(ages)
        L_mid = 0.5 * (L_arr[:-1] + L_arr[1:])
        L_avg = np.sum(L_mid * dt) / np.sum(dt)
    else:
        L_avg = L_arr[0]
    
    # Fuel fraction f_nuc from total_mass_h1
    total_h1_zams = h.total_mass_h1[zams_idx]
    total_h1_tams = h.total_mass_h1[tams_idx]
    star_mass = h.star_mass[zams_idx]
    delta_H = total_h1_zams - total_h1_tams
    f_nuc = delta_H / star_mass
    
    # beta at center (gas pressure fraction)
    T_c = Tc_zams
    P_c = Pc_zams
    P_rad_c = a_rad * T_c**4 / 3.0
    beta_c = (P_c - P_rad_c) / P_c
    
    # Eddington luminosity prediction using center values
    # L_Edd ≈ 0.003 * (4π c G M_sun / κ) * μ^4 * β^4 * (M/M_sun)^3
    # For 1 M_sun, (M/M_sun) = 1
    # We'll estimate κ from Kramers' opacity: κ ≈ κ_0 * ρ * T^{-3.5}
    # Or use electron scattering: κ_es ≈ 0.2(1+X) ≈ 0.34
    
    # Simple nuclear burning timescale prediction
    phi = 0.007
    yr_sec = 3.1558e7
    tau_simple = phi * 0.1 * (star_mass) * M_sun * c_light**2 / (L_zams * L_sun * yr_sec)
    tau_fnuc = phi * f_nuc * (star_mass) * M_sun * c_light**2 / (L_avg * L_sun * yr_sec)
    
    results[key] = {
        'rate_factor': info['rate_factor'],
        'label': info['label'],
        'zams_idx': zams_idx,
        'tams_idx': tams_idx,
        'age_zams': age_zams,
        'age_tams': age_tams,
        'ms_lifetime': ms_lifetime,
        'L_zams': L_zams,
        'Teff_zams': Teff_zams,
        'R_zams': R_zams,
        'Tc_zams': Tc_zams,
        'rhoc_zams': rhoc_zams,
        'Pc_zams': Pc_zams,
        'mu_zams': mu_zams,
        'beta_c': beta_c,
        'pp_zams': pp_zams,
        'cno_zams': cno_zams,
        'L_avg': L_avg,
        'f_nuc': f_nuc,
        'star_mass': star_mass,
        'tau_simple': tau_simple,
        'tau_fnuc': tau_fnuc,
        'total_h1_zams': total_h1_zams,
        'total_h1_tams': total_h1_tams,
    }

# Print results
for key in ['slower', 'standard', 'faster']:
    r = results[key]
    print(f"\n{'='*60}")
    print(f"  모델: {r['label']} (rate_factor = {r['rate_factor']})")
    print(f"{'='*60}")
    print(f"  ZAMS 나이:         {r['age_zams']:.3e} yr")
    print(f"  TAMS 나이:         {r['age_tams']:.3e} yr")
    print(f"  주계열 수명:       {r['ms_lifetime']:.3e} yr")
    print(f"  ZAMS 광도:         {r['L_zams']:.4f} L_sun")
    print(f"  ZAMS T_eff:        {r['Teff_zams']:.1f} K")
    print(f"  ZAMS R:            {r['R_zams']:.4f} R_sun")
    print(f"  ZAMS T_c:          {r['Tc_zams']:.3e} K")
    print(f"  ZAMS rho_c:        {r['rhoc_zams']:.3e} g/cm^3")
    print(f"  ZAMS P_c:          {r['Pc_zams']:.3e} dyn/cm^2")
    print(f"  ZAMS mu_c:         {r['mu_zams']:.4f}")
    print(f"  ZAMS beta_c:       {r['beta_c']:.6f}")
    print(f"  ZAMS pp (log L):   {r['pp_zams']:.4f}")
    print(f"  ZAMS cno (log L):  {r['cno_zams']:.4f}")
    print(f"  평균 광도 <L>:     {r['L_avg']:.4f} L_sun")
    print(f"  연료 비율 f_nuc:   {r['f_nuc']:.4f}")
    print(f"  단순 수명 예측:    {r['tau_simple']:.3e} yr")
    print(f"  연료+평균광도 수명:{r['tau_fnuc']:.3e} yr")
    print(f"  실제/예측 비율:    {r['ms_lifetime']/r['tau_fnuc']:.3f}")

# Comparative analysis
print("\n" + "="*120)
print("비교 분석: 반응 속도별 주계열 수명 역설")
print("="*120)

r_slow = results['slower']
r_std = results['standard']
r_fast = results['faster']

print(f"\n1. 주계열 수명 비교:")
print(f"   100x 느림:  {r_slow['ms_lifetime']:.3e} yr")
print(f"   표준:       {r_std['ms_lifetime']:.3e} yr")
print(f"   100x 빠름:  {r_fast['ms_lifetime']:.3e} yr")
print(f"   빠름/느림 수명 비율: {r_fast['ms_lifetime']/r_slow['ms_lifetime']:.2f}배")

print(f"\n2. ZAMS 광도 비교:")
print(f"   100x 느림:  {r_slow['L_zams']:.4f} L_sun")
print(f"   표준:       {r_std['L_zams']:.4f} L_sun")
print(f"   100x 빠름:  {r_fast['L_zams']:.4f} L_sun")
print(f"   느림/빠름 광도 비율: {r_slow['L_zams']/r_fast['L_zams']:.2f}배")

print(f"\n3. 평균 광도 비교:")
print(f"   100x 느림:  {r_slow['L_avg']:.4f} L_sun")
print(f"   표준:       {r_std['L_avg']:.4f} L_sun")
print(f"   100x 빠름:  {r_fast['L_avg']:.4f} L_sun")

print(f"\n4. 중심 온도 비교:")
print(f"   100x 느림:  {r_slow['Tc_zams']:.3e} K")
print(f"   표준:       {r_std['Tc_zams']:.3e} K")
print(f"   100x 빠름:  {r_fast['Tc_zams']:.3e} K")

print(f"\n5. 연료 비율 f_nuc 비교:")
print(f"   100x 느림:  {r_slow['f_nuc']:.4f}")
print(f"   표준:       {r_std['f_nuc']:.4f}")
print(f"   100x 빠름:  {r_fast['f_nuc']:.4f}")

print(f"\n6. 반경 비교:")
print(f"   100x 느림:  {r_slow['R_zams']:.4f} R_sun")
print(f"   표준:       {r_std['R_zams']:.4f} R_sun")
print(f"   100x 빠름:  {r_fast['R_zams']:.4f} R_sun")

# Eddington model analysis: why luminosity is different
# Key: at lower T_c, opacity is higher (Kramers' law for low-mass stars)
# L_Edd ∝ μ^4 β^4 M^3 / κ
# Since μ, β are similar for all models (same composition, same mass), the difference is κ
# With Kramers' opacity κ ∝ ρ T^{-3.5}, the effective opacity depends on the structure

print(f"\n7. 에딩턴 모델 분석:")
print(f"   μ_c (느림):  {r_slow['mu_zams']:.4f}")
print(f"   μ_c (표준):  {r_std['mu_zams']:.4f}")
print(f"   μ_c (빠름):  {r_fast['mu_zams']:.4f}")
print(f"   β_c (느림):  {r_slow['beta_c']:.6f}")
print(f"   β_c (표준):  {r_std['beta_c']:.6f}")
print(f"   β_c (빠름):  {r_fast['beta_c']:.6f}")

# Estimate Kramers' opacity ratio at center
# κ_Kramers ∝ ρ T^{-3.5}
kappa_ratio_slow_std = (r_slow['rhoc_zams'] / r_std['rhoc_zams']) * (r_std['Tc_zams'] / r_slow['Tc_zams'])**3.5
kappa_ratio_fast_std = (r_fast['rhoc_zams'] / r_std['rhoc_zams']) * (r_std['Tc_zams'] / r_fast['Tc_zams'])**3.5
print(f"\n8. 크래머스 불투명도 비율 (중심부 기준):")
print(f"   κ_slow/κ_std ∝ (ρ_slow/ρ_std)(T_std/T_slow)^3.5 = {kappa_ratio_slow_std:.3f}")
print(f"   κ_fast/κ_std ∝ (ρ_fast/ρ_std)(T_std/T_fast)^3.5 = {kappa_ratio_fast_std:.3f}")

# The Eddington luminosity ratio (assuming μ and β are similar)
# L ∝ 1/κ → L_slow/L_std ≈ κ_std/κ_slow
L_ratio_slow_std_pred = 1.0 / kappa_ratio_slow_std
L_ratio_fast_std_pred = 1.0 / kappa_ratio_fast_std
print(f"\n9. 에딩턴 모델에 의한 광도 비율 예측 (L ∝ 1/κ):")
print(f"   L_slow/L_std (예측): {L_ratio_slow_std_pred:.3f}")
print(f"   L_slow/L_std (실제): {r_slow['L_zams']/r_std['L_zams']:.3f}")
print(f"   L_fast/L_std (예측): {L_ratio_fast_std_pred:.3f}")
print(f"   L_fast/L_std (실제): {r_fast['L_zams']/r_std['L_zams']:.3f}")

# Virial theorem analysis: T_c ∝ M/R
print(f"\n10. 비리얼 정리 검증 (T_c ∝ M/R):")
print(f"   T_c_slow * R_slow = {r_slow['Tc_zams'] * r_slow['R_zams']:.3e}")
print(f"   T_c_std  * R_std  = {r_std['Tc_zams'] * r_std['R_zams']:.3e}")
print(f"   T_c_fast * R_fast = {r_fast['Tc_zams'] * r_fast['R_zams']:.3e}")

# τ ∝ M/L (since f_nuc is similar)
print(f"\n11. 수명 ∝ M/<L> 검증:")
print(f"   M/L_avg (느림):  {r_slow['star_mass']/r_slow['L_avg']:.4f}")  
print(f"   M/L_avg (표준):  {r_std['star_mass']/r_std['L_avg']:.4f}")
print(f"   M/L_avg (빠름):  {r_fast['star_mass']/r_fast['L_avg']:.4f}")
print(f"   수명 비율 (느림:표준:빠름) = {r_slow['ms_lifetime']/r_std['ms_lifetime']:.3f} : 1.000 : {r_fast['ms_lifetime']/r_std['ms_lifetime']:.3f}")
print(f"   M/L 비율 (느림:표준:빠름) = {(r_slow['star_mass']/r_slow['L_avg'])/(r_std['star_mass']/r_std['L_avg']):.3f} : 1.000 : {(r_fast['star_mass']/r_fast['L_avg'])/(r_std['star_mass']/r_std['L_avg']):.3f}")

# Lifetime prediction using Eddington: τ ∝ f_nuc * M / L_Edd ∝ f_nuc * κ / (μ^4 β^4 M^2)
print(f"\n12. 수명 공식으로 예측한 수명 비교:")
print(f"   τ = φ * f_nuc * M * c^2 / (L_avg * L_sun)")
for key in ['slower', 'standard', 'faster']:
    r = results[key]
    print(f"   {r['label']:25s}: τ_pred = {r['tau_fnuc']:.3e} yr, τ_actual = {r['ms_lifetime']:.3e} yr, 비율 = {r['ms_lifetime']/r['tau_fnuc']:.3f}")
