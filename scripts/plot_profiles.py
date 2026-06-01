import os
import numpy as np
import matplotlib.pyplot as plt
import mesa_reader as mr

# Physical constants in cgs
c = 2.99792458e10
sigma_sb = 5.670374419e-5
a = 4 * sigma_sb / c

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def get_zams_profile(m_str):
    log_dir = os.path.join(base_dir, 'mesa_data', f'LOGS_{m_str}')
    h = mr.MesaData(os.path.join(log_dir, 'history.data'))
    zams_indices = np.where(np.abs(h.log_L - h.log_LH) < 0.01)[0]
    idx = zams_indices[0]
    zams_model_number = h.model_number[idx]
    
    ld = mr.MesaLogDir(log_dir)
    closest_profile_idx = np.argmin(np.abs(ld.profiles.model_numbers - zams_model_number))
    profile_number = ld.profile_numbers[closest_profile_idx]
    p = mr.MesaData(os.path.join(log_dir, f'profile{profile_number}.data'))
    return p

p1 = get_zams_profile('1.0')
p30 = get_zams_profile('30.0')

# Extract data for 1.0 Msun
m1 = p1.mass # in Msun
kappa1 = p1.opacity
T1 = 10 ** p1.logT
P1 = 10 ** p1.logP
beta1 = 1.0 - (a * T1**4) / (3.0 * P1)

# Extract data for 30.0 Msun
m30 = p30.mass # in Msun
kappa30 = p30.opacity
T30 = 10 ** p30.logT
P30 = 10 ** p30.logP
beta30 = 1.0 - (a * T30**4) / (3.0 * P30)

# Normalize enclosed mass coordinate to [0, 1]
m1_norm = m1 / m1[0]
m30_norm = m30 / m30[0]

# Setup plot
fig, axs = plt.subplots(2, 2, figsize=(14, 10))

# 1. Opacity Profile for 1.0 Msun
axs[0, 0].plot(m1_norm, kappa1, color='#1f77b4', linewidth=2.5, label=r'$1.0 M_\odot$')
axs[0, 0].set_yscale('log')
axs[0, 0].set_xlabel(r'Enclosed Mass Fraction ($M_r / M_{\rm tot}$)', fontsize=12)
axs[0, 0].set_ylabel(r'Opacity $\kappa$ ($\rm cm^2/g$)', fontsize=12)
axs[0, 0].set_title(r'Opacity Profile ($1.0 M_\odot$ ZAMS)', fontsize=13, fontweight='bold')
axs[0, 0].grid(True, which="both", ls="--", alpha=0.5)
axs[0, 0].legend()

# 2. Opacity Profile for 30.0 Msun
axs[0, 1].plot(m30_norm, kappa30, color='#ff7f0e', linewidth=2.5, label=r'$30.0 M_\odot$')
axs[0, 1].set_xlabel(r'Enclosed Mass Fraction ($M_r / M_{\rm tot}$)', fontsize=12)
axs[0, 1].set_ylabel(r'Opacity $\kappa$ ($\rm cm^2/g$)', fontsize=12)
axs[0, 1].set_title(r'Opacity Profile ($30.0 M_\odot$ ZAMS)', fontsize=13, fontweight='bold')
axs[0, 1].grid(True, which="both", ls="--", alpha=0.5)
axs[0, 1].legend()

# 3. Gas Pressure Fraction Beta Profile for 1.0 Msun
axs[1, 0].plot(m1_norm, beta1, color='#2ca02c', linewidth=2.5, label=r'$1.0 M_\odot$')
axs[1, 0].set_xlabel(r'Enclosed Mass Fraction ($M_r / M_{\rm tot}$)', fontsize=12)
axs[1, 0].set_ylabel(r'Gas Pressure Fraction $\beta$', fontsize=12)
axs[1, 0].set_title(r'Gas Pressure Fraction $\beta$ Profile ($1.0 M_\odot$)', fontsize=13, fontweight='bold')
axs[1, 0].grid(True, which="both", ls="--", alpha=0.5)
axs[1, 0].set_ylim(0.999, 1.0001)
axs[1, 0].legend()

# 4. Gas Pressure Fraction Beta Profile for 30.0 Msun
axs[1, 1].plot(m30_norm, beta30, color='#d62728', linewidth=2.5, label=r'$30.0 M_\odot$')
axs[1, 1].set_xlabel(r'Enclosed Mass Fraction ($M_r / M_{\rm tot}$)', fontsize=12)
axs[1, 1].set_ylabel(r'Gas Pressure Fraction $\beta$', fontsize=12)
axs[1, 1].set_title(r'Gas Pressure Fraction $\beta$ Profile ($30.0 M_\odot$)', fontsize=13, fontweight='bold')
axs[1, 1].grid(True, which="both", ls="--", alpha=0.5)
axs[1, 1].legend()

plt.tight_layout()
output_path = os.path.join(base_dir, 'figures', 'A2_profile_analysis.png')
plt.savefig(output_path, dpi=300)
print(f"Saved profile analysis plot to {output_path}")
