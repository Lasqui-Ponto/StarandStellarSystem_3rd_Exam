import os
import numpy as np
import matplotlib.pyplot as plt
import json

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Read lifetime analysis
with open(os.path.join(base_dir, 'data', 'lifetime_analysis.json'), 'r') as f:
    results = json.load(f)

mass_vals = []
actual_tau = []
edd_orig = []
edd_imp = []
tau_edd_fuel = []

for m_str in ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']:
    if m_str in results:
        res = results[m_str]
        mass_vals.append(res['m'])
        actual_tau.append(res['tau_act'])
        edd_orig.append(res['tau_edd_orig'])
        edd_imp.append(res['tau_edd_imp'])
        tau_edd_fuel.append(res['tau_edd_fuel'])

plt.figure(figsize=(10, 8))

# Define colors and styles for premium aesthetic
plt.plot(mass_vals, actual_tau, marker='o', color='#1f77b4', label=r'$\tau_{act}$', linewidth=2.5, markersize=8)
plt.plot(mass_vals, edd_orig, marker='s', linestyle='--', color='#d62728', label=r'$\tau_{nuc, orig}$', linewidth=2.0, markersize=6)
plt.plot(mass_vals, edd_imp, marker='^', linestyle='-.', color='#2ca02c', label=r'$\tau_{nuc, imp}$', linewidth=2.0, markersize=7)
plt.plot(mass_vals, tau_edd_fuel, marker='d', linestyle=':', color='#9467bd', label=r'$\tau_{nuc, f}$', linewidth=2.5, markersize=8)

plt.xscale('log')
plt.yscale('log')
plt.xlabel(r'Stellar Mass ($M_\odot$)', fontsize=14, fontweight='bold')
plt.ylabel(r'Main Sequence Lifetime (yr)', fontsize=14, fontweight='bold')
plt.title('ZAMS Mass-Lifetime Relation', fontsize=16, fontweight='bold', pad=15)
plt.legend(fontsize=11, loc='lower left')
plt.grid(True, which="both", ls="--", alpha=0.5)

# Style adjustments
plt.gca().tick_params(axis='both', which='major', labelsize=12)

output_path = os.path.join(base_dir, 'figures', 'A3_Mass_Lifetime_Comparison.png')
plt.savefig(output_path, dpi=300)
print(f"Saved improved Mass-Lifetime comparison to {output_path}")
