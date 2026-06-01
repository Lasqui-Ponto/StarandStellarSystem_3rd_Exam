import os
import numpy as np
import matplotlib.pyplot as plt
import json

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Read the data from discrepancy_analysis.json
with open(os.path.join(base_dir, 'data', 'discrepancy_analysis.json'), 'r') as f:
    results = json.load(f)

mass_vals = []
actual_L = []
edd_orig = []
edd_avg_k = []
edd_both = []

for m_str in ['0.8', '1.0', '2.0', '5.0', '10.0', '20.0', '30.0']:
    if m_str in results:
        res = results[m_str]
        mass_vals.append(res['m'])
        actual_L.append(res['L_act'])
        edd_orig.append(res['L_edd_orig'])
        edd_avg_k.append(res['L_edd_avg_kappa'])
        edd_both.append(res['L_edd_avg_both'])

plt.figure(figsize=(10, 8))

# Define colors and styles for premium aesthetic
plt.plot(mass_vals, actual_L, marker='o', color='#1f77b4', label='MESA Simulation (Actual)', linewidth=2.5, markersize=8)
plt.plot(mass_vals, edd_orig, marker='s', linestyle='--', color='#d62728', label=r'Eddington Model (Central $\kappa_c$, $\beta_c$)', linewidth=2.0, markersize=6)
plt.plot(mass_vals, edd_avg_k, marker='^', linestyle='-.', color='#2ca02c', label=r'Eddington Model (Mass-Weighted $\bar{\kappa}$)', linewidth=2.0, markersize=7)

plt.xscale('log')
plt.yscale('log')
plt.xlabel(r'Stellar Mass ($M_\odot$)', fontsize=14, fontweight='bold')
plt.ylabel(r'ZAMS Luminosity ($L_\odot$)', fontsize=14, fontweight='bold')
plt.title('ZAMS Mass-Luminosity Relation: MESA vs Eddington Model', fontsize=16, fontweight='bold', pad=15)
plt.legend(fontsize=11, loc='upper left')
plt.grid(True, which="both", ls="--", alpha=0.5)

# Style adjustments
plt.gca().tick_params(axis='both', which='major', labelsize=12)

output_path = os.path.join(base_dir, 'figures', 'A2_Mass_Luminosity_Comparison.png')
plt.savefig(output_path, dpi=300)
print(f"Saved improved Mass-Luminosity comparison to {output_path}")
