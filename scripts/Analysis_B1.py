import os
import numpy as np
import matplotlib.pyplot as plt
import mesa_reader as mr

# 1. 경로 설정
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
figures_dir = os.path.join(base_dir, 'figures')
if not os.path.exists(figures_dir):
    os.makedirs(figures_dir)

# 모델 정의
models = {
    'standard': {
        'dir': 'LOGS_1.0',
        'label': 'Standard (100% Rate)',
        'color': '#2C3E50',  # Sleek Dark Slate Blue
        'linestyle': '-'
    },
    'slower': {
        'dir': 'LOGS_100times_slower_1.0',
        'label': '100x Slower Nuclear Rates',
        'color': '#E74C3C',  # Vibrant Coral/Red
        'linestyle': '--'
    },
    'faster': {
        'dir': 'LOGS_100times_faster_1.0',
        'label': '100x Faster Nuclear Rates',
        'color': '#2ECC71',  # Emerald Green
        'linestyle': '-.'
    }
}

# 플롯 설정
plt.figure(figsize=(10, 8))
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.size'] = 11

for key, info in models.items():
    log_dir = os.path.join(base_dir, 'mesa_data', info['dir'])
    history_file = os.path.join(log_dir, 'history.data')
    
    if not os.path.exists(history_file):
        print(f"Error: {history_file} not found.")
        continue
        
    try:
        h = mr.MesaData(history_file)
    except Exception as e:
        print(f"Failed to read {history_file}: {e}")
        continue
        
    log_L = h.log_L
    log_LH = h.log_LH
    log_Teff = h.log_Teff
    
    # ZAMS 판정 조건: |log L - log LH| < 0.01
    zams_indices = np.where(np.abs(log_L - log_LH) < 0.01)[0]
    
    if len(zams_indices) > 0:
        zams_idx = zams_indices[0]
    else:
        # 만족하지 않는 경우 가장 근접한 인덱스를 ZAMS로 설정
        zams_idx = np.argmin(np.abs(log_L - log_LH))
        print(f"Warning: Exact ZAMS condition not met for {info['label']}. Using nearest point.")
        
    tams_idx = -1  # Simulation runs to TAMS, so use the end of file
    
    # 궤적 플롯
    plt.plot(
        log_Teff[zams_idx:tams_idx], 
        log_L[zams_idx:tams_idx], 
        label=info['label'], 
        color=info['color'], 
        linestyle=info['linestyle'],
        linewidth=2.5
    )
    
    # ZAMS 포인트 플롯 (마커)
    plt.scatter(
        log_Teff[zams_idx], 
        log_L[zams_idx], 
        color=info['color'], 
        edgecolors='black',
        marker='o', 
        s=80, 
        zorder=5
    )
    
    # TAMS 포인트 플롯 (마커)
    plt.scatter(
        log_Teff[tams_idx], 
        log_L[tams_idx], 
        color=info['color'], 
        edgecolors='black',
        marker='s', 
        s=80, 
        zorder=5
    )
    
    # 콘솔 출력 (데이터 확인용)
    print(f"[{info['label']}]")
    print(f"  ZAMS index: {zams_idx} | Star Age: {h.star_age[zams_idx]:.3e} yr")
    print(f"  ZAMS Log Teff: {log_Teff[zams_idx]:.4f} | ZAMS Log L: {log_L[zams_idx]:.4f}")
    print(f"  TAMS Log Teff: {log_Teff[tams_idx]:.4f} | TAMS Log L: {log_L[tams_idx]:.4f}")
    print(f"  MS Lifetime: {h.star_age[tams_idx] - h.star_age[zams_idx]:.3e} yr\n")

# ZAMS & TAMS 범례를 위한 더미 플롯
plt.scatter([], [], color='gray', edgecolors='black', marker='o', s=80, label='ZAMS (Zero-Age Main Sequence)')
plt.scatter([], [], color='gray', edgecolors='black', marker='s', s=80, label='TAMS (Terminal-Age Main Sequence)')

# HR도 서식 설정
plt.gca().invert_xaxis()  # HR도는 왼쪽이 온도가 높으므로 x축 반전
plt.xlabel(r'$\log (T_{\mathrm{eff}} / \mathrm{K})$', fontsize=13, fontweight='bold')
plt.ylabel(r'$\log (L / L_\odot)$', fontsize=13, fontweight='bold')
plt.title(r'Evolutionary Tracks on HR Diagram ($1.0\,M_\odot$ Stars in Parallel Universes)', fontsize=14, fontweight='bold', pad=15)
plt.grid(True, linestyle=':', alpha=0.6)
plt.legend(loc='best', frameon=True, shadow=True, fancybox=True, facecolor='#FDFEFE')
plt.tight_layout()

# 그래프 저장
output_path = os.path.join(figures_dir, 'B1_HR_diagram.png')
plt.savefig(output_path, dpi=300)
print(f"Successfully saved HR diagram to {output_path}")
