import os
import numpy as np
import mesa_reader as mr

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

models = {
    'slower': {
        'folder': 'LOGS_100times_slower_1.0',
        'zams_model': 30
    },
    'standard': {
        'folder': 'LOGS_1.0',
        'zams_model': 10
    },
    'faster': {
        'folder': 'LOGS_100times_faster_1.0',
        'zams_model': 30
    }
}

for key, info in models.items():
    log_dir = os.path.join(base_dir, 'mesa_data', info['folder'])
    ld = mr.MesaLogDir(log_dir)
    
    try:
        p = ld.profile_data(model_number=info['zams_model'])
        print(f"=== Model: {key} (ZAMS Model {info['zams_model']}) ===")
        
        # 중심 물리량은 프로파일 데이터의 첫 번째 또는 마지막 인덱스에 있습니다.
        # MESA 프로파일은 일반적으로 표면(index=0)에서 중심(index=N-1) 순서이거나 그 반대입니다.
        # 중심인 곳은 radius가 가장 작거나 enclosed mass가 0에 가깝습니다.
        # r = p.radius
        # 중심 인덱스를 찾습니다.
        center_idx = np.argmin(p.radius)
        surface_idx = np.argmax(p.radius)
        
        print(f"  Center index: {center_idx}, Surface index: {surface_idx}")
        print(f"  Center Radius: {p.radius[center_idx]:.6e} Rsun")
        print(f"  Center Temp (logT): {p.logT[center_idx]:.4f} (value: {10**p.logT[center_idx]:.3e} K)")
        print(f"  Center Rho (logRho): {p.logRho[center_idx]:.4f} (value: {10**p.logRho[center_idx]:.3e} g/cm^3)")
        print(f"  Center P (logP): {p.logP[center_idx]:.4f} (value: {10**p.logP[center_idx]:.3e} dyn/cm^2)")
        
        # 기체 압력 비율 beta = P_gas / P_tot
        # 만약 beta가 컬럼에 없다면 유도해야 함
        if 'beta' in p.bulk_names:
            print(f"  Center beta: {p.beta[center_idx]:.4f}")
        else:
            # P_rad = a * T^4 / 3
            # a = 7.5657e-15 erg/cm^3/K^4
            # P = 10**logP
            T = 10**p.logT[center_idx]
            P = 10**p.logP[center_idx]
            Prad = (7.5657e-15 * T**4) / 3.0
            beta = (P - Prad) / P
            print(f"  Center beta (derived): {beta:.4f}")
            
        # 에너지 생성율 확인
        if 'eps_nuc' in p.bulk_names:
            print(f"  Center eps_nuc: {p.eps_nuc[center_idx]:.4e} erg/g/s")
        if 'pp' in p.bulk_names:
            print(f"  Center pp: {p.pp[center_idx]:.4e} erg/g/s")
        if 'cno' in p.bulk_names:
            print(f"  Center cno: {p.cno[center_idx]:.4e} erg/g/s")
            
        print()
        
    except Exception as e:
        print(f"Failed to read profile for {key}: {e}")
        # 만약 profile_data를 가져오지 못했다면 어떤 profile 번호가 있는지 출력
        print("Available models in profiles:", ld.profiles.model_numbers)
        print()
