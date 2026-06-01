import os
import mesa_reader as mr

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
log_dir = os.path.join(base_dir, 'mesa_data', 'LOGS_1.0')
h = mr.MesaData(os.path.join(log_dir, 'history.data'))
print("=== History Columns ===")
for name in sorted(h.bulk_names):
    print(name)
