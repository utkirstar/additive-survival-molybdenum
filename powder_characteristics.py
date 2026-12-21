"""Effect of powder and particle characteristics on additive survival in molybdenum.

Runs additive_survival.py (same model, same data) and then evaluates
  (a) retained fraction of volatile additives in powder routes versus the escape depth h of the compact
      and versus the Cu content of Mo-Cu;
  (b) LSW doubling time of oxide dispersoids versus their initial radius r0.
Results are written to results/powder_*.csv.
"""
import os, runpy
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ns = runpy.run_path(os.path.join(HERE, 'additive_survival.py'), run_name='additive_survival')
tau, x_Cu, t_double, OUT = ns['tau'], ns['x_Cu'], ns['t_double'], ns['OUT']

# (a) escape depth: powder routes at the conditions of Table 1
routes = {'H2 sintering': (1673, 2*3600), 'Hot press / HIP': (1723, 1.25*3600), 'SPS': (1273, 300)}
depths_mm = [0.05, 0.5, 1, 2, 5, 10, 20, 50]
rows = []
for r, (T, t) in routes.items():
    for h in depths_mm:
        row = dict(route=r, T_K=T, hold_s=t, h_mm=h)
        for e in ['K', 'Cu', 'Si', 'Fe', 'Co', 'Ni', 'B']:
            row[f'S_{e}_dilute'] = np.exp(-t/tau(e, T, h*1e-3))
        for w in [10, 20, 30, 40]:
            row[f'S_Cu_phase_{w}wt'] = np.exp(-t/(x_Cu(w)*tau('Cu', T, h*1e-3)))
        rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'powder_escape_depth_retention.csv'), index=False, float_format='%.4g')

# (b) initial dispersoid radius
r0s = [5, 10, 25, 50, 100, 200]
rows = []
for T_C in [1000, 1400, 1600, 1900]:
    T = T_C + 273.15
    for ox in ['Y2O3', 'La2O3', 'ZrO2', 'Al2O3', 'TiO2', 'SiO2']:
        row = dict(T_C=T_C, oxide=ox)
        for r0 in r0s:
            row[f'r0_{r0}nm'] = t_double(ox, T, r0=r0*1e-9)
        rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'powder_dispersoid_size_doubling_time_s.csv'), index=False, float_format='%.3e')
print('Powder-characteristics results written to', OUT)
