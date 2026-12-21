"""Fig. 5: effect of powder and particle characteristics (run powder_characteristics.py first)."""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import runpy

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'Figure_5.png')

plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                     'font.size': 8, 'axes.linewidth': 0.8, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
                     'axes.spines.top': False, 'axes.spines.right': False, 'mathtext.default': 'regular'})

esc = pd.read_csv(os.path.join(RES, 'powder_escape_depth_retention.csv'))
dbl = pd.read_csv(os.path.join(RES, 'powder_dispersoid_size_doubling_time_s.csv'))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(183/25.4, 72/25.4), gridspec_kw={'wspace': 0.42})

# (a) retained fraction vs escape depth, H2 sintering 1400 C / 2 h, and SPS 1000 C / 300 s
ns = runpy.run_path(os.path.join(HERE, 'additive_survival.py'), run_name='additive_survival')
tau, x_Cu = ns['tau'], ns['x_Cu']
hh = np.logspace(np.log10(0.05), np.log10(50), 200)
def S(e, T, t, wt=None):
    return np.array([np.exp(-t/((x_Cu(wt) if wt else 1.0)*tau(e, T, h*1e-3))) for h in hh])
h2 = {'S_Si_dilute': S('Si', 1673, 7200), 'S_Ni_dilute': S('Ni', 1673, 7200), 'S_Fe_dilute': S('Fe', 1673, 7200),
      'S_Cu_dilute': S('Cu', 1673, 7200), 'S_Cu_phase_40wt': S('Cu', 1673, 7200, 40), 'S_Cu_phase_20wt': S('Cu', 1673, 7200, 20)}
sps20 = S('Cu', 1273, 300, 20)
series = [('S_Si_dilute', 'Si', '#7b3f98'), ('S_Ni_dilute', 'Ni, Co', '#3a7dc9'), ('S_Fe_dilute', 'Fe', '#1f4e79'),
          ('S_Cu_dilute', 'Cu, dilute', '#c8932b'), ('S_Cu_phase_40wt', 'Cu phase, 40 wt%', '#c0392b'),
          ('S_Cu_phase_20wt', 'Cu phase, 20 wt%', '#e07b6a')]
for col, lab, c in series:
    ax1.plot(hh, h2[col], '-', color=c, lw=1.4, label=lab)
ax1.plot(hh, sps20, '--', color='#e07b6a', lw=1.2, label='Cu phase, 20 wt% (SPS)')
ax1.axvline(5, color='0.6', lw=0.8, ls=':')
ax1.set_xscale('log')
ax1.set_xlim(0.05, 50)
ax1.set_ylim(0, 1.02)
ax1.set_xlabel('Escape depth h of the compact (mm)')
ax1.set_ylabel('Fraction retained, S')
fig.legend(*ax1.get_legend_handles_labels(), frameon=False, fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.02), ncol=4, handlelength=1.8, columnspacing=1.2)
ax1.set_title('H$_2$ sintering, 1400 °C, 2 h (dashed: SPS)', fontsize=8, loc='left', fontweight='bold')
ax1.text(-0.2, 1.06, 'a', transform=ax1.transAxes, fontsize=10, fontweight='bold')

# (b) doubling time vs initial radius at 1400 C
cols = {'Y2O3': '#1f4e79', 'La2O3': '#3a7dc9', 'ZrO2': '#4f9e6b', 'Al2O3': '#c8932b', 'TiO2': '#c0392b', 'SiO2': '#7b3f98'}
labs = {'Y2O3': 'Y$_2$O$_3$', 'La2O3': 'La$_2$O$_3$', 'ZrO2': 'ZrO$_2$', 'Al2O3': 'Al$_2$O$_3$', 'TiO2': 'TiO$_2$', 'SiO2': 'SiO$_2$'}
r0 = np.array([5, 10, 25, 50, 100, 200])
d14 = dbl[dbl.T_C == 1400].set_index('oxide')
for ox, c in cols.items():
    y = d14.loc[ox, [f'r0_{r}nm' for r in r0]].values.astype(float)
    ax2.loglog(r0, y, '-o', color=c, lw=1.4, ms=3)
    ax2.text(215, y[-1]*{'La2O3': 2.2, 'ZrO2': 0.45}.get(ox, 1.0), labs[ox], color=c, fontsize=7, va='center')
for t, lab in [(3600, '1 h'), (3.6e5, '100 h'), (3.15e8, '10 yr')]:
    ax2.axhline(t, color='0.6', lw=0.8, ls=':')
    ax2.text(6.5 if lab == '10 yr' else 130, t/2.6, lab, color='0.4', fontsize=6.5, ha='center', va='top')
ax2.set_xlim(4.5, 200)
ax2.set_ylim(1e2, 1e16)
ax2.set_xlabel('Initial particle radius $r_0$ (nm)')
ax2.set_ylabel('Time for radius to double (s)')
ax2.set_title('Oxide dispersoids, 1400 °C', fontsize=8, loc='left', fontweight='bold')
ax2.text(-0.2, 1.06, 'b', transform=ax2.transAxes, fontsize=10, fontweight='bold')

fig.savefig(out, dpi=600, bbox_inches='tight')
print('saved', out)


