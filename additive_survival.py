#!/usr/bin/env python3
"""
Additive survival in molybdenum processing routes: a thermodynamic and kinetic map
validated against the literature  --  calculation code.

Reproduces every computed table of the article from the NIST-JANAF tables in data/janaf
and the parameters listed below:

  results/Ellingham_dG_perO2.csv          standard Gibbs energy of oxide formation per mol O2 (kJ)
  results/Ellingham_margin_vs_MoO2.csv    margin relative to the Mo/MoO2 couple (kJ per mol O2)
  results/Carbides_dfG.csv                standard Gibbs energy of carbide formation per mol C (kJ)
  results/H2_reduction_equilibrium.csv    equilibrium pH2O/pH2 and pO2 for each oxide
  results/Vapour_pressure_Pa.csv          equilibrium vapour pressure of the pure elements (Pa)
  results/Evaporation_depletion_time_s.csv  Langmuir 1/e depletion time, 10 mm melt (s)
  results/survival_map.csv                predicted retained fraction, 17 additives x 7 routes
  results/survival_map_literature_check.csv  route-level comparison with literature outcomes
  results/validation_per_paper.csv        paper-level comparison for Cu (ideal / separate phase)
  results/Coarsening_doubling_time_s.csv  LSW doubling time (25 -> 50 nm) of oxide dispersoids (s)
  results/Carbide_coarsening_rate_vs_TiC.csv

Usage:  python additive_survival.py            (Python >= 3.8, numpy, pandas)
"""
import os, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
J = os.path.join(HERE, 'data', 'janaf')
DATA = os.path.join(HERE, 'data')
OUT = os.path.join(HERE, 'results')
os.makedirs(OUT, exist_ok=True)
R = 8.314462618

# ---------------------------------------------------------------- NIST-JANAF tables
def load_janaf(id_):
    rows = []
    with open(os.path.join(J, id_ + '.txt'), encoding='latin-1') as fh:
        for line in fh.read().splitlines()[2:]:
            f = line.split('\t')
            try:
                rows.append((float(f[0]), float(f[5]), float(f[6])))
            except (ValueError, IndexError):
                continue
    return pd.DataFrame(rows, columns=['T', 'dfH', 'dfG']).drop_duplicates('T', keep='last').set_index('T')

_tabs = {}
def dG(id_, T):
    """Standard Gibbs energy of formation (J/mol) interpolated in a JANAF table."""
    if id_ not in _tabs:
        _tabs[id_] = load_janaf(id_)
    d = _tabs[id_]['dfG'].dropna()
    return np.interp(T, d.index.values, d.values, left=np.nan, right=np.nan) * 1000

# ------------------------------------------- compounds absent from JANAF (La2O3, Y2O3, HfC)
L = np.log
def _piece(T, ranges):
    for lo, hi, f in ranges:
        if lo <= T <= hi:
            return f(T)
    return np.nan
def _Gstable(phases, T):
    return np.nanmin([_piece(T, r) for r in phases.values()])

# SGTE unary data (Dinsdale 1991), G - H_SER in J/mol
La_ph = {'dhcp': [(298.15, 550, lambda T: -7968.403 + 120.284604*T - 26.34*T*L(T) - 1.295165e-3*T**2),
                  (550, 2000, lambda T: -3381.413 + 59.06113*T - 17.1659411*T*L(T) - 8.371705e-3*T**2 + 0.68932e-6*T**3 - 399448/T),
                  (2000, 4000, lambda T: -15608.882 + 181.390071*T - 34.3088*T*L(T))],
         'fcc': [(298.15, 1134, lambda T: -6109.797 + 89.878761*T - 21.7919*T*L(T) - 4.045175e-3*T**2 - 0.525865e-6*T**3),
                 (1134, 2000, lambda T: -124598.976 + 955.878375*T - 139.3467411*T*L(T) + 42.032405e-3*T**2 - 3.066199e-6*T**3 + 20994153/T),
                 (2000, 4000, lambda T: -12599.386 + 178.54399*T - 34.3088*T*L(T))],
         'bcc': [(298.15, 800, lambda T: -3952.161 + 88.072353*T - 21.7919*T*L(T) - 4.045175e-3*T**2 - 0.525865e-6*T**3),
                 (800, 1134, lambda T: 321682.673 - 3565.082518*T + 513.4407077*T*L(T) - 387.295093e-3*T**2 + 49.547989e-6*T**3 - 36581228/T),
                 (1134, 1193, lambda T: -16377.894 + 218.492988*T - 39.5388*T*L(T)),
                 (1193, 2000, lambda T: -136609.91 + 1123.343974*T - 163.4130738*T*L(T) + 53.968535e-3*T**2 - 4.056395e-6*T**3 + 21167204/T),
                 (2000, 4000, lambda T: -8205.988 + 174.836315*T - 34.3088*T*L(T))],
         'liq': [(298.15, 1134, lambda T: 5332.653 + 18.23012*T - 11.0188191*T*L(T) - 20.171603e-3*T**2 + 2.93775e-6*T**3 - 133541/T),
                 (1134, 4000, lambda T: -3942.004 + 171.018431*T - 34.3088*T*L(T))]}
Y_ph = {'hcp': [(298.15, 1500, lambda T: -7347.055 + 117.532124*T - 23.8685*T*L(T) - 3.845475e-3*T**2 + 0.011125e-6*T**3 - 16486/T),
                (1500, 1799, lambda T: -15802.62 + 229.831717*T - 40.2851*T*L(T) + 6.8095e-3*T**2 - 1.14182e-6*T**3),
                (1799, 3700, lambda T: -72946.216 + 393.885821*T - 58.2078433*T*L(T) + 2.436461e-3*T**2 - 0.072627e-6*T**3 + 20866567/T)],
        'bcc': [(298.15, 1752, lambda T: -1861.198 + 97.522398*T - 20.940576*T*L(T) - 7.995833e-3*T**2 + 0.758716e-6*T**3 - 54349/T),
                (1752, 1799, lambda T: -10207.724 + 195.741984*T - 35.0201*T*L(T)),
                (1799, 3700, lambda T: 104813.954 - 386.167564*T + 39.8075986*T*L(T) - 19.918739e-3*T**2 + 0.841308e-6*T**3 - 31549963/T)],
        'liq': [(298.15, 1799, lambda T: 3934.121 + 59.921688*T - 14.8146562*T*L(T) - 15.623487e-3*T**2 + 1.442946e-6*T**3 - 140695/T),
                (1799, 3700, lambda T: -13337.609 + 258.004539*T - 43.0952*T*L(T))]}
Hf_ph = {'hcp': [(298.15, 2506, lambda T: -6987.297 + 110.744026*T - 22.7075*T*L(T) - 4.146145e-3*T**2 - 0.000477e-6*T**3 - 22590/T)],
         'bcc': [(298.15, 2506, lambda T: 5370.703 + 103.836026*T - 22.8995*T*L(T) - 4.206605e-3*T**2 + 0.871923e-6*T**3 - 22590/T - 0.1446e-9*T**4)],
         'liq': [(2506, 3000, lambda T: -4247.217 + 265.470523*T - 44*T*L(T))]}
G_C = lambda T: -17368.441 + 170.73*T - 24.3*T*L(T) - 4.723e-4*T**2 + 2562600/T - 2.643e8/T**2 + 1.2e10/T**3

_o2 = pd.read_csv(os.path.join(J, 'O-029.txt'), sep='\t', skiprows=1, encoding='latin-1')
_o2 = _o2[pd.to_numeric(_o2['T(K)'], errors='coerce') > 0].astype(float)
G_O2 = lambda T: np.interp(T, _o2['T(K)'], _o2['H-H(Tr)']*1000 - _o2['T(K)']*_o2['S'])

def _HS_La2O3(T):  # Konings et al. 2014: Cp(A) = a + bT + c/T^2 to 2313 K, then 150 J/(mol K)
    a, b, c = 120.6805, 13.42414e-3, -14.13668e5
    dH = lambda T0, T1: a*(T1 - T0) + b/2*(T1**2 - T0**2) - c*(1/T1 - 1/T0)
    dS = lambda T0, T1: a*np.log(T1/T0) + b*(T1 - T0) - c/2*(1/T1**2 - 1/T0**2)
    H, S = -1791.6e3, 127.32
    if T <= 2313:
        return H + dH(298.15, T), S + dS(298.15, T)
    H += dH(298.15, 2313) + 23e3; S += dS(298.15, 2313) + 23e3/2313
    if T <= 2386:
        return H + 150*(T - 2313), S + 150*np.log(T/2313)
    H += 150*(2386 - 2313) + 17e3; S += 150*np.log(2386/2313) + 17e3/2386
    return H + 150*(T - 2386), S + 150*np.log(T/2386)
def dfG_La2O3(T):
    H, S = _HS_La2O3(T); return (H - T*S) - 2*_Gstable(La_ph, T) - 1.5*G_O2(T)
def dfG_Y2O3(T):  # Swamy et al. 1998
    Gc = -1981736 + 763.71851*T - 125.692*T*L(T) - 0.00558*T**2 + 344020.5/T - 1.1730556e8/T**2
    return Gc - 2*_Gstable(Y_ph, T) - 1.5*G_O2(T)
def dfG_HfC(T):  # Bittermann and Rogl 1997
    Gc = -226447 + 272.916*T - 45.61482*T*L(T) - 0.00299726*T**2 + 501495/T - 958263000/T**3
    return Gc - _Gstable(Hf_ph, T) - G_C(T)

# ------------------------------------------------------------------- 1. Ellingham margins
oxides = {  # name: (JANAF table, metal atoms, O atoms)
    'Al2O3': ('Al-101', 2, 3), 'ZrO2': ('O-054', 1, 2), 'TiO2': ('O-045', 1, 2), 'Ti2O3': ('O-061', 2, 3),
    'SiO2': ('O-039', 1, 2), 'B2O3': ('B-097', 2, 3), 'Nb2O5': ('Nb-018', 2, 5), 'NbO': ('Nb-010', 1, 1),
    'Ta2O5': ('O-079', 2, 5), 'WO2': ('O-047', 1, 2), 'WO3': ('O-067', 1, 3), 'MoO2': ('Mo-009', 1, 2),
    'MoO3': ('Mo-016', 1, 3), 'Cu2O': ('Cu-021', 2, 1), 'K2O': ('K-012', 2, 1), 'FeO': ('Fe-020', 1, 1),
    'CoO': ('Co-013', 1, 1)}
def dG_perO2(name, T):
    if name == 'La2O3': return dfG_La2O3(T)*2/3
    if name == 'Y2O3': return dfG_Y2O3(T)*2/3
    t, m, o = oxides[name]; return dG(t, T)*2/o

Ts = [1000, 1500, 2000, 2500, 2900]
ell = pd.DataFrame({f'dG_O2_{T}K': [round(dG_perO2(k, T)/1000, 1) for k in list(oxides) + ['La2O3', 'Y2O3']] for T in Ts},
                   index=list(oxides) + ['La2O3', 'Y2O3'])
ell.index.name = 'oxide'
ell.to_csv(os.path.join(OUT, 'Ellingham_dG_perO2.csv'))
(ell - ell.loc['MoO2']).round(1).to_csv(os.path.join(OUT, 'Ellingham_margin_vs_MoO2.csv'))

carb = {'TiC': 'C-109', 'ZrC': 'C-112', 'NbC0.98': 'C-001', 'TaC': 'C-106', 'SiC': 'C-100', 'B4C': 'C-010'}
cr = pd.DataFrame({f'{T}K': [round(dG(v, T)/1000, 1) for v in carb.values()] for T in Ts}, index=list(carb))
cr.loc['HfC'] = [round(dfG_HfC(T)/1000, 1) for T in Ts]
cr.to_csv(os.path.join(OUT, 'Carbides_dfG.csv'))

# --------------------------------------------- 2. reduction of oxides by hydrogen
rows = []
for k, (t, m, o) in oxides.items():
    for T in [1273, 1573, 1873, 2173]:
        g = dG(t, T)*2/o; gw = 2*dG('H-064', T)
        rows.append((k, T, np.exp(-(gw - g)/(2*R*T)), np.exp(g/(R*T))))
h2 = pd.DataFrame(rows, columns=['oxide', 'T_K', 'pH2O_pH2_eq', 'pO2_eq_bar'])
h2.to_csv(os.path.join(OUT, 'H2_reduction_equilibrium.csv'), index=False)

# ------------------------------------------------- 3. evaporation of volatile additives
RHO = 10.2e3        # kg m-3, density of Mo (approx.)
M_MO = 95.95e-3     # kg mol-1
molar = {'Cu': 63.546, 'Ni': 58.693, 'Co': 58.933, 'Fe': 55.845, 'Al': 26.982, 'Si': 28.085, 'B': 10.81,
         'Ti': 47.867, 'Zr': 91.224, 'Hf': 178.49, 'K': 39.098, 'Re': 186.21, 'La': 138.91, 'Y': 88.906,
         'Nb': 92.906, 'Ta': 180.95, 'W': 183.84, 'Mo': 95.95}
gas = {'Cu': 'Cu-005', 'Ni': 'Ni-005', 'Co': 'Co-005', 'Fe': 'Fe-008', 'Al': 'Al-005', 'Si': 'Si-005', 'B': 'B-005',
       'Ti': 'Ti-006', 'Zr': 'Zr-006', 'Hf': 'Hf-006', 'K': 'K-005', 'Nb': 'Nb-005', 'Ta': 'Ta-005', 'W': 'W-005', 'Mo': 'Mo-005'}
# Alcock, Itkin and Horrigan, Canadian Metallurgical Quarterly 23 (1984) 309: log10(p/atm) = A + B/T + C log10 T + D T/1000
alcock = {('Y', 'sol'): (6.421, -22138.0, 0.2848, -0.3099), ('Y', 'liq'): (13.745, -22215.0, -2.1235, 0.0),
          ('La', 'sol'): (7.514, -22553.0, -0.3323, 0.0062), ('La', 'liq'): (6.524, -21977.0, -0.1667, 0.0),
          ('Re', 'sol'): (9.368, -40550.0, -0.4647, -0.1053)}
T_melt = {'La': 1193, 'Y': 1799, 'Re': 3459}

def p_el(el, T):
    """Equilibrium vapour pressure of the pure element (Pa), capped at 1 bar."""
    if el in gas:
        return min(np.exp(-dG(gas[el], T)/(R*T))*1e5, 1e5)
    ph = 'liq' if (T > T_melt[el] and (el, 'liq') in alcock) else 'sol'
    A, B, C, D = alcock[(el, ph)]
    return min(101325*10**(A + B/T + C*np.log10(T) + D*T*1e-3), 1e5)

def tau(el, T, h=0.01):
    """Langmuir 1/e depletion time (s) of a dilute ideal solute from a slab of depth h (m)."""
    return RHO*h*np.sqrt(2*np.pi*molar[el]*1e-3*R*T)/(M_MO*p_el(el, T))

def ar_factor(el, T, delta=5e-3, P=1.0):
    """Arc melting under 1 atm Ar: free evaporation in series with diffusion across a gas film of thickness delta (m)."""
    vL = np.sqrt(R*T/(2*np.pi*molar[el]*1e-3))
    D = 1.5e-5*(T/273)**1.75/P
    return 1 + vL/(D/delta)

def x_Cu(wt):  # mole fraction of Cu in Mo-Cu
    return (wt/63.546)/(wt/63.546 + (100 - wt)/95.95)

Tv = [1500, 2000, 2500, 2900, 3100]
els = ['Mo', 'W', 'Ta', 'Nb', 'Hf', 'Zr', 'Ti', 'Si', 'B', 'Fe', 'Co', 'Ni', 'Cu', 'Al', 'K']
# uncapped pure-element pressures for the table
pd.DataFrame({f'{T}K': [np.exp(-dG(gas[e], T)/(R*T))*1e5 for e in els] for T in Tv}, index=els).rename_axis('el') \
  .to_csv(os.path.join(OUT, 'Vapour_pressure_Pa.csv'))
pd.DataFrame({f'{T}K': [RHO*0.01*np.sqrt(2*np.pi*molar[e]*1e-3*R*T)/(M_MO*np.exp(-dG(gas[e], T)/(R*T))*1e5) for e in els] for T in Tv},
             index=els).rename_axis('el').to_csv(os.path.join(OUT, 'Evaporation_depletion_time_s.csv'))

# ------------------------------------------------------------------- 4. survival map
# route: (T in K, hold in s, melt or compact depth in m); medians of the experimental corpus,
# solar furnace assumed (no corpus papers)
routes = {'H$_2$ sintering': (1673, 2*3600, 5e-3), 'Hot press / HIP': (1723, 1.25*3600, 5e-3), 'SPS': (1273, 300, 5e-3),
          'Arc melting': (2900, 60, 1e-2), 'EB / zone melting': (2900, 600, 1e-2), 'Laser PBF': (2900, 1e-2, 5e-5),
          'Solar furnace*': (2900, 300, 1e-2)}
dispersoids = ['Y2O3', 'La2O3', 'ZrO2', 'HfC', 'ZrC', 'TiC']   # more stable than MoO2 / Mo2C: retained = 1
elements = ['K', 'Re', 'W', 'Ta', 'Nb', 'Si', 'B', 'Ni', 'Fe', 'Co', 'Cu']
CU_WT = 20.0
S = pd.DataFrame(index=dispersoids + elements, columns=list(routes), dtype=float)
for r, (T, t, h) in routes.items():
    for a in dispersoids:
        S.loc[a, r] = 1.0
    for e in elements:
        ti = tau(e, T, h)
        if r == 'Arc melting':
            ti *= ar_factor(e, T)
        if e == 'Cu':
            ti *= x_Cu(CU_WT)          # Cu as a separate phase of unit activity
        S.loc[e, r] = np.exp(-t/ti)
# free K boils at 2900 K (p >> 1 bar): the gas-film limit does not apply
S.loc['K', 'Arc melting'] = 0.0
S.to_csv(os.path.join(OUT, 'survival_map.csv'))

lit = pd.read_csv(os.path.join(DATA, 'literature_outcomes_route_level.csv'))
lit['S_pred'] = [S.loc[a, r] for a, r in zip(lit['add'], lit['route'])]
lit['pred_lost'] = np.where(lit.S_pred < 0.5, 'yes', 'no')
lit.to_csv(os.path.join(OUT, 'survival_map_literature_check.csv'), index=False)
ev = lit[lit.obs != 'other']
print(f'Route-level check: {(ev.pred_lost == ev.obs).sum()} of {len(ev)} cases agree')

# paper-level check for Cu in hydrogen and SPS
cases = [('H2 sintering', 1100, 5400, 25, 'wang2014'), ('H2 sintering', 1200, 7200, 30, 'wang2016'),
         ('H2 sintering', 1350, 7200, 18, 'guo2012'), ('H2 infiltration', 1350, 5400, 30, 'ma2024'),
         ('H2 sintering', 1450, 3600, 20, 'johnson2001'), ('SPS', 1000, 1800, 20, 'reddy2023'), ('SPS', 1000, 240, 20, 'lee2016')]
pp = []
for route, Tc, t, w, ref in cases:
    ti = tau('Cu', Tc + 273.15, 5e-3)
    pp.append(dict(add='Cu', route=route, T_C=Tc, hold_s=t, Cu_wt=w, S_ideal=round(np.exp(-t/ti), 3),
                   S_separate_phase=round(np.exp(-t/(x_Cu(w)*ti)), 3), ref=ref))
pd.DataFrame(pp).to_csv(os.path.join(OUT, 'validation_per_paper.csv'), index=False)
tSi = tau('Si', 2273.15, 5e-3)
print('Si, 2000 C, 10 h: activity coefficient needed for >= 90 %% retention: %.2e' % (tSi/(36000/-np.log(0.9))))

# ------------------------------------------------------------- 5. coarsening of dispersoids
Tg = np.arange(1000, 3001, 25.)
D_Mo = lambda T: 0.5e-4*np.exp(-96.9e3*4.184/(8.314*T))   # Mo self-diffusion, Askill and Tomlin 1963 (m2/s)
V_MO = 9.39e-6
GAMMA = 1.0                                             # J m-2, assumed
oxd = {'Y2O3': (1.5, 225.81, 5.01, 2), 'La2O3': (1.5, 325.81, 6.51, 2), 'ZrO2': (2, 123.22, 5.68, 1),
       'Al2O3': (1.5, 101.96, 3.99, 2), 'TiO2': (2, 79.87, 4.23, 1), 'SiO2': (2, 60.08, 2.65, 1)}
#     name: (O atoms per metal atom n, molar mass g/mol, density g/cm3, metal atoms per formula)
margin = {o: np.array([dG_perO2(o, T) - dG('Mo-009', T) for T in Tg])/1000 for o in oxd}
r_MoO2 = lambda T: np.interp(T, h2[h2.oxide == 'MoO2'].T_K, h2[h2.oxide == 'MoO2'].pH2O_pH2_eq)

def t_double(ox, T, ratio=1e-4, r0=25e-9):
    """Time (s) for the mean radius to grow from r0 to 2 r0 by LSW ripening at furnace pH2O/pH2 = ratio."""
    n, Mw, rho, nm = oxd[ox]
    xe = np.exp((n/2)*np.interp(T, Tg, margin[ox])*1e3/(8.314*T))
    Vp = Mw/rho*1e-6/nm
    K = 8*GAMMA*D_Mo(T)*(xe/V_MO)*Vp**2/(9*8.314*T)*(r_MoO2(T)/ratio)**n
    return ((2*r0)**3 - r0**3)/K

TT = np.arange(1300, 2201, 10.)
pd.DataFrame({o: [t_double(o, T) for T in TT] for o in oxd}, index=TT) \
  .to_csv(os.path.join(OUT, 'Coarsening_doubling_time_s.csv'))
cbr = pd.DataFrame({T: [np.exp((cr.loc[c, T] - cr.loc['TiC', T])*1e3/(8.314*int(T[:-1]))) for c in cr.index]
                    for T in ['1500K', '2000K']}, index=cr.index)
cbr.to_csv(os.path.join(OUT, 'Carbide_coarsening_rate_vs_TiC.csv'))
print('Results written to', OUT)
