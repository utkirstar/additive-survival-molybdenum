# Additive survival in molybdenum processing routes

Code and data for the article *"Additive survival in molybdenum processing routes: a thermodynamic
and kinetic map"*.

The script `additive_survival.py` recomputes every calculated table of the article from the
thermodynamic data in `data/` and the model parameters written at the top of each section of
the script. It needs only Python 3.8 or newer with NumPy and pandas:

    pip install -r requirements.txt
    python additive_survival.py

The results are written to `results/` (about one second on a laptop). The files in `results/`
in this repository are the output used in the article.

## What is calculated

| Step | Model | Output |
|---|---|---|
| 1 | Standard Gibbs energy of oxide and carbide formation; margin of each oxide relative to Mo/MoO2 | `Ellingham_dG_perO2.csv`, `Ellingham_margin_vs_MoO2.csv`, `Carbides_dfG.csv` |
| 2 | Equilibrium pH2O/pH2 and pO2 for reduction of each oxide by hydrogen | `H2_reduction_equilibrium.csv` |
| 3 | Pure-element vapour pressures; Langmuir depletion time of a dilute ideal solute | `Vapour_pressure_Pa.csv`, `Evaporation_depletion_time_s.csv` |
| 4 | Retained fraction of 17 additives in 7 processing routes (Langmuir evaporation, gas-film limit under 1 atm Ar for arc melting, Cu as a separate phase of unit activity) and comparison with literature outcomes | `survival_map.csv`, `survival_map_literature_check.csv`, `validation_per_paper.csv` |
| 6 | Effect of powder and particle characteristics: retention versus escape depth of the compact and Cu content; doubling time versus initial dispersoid radius (`powder_characteristics.py`, Fig. 5 by `fig5_powder.py`) | `powder_escape_depth_retention.csv`, `powder_dispersoid_size_doubling_time_s.csv` |
| 5 | Lifshitz–Slyozov–Wagner coarsening of oxide dispersoids by lattice diffusion; carbide coarsening rate relative to TiC | `Coarsening_doubling_time_s.csv`, `Carbide_coarsening_rate_vs_TiC.csv` |

## Data

* `data/janaf/` – NIST-JANAF Thermochemical Tables (M. W. Chase Jr., J. Phys. Chem. Ref. Data,
  Monograph 9, 1998), as distributed by NIST (https://janaf.nist.gov). File names are the JANAF table codes.
* Coefficients for La2O3 (Konings et al., J. Phys. Chem. Ref. Data 43 (2014) 013101), Y2O3
  (Swamy et al., J. Phase Equilib. 19 (1998)), HfC (Bittermann and Rogl, J. Phase Equilib. 18 (1997) 344),
  the SGTE unary data (Dinsdale, Calphad 15 (1991) 317) and the vapour-pressure equations of
  Alcock, Itkin and Horrigan (Can. Metall. Q. 23 (1984) 309) are written in the script with their sources.
* `data/literature_corpus_extracted.csv` – processing conditions and reported additive outcomes
  extracted from the experimental papers of the literature corpus, with DOIs.
* `data/route_conditions_from_corpus.csv` – median temperature and hold of each route in the corpus,
  from which the route conditions of the survival map were set.
* `data/literature_outcomes_route_level.csv` – hand-curated literature outcomes (additive lost,
  retained, or lost by another mechanism) used to check the survival map, with DOIs.

## Main parameters

| Parameter | Value |
|---|---|
| Melt / compact depth | 10 mm (melting), 5 mm (solid state), 50 µm (laser powder-bed fusion) |
| Density of Mo | 10.2 g cm⁻³ |
| Gas-film thickness in arc melting | 5 mm (sensitivity 1–20 mm discussed in the article) |
| Vapour diffusivity in Ar | D0 = 1.5×10⁻⁵ m² s⁻¹ at 273 K and 1 bar, D ∝ T^1.75/P |
| Cu content (separate phase) | 20 wt% |
| Mo self-diffusion | D = 0.5 cm² s⁻¹ exp(−96.9 kcal mol⁻¹/RT) (Askill and Tomlin, Phil. Mag. 8 (1963) 997) |
| Particle/matrix interfacial energy | 1 J m⁻² |
| Furnace pH2O/pH2 for coarsening | 10⁻⁴ (dry hydrogen) |
| Initial particle radius | 25 nm (doubling time to 50 nm) |

## Licence

Code: MIT licence (see `LICENSE`). Derived data tables: CC BY 4.0. The NIST-JANAF tables are
distributed under the terms of NIST.

## Contact

Utkirjon B. Sharopov, S.A. Azimov Physical-Technical Institute of Uzbekistan Academy of Sciences,
utkirstar@gmail.com

