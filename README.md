# ThoriumSim: Computational Reactor Physics & Thorium Cycle Benchmark Suite

A modular, reproducible computational nuclear engineering framework built on [OpenMC](https://openmc.org) (`0.16.0`) and **ENDF/B-VII.1** continuous-energy nuclear data.

Implements two benchmark tracks up to **20.0 MWd/kgHM** using the second-order **`CECMIntegrator`** (predictor-corrector):

1. **Phase 1 (Solid Cycle):** **Weaver et al. (PHYSOR 2000)** $\text{ThO}_2\text{–UO}_2$ PWR pin-cell ($75\text{ wt}\%\ \text{ThO}_2 - 25\text{ wt}\%\ \text{UO}_2$, $19.5\%$ enriched U) vs. a standard PWR $\text{UO}_2$ baseline ($4.5\%$ enriched).
2. **Phase 2 (Liquid Cycle — MSR Ablation):** Graphite-moderated FLiBe-$\text{ThF}_4$-$\text{UF}_4$ molten salt unit cell **with** continuous online noble-gas sparging ($^{135}\text{Xe}$, $^{85}\text{Kr}$ at $\lambda = 10^{-3}\text{ s}^{-1}$) vs. **without** reprocessing (poisons trapped).

---

## Measured Results Summary (`0 → 20 MWd/kgHM`, 10,000 particles × 60 batches, 20 inactive)

*Session: `outputs/20261231_191000/` (8 burnup steps: `0.1, 0.5, 1.0, 2.5, 5.0, 10.0, 15.0, 20.0 MWd/kgHM` at `38.5 W/gHM`, `CECMIntegrator`)*

| Case | BOL $k_\infty$ | EOC $k_\infty$ (20 MWd/kgHM) | $\Delta k_\infty$ Swing | EOC $^{135}\text{Xe}$ (atoms/b-cm) | EOC $^{233}\text{U}$ (atoms/b-cm) | EOC $^{232}\text{U}/^{233}\text{U}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `uo2_baseline` (PWR) | `1.3587 ± 0.0016` | `1.1824 ± 0.0015` | `-17,632 pcm` | `1.084e-08` | *(trace)* | — |
| `thorium_pin` (PWR) | `1.2499 ± 0.0014` | `1.1325 ± 0.0014` | `-11,744 pcm` | `9.670e-09` | `1.377e-04` | **2,202 ppm** |
| `msr_thorium_static` | `1.1452 ± 0.0016` | `1.0516 ± 0.0016` | `-9,364 pcm` | `9.856e-10` | `3.450e-05` | **201.2 ppm** |
| `msr_thorium_sparged` | `1.1452 ± 0.0016` | `1.0816 ± 0.0014` | **`-6,359 pcm`** | **`9.296e-11`** | `3.422e-05` | **199.1 ppm** |

### Key Physics Takeaways

1. **Online Noble-Gas Sparging Works (`Phase 2`):** Helium sparging ($\lambda = 10^{-3}\text{ s}^{-1}$) cuts equilibrium $^{135}\text{Xe}$ poison density by **~11×** (`1.126e-09` → `9.772e-11` at 0.1 MWd/kgHM; `9.856e-10` → `9.296e-11` atoms/b-cm at EOC), recovering **`+3,000 pcm`** of reactivity across the full burnup cycle (`1.0816` vs `1.0516` at 20 MWd/kgHM).
2. **Flatter Reactivity Swing (`Phase 1`):** Continuous $^{233}\text{U}$ breeding from $^{232}\text{Th}$ gives the solid $\text{ThO}_2\text{–UO}_2$ pin a **5,888 pcm** flatter reactivity drop (`-11,744 pcm` vs `-17,632 pcm` for standard $\text{UO}_2$).
3. **Hard-Gamma $^{232}\text{U}$ Hazard (Proliferation & Shielding):** $^{232}\text{U}$ decays to $^{208}\text{Tl}$ ($2.6\text{ MeV}$ gamma). The softer graphite-moderated MSR spectrum produces **~11.1× lower $^{232}\text{U}/^{233}\text{U}$** (`199.1 ppm` vs `2,201.5 ppm` in the harder PWR pin spectrum).

---

## Figures

### Phase 1: Solid $\text{ThO}_2\text{–UO}_2$ vs. Standard $\text{UO}_2$ PWR Pin

![Phase 1 Reactivity Comparison](docs/figures/kinf_vs_burnup_phase1_solid.png)

### Phase 2: MSR Online Xe/Kr Sparging Ablation

![Phase 2 MSR Reactivity Comparison](docs/figures/kinf_vs_burnup_phase2_msr.png)
![Phase 2 Xe-135 Sparging Proof](docs/figures/xe135_comparison_phase2_msr.png)

### Thorium Breeding Kinetics ($^{232}\text{Th} \to {}^{233}\text{Pa} \to {}^{233}\text{U}$)

![MSR Breeding Kinetics](docs/figures/breeding_kinetics_msr_thorium_sparged.png)

---

## Repository Structure

```text
ThoriumSim/
├── configs/
│   ├── thorium_pin.yaml           # Phase 1: Solid ThO2-UO2 PWR pin-cell
│   ├── uo2_baseline.yaml          # Phase 1: Standard PWR UO2 baseline
│   ├── msr_thorium_sparged.yaml   # Phase 2: MSR with online Xe/Kr removal
│   └── msr_thorium_static.yaml    # Phase 2: MSR without gas removal (ablation)
├── src/
│   ├── config.py                  # YAML config parser, session path builder & OpenMC env setup
│   ├── materials.py               # Exact enriched-U molar mass, FLiBe-Th salt, graphite, Zircaloy-4
│   ├── geometry.py                # 2D infinite square lattices (reflective BCs)
│   ├── runner.py                  # OpenMC CECM/Predictor depletion + run_metadata.json writer
│   └── postprocess.py             # Number-density reporting (CSV + Markdown) & comparison plotting
├── tests/
│   └── test_thoriumsim.py         # Lightweight unit tests (configs, session resolution, reports, plots)
├── docs/
│   └── figures/                   # Git-tracked figures embedded in README.md
├── outputs/                       # Gitignored local simulation outputs
│   └── <YYYYMMDD_HHMMSS>/         # Unified timestamped session folder (never overwrites prior runs)
│       ├── run_all.log            # Full execution log (when invoked via ./run_all.sh)
│       ├── runs/<case>/           # Isolated HDF5 statepoints, depletion_results.h5, run_metadata.json
│       ├── reports/<case>.{csv,md}# Machine-readable CSV and formatted Markdown tables
│       └── figures/*.png          # 300 DPI comparison & breeding-kinetics charts
├── environment.yml                # Conda-forge environment (Python 3.11–3.13 + OpenMC >=0.16)
├── run_all.sh                     # End-to-end runner (tests → 4 sims → 4 reports → plots)
└── main.py                        # Unified CLI
```

---

## Setup & Quickstart

### 1. Environment & Nuclear Data

```bash
conda env create -f environment.yml
conda activate openmc-env
```

Ensure ENDF/B-VII.1 cross sections and the PWR depletion chain are available at:

- `~/.openmc_data/cross_sections.xml` (or set `OPENMC_CROSS_SECTIONS`)
- `~/.openmc_data/chains/chain_endfb71_pwr.xml` (or set `OPENMC_DEPLETION_CHAIN`)

Official libraries are available from [openmc.org/official-data-libraries](https://openmc.org/official-data-libraries/) and [openmc.org/depletion-chains](https://openmc.org/depletion-chains/).

### 2. Run the Full Suite (Recommended)

Creates a single timestamped session folder `outputs/<YYYYMMDD_HHMMSS>/` at startup and stores all logs, HDF5 runs, CSV/Markdown reports, and PNG figures inside it:

```bash
./run_all.sh

# Optional: cap OpenMP threads on a shared machine
OMP_NUM_THREADS=16 ./run_all.sh
```

### 3. Run Individual Commands

```bash
# Lightweight unit tests
python -m pytest tests/

# Run one or more configs into a shared timestamped session folder
SESSION="outputs/$(date +%Y%m%d_%H%M%S)"
python main.py run --config configs/thorium_pin.yaml --out "$SESSION"
python main.py run --config configs/uo2_baseline.yaml --out "$SESSION"
python main.py run --config configs/msr_thorium_sparged.yaml --out "$SESSION"
python main.py run --config configs/msr_thorium_static.yaml --out "$SESSION"

# Print reports & save CSV + Markdown into <session>/reports/
# (accepts either a full session run path or a case name for the latest session)
python main.py report --run "$SESSION/runs/thorium_pin"
python main.py report --run thorium_pin

# Generate comparison plots into <session>/figures/
python main.py plot --runs "$SESSION/runs/thorium_pin" "$SESSION/runs/uo2_baseline" --tag phase1_solid
python main.py plot --runs "$SESSION/runs/msr_thorium_sparged" "$SESSION/runs/msr_thorium_static" --tag phase2_msr
```

---

## Modeling Assumptions & Scope

- **Geometry:** 2D infinite unit cells with reflective boundary conditions (no axial/radial leakage).
- **Thermal-hydraulics:** Single uniform material temperature (294 K ENDF/B-VII.1 cross-section evaluation; no coupled coolant feedback).
- **MSR chemistry:** Simplified noble-gas (Xe/Kr) transfer-rate operator only; no fuel salt circulation loop or continuous fissile feed.

## References

1. Weaver, K. D., Zhao, X., Pilat, E. E., & Hejzlar, P. (2000). *A PWR Thorium Pin Cell Burnup Benchmark*. PHYSOR 2000.
2. Copenhagen Atomics & Paul Scherrer Institute (2024/2025). *Multi-step verification of the Copenhagen Atomics molten salt reactor depletion model*. Frontiers in Nuclear Engineering.
3. IAEA-TECDOC-1450 (2005). *Thorium fuel cycle in water cooled reactors*.
