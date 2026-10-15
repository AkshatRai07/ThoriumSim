"""
ThoriumSim - Analysis, Reporting & Publication Plotter

Fixes:
- Reads power_density & fuel_volume_cm3 from run_metadata.json (no hardcoded 38.5 W/gHM).
- Converts get_atoms() total counts to true number density (atoms / b-cm) when
  fuel_volume_cm3 is available, otherwise labels axes accurately as Total Atoms.
- Reports Xe-135 (to verify MSR noble-gas sparging) and U-232 / U-233 ratio (ppm)
  for Tl-208 (2.6 MeV) hard-gamma hazard assessment.
- Saves non-overwriting comparison figures tagged by study name.
"""

import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np


def load_results(run_dir: str | Path):
    import openmc.deplete

    path = Path(run_dir)
    h5_file = path / "depletion_results.h5" if path.is_dir() else path
    if not h5_file.exists():
        raise FileNotFoundError(f"Depletion results not found at: {h5_file}")
    return openmc.deplete.Results(str(h5_file))


def load_metadata(run_dir: str | Path) -> dict:
    """Loads run_metadata.json if present, with safe defaults for legacy runs."""
    path = Path(run_dir)
    meta_file = (path if path.is_dir() else path.parent) / "run_metadata.json"
    if meta_file.exists():
        with open(meta_file, "r") as f:
            return json.load(f)
    return {"power_density": 38.5, "fuel_volume_cm3": None, "name": path.name}


def _atoms_to_display(atoms: np.ndarray, fuel_volume_cm3: float | None):
    """Converts total atom counts to number density (atoms / b-cm) if volume is known."""
    arr = np.asarray(atoms, dtype=np.float64)
    if fuel_volume_cm3 and fuel_volume_cm3 > 0.0:
        return arr / (fuel_volume_cm3 * 1.0e24), "Number Density (atoms / b-cm)"
    return arr, "Total Atoms in Fuel Cell"


def _safe_get_atoms(res, mat_id: str, nuc: str, n_steps: int) -> np.ndarray:
    if nuc in res[0].index_nuc:
        _, vals = res.get_atoms(mat_id, nuc)
        return np.asarray(vals, dtype=np.float64)
    return np.zeros(n_steps, dtype=np.float64)


def generate_report(run_dir: str | Path):
    """Prints a formatted table of reactivity and isotopic evolution across burnup."""
    path = Path(run_dir)
    res = load_results(path)
    meta = load_metadata(path)
    power_density = float(meta.get("power_density", 38.5))
    fuel_volume_cm3 = meta.get("fuel_volume_cm3")
    days_per_mwd = 1000.0 / power_density

    time, keff = res.get_keff()
    days = np.asarray(time, dtype=np.float64) / 86400.0
    burnup = days / days_per_mwd
    n_steps = len(days)

    fuel_mat_id = list(res[0].index_mat.keys())[0]

    u235, unit_label = _atoms_to_display(_safe_get_atoms(res, fuel_mat_id, "U235", n_steps), fuel_volume_cm3)
    pa233, _ = _atoms_to_display(_safe_get_atoms(res, fuel_mat_id, "Pa233", n_steps), fuel_volume_cm3)
    u233, _ = _atoms_to_display(_safe_get_atoms(res, fuel_mat_id, "U233", n_steps), fuel_volume_cm3)
    u232, _ = _atoms_to_display(_safe_get_atoms(res, fuel_mat_id, "U232", n_steps), fuel_volume_cm3)
    xe135, _ = _atoms_to_display(_safe_get_atoms(res, fuel_mat_id, "Xe135", n_steps), fuel_volume_cm3)

    print("\n" + "=" * 112)
    print(f" SIMULATION REPORT: {path.name}  (Power Density: {power_density:.2f} W/gHM | Units: {unit_label})")
    print("=" * 112)
    header = (
        f"{'Step':>4} | {'Days':>7} | {'Burnup':>8} | {'k-infinity':>16} | "
        f"{'U-235':>11} | {'Pa-233':>11} | {'U-233':>11} | {'Xe-135':>11} | {'U232/U233':>10}"
    )
    print(header)
    print("-" * 112)

    for i in range(n_steps):
        k_val, k_err = keff[i][0], keff[i][1]
        u232_ppm = (u232[i] / u233[i] * 1.0e6) if u233[i] > 0 else 0.0
        print(
            f"{i:4d} | {days[i]:7.2f} | {burnup[i]:8.3f} | {k_val:6.4f} +/- {k_err:6.4f} | "
            f"{u235[i]:11.4e} | {pa233[i]:11.4e} | {u233[i]:11.4e} | {xe135[i]:11.4e} | {u232_ppm:7.2f} ppm"
        )
    print("=" * 112 + "\n")


def plot_comparison(
    run_dirs: list[str | Path],
    output_dir: str | Path = "outputs/figures",
    tag: str | None = None,
):
    """Generates non-overwriting comparison charts from one or more run directories."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    run_paths = [Path(r) for r in run_dirs]
    study_tag = tag or "_vs_".join(p.name for p in run_paths)

    plt.style.use("seaborn-v0_8-whitegrid" if "seaborn-v0_8-whitegrid" in plt.style.available else "default")

    # --- 1. k_inf vs Burnup ---
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=300)
    loaded_runs = []

    for path in run_paths:
        try:
            res = load_results(path)
        except FileNotFoundError:
            print(f"[!] Skipping {path.name}: depletion_results.h5 not found.")
            continue
        meta = load_metadata(path)
        power_density = float(meta.get("power_density", 38.5))
        fuel_volume_cm3 = meta.get("fuel_volume_cm3")
        days_per_mwd = 1000.0 / power_density

        time, keff = res.get_keff()
        burnup = (np.asarray(time, dtype=np.float64) / 86400.0) / days_per_mwd
        k_vals = np.array([k[0] for k in keff])
        k_errs = np.array([k[1] for k in keff])

        ax.errorbar(
            burnup,
            k_vals,
            yerr=k_errs,
            fmt="-o",
            label=f"{path.name}",
            capsize=3,
            linewidth=2,
            markersize=5,
        )
        fuel_mat_id = list(res[0].index_mat.keys())[0]
        loaded_runs.append((path.name, res, fuel_mat_id, burnup, fuel_volume_cm3))

    if loaded_runs:
        ax.axhline(1.0, color="red", linestyle="--", alpha=0.7, label="Criticality Threshold (k=1.0)")
        ax.set_title("Neutron Multiplication Factor ($k_\\infty$) vs Burnup", fontsize=14, pad=12)
        ax.set_xlabel("Burnup (MWd/kgHM)", fontsize=12)
        ax.set_ylabel("Infinite Multiplication Factor ($k_\\infty$)", fontsize=12)
        ax.legend(fontsize=10)
        plt.tight_layout()

        kinf_plot_path = out_dir / f"kinf_vs_burnup_{study_tag}.png"
        plt.savefig(kinf_plot_path)
        print(f"[+] Saved Reactivity Comparison: {kinf_plot_path}")
    plt.close(fig)

    # --- 2. Xe-135 Poison Comparison (directly proves MSR online sparging) ---
    xe_runs = [r for r in loaded_runs if "Xe135" in r[1][0].index_nuc]
    if len(xe_runs) >= 2:
        fig, ax = plt.subplots(figsize=(9, 5.2), dpi=300)
        y_label = "Total Atoms in Fuel Cell"
        for name, res, mat_id, burnup, vol in xe_runs:
            xe_vals, y_label = _atoms_to_display(_safe_get_atoms(res, mat_id, "Xe135", len(burnup)), vol)
            ax.plot(burnup, xe_vals, "-o", linewidth=2, markersize=4, label=f"{name}")
        ax.set_title(r"$^{135}\text{Xe}$ Fission Product Poison Inventory vs Burnup", fontsize=13, pad=12)
        ax.set_xlabel("Burnup (MWd/kgHM)", fontsize=12)
        ax.set_ylabel(f"$^{{135}}\\text{{Xe}}$ {y_label}", fontsize=11)
        ax.legend(fontsize=10)
        ax.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()

        xe_plot_path = out_dir / f"xe135_comparison_{study_tag}.png"
        plt.savefig(xe_plot_path)
        print(f"[+] Saved Xe-135 Comparison: {xe_plot_path}")
        plt.close(fig)

    # --- 3. Breeding Kinetics per Thorium run ---
    for name, res, mat_id, burnup, vol in loaded_runs:
        if "U233" not in res[0].index_nuc:
            continue
        u233, y_label = _atoms_to_display(_safe_get_atoms(res, mat_id, "U233", len(burnup)), vol)
        pa233, _ = _atoms_to_display(_safe_get_atoms(res, mat_id, "Pa233", len(burnup)), vol)
        u235, _ = _atoms_to_display(_safe_get_atoms(res, mat_id, "U235", len(burnup)), vol)

        fig, ax1 = plt.subplots(figsize=(9, 5.5), dpi=300)
        ax1.plot(burnup, u233, "g-o", linewidth=2.2, markersize=4, label=r"Bred $^{233}\text{U}$")
        ax1.plot(
            burnup,
            pa233,
            color="orange",
            linestyle="--",
            linewidth=2.0,
            label=r"Intermediate $^{233}\text{Pa}$ ($\tau_{1/2}=27\text{d}$)",
        )
        ax1.set_xlabel("Burnup (MWd/kgHM)", fontsize=12)
        ax1.set_ylabel(y_label, fontsize=11)
        ax1.grid(True, linestyle="--", alpha=0.5)

        ax2 = ax1.twinx()
        ax2.plot(burnup, u235, color="purple", linestyle="-.", linewidth=1.8, label=r"Driver $^{235}\text{U}$")
        ax2.set_ylabel(rf"Driver $^{{235}}\text{{U}}$ {y_label}", fontsize=11, color="purple")
        ax2.tick_params(axis="y", labelcolor="purple")

        lines_1, labels_1 = ax1.get_legend_handles_labels()
        lines_2, labels_2 = ax2.get_legend_handles_labels()
        ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc="center right", fontsize=10)

        plt.title(f"Thorium Cycle Breeding Kinetics ({name})", fontsize=13, pad=12)
        plt.tight_layout()

        breeding_plot_path = out_dir / f"breeding_kinetics_{name}.png"
        plt.savefig(breeding_plot_path)
        print(f"[+] Saved Breeding Kinetics Plot: {breeding_plot_path}")
        plt.close(fig)
