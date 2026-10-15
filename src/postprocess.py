"""
ThoriumSim - Analysis, Reporting & Publication Plotter

Strictly operates on unified timestamped session directories:
    outputs/<YYYYMMDD_HHMMSS>/
      ├── runs/<case>/          (depletion_results.h5, run_metadata.json, statepoints)
      ├── reports/<case>.{csv,md}
      └── figures/*.png

Features:
- Accepts an explicit run directory (outputs/<YYYYMMDD_HHMMSS>/runs/<case>) or a
  case name (e.g. thorium_pin) to auto-select the latest timestamped session.
- Saves CSV and Markdown reports into <session>/reports/ by default.
- Saves comparison figures into <session>/figures/ by default (or a timestamped
  folder under outputs/figures/ when comparing runs across different sessions).
"""

import csv
import json
import re
from datetime import datetime
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

_TIMESTAMP_RE = re.compile(r"^\d{8}_\d{6}$")


def _is_session_run_dir(path: Path) -> bool:
    """True when path matches <...>/<YYYYMMDD_HHMMSS>/runs/<case>."""
    return (
        path.is_dir()
        and path.parent.name == "runs"
        and bool(_TIMESTAMP_RE.match(path.parent.parent.name))
    )


def infer_session_dir(run_dir: Path) -> Path:
    """Returns the parent <YYYYMMDD_HHMMSS> session directory for a resolved run."""
    return run_dir.parent.parent


def resolve_run_dir(
    run_path: str | Path,
    base_output_dir: str | Path = "outputs",
) -> Path:
    """
    Resolves a run reference to a concrete directory containing depletion_results.h5
    inside a timestamped session (<YYYYMMDD_HHMMSS>/runs/<case>).

    Accepted forms:
      1. Explicit run dir:  outputs/20261231_191000/runs/thorium_pin
      2. Direct .h5 path:   outputs/20261231_191000/runs/thorium_pin/depletion_results.h5
      3. Case name:         thorium_pin  (picks latest outputs/<YYYYMMDD_HHMMSS>/runs/thorium_pin)
    """
    path = Path(run_path)

    if path.is_file():
        if path.name == "depletion_results.h5" and _is_session_run_dir(path.parent):
            return path.parent
        raise FileNotFoundError(
            f"Expected depletion_results.h5 inside <YYYYMMDD_HHMMSS>/runs/<case>: {path}"
        )

    if _is_session_run_dir(path):
        if (path / "depletion_results.h5").exists():
            return path
        raise FileNotFoundError(f"depletion_results.h5 not found in session run: {path}")

    # Lookup by case name across timestamped sessions under base_output_dir
    if len(path.parts) == 1:
        base = Path(base_output_dir)
        if base.is_dir():
            matches = sorted(
                (
                    session / "runs" / path.name
                    for session in base.iterdir()
                    if session.is_dir()
                    and _TIMESTAMP_RE.match(session.name)
                    and (session / "runs" / path.name / "depletion_results.h5").exists()
                ),
                key=lambda p: p.parent.parent.name,
            )
            if matches:
                return matches[-1]

    raise FileNotFoundError(
        f"No timestamped session run (<YYYYMMDD_HHMMSS>/runs/<case>/depletion_results.h5) "
        f"found for: {run_path}"
    )


def _extract_run_identity(resolved_dir: Path, meta: dict) -> tuple[str, str]:
    """Returns (run_name, session_timestamp) for filenames and headers."""
    run_name = meta.get("name") or resolved_dir.name
    session_ts = meta.get("timestamp") or infer_session_dir(resolved_dir).name
    return str(run_name), str(session_ts)


def load_results(run_dir: str | Path, base_output_dir: str | Path = "outputs"):
    import openmc.deplete

    resolved = resolve_run_dir(run_dir, base_output_dir=base_output_dir)
    h5_file = resolved / "depletion_results.h5"
    return openmc.deplete.Results(str(h5_file))


def load_metadata(run_dir: str | Path, base_output_dir: str | Path = "outputs") -> dict:
    """Loads run_metadata.json from a timestamped session run directory."""
    path = Path(run_dir)
    try:
        target_dir = resolve_run_dir(path, base_output_dir=base_output_dir)
    except FileNotFoundError:
        if _is_session_run_dir(path):
            target_dir = path
        elif len(path.parts) == 1 and Path(base_output_dir).is_dir():
            matches = sorted(
                (
                    session / "runs" / path.name
                    for session in Path(base_output_dir).iterdir()
                    if session.is_dir()
                    and _TIMESTAMP_RE.match(session.name)
                    and (session / "runs" / path.name / "run_metadata.json").exists()
                ),
                key=lambda p: p.parent.parent.name,
            )
            if not matches:
                raise
            target_dir = matches[-1]
        else:
            raise

    meta_file = target_dir / "run_metadata.json"
    if not meta_file.exists():
        raise FileNotFoundError(f"run_metadata.json not found in session run: {target_dir}")
    with open(meta_file, "r") as f:
        return json.load(f)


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


def generate_report(
    run_dir: str | Path,
    output_dir: str | Path | None = None,
    save: bool = True,
    base_output_dir: str | Path = "outputs",
):
    """
    Prints a formatted table of reactivity and isotopic evolution across burnup,
    and saves CSV + Markdown reports into <session>/reports/ (or output_dir).
    """
    resolved_dir = resolve_run_dir(run_dir, base_output_dir=base_output_dir)
    res = load_results(resolved_dir, base_output_dir=base_output_dir)
    meta = load_metadata(resolved_dir, base_output_dir=base_output_dir)
    run_name, session_ts = _extract_run_identity(resolved_dir, meta)

    power_density = float(meta.get("power_density", 38.5))
    fuel_volume_cm3 = meta.get("fuel_volume_cm3")
    days_per_mwd = 1000.0 / power_density

    time, keff = res.get_keff()
    days = np.asarray(time, dtype=np.float64) / 86400.0
    burnup = days / days_per_mwd
    n_steps = len(days)

    fuel_mat_id = list(res[0].index_mat.keys())[0]

    u235, unit_label = _atoms_to_display(
        _safe_get_atoms(res, fuel_mat_id, "U235", n_steps), fuel_volume_cm3
    )
    pa233, _ = _atoms_to_display(
        _safe_get_atoms(res, fuel_mat_id, "Pa233", n_steps), fuel_volume_cm3
    )
    u233, _ = _atoms_to_display(
        _safe_get_atoms(res, fuel_mat_id, "U233", n_steps), fuel_volume_cm3
    )
    u232, _ = _atoms_to_display(
        _safe_get_atoms(res, fuel_mat_id, "U232", n_steps), fuel_volume_cm3
    )
    xe135, _ = _atoms_to_display(
        _safe_get_atoms(res, fuel_mat_id, "Xe135", n_steps), fuel_volume_cm3
    )

    rows = []
    for i in range(n_steps):
        k_val, k_err = float(keff[i][0]), float(keff[i][1])
        u232_ppm = float(u232[i] / u233[i] * 1.0e6) if u233[i] > 0 else 0.0
        rows.append(
            {
                "step": i,
                "days": float(days[i]),
                "burnup_mwd_kghm": float(burnup[i]),
                "keff": k_val,
                "keff_err": k_err,
                "u235": float(u235[i]),
                "pa233": float(pa233[i]),
                "u233": float(u233[i]),
                "u232": float(u232[i]),
                "xe135": float(xe135[i]),
                "u232_u233_ppm": u232_ppm,
            }
        )

    print("\n" + "=" * 112)
    print(
        f" SIMULATION REPORT: {run_name} [{session_ts}]  "
        f"(Power Density: {power_density:.2f} W/gHM | Units: {unit_label})"
    )
    print(f" Source Run: {resolved_dir}")
    print("=" * 112)
    header = (
        f"{'Step':>4} | {'Days':>7} | {'Burnup':>8} | {'k-infinity':>16} | "
        f"{'U-235':>11} | {'Pa-233':>11} | {'U-233':>11} | {'Xe-135':>11} | {'U232/U233':>10}"
    )
    print(header)
    print("-" * 112)

    for r in rows:
        print(
            f"{r['step']:4d} | {r['days']:7.2f} | {r['burnup_mwd_kghm']:8.3f} | "
            f"{r['keff']:6.4f} +/- {r['keff_err']:6.4f} | "
            f"{r['u235']:11.4e} | {r['pa233']:11.4e} | {r['u233']:11.4e} | "
            f"{r['xe135']:11.4e} | {r['u232_u233_ppm']:7.2f} ppm"
        )
    print("=" * 112 + "\n")

    if not save:
        return {"run_dir": resolved_dir}

    out_dir = Path(output_dir) if output_dir is not None else infer_session_dir(resolved_dir) / "reports"
    out_dir.mkdir(parents=True, exist_ok=True)

    csv_path = out_dir / f"{run_name}.csv"
    fieldnames = [
        "step",
        "days",
        "burnup_mwd_kghm",
        "keff",
        "keff_err",
        "u235",
        "pa233",
        "u233",
        "u232",
        "xe135",
        "u232_u233_ppm",
    ]
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    md_path = out_dir / f"{run_name}.md"
    md_lines = [
        f"# Simulation Report: `{run_name}` (`{session_ts}`)",
        "",
        f"- **Run Directory:** `{resolved_dir}`",
        f"- **Power Density:** `{power_density:.2f} W/gHM`",
        f"- **Units:** `{unit_label}`",
    ]
    if "particles" in meta and "batches" in meta:
        md_lines.append(
            f"- **Transport Settings:** `{meta['particles']}` particles × `{meta['batches']}` batches "
            f"(`{meta.get('inactive', 0)}` inactive)"
        )
    if "integrator" in meta:
        md_lines.append(f"- **Integrator:** `{meta['integrator']}`")
    if rows:
        bol, eoc = rows[0], rows[-1]
        delta_pcm = (eoc["keff"] - bol["keff"]) * 1.0e5
        md_lines.extend(
            [
                f"- **BOL $k_\\infty$:** `{bol['keff']:.4f} ± {bol['keff_err']:.4f}`",
                f"- **EOC $k_\\infty$ ({eoc['burnup_mwd_kghm']:.2f} MWd/kgHM):** "
                f"`{eoc['keff']:.4f} ± {eoc['keff_err']:.4f}` (Swing: `{delta_pcm:+.0f} pcm`)",
            ]
        )

    md_lines.extend(
        [
            "",
            "| Step | Days | Burnup (MWd/kgHM) | k-infinity | U-235 | Pa-233 | U-233 | U-232 | Xe-135 | U232/U233 (ppm) |",
            "| ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for r in rows:
        md_lines.append(
            f"| {r['step']} | {r['days']:.2f} | {r['burnup_mwd_kghm']:.3f} | "
            f"{r['keff']:.4f} ± {r['keff_err']:.4f} | {r['u235']:.4e} | {r['pa233']:.4e} | "
            f"{r['u233']:.4e} | {r['u232']:.4e} | {r['xe135']:.4e} | {r['u232_u233_ppm']:.2f} |"
        )
    md_lines.append("")
    md_path.write_text("\n".join(md_lines))

    print(f"[+] Saved CSV Report:      {csv_path}")
    print(f"[+] Saved Markdown Report: {md_path}")
    return {"csv": csv_path, "markdown": md_path, "run_dir": resolved_dir}


def plot_comparison(
    run_dirs: list[str | Path],
    output_dir: str | Path | None = None,
    tag: str | None = None,
    base_output_dir: str | Path = "outputs",
):
    """
    Generates comparison charts from one or more timestamped session runs.
    Defaults to saving in <session>/figures/ when all runs share a session, or
    outputs/comparisons/<YYYYMMDD_HHMMSS>/ when comparing across sessions.
    """
    plt.style.use(
        "seaborn-v0_8-whitegrid" if "seaborn-v0_8-whitegrid" in plt.style.available else "default"
    )

    loaded_runs = []
    session_dirs = set()
    for raw_path in run_dirs:
        try:
            resolved_dir = resolve_run_dir(raw_path, base_output_dir=base_output_dir)
            res = load_results(resolved_dir, base_output_dir=base_output_dir)
            meta = load_metadata(resolved_dir, base_output_dir=base_output_dir)
        except FileNotFoundError as exc:
            print(f"[!] Skipping {raw_path}: {exc}")
            continue

        session_dir = infer_session_dir(resolved_dir)
        session_dirs.add(session_dir)
        base_name, session_ts = _extract_run_identity(resolved_dir, meta)
        power_density = float(meta.get("power_density", 38.5))
        fuel_volume_cm3 = meta.get("fuel_volume_cm3")
        days_per_mwd = 1000.0 / power_density

        time, keff = res.get_keff()
        burnup = (np.asarray(time, dtype=np.float64) / 86400.0) / days_per_mwd
        k_vals = np.array([k[0] for k in keff])
        k_errs = np.array([k[1] for k in keff])
        fuel_mat_id = list(res[0].index_mat.keys())[0]

        loaded_runs.append(
            {
                "base_name": base_name,
                "session_ts": session_ts,
                "res": res,
                "mat_id": fuel_mat_id,
                "burnup": burnup,
                "k_vals": k_vals,
                "k_errs": k_errs,
                "vol": fuel_volume_cm3,
            }
        )

    if not loaded_runs:
        print("[!] No valid timestamped session runs loaded for plotting.")
        return []

    if output_dir is not None:
        out_dir = Path(output_dir)
    elif len(session_dirs) == 1:
        out_dir = next(iter(session_dirs)) / "figures"
    else:
        out_dir = Path(base_output_dir) / "comparisons" / datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir.mkdir(parents=True, exist_ok=True)

    name_counts: dict[str, int] = {}
    for run in loaded_runs:
        name_counts[run["base_name"]] = name_counts.get(run["base_name"], 0) + 1

    for run in loaded_runs:
        if name_counts[run["base_name"]] > 1:
            run["label"] = f"{run['base_name']} ({run['session_ts']})"
            run["file_label"] = f"{run['base_name']}_{run['session_ts']}"
        else:
            run["label"] = run["base_name"]
            run["file_label"] = run["base_name"]

    study_tag = tag or "_vs_".join(r["file_label"] for r in loaded_runs)
    saved_paths: list[Path] = []

    # --- 1. k_inf vs Burnup ---
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=300)
    for run in loaded_runs:
        ax.errorbar(
            run["burnup"],
            run["k_vals"],
            yerr=run["k_errs"],
            fmt="-o",
            label=run["label"],
            capsize=3,
            linewidth=2,
            markersize=5,
        )

    ax.axhline(1.0, color="red", linestyle="--", alpha=0.7, label="Criticality Threshold (k=1.0)")
    ax.set_title("Neutron Multiplication Factor ($k_\\infty$) vs Burnup", fontsize=14, pad=12)
    ax.set_xlabel("Burnup (MWd/kgHM)", fontsize=12)
    ax.set_ylabel("Infinite Multiplication Factor ($k_\\infty$)", fontsize=12)
    ax.legend(fontsize=10)
    plt.tight_layout()

    kinf_plot_path = out_dir / f"kinf_vs_burnup_{study_tag}.png"
    plt.savefig(kinf_plot_path)
    saved_paths.append(kinf_plot_path)
    print(f"[+] Saved Reactivity Comparison: {kinf_plot_path}")
    plt.close(fig)

    # --- 2. Xe-135 Poison Comparison (directly proves MSR online sparging) ---
    xe_runs = [r for r in loaded_runs if "Xe135" in r["res"][0].index_nuc]
    if len(xe_runs) >= 2:
        fig, ax = plt.subplots(figsize=(9, 5.2), dpi=300)
        y_label = "Total Atoms in Fuel Cell"
        for run in xe_runs:
            xe_vals, y_label = _atoms_to_display(
                _safe_get_atoms(run["res"], run["mat_id"], "Xe135", len(run["burnup"])),
                run["vol"],
            )
            ax.plot(run["burnup"], xe_vals, "-o", linewidth=2, markersize=4, label=run["label"])
        ax.set_title(
            r"$^{135}\text{Xe}$ Fission Product Poison Inventory vs Burnup", fontsize=13, pad=12
        )
        ax.set_xlabel("Burnup (MWd/kgHM)", fontsize=12)
        ax.set_ylabel(f"$^{{135}}\\text{{Xe}}$ {y_label}", fontsize=11)
        ax.legend(fontsize=10)
        ax.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()

        xe_plot_path = out_dir / f"xe135_comparison_{study_tag}.png"
        plt.savefig(xe_plot_path)
        saved_paths.append(xe_plot_path)
        print(f"[+] Saved Xe-135 Comparison: {xe_plot_path}")
        plt.close(fig)

    # --- 3. Breeding Kinetics per Thorium run ---
    for run in loaded_runs:
        res = run["res"]
        if "U233" not in res[0].index_nuc:
            continue
        burnup = run["burnup"]
        mat_id = run["mat_id"]
        vol = run["vol"]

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
        ax2.plot(
            burnup, u235, color="purple", linestyle="-.", linewidth=1.8, label=r"Driver $^{235}\text{U}$"
        )
        ax2.set_ylabel(rf"Driver $^{{235}}\text{{U}}$ {y_label}", fontsize=11, color="purple")
        ax2.tick_params(axis="y", labelcolor="purple")

        lines_1, labels_1 = ax1.get_legend_handles_labels()
        lines_2, labels_2 = ax2.get_legend_handles_labels()
        ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc="center right", fontsize=10)

        plt.title(f"Thorium Cycle Breeding Kinetics ({run['label']})", fontsize=13, pad=12)
        plt.tight_layout()

        breeding_plot_path = out_dir / f"breeding_kinetics_{run['file_label']}.png"
        plt.savefig(breeding_plot_path)
        saved_paths.append(breeding_plot_path)
        print(f"[+] Saved Breeding Kinetics Plot: {breeding_plot_path}")
        plt.close(fig)

    return saved_paths
