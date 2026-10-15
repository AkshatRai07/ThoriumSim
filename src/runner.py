"""
ThoriumSim - Simulation Execution Runner
Runs transport and depletion strictly inside isolated output folders.
Supports continuous online reprocessing (transfer rates) for Molten Salt Reactors
and saves run_metadata.json for reproducible post-processing.
"""

import json
import os
from pathlib import Path
import openmc
import openmc.deplete

from .materials import build_materials
from .geometry import build_geometry
from .config import SimulationConfig, setup_openmc_env


def create_settings(cfg: SimulationConfig) -> openmc.Settings:
    """Builds OpenMC settings and initial source."""
    settings = openmc.Settings()
    settings.batches = cfg.batches
    settings.inactive = cfg.inactive
    settings.particles = cfg.particles
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, 0.0))
    )
    settings.temperature = {"method": "interpolation"}
    return settings


def _write_metadata(cfg: SimulationConfig, fuel_volume_cm3: float, integrator_name: str):
    """Persists run configuration & geometry metadata alongside HDF5 outputs."""
    meta = {
        "name": cfg.name,
        "timestamp": cfg.timestamp,
        "fuel_type": cfg.fuel_type,
        "mode": cfg.mode,
        "particles": cfg.particles,
        "batches": cfg.batches,
        "inactive": cfg.inactive,
        "power_density": float(cfg.depletion.get("power_density", 38.5)),
        "target_burnup": float(cfg.depletion.get("target_burnup", 10.0)),
        "integrator": integrator_name,
        "fuel_volume_cm3": float(fuel_volume_cm3),
        "reprocessing": cfg.depletion.get("reprocessing", {"enabled": False}),
    }
    with open(Path(cfg.run_dir) / "run_metadata.json", "w") as f:
        json.dump(meta, f, indent=2)


def execute_simulation(cfg: SimulationConfig):
    """Executes either eigenvalue or depletion simulation inside cfg.run_dir."""
    chain_file = setup_openmc_env()
    run_dir = Path(cfg.run_dir).resolve()
    cfg.run_dir = run_dir
    run_dir.mkdir(parents=True, exist_ok=True)

    orig_cwd = os.getcwd()
    os.chdir(run_dir)

    try:
        materials, mat_map = build_materials(cfg.materials, fuel_type=cfg.fuel_type)
        fuel = mat_map["fuel"]
        geometry = build_geometry(cfg.geometry, mat_map, fuel_type=cfg.fuel_type)
        settings = create_settings(cfg)
        fuel_volume_cm3 = float(getattr(fuel, "volume", 0.0) or 0.0)

        model = openmc.Model(materials=materials, geometry=geometry, settings=settings)

        if cfg.mode == "eigen":
            _write_metadata(cfg, fuel_volume_cm3, integrator_name="none")
            print(f"\n[RUNNING] Eigenvalue Criticality Calculation for '{cfg.name}'...")
            sp_path = model.run(output=True)
            sp = openmc.StatePoint(sp_path)
            keff = sp.keff if hasattr(sp, "keff") else sp.k_combined
            print(f"\n[SUCCESS] Beginning-of-Life k-inf: {keff.nominal_value:.5f} +/- {keff.std_dev:.5f}")
            print(f"Results stored in: {cfg.run_dir}")
            return keff

        elif cfg.mode == "deplete":
            print(f"\n[RUNNING] Depletion / Burnup Calculation for '{cfg.name}'...")

            dep_cfg = cfg.depletion
            power_density = float(dep_cfg.get("power_density", 38.5))
            target_burnup = float(dep_cfg.get("target_burnup", 10.0))
            milestones = dep_cfg.get("burnup_milestones", [0.1, 0.5, 1.0, 2.5, 5.0, 10.0])
            integrator_name = str(dep_cfg.get("integrator", "cecm")).lower()

            selected = sorted(
                {float(m) for m in milestones if 0.0 < float(m) <= target_burnup}
            )
            if not selected or selected[-1] < target_burnup:
                selected.append(target_burnup)

            # 1 MWd/kgHM = 1000 W*d/gHM. Days = Burnup * (1000 / power_density)
            days_per_mwd = 1000.0 / power_density

            timesteps = []
            prev_b = 0.0
            for b in selected:
                delta_b = b - prev_b
                timesteps.append(delta_b * days_per_mwd)
                prev_b = b

            operator = openmc.deplete.CoupledOperator(model, chain_file)
            if integrator_name == "cecm":
                integrator = openmc.deplete.CECMIntegrator(
                    operator=operator,
                    timesteps=timesteps,
                    power_density=power_density,
                    timestep_units="d",
                )
            else:
                integrator_name = "predictor"
                integrator = openmc.deplete.PredictorIntegrator(
                    operator=operator,
                    timesteps=timesteps,
                    power_density=power_density,
                    timestep_units="d",
                )

            # Continuous Online Reprocessing (e.g., Noble Gas Bubbling for MSR)
            reprocessing = dep_cfg.get("reprocessing", {})
            if reprocessing.get("enabled", False):
                elements = reprocessing.get("elements", ["Xe", "Kr"])
                removal_rate = float(reprocessing.get("removal_rate", 1.0e-3))  # in 1/s
                if hasattr(integrator, "add_transfer_rate"):
                    integrator.add_transfer_rate(
                        material=fuel,
                        components=elements,
                        transfer_rate=removal_rate,
                        transfer_rate_units="1/s",
                    )
                    print(f"[REPROCESSING ACTIVE] Online sparging of {elements} at {removal_rate:.1e} s^-1")
                else:
                    raise RuntimeError(
                        f"Integrator '{integrator_name}' does not support add_transfer_rate. "
                        "Use integrator: 'predictor' for transfer-rate cases."
                    )
            else:
                print("[REPROCESSING INACTIVE] Static fuel burnup (poisons remain trapped)")

            _write_metadata(cfg, fuel_volume_cm3, integrator_name=integrator_name)
            print(
                f"Executing {len(timesteps)} depletion steps up to {target_burnup} MWd/kgHM "
                f"(integrator={integrator_name})..."
            )
            integrator.integrate()

            print("\n[SUCCESS] Depletion completed.")
            print(f"Results stored in: {cfg.run_dir / 'depletion_results.h5'}")

    finally:
        os.chdir(orig_cwd)
