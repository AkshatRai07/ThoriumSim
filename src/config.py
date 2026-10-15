"""
ThoriumSim - Configuration Loader & Validator
"""

import os
import re
from datetime import datetime
from pathlib import Path
import yaml
from dataclasses import dataclass

_TIMESTAMP_RE = re.compile(r"^\d{8}_\d{6}$")


@dataclass
class SimulationConfig:
    raw: dict
    name: str
    fuel_type: str
    mode: str
    particles: int
    batches: int
    inactive: int
    geometry: dict
    materials: dict
    depletion: dict
    session_dir: Path
    run_dir: Path
    timestamp: str

    @classmethod
    def from_yaml(
        cls,
        yaml_path: str | Path,
        session_dir: str | Path | None = None,
        base_output_dir: str | Path = "outputs",
        timestamp: str | None = None,
    ):
        path = Path(yaml_path)
        if not path.exists():
            raise FileNotFoundError(f"Configuration file not found: {path}")

        with open(path, "r") as f:
            data = yaml.safe_load(f)

        name = data.get("name", path.stem)

        if session_dir is not None:
            session_path = Path(session_dir)
            ts = timestamp or (
                session_path.name
                if _TIMESTAMP_RE.match(session_path.name)
                else datetime.now().strftime("%Y%m%d_%H%M%S")
            )
        else:
            ts = timestamp or datetime.now().strftime("%Y%m%d_%H%M%S")
            session_path = Path(base_output_dir) / ts

        run_dir = session_path / "runs" / name

        sim = data.get("simulation", {})
        return cls(
            raw=data,
            name=name,
            fuel_type=data.get("fuel_type", "thorium"),
            mode=sim.get("mode", "eigen"),
            particles=sim.get("particles", 3000),
            batches=sim.get("batches", 30),
            inactive=sim.get("inactive", 5),
            geometry=data.get("geometry", {}),
            materials=data.get("materials", {}),
            depletion=data.get("depletion", {}),
            session_dir=session_path,
            run_dir=run_dir,
            timestamp=ts,
        )


def setup_openmc_env():
    """Ensures OpenMC cross sections and depletion chains are located."""
    import openmc

    data_dir = Path.home() / ".openmc_data"
    default_xs = data_dir / "cross_sections.xml"
    default_chain = data_dir / "chains" / "chain_endfb71_pwr.xml"

    if not os.environ.get("OPENMC_CROSS_SECTIONS") and default_xs.exists():
        openmc.config["cross_sections"] = str(default_xs)

    conda_bin = Path.home() / ".conda" / "envs" / "openmc-env" / "bin"
    if conda_bin.exists() and str(conda_bin) not in os.environ.get("PATH", ""):
        os.environ["PATH"] = f"{conda_bin}:{os.environ.get('PATH', '')}"

    chain_path = os.environ.get("OPENMC_DEPLETION_CHAIN", str(default_chain))
    return chain_path
