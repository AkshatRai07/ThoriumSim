"""Lightweight unit tests for ThoriumSim (do not require running OpenMC transport)."""

import json
import sys
import tempfile
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.config import SimulationConfig
from src.postprocess import _atoms_to_display, load_metadata


def test_config_loads_all_yamls():
    configs_dir = Path(__file__).resolve().parent.parent / "configs"
    yamls = sorted(configs_dir.glob("*.yaml"))
    assert len(yamls) >= 4
    for y in yamls:
        cfg = SimulationConfig.from_yaml(y)
        assert cfg.name
        assert cfg.particles > 0
        assert cfg.batches > cfg.inactive


def test_atoms_to_display_converts_to_number_density():
    atoms = np.array([1.0e24, 2.0e24])
    density, label = _atoms_to_display(atoms, fuel_volume_cm3=2.0)
    assert np.allclose(density, [0.5, 1.0])
    assert "b-cm" in label

    raw, raw_label = _atoms_to_display(atoms, fuel_volume_cm3=None)
    assert np.allclose(raw, atoms)
    assert "Total Atoms" in raw_label


def test_metadata_roundtrip():
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        expected = {"power_density": 42.0, "fuel_volume_cm3": 3.14, "name": "test_run"}
        (p / "run_metadata.json").write_text(json.dumps(expected))
        loaded = load_metadata(p)
        assert loaded["power_density"] == 42.0
        assert loaded["fuel_volume_cm3"] == 3.14
