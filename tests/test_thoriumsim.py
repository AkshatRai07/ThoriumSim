"""Lightweight unit tests for ThoriumSim (do not require running OpenMC transport)."""

import csv
import json
import re
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.config import SimulationConfig
from src.postprocess import (
    _atoms_to_display,
    generate_report,
    load_metadata,
    plot_comparison,
    resolve_run_dir,
)


class _DummyStep:
    def __init__(self):
        self.index_mat = {"1": 0}
        self.index_nuc = {"U235": 0, "Pa233": 1, "U233": 2, "U232": 3, "Xe135": 4}


class _DummyResults:
    def __init__(self):
        self._step = _DummyStep()
        self._times = np.array([0.0, 86400.0 * 100.0])
        self._keff = np.array([[1.2500, 0.0020], [1.1400, 0.0025]])
        self._atoms = {
            "U235": np.array([2.0e20, 1.5e20]),
            "Pa233": np.array([0.0, 1.0e18]),
            "U233": np.array([0.0, 1.0e20]),
            "U232": np.array([0.0, 2.0e17]),
            "Xe135": np.array([0.0, 5.0e15]),
        }

    def __getitem__(self, idx):
        return self._step

    def get_keff(self):
        return self._times, self._keff

    def get_atoms(self, mat_id, nuc):
        return self._times, self._atoms[nuc]


def test_config_loads_all_yamls():
    configs_dir = Path(__file__).resolve().parent.parent / "configs"
    yamls = sorted(configs_dir.glob("*.yaml"))
    assert len(yamls) >= 4
    for y in yamls:
        cfg = SimulationConfig.from_yaml(y)
        assert cfg.name
        assert cfg.particles > 0
        assert cfg.batches > cfg.inactive
        assert re.match(r"^\d{8}_\d{6}$", cfg.timestamp)
        assert cfg.session_dir == Path("outputs") / cfg.timestamp
        assert cfg.run_dir == cfg.session_dir / "runs" / cfg.name

        shared = SimulationConfig.from_yaml(y, session_dir="outputs/20261231_191000")
        assert shared.session_dir == Path("outputs/20261231_191000")
        assert shared.run_dir == Path("outputs/20261231_191000/runs") / cfg.name
        assert shared.timestamp == "20261231_191000"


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
        base = Path(tmp)
        run_dir = base / "20261231_183000" / "runs" / "test_run"
        run_dir.mkdir(parents=True)
        expected = {
            "power_density": 42.0,
            "fuel_volume_cm3": 3.14,
            "name": "test_run",
            "timestamp": "20261231_183000",
        }
        (run_dir / "run_metadata.json").write_text(json.dumps(expected))
        loaded = load_metadata(run_dir)
        assert loaded["power_density"] == 42.0
        assert loaded["fuel_volume_cm3"] == 3.14
        # Case name lookup resolves to latest timestamped session
        assert load_metadata("test_run", base_output_dir=base)["timestamp"] == "20261231_183000"


def test_resolve_run_dir_session_layout_only():
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)

        # Flat non-session directory must be rejected
        flat = base / "thorium_pin"
        flat.mkdir()
        (flat / "depletion_results.h5").write_text("flat")
        try:
            resolve_run_dir(flat, base_output_dir=base)
            raise AssertionError("Expected FileNotFoundError for flat non-session dir")
        except FileNotFoundError:
            pass

        # Create two timestamped session runs
        r1 = base / "20261230_100000" / "runs" / "thorium_pin"
        r2 = base / "20261231_180000" / "runs" / "thorium_pin"
        r1.mkdir(parents=True)
        r2.mkdir(parents=True)
        (r1 / "depletion_results.h5").write_text("old")
        (r2 / "depletion_results.h5").write_text("new")

        # Case name resolves to latest session
        assert resolve_run_dir("thorium_pin", base_output_dir=base) == r2
        # Explicit older session run resolves directly
        assert resolve_run_dir(r1, base_output_dir=base) == r1
        # Direct .h5 inside session run resolves to its run dir
        assert resolve_run_dir(r1 / "depletion_results.h5", base_output_dir=base) == r1


def test_generate_report_saves_into_session_reports_folder():
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        session = base / "20261231_191000"
        run_dir = session / "runs" / "thorium_pin"
        run_dir.mkdir(parents=True)
        (run_dir / "depletion_results.h5").write_text("stub")
        (run_dir / "run_metadata.json").write_text(
            json.dumps(
                {
                    "name": "thorium_pin",
                    "timestamp": "20261231_191000",
                    "power_density": 40.0,
                    "fuel_volume_cm3": 1.0,
                    "particles": 10000,
                    "batches": 60,
                    "inactive": 20,
                    "integrator": "cecm",
                }
            )
        )

        with patch("src.postprocess.load_results", return_value=_DummyResults()):
            saved = generate_report("thorium_pin", save=True, base_output_dir=base)

        assert saved["csv"] == session / "reports" / "thorium_pin.csv"
        assert saved["markdown"] == session / "reports" / "thorium_pin.md"
        assert saved["csv"].exists()
        assert saved["markdown"].exists()

        with open(saved["csv"], newline="") as f:
            rows = list(csv.DictReader(f))
        assert len(rows) == 2
        assert abs(float(rows[1]["burnup_mwd_kghm"]) - 4.0) < 1e-6
        assert abs(float(rows[1]["u232_u233_ppm"]) - 2000.0) < 1e-6

        md_text = saved["markdown"].read_text()
        assert "thorium_pin" in md_text
        assert "20261231_191000" in md_text
        assert "-11000 pcm" in md_text


def test_plot_comparison_saves_into_session_figures_folder():
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        session = base / "20261231_191000"
        r1 = session / "runs" / "thorium_pin"
        r2 = session / "runs" / "uo2_baseline"
        for rd, name in [(r1, "thorium_pin"), (r2, "uo2_baseline")]:
            rd.mkdir(parents=True)
            (rd / "depletion_results.h5").write_text("stub")
            (rd / "run_metadata.json").write_text(
                json.dumps(
                    {
                        "name": name,
                        "timestamp": "20261231_191000",
                        "power_density": 38.5,
                        "fuel_volume_cm3": 1.0,
                    }
                )
            )

        with patch("src.postprocess.load_results", return_value=_DummyResults()):
            paths = plot_comparison([r1, r2], tag="phase1_solid", base_output_dir=base)

        assert len(paths) == 4  # kinf, xe135, and 2 breeding kinetics plots
        for p in paths:
            assert p.exists()
            assert p.parent == session / "figures"
        assert (session / "figures" / "kinf_vs_burnup_phase1_solid.png").exists()
        assert (session / "figures" / "xe135_comparison_phase1_solid.png").exists()
