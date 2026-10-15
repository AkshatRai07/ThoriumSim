#!/usr/bin/env python3
"""
ThoriumSim - Main CLI Entrypoint
Unified interface for running benchmarks, reporting data, and plotting figures.
All outputs are organized into timestamped session folders: outputs/<YYYYMMDD_HHMMSS>/.
"""

import argparse
import sys
from pathlib import Path

# Add ThoriumSim package to path
sys.path.insert(0, str(Path(__file__).parent))

from src.config import SimulationConfig
from src.runner import execute_simulation
from src.postprocess import generate_report, plot_comparison


def main():
    parser = argparse.ArgumentParser(
        description="ThoriumSim - Reactor Physics & Depletion Benchmark Suite",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # 1. Run simulation (creates outputs/<YYYYMMDD_HHMMSS>/runs/<case>/):
  python main.py run --config configs/thorium_pin.yaml

  # 2. Run multiple configs into the same session folder:
  python main.py run --config configs/thorium_pin.yaml --out outputs/20261231_191000

  # 3. Print & save CSV/Markdown report into <session>/reports/:
  python main.py report --run outputs/20261231_191000/runs/thorium_pin
  python main.py report --run thorium_pin

  # 4. Generate comparison charts into <session>/figures/:
  python main.py plot --runs outputs/20261231_191000/runs/thorium_pin outputs/20261231_191000/runs/uo2_baseline --tag phase1_solid
        """,
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    # --- Command: run ---
    run_parser = subparsers.add_parser("run", help="Run simulation from YAML config")
    run_parser.add_argument(
        "--config",
        "-c",
        required=True,
        type=str,
        help="Path to YAML configuration file (e.g., configs/thorium_pin.yaml)",
    )
    run_parser.add_argument(
        "--mode",
        choices=["eigen", "deplete"],
        default=None,
        help="Override simulation mode ('eigen' or 'deplete')",
    )
    run_parser.add_argument(
        "--out",
        default=None,
        type=str,
        help="Session output directory (default: auto-creates outputs/<YYYYMMDD_HHMMSS>)",
    )

    # --- Command: report ---
    report_parser = subparsers.add_parser(
        "report", help="Print formatted report and save CSV/Markdown files into the session folder"
    )
    report_parser.add_argument(
        "--run",
        "-r",
        required=True,
        type=str,
        help="Session run directory (outputs/<TS>/runs/<case>) or case name (uses latest session)",
    )
    report_parser.add_argument(
        "--out",
        default=None,
        help="Directory to save CSV and Markdown reports (default: <session>/reports)",
    )
    report_parser.add_argument(
        "--no-save",
        action="store_true",
        help="Print report to terminal only without saving files",
    )

    # --- Command: plot ---
    plot_parser = subparsers.add_parser("plot", help="Generate publication charts")
    plot_parser.add_argument(
        "--runs",
        nargs="+",
        required=True,
        help="One or more session run directories (outputs/<TS>/runs/<case>) or case names",
    )
    plot_parser.add_argument(
        "--out",
        default=None,
        help="Directory to save figures (default: <session>/figures)",
    )
    plot_parser.add_argument(
        "--tag",
        default=None,
        help="Optional suffix tag for output figure filenames",
    )

    args = parser.parse_args()

    if args.command == "run":
        cfg = SimulationConfig.from_yaml(args.config, session_dir=args.out)
        if args.mode:
            cfg.mode = args.mode
        execute_simulation(cfg)

    elif args.command == "report":
        generate_report(args.run, output_dir=args.out, save=not args.no_save)

    elif args.command == "plot":
        plot_comparison(args.runs, output_dir=args.out, tag=args.tag)


if __name__ == "__main__":
    main()
