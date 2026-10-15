#!/usr/bin/env python3
"""
ThoriumSim - Main CLI Entrypoint
Unified interface for running benchmarks, reporting data, and plotting figures.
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
  # 1. Run simulation via YAML configuration:
  python main.py run --config configs/thorium_pin.yaml

  # 2. Print formatted isotopic & reactivity table:
  python main.py report --run outputs/runs/thorium_pin

  # 3. Generate publication comparison charts:
  python main.py plot --runs outputs/runs/thorium_pin outputs/runs/uo2_baseline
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

    # --- Command: report ---
    report_parser = subparsers.add_parser("report", help="Print formatted ASCII report")
    report_parser.add_argument(
        "--run",
        "-r",
        required=True,
        type=str,
        help="Path to output run directory (e.g., outputs/runs/thorium_pin)",
    )

    # --- Command: plot ---
    plot_parser = subparsers.add_parser("plot", help="Generate publication charts")
    plot_parser.add_argument(
        "--runs",
        nargs="+",
        required=True,
        help="One or more run directories to compare",
    )
    plot_parser.add_argument(
        "--out",
        default="outputs/figures",
        help="Directory to save figures (default: outputs/figures)",
    )
    plot_parser.add_argument(
        "--tag",
        default=None,
        help="Optional suffix tag for output figure filenames (prevents overwriting)",
    )

    args = parser.parse_args()

    if args.command == "run":
        cfg = SimulationConfig.from_yaml(args.config)
        if args.mode:
            cfg.mode = args.mode
        execute_simulation(cfg)

    elif args.command == "report":
        generate_report(args.run)

    elif args.command == "plot":
        plot_comparison(args.runs, output_dir=args.out, tag=args.tag)


if __name__ == "__main__":
    main()
