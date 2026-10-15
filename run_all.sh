#!/usr/bin/env bash
# ThoriumSim - Full Benchmark Suite Runner
# Creates a single timestamped session folder outputs/<YYYYMMDD_HHMMSS>/ at
# startup and writes everything (runs, reports, figures, and log) into it.
#
# Usage:
#   conda activate openmc-env
#   ./run_all.sh
#
# Optional:
#   OMP_NUM_THREADS=16 ./run_all.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

RUN_TS="$(date +%Y%m%d_%H%M%S)"
SESSION_DIR="outputs/${RUN_TS}"
mkdir -p "${SESSION_DIR}/runs" "${SESSION_DIR}/reports" "${SESSION_DIR}/figures"
LOG_FILE="${SESSION_DIR}/run_all.log"

# Mirror all stdout/stderr to the session log file
exec > >(tee -a "$LOG_FILE") 2>&1

echo "========================================================================"
echo " ThoriumSim Full Suite Run  |  Started: $(date)"
echo " Session Directory: ${SESSION_DIR}"
echo " Log File:          ${LOG_FILE}"
echo "========================================================================"

# Verify OpenMC is available in the active Python environment
if ! python -c "import openmc; print(f'Using OpenMC {openmc.__version__}')" 2>/dev/null; then
  echo "[ERROR] 'openmc' is not importable in the current Python environment."
  echo "        Activate your conda environment first: conda activate openmc-env"
  exit 1
fi

echo ""
echo "[1/4] Running unit tests..."
python -m pytest tests/

echo ""
echo "[2/4] Running all 4 depletion simulations into ${SESSION_DIR}/runs/..."
CONFIGS=(
  "configs/thorium_pin.yaml"
  "configs/uo2_baseline.yaml"
  "configs/msr_thorium_sparged.yaml"
  "configs/msr_thorium_static.yaml"
)

for cfg in "${CONFIGS[@]}"; do
  echo ""
  echo ">>> Running ${cfg} (started $(date))..."
  python main.py run --config "$cfg" --out "$SESSION_DIR"
done

echo ""
echo "[3/4] Generating CSV & Markdown reports into ${SESSION_DIR}/reports/..."
CASES=(
  "thorium_pin"
  "uo2_baseline"
  "msr_thorium_sparged"
  "msr_thorium_static"
)

for case_name in "${CASES[@]}"; do
  python main.py report \
    --run "${SESSION_DIR}/runs/${case_name}" \
    --out "${SESSION_DIR}/reports"
done

echo ""
echo "[4/4] Generating comparison plots into ${SESSION_DIR}/figures/..."
python main.py plot \
  --runs "${SESSION_DIR}/runs/thorium_pin" "${SESSION_DIR}/runs/uo2_baseline" \
  --out "${SESSION_DIR}/figures" \
  --tag phase1_solid

python main.py plot \
  --runs "${SESSION_DIR}/runs/msr_thorium_sparged" "${SESSION_DIR}/runs/msr_thorium_static" \
  --out "${SESSION_DIR}/figures" \
  --tag phase2_msr

echo ""
echo "========================================================================"
echo " All benchmarks, reports, and figures completed at $(date)"
echo " Session Folder: ${SESSION_DIR}/"
echo "   ├── run_all.log"
echo "   ├── runs/      (HDF5 statepoints, depletion_results.h5, metadata)"
echo "   ├── reports/   (CSV & Markdown tables)"
echo "   └── figures/   (300 DPI PNG charts)"
echo "========================================================================"
