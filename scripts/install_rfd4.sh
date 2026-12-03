#!/bin/bash
#SBATCH --job-name=p5_rfd4_install
#SBATCH --partition=bigTiger
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/project/wliu9/8170-project5/logs/install_%j.out
#SBATCH --error=/project/wliu9/8170-project5/logs/install_%j.err
#
# Install RFD4-Proteina for project 5 step 2, via the documented pip route.
# Deliberately does NOT execute the upstream setup.sh (that would mean running a shell
# script downloaded from the internet). Every install command here is explicit.
# Weights are not pre-fetched either; inference passes hf_ckpt_path=nvidia/RFD4-Proteina.
# Env lives OUTSIDE the git repo: /project/wliu9/rfd4
set -o pipefail

TOOLROOT=/project/wliu9/rfd4
VENV=$TOOLROOT/venv
export HF_HOME=$TOOLROOT/hf_cache
export PIP_CACHE_DIR=$TOOLROOT/pip_cache

echo "=== node: $(hostname)  $(date) ==="
mkdir -p "$TOOLROOT" "$HF_HOME" "$PIP_CACHE_DIR" /project/wliu9/8170-project5/logs

echo "--- [1/5] GPU + driver ---"
nvidia-smi || { echo "FATAL: no nvidia-smi"; exit 1; }
DRV=$(nvidia-smi | sed -n 's/.*CUDA Version: *\([0-9]*\)\..*/\1/p' | head -1)
echo "driver max CUDA major: ${DRV:-unknown}"
if [ "${DRV:-0}" -ge 13 ]; then EXTRA=all-cuda13; IDX=cu132; else EXTRA=all-cuda12; IDX=cu126; fi
echo "chosen extra: rfd4-proteina[$EXTRA]  (torch index $IDX)"

echo "--- [2/5] egress check (stop before any partial install) ---"
curl -sS -m 20 -o /dev/null https://pypi.org/simple/ \
  && echo "pypi: OK" || { echo "FATAL: no egress to pypi from compute node"; exit 2; }
curl -sS -m 20 -o /dev/null https://huggingface.co \
  && echo "huggingface: OK" || echo "WARN: huggingface unreachable (weights will fail)"

echo "--- [3/5] python 3.12 venv (clean) ---"
/project/wliu9/miniconda3/bin/python3 --version
rm -rf "$VENV"
/project/wliu9/miniconda3/bin/python3 -m venv "$VENV" || exit 3
# shellcheck disable=SC1091
source "$VENV/bin/activate"
python --version
python -m pip install -q --upgrade pip wheel || exit 3

echo "--- [4/5] install rfd4-proteina ---"
# The driver here tops out at CUDA 12.6, and CUDA is only minor-version compatible: a cu13
# torch build will NOT run on a 12.x driver. PyPI's default torch 2.14.1 IS a cu13 build, and
# --extra-index-url does not outrank it, so a plain install silently yields a broken env
# (first attempt, job 315917, pulled nvidia-cudnn-cu13 + cuda-toolkit 13.2.2).
# Fix: make the PyTorch cu126 channel the PRIMARY index. torch 2.14.1+cu126 exists there, and
# the +cu126 local version sorts above the bare 2.14.1 on PyPI, so it wins the resolution.
echo "pinning torch first from $IDX"
python -m pip install "torch" --index-url "https://download.pytorch.org/whl/$IDX" || exit 4
python -c "import torch; print('pinned torch:', torch.__version__)" || exit 4

echo "installing rfd4-proteina[$EXTRA] on top (torch already satisfied)"
python -m pip install \
  --index-url "https://download.pytorch.org/whl/$IDX" \
  --extra-index-url "https://pypi.org/simple" \
  "rfd4-proteina[$EXTRA]"
RC=$?
echo "pip rc=$RC"
if [ $RC -ne 0 ]; then
  echo "FATAL: install failed; not falling back (a fallback here risks a cu13 torch)"
  exit 4
fi

echo "--- torch build sanity: must be a cu12 build, not cu13 ---"
python - <<'PY'
import torch, sys
v = torch.__version__
print("torch:", v, "| built for CUDA:", torch.version.cuda)
if torch.version.cuda and not torch.version.cuda.startswith("12"):
    print("FATAL: torch is built for CUDA", torch.version.cuda, "but the driver is 12.6")
    sys.exit(9)
PY
[ $? -ne 0 ] && { echo "aborting: wrong torch CUDA major"; exit 5; }

echo "--- [5/5] smoke test ---"
python - <<'PY'
import sys
print("python:", sys.version.split()[0])
try:
    import torch
    print("torch:", torch.__version__, "| cuda_avail:", torch.cuda.is_available(),
          "|", torch.cuda.get_device_name(0) if torch.cuda.is_available() else "no gpu")
except Exception as e:
    print("torch import FAILED:", e)
try:
    import rfd4_proteina as r
    print("rfd4_proteina:", getattr(r, "__version__", "?"))
except Exception as e:
    print("rfd4_proteina import note:", e)
PY
echo "--- CLI ---"
which rfd4-generate && rfd4-generate --help 2>&1 | head -60 || echo "rfd4-generate NOT on PATH"

echo "=== done $(date) ==="
echo "activate with: source $VENV/bin/activate"
