#!/bin/bash
#SBATCH --job-name=p5_design
#SBATCH --partition=bigTiger
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/project/wliu9/8170-project5/logs/design_%j.out
#SBATCH --error=/project/wliu9/8170-project5/logs/design_%j.err
#
# Pipeline step 2: backbone+sequence generation for both settings, 5 candidates each.
#   dn01-dn05 from config/rfd4_de_novo.yaml
#   ms01-ms05 from config/rfd4_motif.yaml
# Outputs land in designs/{de_novo,motif}/inference_samples/*_generated.cif
#
# '~metrics' skips RFD4's own refolding metrics: they need a separate AF3/OpenFold3
# environment, and the plan evaluates with the AlphaFold Server instead (same procedure for
# both settings, which is the basis of the comparison).
set -o pipefail

PROJ=/project/wliu9/8170-project5
TOOLROOT=/project/wliu9/rfd4
export HF_HOME=$TOOLROOT/hf_cache

cd "$PROJ" || exit 1
# shellcheck disable=SC1091
source "$TOOLROOT/venv/bin/activate" || { echo "FATAL: venv missing, run install_rfd4.sh"; exit 1; }

echo "=== node: $(hostname)  $(date) ==="
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available())"

echo
echo "--- pre-flight: validate the specs before spending the GPU ---"
python scripts/preflight.py || { echo "FATAL: pre-flight failed, not running designs"; exit 2; }

COMMON="num_replicates=5 batch_size=1 hf_ckpt_path=nvidia/RFD4-Proteina"
# recycle_strategy: the docs' recommended preset for PPI
COMMON="$COMMON recycle_strategy=medium/front_loaded"

# Which settings to run; pass e.g. `sbatch scripts/run_design.sh motif` to redo just one.
SETTINGS="${*:-de_novo motif}"
echo "settings to run: $SETTINGS"

for SETTING in $SETTINGS; do
  echo
  echo "############ $SETTING ############  $(date)"
  OUT="$PROJ/designs/$SETTING"
  mkdir -p "$OUT"
  # shellcheck disable=SC2086
  rfd4-generate \
    inputs="$PROJ/config/rfd4_${SETTING}.yaml" \
    out_dir="$OUT" \
    $COMMON \
    '~metrics'
  echo "$SETTING rc=$?"
  echo "--- produced ---"
  # RFD4 nests one directory per design: inference_samples/<name>_<n>/<name>_<n>_generated.cif
  ls -1 "$OUT/inference_samples/" 2>/dev/null | head -20
  echo "count: $(ls -1 "$OUT"/inference_samples/*/*_generated.cif 2>/dev/null | wc -l)"
done

echo
echo "=== done $(date) ==="
echo "NEXT: check whether *_generated.cif carries real residue identities (not poly-GLY)."
echo "      If it does, ProteinMPNN is unnecessary and AF3 can take these sequences directly."
