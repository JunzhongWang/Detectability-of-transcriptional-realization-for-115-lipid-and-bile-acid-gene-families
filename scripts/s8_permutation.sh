#!/usr/bin/env bash
# F1-C S8 · 20 次按 RNA reads 数分层标签置换 -> CR 零分布（定稿；CW-20261220-04）
# 依据：设计 §4.4 / 契约 §2（N_PERMUTATIONS=20，按 RNA reads 数分层）。
# 硬前置：random_seed 必须在 s2_run_manifest.json 中定案（当前 UNSET）；不得由脚本编造种子。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"
OUT="$F1C_S2_OUT"
need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }

need "$OUT/s2_run_manifest.json"
need "$OUT/assessability_matrix.tsv"
need "$OUT/qc_table.tsv"
need "$HERE/s8_permutation.py"
grep -q '"random_seed": *"UNSET' "$OUT/s2_run_manifest.json" && \
  { echo "ABORT: random_seed UNSET (G0-3 design decision pending); 20x permutation must not run without a registered seed" >&2; exit 1; }

# 种子非 UNSET 的复核在 s8_permutation.py 内重复一次（不依赖调用方）；实现层口径 A3
nice -n "$NICE_LEVEL" python3 "$HERE/s8_permutation.py" \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST"

need "$OUT/permutation_null.tsv"; need "$OUT/permutation_summary.tsv"
echo "S8 DONE -> $OUT/permutation_null.tsv (n_permutations=$N_PERMUTATIONS; descriptive null only, no p-value)"
