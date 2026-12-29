#!/usr/bin/env bash
# F1-C S9 · 开源流程打包（版本、阈值、种子、manifest、脚本、图）（定稿；CW-20261220-04）
# 依据：设计 §5 S9 行 / §6 开源可复现流程；契约 §5 产物表 / §17 冻结列结构。
# 单一实现：统一委托 s9_pack.py（只读收集 + 复制不覆盖 + SHA256 + pack_manifest.json），
#   避免 bash/Python 两套打包逻辑漂移；前置缺失即 ABORT、不写半截包、不改任何上游产物。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"
OUT="$F1C_S2_OUT"
need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }

for f in s2_run_manifest.json s2_preflight_report.tsv qc_table.tsv \
         dna_family_matrix.tsv rna_family_matrix.tsv d90_by_family.tsv \
         assessability_matrix.tsv s3/s3_control_report.tsv; do need "$OUT/$f"; done
need "$F1C_BASE/s0/hmm_v0.1_manifest.json"
grep -q '"random_seed": *"UNSET' "$OUT/s2_run_manifest.json" && \
  { echo "ABORT: random_seed UNSET; reproduction pack cannot claim reproducibility without a registered seed" >&2; exit 1; }

need "$HERE/s9_pack.py"
# s9_pack.py 内部对 16 类产物、s0/hmm_v0.1_manifest.json、4 份口径文档、random_seed 逐项复核
nice -n "$NICE_LEVEL" python3 "$HERE/s9_pack.py" \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST"

need "$OUT/repro_pack/deliverables.sha256"; need "$OUT/repro_pack/pack_manifest.json"
echo "S9 PACK -> $OUT/repro_pack (read-only collection; upstream deliverables untouched)"
