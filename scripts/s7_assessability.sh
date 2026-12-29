#!/usr/bin/env bash
# F1-C S7 · 三层判定 + ADR/CR/AGR + 分层报告（定稿；CW-20261220-04）
# 依据：设计 §3.1 三层状态矩阵 / §3.2(4) candidate_silenced 条件 / §3.3 四估计量 / §3.4 混杂分层。
# 工具齐备（python3 + pandas）；所有判据取 s2_params.env，禁止硬编码；输入列结构做显式断言。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"
OUT="$F1C_S2_OUT"
need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }

need "$OUT/qc_table.tsv"
need "$OUT/dna_family_matrix.tsv"
need "$OUT/rna_family_matrix.tsv"
need "$OUT/d90_by_family.tsv"
need "$OUT/s3/s3_control_report.tsv"       # 阳性对照闸门：S3 未过不得进入生物学解读
need "$HERE/s7_assess.py"
command -v python3 >/dev/null 2>&1 || { echo "ABORT: python3 missing" >&2; exit 1; }

# 判定规则（设计 §3.1/§3.2(4)，写在注释里供 s7_assess.py 对齐，不在此处另设数值）：
#   DNA+ RNA+ -> consistent；DNA+ RNA- -> below_LOD 默认，仅当 effective_mRNA_reads >= D90(f)
#     且 QC 通过且阳性对照正常才升级 candidate_silenced；DNA- RNA+ -> annotation_gap；DNA- RNA- -> uninformative
#   ADR = 可判定单元 / 全部 D+ 单元（主终点）；CR 只在可判定单元内报；AGR 按家族来源 88/27 分层
# S3_gate PASS 的硬校验在 s7_assess.py 中先于任何产物写出（设计 §5 S3 行），此处不重复设闸
nice -n "$NICE_LEVEL" python3 "$HERE/s7_assess.py" \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST"

for f in assessability_matrix.tsv estimators.tsv stratified_report.tsv failure_list.tsv; do
  need "$OUT/$f"
done
echo "S7 DONE -> $OUT/assessability_matrix.tsv (ADR/CR/AGR descriptive only; no p-value, no PFS)"
