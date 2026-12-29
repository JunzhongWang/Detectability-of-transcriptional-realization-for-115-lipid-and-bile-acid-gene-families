#!/usr/bin/env bash
# F1-C S6 · 5 例高深度样本 × 5 档降采样 -> D90(f)（定稿；CW-20261220-04）
# 依据：设计 §3.2；契约 §2 参数表（DOWNSAMPLE_LEVELS / D90_TARGET_FRAC / 校准集）。
# 接口缺口已闭环：契约 §17 补登记 rna_read_assignments.tsv（逐 read 家族归属），
#   由 S5 产出，故可按设计 §3.2(2)「复用已比对结果按概率抽样、不重跑全流程」实现。
#   实现层口径 A1/A2 见 CW-20261218-04 §3.3；不新增、不重设任何预注册数值。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"
OUT="$F1C_S2_OUT"
need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }

need "$OUT/qc_table.tsv"
need "$OUT/rna_family_matrix.tsv"
need "$HERE/s6_calibration_samples.tsv"   # CW-20261219-02 定案：5 例校准集，脚本绝不自行挑样本
need "$HERE/s6_d90.py"

# 定案清单校验：5 行、sample 唯一、qc_flag=PASS、run 与 QC 实测深度逐行一致
CALIB_FILE="$HERE/s6_calibration_samples.tsv"
calib_n=$(awk -F'\t' 'NR>1 && NF>=2 {n++} END{print n+0}' "$CALIB_FILE")
[ "$calib_n" -eq 5 ] || { echo "ABORT: calibration set must have 5 rows, got $calib_n" >&2; exit 1; }
awk -F'\t' 'NR>1 && NF>=2 {if ($8!="PASS") {print "ABORT: calibration sample not PASS: "$1 > "/dev/stderr"; bad=1}
  if ($4 != 2*$3) {print "ABORT: qc_raw/spots != 2 for "$1 > "/dev/stderr"; bad=1}
  if (seen[$1]++) {print "ABORT: duplicate sample "$1 > "/dev/stderr"; bad=1}} END{exit bad+0}' "$CALIB_FILE"
CALIB=$(awk -F'\t' 'NR>1 && NF>=2 {printf "%s%s", sep, $1; sep=","}' "$CALIB_FILE")
echo "CALIB_FIXED (CW-20261219-02): $CALIB"
echo "  rule=ENA_spots>=25M (#5/#6/#15) + effective_mRNA_reads desc complement to 5; qc_flag=PASS"
echo "  sensitivity_check_pending: rank5 Ahn.Mel43 vs rank6 Ahn.Mel01 differ by 29996 reads (0.083%)"

need "$OUT/rna_read_assignments.tsv"   # 契约 §17 已补登记（CW-20261218-04 §2.4）；产物由 S5 产出
need "$HERE/../s2/s2_seed.env"         # RANDOM_SEED 定案文件；绝不在此编造种子

# 只做只读重抽样，不重跑任何比对；校准集由定案清单给出，脚本绝不自行挑样本
nice -n "$NICE_LEVEL" python3 "$HERE/s6_d90.py" \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST" \
  --calibration-samples "$CALIB"

need "$OUT/d90_by_family.tsv"; need "$OUT/saturation_curve.tsv"
echo "S6 DONE -> $OUT/d90_by_family.tsv (calibration set fixed by CW-20261219-02; seed from s2_seed.env)"
