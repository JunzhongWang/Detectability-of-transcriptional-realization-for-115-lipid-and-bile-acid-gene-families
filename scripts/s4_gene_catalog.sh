#!/usr/bin/env bash
# F1-C S4 · 链 W：配对 WGS -> 样本特异基因目录 -> 115 HMM 注释
# 依据：设计 §2.3 路线 A / §5 S4 行；契约 §5 产物 dna_family_matrix.tsv；CW-20261219-05 / 06。
# 状态：CW-20261219-06 放行后上传云端并执行；megahit 1.2.9-5 / prodigal 1:2.6.3-6 已装并登记版本与 SHA。
# 路线纪律：不走 DIAMOND blastx 直接读 WGS reads（会改科学口径，禁止）；缺口未解时本脚本硬前置 ABORT。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"

OUT="$F1C_S2_OUT"
need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }
needtool(){ command -v "$1" >/dev/null 2>&1 || { echo "ABORT: tool missing: $1" >&2; exit 1; }; }

# ---- 硬前置闸门（缺任一即 ABORT，绝不静默降级）----
need "$FASTQ_MANIFEST"; need "$HMM88_DIR"; need "$HMM27_DIR"; need "$HMM_MANIFEST"
for t in megahit prodigal hmmsearch python3; do needtool "$t"; done
n88=$(find "$HMM88_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' | wc -l)
n27=$(find "$HMM27_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' | wc -l)
[ "$n88" -eq "$HMM_EXPECTED_88" ] && [ "$n27" -eq "$HMM_EXPECTED_27" ] || \
  { echo "ABORT: HMM count 88=$n88 (want $HMM_EXPECTED_88), 27=$n27 (want $HMM_EXPECTED_27)" >&2; exit 1; }
wgs=$(find "$WGS_DIR" -maxdepth 1 -type f -name '*.fastq.gz' | wc -l)
[ "$wgs" -eq 34 ] || { echo "ABORT: WGS fastq.gz = $wgs (want 34)" >&2; exit 1; }

# ---- 逐样本：组装 -> 基因预测 -> 115 HMM 注释；nice -n 15、.done 断点续跑 ----
# 阈值全部取自 s2_params.env：88 用 $HMM88_MODE，27 用 $HMM27_EVALUE，BaiE 用 $BAIE_SCORE_MIN；
# 不在此处硬编码任何预注册数值；GA/TC 缺失档用 E 阈值为 s0 manifest 既定口径。
# 并发口径（CW-20261219-05 §2.1 P1）：megahit 默认 -m 0.9 占 61 GiB 无 swap 机器的 ~90% 内存，
#   探针实测 Memory used ≈ 55.3 GiB；两个并发实例必然争抢。故组装阶段取 -P 1（纯调度，
#   不改任何预注册数值：$MAX_PARALLEL=2 是 CPU 纪律上限，不是必须取满）。
CATALOG="$OUT/catalog"; mkdir -p "$CATALOG"
WGS_RUNS=$(awk -F'\t' 'NR>1 && $2=="WGS" {print $3}' "$FASTQ_MANIFEST" | sort -u)
need "$HERE/s4_one.sh"; need "$HERE/s4_aggregate.py"
printf '%s\n' "$WGS_RUNS" | nice -n "$NICE_LEVEL" xargs -P 1 -n 1 \
  nice -n "$NICE_LEVEL" bash "$HERE/s4_one.sh"

# 逐样本片段齐套后才单次汇总，避免并发写同一产物（CW-20261219-05 §5 接口补登记）
nice -n "$NICE_LEVEL" python3 "$HERE/s4_aggregate.py" --aggregate \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST"

need "$OUT/dna_family_matrix.tsv"; need "$CATALOG/family_gene_map.tsv"; need "$OUT/s4_params.tsv"
echo "S4 DONE -> $OUT/dna_family_matrix.tsv (k_list per-sample in s4_params.tsv)"
