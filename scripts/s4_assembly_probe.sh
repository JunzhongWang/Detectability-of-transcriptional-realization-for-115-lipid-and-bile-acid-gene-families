#!/usr/bin/env bash
# F1-C S4 · 单样本组装探针（本地草稿；**不上传、不执行**，2026-12-18）
# 依据：F1_S2S3定案提案与S4工具缺口报备_20261218.md §12；CW-20261218-04 §2.1。
# 目的：产出 N50 / 预测基因数 / 115 HMM 命中数，为 S4 的 go/no-go 与 §3.4 第 7 维
#       「WGS 组装深度 / N50」提供实测来源；**探针结果不构成 S4 参数定案**。
# 纪律：nice -n 15、显式单线程、精确 tmux 会话匹配、不覆盖运行中脚本、不动 S2 work。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"

RUN="SRR9033724"                       # 中位深度 3.17 GiB pair（§12 定案）；不改
OUT="/data/f1c/s4_probe"
REPORT="$OUT/assembly_probe_report.tsv"
WORK="$OUT/$RUN"
R1="$WGS_DIR/${RUN}_1.fastq.gz"
R2="$WGS_DIR/${RUN}_2.fastq.gz"

abort(){ echo "ABORT: $*" >&2; exit 1; }

# ---- 触发条件（§12）：S2 退出 + load1 ≤ 2 + 可用盘 ≥ 100 G ----
# 精确匹配，避免前缀自命中（CW-06 / s1_gapfix_v2 教训）
if tmux has-session -t "=f1c_s2_rnaqc" 2>/dev/null; then
  abort "f1c_s2_rnaqc still running; assembly probe is queued (§12)"
fi
for t in diamond bowtie2-align-s fastp; do
  pgrep -x "$t" >/dev/null 2>&1 && abort "heavy process still running: $t"
done
load1=$(awk '{print $1}' /proc/loadavg)
awk -v l="$load1" 'BEGIN{exit !(l<=2)}' || abort "load1=$load1 > 2 (§12 threshold)"
avail_g=$(df -BG --output=avail /data | awk 'NR==2{gsub("G","",$1); print $1}')
[ "$avail_g" -ge 100 ] || abort "available ${avail_g}G < 100G (§12 threshold)"

[ -f "$REPORT" ] && abort "probe report already exists (no silent overwrite): $REPORT"
for f in "$R1" "$R2"; do [ -s "$f" ] || abort "missing input FASTQ: $f"; done
for t in megahit prodigal hmmsearch python3; do
  command -v "$t" >/dev/null 2>&1 || abort "tool missing: $t"
done
mkdir -p "$WORK"

pair_bytes=$(( $(stat -c %s "$R1") + $(stat -c %s "$R2") ))
t0=$(date +%s)
echo "[$(date -u +%FT%TZ)] PROBE START run=$RUN pair_bytes=$pair_bytes load1=$load1 avail=${avail_g}G"

# 探针阶段采用工具默认 k-list 并登记来源；**S4 正式 k-list / prodigal 参数仍待定案**
nice -n "$NICE_LEVEL" megahit -t 1 -1 "$R1" -2 "$R2" -o "$WORK/megahit" \
  > "$WORK/megahit.stdout" 2> "$WORK/megahit.log"
CONTIGS="$WORK/megahit/final.contigs.fa"
[ -s "$CONTIGS" ] || abort "megahit produced no contigs"

# -p meta 为宏基因组片段模式（探针阶段方法选择，不构成 S4 参数定案）
nice -n "$NICE_LEVEL" prodigal -p meta -i "$CONTIGS" -a "$WORK/proteins.faa" \
  -o /dev/null > "$WORK/prodigal.stdout" 2> "$WORK/prodigal.log"
[ -s "$WORK/proteins.faa" ] || abort "prodigal produced no proteins"
genes=$(grep -c '^>' "$WORK/proteins.faa")

# 115 HMM 探索性命中计数：统一宽松 E≤1e-3，**不是 S4 正式双阈值口径**
# 排除 ._* AppleDouble 文件（preflight 已实证 118 个），否则会污染 HMM 集
find "$HMM88_DIR" "$HMM27_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' -print0 | \
  nice -n "$NICE_LEVEL" xargs -0 cat > "$WORK/probe115.hmm"
[ -s "$WORK/probe115.hmm" ] || abort "cannot assemble 115 HMM probe set"
nice -n "$NICE_LEVEL" hmmsearch --cpu 1 -E "$HMM27_EVALUE" \
  --tblout "$WORK/hmm115.tbl" "$WORK/probe115.hmm" "$WORK/proteins.faa" \
  > "$WORK/hmmsearch.stdout" 2> "$WORK/hmmsearch.log"
hits=$(grep -vc '^#' "$WORK/hmm115.tbl" || true)

# N50（contig 长度降序累加过半）
n50=$(python3 - "$CONTIGS" <<'PY'
import sys
L=[]
seq=''
for line in open(sys.argv[1]):
    if line.startswith('>'):
        if seq: L.append(len(seq))
        seq=''
    else:
        seq+=line.strip()
if seq: L.append(len(seq))
L.sort(reverse=True)
tot=sum(L); acc=0
for x in L:
    acc+=x
    if acc>=tot/2: print(x); break
else: print('NA')
PY
)
elapsed=$(( $(date +%s) - t0 ))
printf 'run\tpair_bytes\tk_list_source\tcontigs\tN50\tpredicted_genes\thmm115_hits\telapsed_s\tverdict\n' > "$REPORT"
printf '%s\t%d\t%s\t%d\t%s\t%d\t%d\t%d\t%s\n' \
  "$RUN" "$pair_bytes" "megahit default (probe only; S4 k-list NOT frozen)" \
  "$(grep -c '^>' "$CONTIGS")" "$n50" "$genes" "$hits" "$elapsed" \
  "PROBE_ONLY_NOT_S4_PARAMS" >> "$REPORT"

echo "[$(date -u +%FT%TZ)] PROBE DONE contigs=$(grep -c '^>' "$CONTIGS") N50=$n50 genes=$genes hmm115_hits=$hits elapsed=${elapsed}s"
echo "REPORT -> $REPORT"
echo "NOTE: feed N50 / predicted_genes / hmm115_hits into design §3.4 dimension 7 and the failure list; "
echo "      S4 k-list and prodigal parameters still require a separate go/no-go decision."
