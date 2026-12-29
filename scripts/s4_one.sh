#!/usr/bin/env bash
# F1-C S4 · 逐样本：配对 WGS -> megahit -> prodigal -p meta -> 115 HMM 双阈值注释
# 依据：CW-20261219-05《S4 探针 GO 判定与参数定案》§2/§3/§5；探针 GO（2026-12-19T06:01:52Z）。
# 纪律：nice -n 15；显式单线程；-P 1 由 s4_gene_catalog.sh 保证（megahit -m 0.9 / 61 GiB 无 swap）；
#       不覆盖运行中脚本；.done 断点续跑；逐样本清理 megahit/tmp 与 intermediate_contigs。
# 边界：本脚本只写 $OUT/catalog/<RUN>/ 下的片段，绝不并发写任何汇总产物（由 s4_aggregate.py --aggregate 负责）。
#       CW-20261219-06 放行后上传云端、执行 S4 本体（-P 1 / nice -n 15 / .done 断点续跑）。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"

RUN="${1:?usage: s4_one.sh <WGS_RUN>}"
OUT="$F1C_S2_OUT"
CATALOG="$OUT/catalog"
W="$CATALOG/$RUN"
R1="$WGS_DIR/${RUN}_1.fastq.gz"
R2="$WGS_DIR/${RUN}_2.fastq.gz"

abort(){ echo "ABORT[$RUN]: $*" >&2; exit 1; }
need(){ [ -e "$1" ] || abort "prerequisite missing: $1"; }
needtool(){ command -v "$1" >/dev/null 2>&1 || abort "tool missing: $1"; }

# ---- 硬前置闸门（缺任一即 ABORT，绝不静默降级）----
need "$FASTQ_MANIFEST"; need "$HMM_MANIFEST"; need "$HMM88_DIR"; need "$HMM27_DIR"
need "$OUT/qc_table.tsv"; need "$HERE/s4_aggregate.py"
for t in megahit prodigal hmmsearch hmmstat python3; do needtool "$t"; done
for f in "$R1" "$R2"; do [ -s "$f" ] || abort "missing input FASTQ: $f"; done
n88=$(find "$HMM88_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' | wc -l)
n27=$(find "$HMM27_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' | wc -l)
[ "$n88" -eq "$HMM_EXPECTED_88" ] && [ "$n27" -eq "$HMM_EXPECTED_27" ] || \
  abort "HMM count 88=$n88 (want $HMM_EXPECTED_88), 27=$n27 (want $HMM_EXPECTED_27)"
# WGS run 必须来自 manifest 的 WGS 行（唯一映射来源，不新增映射文件）
awk -F'\t' -v r="$RUN" 'NR>1 && $2=="WGS" && $3==r {found=1} END{exit !found}' \
  "$FASTQ_MANIFEST" || abort "run not a WGS row in manifest: $RUN"
# 负载闸门：不喧宾夺主（用户 CPU 铁律；-P 1 下只占 1 核）
load1=$(awk '{print $1}' /proc/loadavg)
awk -v l="$load1" 'BEGIN{exit !(l<=6)}' || abort "load1=$load1 > 6; S4 queued"
# 实现层安全下限（非预注册数值）：CW-20261219-06 §9 纠正。原写死 100G 是按启动时
# 可用 102G 设的静态值，未计 17 样本累积常驻；探针清理后实测常驻 221M，最深样本
# (23.58 GiB ≈ 6.9x) 运行时 tmp+intermediate_contigs 峰值约 12–15G，故取 40G
# 仍留 >2x 峰值余量；若低于此值 ABORT，不冒险让 megahit 在写盘中途耗尽磁盘。
avail_g=$(df -BG --output=avail /data | awk 'NR==2{gsub("G","",$1); print $1}')
[ "$avail_g" -ge 40 ] || abort "available ${avail_g}G < 40G (implementation safety floor)"

mkdir -p "$W"
# ---- 断点续跑：片段齐套即跳过，不重复算 ----
if [ -f "$W/.done" ]; then
  for f in proteins.faa genes.fna hmm88.tbl hmm27.tbl family_gene_map.tsv dna_matrix_row.tsv s4_params_row.tsv; do
    [ -e "$W/$f" ] || abort ".done exists but fragment missing: $f (no silent recompute)"
  done
  echo "SKIP[$RUN]: .done present and 7 fragments complete"
  exit 0
fi
# 不允许在已有报告/产物的目录上静默覆盖
[ -f "$W/dna_matrix_row.tsv" ] && abort "partial run detected (dna_matrix_row.tsv exists without .done); inspect manually"

pair_bytes=$(( $(stat -c %s "$R1") + $(stat -c %s "$R2") ))
t0=$(date +%s)
echo "[$(date -u +%FT%TZ)] S4 ONE START run=$RUN pair_bytes=$pair_bytes load1=$load1 avail=${avail_g}G"

# ---- 1) 组装：沿用 megahit v1.2.9 默认（auto_k=true / -m 0.9），不显式指定 --k-list ----
#      k-list 随样本输入变化；逐样本实测由 s4_aggregate.py --one 从 options.json + log 抽出登记
nice -n "$NICE_LEVEL" megahit -t 1 -1 "$R1" -2 "$R2" -o "$W/megahit" \
  > "$W/megahit.stdout" 2> "$W/megahit.log"
CONTIGS="$W/megahit/final.contigs.fa"
[ -s "$CONTIGS" ] || abort "megahit produced no contigs"

# ---- 2) 基因预测：-a 供 hmmsearch；-d 供 S5 bowtie2-build（CW-20261219-05 §3.2 必需补登记）----
nice -n "$NICE_LEVEL" prodigal -p meta -i "$CONTIGS" \
  -a "$W/proteins.faa" -d "$W/genes.fna" -o /dev/null \
  > "$W/prodigal.stdout" 2> "$W/prodigal.log"
[ -s "$W/proteins.faa" ] || abort "prodigal produced no proteins"
[ -s "$W/genes.fna" ]    || abort "prodigal produced no nucleotide genes (required by S5)"

# ---- 3) 115 HMM 双阈值：分组拼接、排除 ._* AppleDouble、--cpu 1 ----
find "$HMM88_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' -print0 | \
  nice -n "$NICE_LEVEL" xargs -0 cat > "$W/probe88.hmm"
find "$HMM27_DIR" -maxdepth 1 -type f -name '*.hmm' ! -name '._*' -print0 | \
  nice -n "$NICE_LEVEL" xargs -0 cat > "$W/probe27.hmm"
[ -s "$W/probe88.hmm" ] && [ -s "$W/probe27.hmm" ] || abort "cannot assemble 88/27 HMM set"
# 88：全部 88/88 有 GA/TC/NC -> --cut_ga（与 -E 互斥，故必须分组）
nice -n "$NICE_LEVEL" hmmsearch --cpu 1 "$HMM88_MODE" \
  --tblout "$W/hmm88.tbl" "$W/probe88.hmm" "$W/proteins.faa" \
  > "$W/hmm88.stdout" 2> "$W/hmm88.log"
# 27：0/27 有 GA -> -E 1e-3；BaiE score>=50 由 s4_aggregate.py --one 追加落实
nice -n "$NICE_LEVEL" hmmsearch --cpu 1 -E "$HMM27_EVALUE" \
  --tblout "$W/hmm27.tbl" "$W/probe27.hmm" "$W/proteins.faa" \
  > "$W/hmm27.stdout" 2> "$W/hmm27.log"

# ---- 4) 片段产物：唯一化断言、双阈值口径断言、DNA_abundance 与 s4_params_row ----
nice -n "$NICE_LEVEL" python3 "$HERE/s4_aggregate.py" --one "$RUN" \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST" \
  --pair-bytes "$pair_bytes" --elapsed "$(( $(date +%s) - t0 ))"
for f in family_gene_map.tsv dna_matrix_row.tsv s4_params_row.tsv; do
  [ -s "$W/$f" ] || abort "fragment not produced: $f"
done

# ---- 5) 清理中间文件（保留 final.contigs.fa / options.json / log / proteins.faa / genes.fna / tbl）----
rm -rf "$W/megahit/tmp" "$W/megahit/intermediate_contigs"
rm -f "$W/probe88.hmm" "$W/probe27.hmm" "$W/hmm88.stdout" "$W/hmm27.stdout"
touch "$W/.done"
echo "[$(date -u +%FT%TZ)] S4 ONE DONE run=$RUN elapsed=$(( $(date +%s) - t0 ))s"
