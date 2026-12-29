#!/usr/bin/env bash
# F1-C S4 · U1.4 止损后恢复（CW-20261220-01 P1 / CW-20261220-03 执行回执）
# 用途：对「组装/预测/注释产物齐套但 --one 曾 ABORT、故无 .done」的样本，
#       只补跑 s4_aggregate.py --one（分钟级，绝不重算 megahit/prodigal/hmmsearch），
#       再按 s4_one.sh 第 5 步同一规则清理与 touch .done；并把半成品目录隔离保留。
# 纪律：不覆盖 s4_one.sh / s4_gene_catalog.sh；nice -n 15；不删任何产物（半成品用 mv 隔离）；
#       .done 断点续跑；逐文件 SHA / 静态校验由上传侧完成；失败即 ABORT，不写半截 .done。
# 运行前提：f1c_s4_catalog 已停、无残留计算进程、watcher 可保留。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"

OUT="$F1C_S2_OUT"
CATALOG="$OUT/catalog"
NICE="$NICE_LEVEL"
abort(){ echo "ABORT[s4_resume]: $*" >&2; exit 1; }
need(){ [ -e "$1" ] || abort "prerequisite missing: $1"; }

need "$FASTQ_MANIFEST"; need "$HMM_MANIFEST"; need "$OUT/qc_table.tsv"
need "$HERE/s4_aggregate.py"; need "$HERE/f1c_common.py"
command -v python3 >/dev/null 2>&1 || abort "tool missing: python3"

# ---- 硬闸门：确认为停机状态，绝不与仍在运行的链并发 ----
if tmux has-session -t "=f1c_s4_catalog" 2>/dev/null; then abort "f1c_s4_catalog still running"; fi
for t in megahit megahit_core prodigal hmmsearch s4_one.sh; do
  if pgrep -x "$t" >/dev/null 2>&1; then abort "residual compute process: $t"; fi
done
load1=$(awk '{print $1}' /proc/loadavg)
awk -v l="$load1" 'BEGIN{exit !(l<=6)}' || abort "load1=$load1 > 6"
avail_g=$(df -BG --output=avail /data | awk 'NR==2{gsub("G","",$1); print $1}')
[ "$avail_g" -ge 40 ] || abort "available ${avail_g}G < 40G"

# ---- 1) 隔离第 3 例 megahit 半成品（mv 保留，不删除、不静默覆盖）----
PARTIAL="SRR9033719"
QUAR="$CATALOG/${PARTIAL}.u14_partial_20261220"
if [ -d "$CATALOG/$PARTIAL" ] && [ ! -e "$QUAR" ]; then
  if [ -e "$CATALOG/$PARTIAL/megahit/final.contigs.fa" ]; then
    abort "$PARTIAL has final.contigs.fa; not a partial product, inspect manually"
  fi
  mv "$CATALOG/$PARTIAL" "$QUAR"
  echo "[$(date -u +%FT%TZ)] RESUME QUARANTINE $PARTIAL -> $(basename "$QUAR") (preserved, not deleted)"
elif [ -e "$QUAR" ]; then
  echo "[$(date -u +%FT%TZ)] RESUME QUARANTINE already present: $(basename "$QUAR")"
fi

# ---- 2) 齐套样本只补跑 --one ----
for RUN in "$@"; do
  W="$CATALOG/$RUN"
  [ -d "$W" ] || abort "missing catalog dir: $W"
  if [ -f "$W/.done" ]; then echo "SKIP[$RUN]: .done already present"; continue; fi
  for f in proteins.faa genes.fna hmm88.tbl hmm27.tbl \
           megahit/final.contigs.fa megahit/options.json megahit/log; do
    [ -s "$W/$f" ] || abort "$RUN prerequisite missing/empty: $f"
  done
  [ -f "$W/dna_matrix_row.tsv" ] && abort "$RUN has dna_matrix_row.tsv without .done; inspect manually"
  awk -F'\t' -v r="$RUN" 'NR>1 && $2=="WGS" && $3==r {found=1} END{exit !found}' \
    "$FASTQ_MANIFEST" || abort "$RUN not a WGS row in manifest"
  R1="$WGS_DIR/${RUN}_1.fastq.gz"; R2="$WGS_DIR/${RUN}_2.fastq.gz"
  [ -s "$R1" ] && [ -s "$R2" ] || abort "$RUN missing input FASTQ"
  pair_bytes=$(( $(stat -c %s "$R1") + $(stat -c %s "$R2") ))
  # elapsed_s 取「本样本开工产物 -> 末个计算产物」的真实 mtime 差，不编造、不重算
  t_start=$(stat -c %Y "$W/megahit.stdout")
  t_end=$(stat -c %Y "$W/hmm27.tbl")
  elapsed=$(( t_end - t_start ))
  [ "$elapsed" -gt 0 ] || abort "$RUN non-positive elapsed derived from mtimes"
  echo "[$(date -u +%FT%TZ)] RESUME ONE START run=$RUN pair_bytes=$pair_bytes elapsed_from_mtime=${elapsed}s"
  nice -n "$NICE" python3 "$HERE/s4_aggregate.py" --one "$RUN" \
    --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST" \
    --pair-bytes "$pair_bytes" --elapsed "$elapsed"
  for f in family_gene_map.tsv dna_matrix_row.tsv s4_params_row.tsv \
           annotation_ambiguity.tsv annotation_tie_qc.tsv; do
    [ -s "$W/$f" ] || abort "$RUN fragment not produced: $f"
  done
  # 与 s4_one.sh 第 5 步同一清理规则（止损时未执行，故中间文件仍常驻）
  rm -rf "$W/megahit/tmp" "$W/megahit/intermediate_contigs"
  rm -f "$W/probe88.hmm" "$W/probe27.hmm" "$W/hmm88.stdout" "$W/hmm27.stdout"
  touch "$W/.done"
  echo "[$(date -u +%FT%TZ)] RESUME ONE DONE run=$RUN .done touched"
done

echo "[$(date -u +%FT%TZ)] S4 RESUME DONE; restart f1c_s4_catalog with -P 1 / nice -n 15 / .done resume"
