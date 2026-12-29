#!/usr/bin/env bash
# F1-C S5 · 剩余 16 例带断点 runner（CW-20261223-01 单独授权新增的调度入口）
# 依据：CW-20261222-02 §6 排程；仅改「调度」，不改 s5_count.py / s2_params.env /
#       契约 §1–§30 / 列结构 / 参数 / 阈值 / U1 判据 / 任何口径。
# 与 s5_rna_mapping.sh 的差别只有两点（外加末尾同款 --aggregate 的验收）：
#   ① -P 1：原脚本 -P "$MAX_PARALLEL"(=2)，叠加单例 bowtie2 实测 2 核 => 4 核，
#      违反「并行度上限 = 2」铁律；此处固定串行 -P 1（单例 2 核）。
#   ② 断点：逐例按 catalog/<wgs>/ 的 5 个片段齐套判定，齐套即跳过；
#      原脚本取 manifest 全 17 例且无 .done/片段判定，会重跑最贵的首例（51.9 min），
#      且长任务中途停止无法无损失恢复。
# 每次启动重新扫描片段集合 => 可随时停止、原命令重启，已完成例零成本跳过。
# 片段由 s5_count.py --one 原子写盘（os.replace / write_tsv），5/5 非空即该例完整。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"
OUT="$F1C_S2_OUT"
PY="$HERE/s5_count.py"
COMMON_ARGS=(--params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST")
FRAGS=(rna_assign_row.tsv rna_matrix_row.tsv rna_assignment_qc_row.tsv
       housekeeping_signal_row.tsv housekeeping_gene_map.tsv)
LIST_ONLY=0
[ "${1:-}" = "--list" ] && LIST_ONLY=1

need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }
needtool(){ command -v "$1" >/dev/null 2>&1 || { echo "ABORT: tool missing: $1" >&2; exit 1; }; }
stamp(){ date -u +%FT%TZ; }

need "$OUT/qc_table.tsv"; need "$OUT/dna_family_matrix.tsv"; need "$OUT/catalog/family_gene_map.tsv"
need "$OUT/s4_params.tsv"; need "$PY"; need "$FASTQ_MANIFEST"
for t in bowtie2 bowtie2-build python3; do needtool "$t"; done
# 同 s5_rna_mapping.sh 的 S2/S4 前置（不新增、不放宽任何判据）
for d in "$OUT"/work/*; do
  [ -f "$d/.done" ] || continue
  [ -s "$d/mrna_1.fq.gz" ] && [ -s "$d/mrna_2.fq.gz" ] || \
    { echo "ABORT: S2 chain-R product incomplete in $d" >&2; exit 1; }
done
for w in "$OUT"/catalog/*/; do
  [ -f "$w/.done" ] || continue
  [ -s "$w/genes.fna" ] || { echo "ABORT: S4 nucleotide gene set missing in $w" >&2; exit 1; }
done

# 唯一映射来源与 s5_count.py 的 sample_run_map / wgs_run_map 一致：
#   RNA-Seq 行 -> {run: sample_alias}；WGS 行 -> {sample_alias: 首个 run}
MAP=$(awk -F'\t' 'NR>1 && $2=="RNA-Seq" { if (!($3 in rna)) rna[$3]=$1 }
                  NR>1 && $2=="WGS"     { if (!($1 in wgs)) wgs[$1]=$3 }
                  END { for (r in rna) { s=rna[r]; if (s in wgs) print r "\t" s "\t" wgs[s] } }' \
     "$FASTQ_MANIFEST" | sort -k1,1)
[ -n "$MAP" ] || { echo "ABORT: empty RNA/WGS mapping from manifest" >&2; exit 1; }
N_TOTAL=$(printf '%s\n' "$MAP" | wc -l | tr -d ' ')

TODO=""
N_SKIP=0
while IFS=$'\t' read -r run sample wgs; do
  cw="$OUT/catalog/$wgs"
  [ -d "$cw" ] || { echo "ABORT: catalog dir missing: $cw" >&2; exit 1; }
  n=0
  for f in "${FRAGS[@]}"; do [ -s "$cw/$f" ] && n=$((n + 1)); done
  if [ "$n" -eq 5 ]; then
    echo "$(stamp) S5 RESUME SKIP run=$run sample=$sample wgs=$wgs fragments=5/5"
    N_SKIP=$((N_SKIP + 1))
  else
    echo "$(stamp) S5 RESUME TODO run=$run sample=$sample wgs=$wgs fragments=$n/5"
    TODO="$TODO$run"$'\n'
  fi
done <<< "$MAP"
N_TODO=$(printf '%s' "$TODO" | grep -c . || true)
echo "$(stamp) S5 RESUME PLAN total=$N_TOTAL skip=$N_SKIP todo=$N_TODO parallel=1 nice=$NICE_LEVEL"
[ "$LIST_ONLY" -eq 1 ] && exit 0

# -P 1：与 s5_rna_mapping.sh 同构的执行层，仅并行度与候选列表不同
if [ "$N_TODO" -gt 0 ]; then
  printf '%s' "$TODO" | nice -n "$NICE_LEVEL" xargs -P 1 -I{} \
    nice -n "$NICE_LEVEL" python3 "$PY" --one {} "${COMMON_ARGS[@]}"
fi

nice -n "$NICE_LEVEL" python3 "$PY" --aggregate "${COMMON_ARGS[@]}"
need "$OUT/rna_family_matrix.tsv"; need "$OUT/rna_read_assignments.tsv"
need "$OUT/rna_assignment_qc.tsv"; need "$OUT/housekeeping_rna_signal.tsv"
echo "$(stamp) S5 REMAINING DONE total=$N_TOTAL skip=$N_SKIP done=$N_TODO"
