#!/usr/bin/env bash
# F1-C S5 · 链 C：RNA reads -> 同一样本特异基因集 -> 家族级转录证据（已定稿；CW-20261220-04 上传云端、未执行）
# 依据：设计 §2.3 路线 A / §5 S5 行；契约 G0-2（不用 samtools/bedtools，改 bowtie2 SAM 流式 + pandas）。
# 工具齐备（bowtie2 2.5.2 + python3 pandas 2.1.4），但依赖 S4 产物与 S2 的 mrna_*.fq.gz；缺则 ABORT。
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=../s2/s2_params.env
source "$HERE/../s2/s2_params.env"
OUT="$F1C_S2_OUT"
need(){ [ -e "$1" ] || { echo "ABORT: prerequisite missing: $1" >&2; exit 1; }; }
needtool(){ command -v "$1" >/dev/null 2>&1 || { echo "ABORT: tool missing: $1" >&2; exit 1; }; }

need "$OUT/qc_table.tsv"; need "$OUT/dna_family_matrix.tsv"; need "$OUT/catalog/family_gene_map.tsv"
need "$OUT/s4_params.tsv"; need "$HERE/s5_count.py"
for t in bowtie2 bowtie2-build python3; do needtool "$t"; done
# 逐 run 检查 S2 链 R 交付产物（有效 mRNA reads）与 S4 的核苷酸基因集，缺失即 ABORT
for d in "$OUT"/work/*; do
  [ -f "$d/.done" ] || continue
  [ -s "$d/mrna_1.fq.gz" ] && [ -s "$d/mrna_2.fq.gz" ] || \
    { echo "ABORT: S2 chain-R product incomplete in $d" >&2; exit 1; }
done
for w in "$OUT"/catalog/*/; do
  [ -f "$w/.done" ] || continue
  [ -s "$w/genes.fna" ] || { echo "ABORT: S4 nucleotide gene set missing in $w" >&2; exit 1; }
done
# 列结构（契约 §17 冻结 / CW-20261219-05 §4）：
#   family_gene_map.tsv : gene_id, family, sample
#   dna_family_matrix.tsv / rna_family_matrix.tsv : 8 列家族矩阵，115×17 全笛卡尔积
#   rna_read_assignments.tsv : read_id, sample, family, gene_id, coverage_frac
#   rna_assignment_qc.tsv : run, sample, aligned_mates, unique_mates, ambiguous_mates, unassigned_mates
# 命中判据一律取预注册值 $RNA_HIT_MIN_READS / $RNA_HIT_MIN_COV_FRAC；
# U1：bowtie2 默认 best（不启用 -k/-a），MAPQ==0 / 未比对 / 缺 AS:i 不写入。
# S5 阶段 bowtie2 -p 1 内存占用小，可用 $MAX_PARALLEL 并发（与 S4 组装 -P 1 的内存约束不同）。
RNA_RUNS=$(awk -F'\t' 'NR>1 && $2=="RNA-Seq" {print $3}' "$FASTQ_MANIFEST" | sort -u)
# -I{} 使 run 紧跟 --one（xargs 默认追加到命令末尾，会破坏 argparse 参数顺序）
printf '%s\n' "$RNA_RUNS" | nice -n "$NICE_LEVEL" xargs -P "$MAX_PARALLEL" -I{} \
  nice -n "$NICE_LEVEL" python3 "$HERE/s5_count.py" --one {} \
    --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST"

nice -n "$NICE_LEVEL" python3 "$HERE/s5_count.py" --aggregate \
  --params "$HERE/../s2/s2_params.env" --out "$OUT" --manifest "$FASTQ_MANIFEST"

need "$OUT/rna_family_matrix.tsv"; need "$OUT/rna_read_assignments.tsv"; need "$OUT/rna_assignment_qc.tsv"
echo "S5 DONE -> $OUT/rna_family_matrix.tsv"
