#!/usr/bin/env python3
"""F1-C S4 · 逐样本注释片段生成（--one）与全队列汇总（--aggregate）。

依据：CW-20261219-05 §3/§4/§5；CW-20261218-04 §3.2（冻结列结构）；
      CW-20261220-01 P1《U1.4 家族归属冲突判定与恢复方案》（2026-12-20 用户授权「按 P1 执行」）。
职责：
  --one <WGS_RUN>  读 hmm88.tbl / hmm27.tbl / proteins.faa / genes.fna / megahit 产物，
                   落实 115 双阈值与 BaiE score 门槛，按 best-hit 竞争式注释产生唯一
                   gene→family 映射，写 5 个逐样本片段（3 个契约产物 + 2 个方法学 QC）；
  --aggregate      17 个片段 -> dna_family_matrix.tsv（115×17 全笛卡尔积）、
                   catalog/family_gene_map.tsv、s4_params.tsv，
                   另拼接 annotation_ambiguity.tsv / annotation_tie_qc.tsv 两份只读方法学产物。

P1 竞争式注释规则（CW-20261220-01 §5，结果产出前冻结）：
  * 面板内 27 组 BileActome HMM 天然同源、非互斥；44–46% 命中基因同时命中多个 family。
    U1.4 原「同 gene 多 family 属上游契约破坏 -> 硬 ABORT」被判定为设计层前提错误，
    本版改为：同一 gene 的多个命中按 hmmsearch full-sequence bit score（tblout 第 6 列）
    取最高者作为唯一 family；得分完全相同按 family 字典序确定性打破，平局数写入 QC 登记。
  * 字典序平局的适用范围**仅限 HMM 注释层**：U1.5 禁止字典序平局针对的是 read 层
    多重比对（bowtie2 默认 best + MAPQ），两者互不冲突，read 层口径一字未改。
  * 零结构改动：family_gene_map.tsv 仍为 3 列唯一映射；rna_read_assignments.tsv 5 列、
    115×17 全笛卡尔积、A1/A2/A3、s5_count.py 及全部预注册数值一律不动。
  * 新增两份**只读方法学产物**（不进契约 §17、不进任何估计量分母）：
    annotation_ambiguity.tsv（8 列，每个冲突基因一行）、annotation_tie_qc.tsv（6 列，
    每样本一行）。它们承载 P1 的强制歧义敏感性分析与升级触发条件。
  * 负向闸门全部保留：真·契约破坏（未知 family、重复 target/query 行、tblout gene 不在
    基因目录、-a/-d 基因集不同、样本不符、矩阵键不符等）仍 ABORT 且不写半截产物。

纪律：全部阈值/路径取 s2_params.env，零硬编码；原子写盘；汇总需 17 例 .done 齐套。
状态：CW-20261220-03 上传云端并执行；--one 由 s4_one.sh / s4_resume.sh 逐样本调用。
"""
import argparse
import json
import os
import re
from collections import defaultdict

from f1c_common import (add_common_args, as_float, as_int, fail, fmt6, is_na,
                        median, need_param, family_source, read_tsv, resolve,
                        run_main, sample_run_map, write_tsv)

QC_COLS = ['run', 'raw', 'post_trim', 'post_host', 'post_rrna',
           'effective_mRNA', 'rRNA_residual_rate', 'qc_flag']
MATRIX_COLS = ['family', 'sample', 'DNA_hit', 'DNA_abundance', 'RNA_hit',
               'RNA_reads', 'effective_mRNA_reads', 'qc_flag']
MAP_COLS = ['gene_id', 'family', 'sample']
PARAM_COLS = ['run', 'sample', 'pair_bytes', 'k_list', 'k_max_reset',
              'contigs', 'N50', 'predicted_genes', 'elapsed_s']
# P1 新增只读方法学产物（CW-20261220-01 §5 P1①）；非契约 §17 列，不进估计量。
AMB_COLS = ['sample', 'gene_id', 'n_families', 'best_family', 'best_score',
            'runner_up_family', 'runner_up_score', 'family_list']
TIE_COLS = ['sample', 'n_hit_genes', 'n_conflict_genes', 'n_tie_genes',
            'n_best_families', 'n_never_best_families']
ONE_FRAGMENTS = ['family_gene_map.tsv', 'dna_matrix_row.tsv', 's4_params_row.tsv',
                 'annotation_ambiguity.tsv', 'annotation_tie_qc.tsv']
HERE = os.path.dirname(os.path.abspath(__file__))


def wgs_run_map(manifest_path):
    """唯一映射来源：f1c_fastq_manifest.tsv 的 WGS 行；返回 {wgs_run: sample_alias}。"""
    cols, rows = read_tsv(manifest_path)
    for c in ('sample_alias', 'library_strategy', 'run_accession', 'mate'):
        if c not in cols:
            fail(f'manifest missing required column {c}: {manifest_path}')
    m = {}
    for r in rows:
        if r['library_strategy'] == 'WGS':
            run, alias = r['run_accession'], r['sample_alias']
            if run in m and m[run] != alias:
                fail(f'conflicting sample_alias for WGS run {run}: {m[run]} vs {alias}')
            m[run] = alias
    if not m:
        fail(f'no WGS rows in {manifest_path}')
    return m


def qc_by_sample(out, run2sample):
    _, qc = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    eff, flag = {}, {}
    for r in qc:
        s = run2sample.get(r['run'])
        if s is None:
            fail(f'qc_table run has no RNA-Seq manifest row: {r["run"]}')
        eff[s] = as_int(r['effective_mRNA'], f'effective_mRNA of {s}')
        flag[s] = r['qc_flag']
        if flag[s] not in ('PASS', 'QC_FAIL'):
            fail(f'unexpected qc_flag: {flag[s]}')
    return eff, flag


def parse_tbl(path, group, expect_group, baie_min):
    """hmmsearch --tblout 数据行 -> [(gene_id, family, full_sequence_score)]。

    tblout: f[0]=target name(gene), f[2]=query name(family), f[5]=full sequence score。
    口径按来源组分别落实；27 组 BaiE_final 追加 score 门槛。
    """
    if not os.path.isfile(path):
        fail(f'prerequisite missing: {path}')
    out = []
    with open(path, encoding='utf-8') as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split()
            if len(f) < 18:
                fail(f'{path}:{ln} malformed tblout row (need >=18 fields): {line[:120]!r}')
            gene, family = f[0], f[2]
            if expect_group.get(family) != group:
                fail(f'{path}:{ln} family {family} not in HMM source group {group}')
            score = as_float(f[5], f'{path}:{ln} full sequence score')
            # 27 组：BaiE_final 追加项目经验阈值（full-sequence score = 第 6 列）
            if group == '27' and family == 'BaiE_final' and score < baie_min:
                continue
            out.append((gene, family, score))
    return out


def fasta_ids(path):
    """返回 header 首 token 列表（prodigal -a/-d 的 gene_id）。"""
    ids = []
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('>'):
                ids.append(line[1:].split()[0])
    return ids


def contig_stats(path):
    """与 s4_assembly_probe.sh 同算法：contig 数与 N50（长度降序累加过半）。"""
    L, seq = [], ''
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('>'):
                if seq:
                    L.append(len(seq))
                seq = ''
            else:
                seq += line.strip()
    if seq:
        L.append(len(seq))
    if not L:
        fail(f'no contigs in {path}')
    L.sort(reverse=True)
    tot, acc = sum(L), 0
    n50 = 'NA'
    for x in L:
        acc += x
        if acc >= tot / 2:
            n50 = x
            break
    return len(L), n50


def megahit_params(w):
    """逐样本实测 k-list / k-max reset（auto_k=true，不放成全局常量）。"""
    klist, kmax = 'NA', 'NA'
    log = os.path.join(w, 'megahit', 'log')
    op = os.path.join(w, 'megahit', 'options.json')
    if os.path.isfile(log):
        txt = open(log, encoding='utf-8', errors='replace').read()
        # 只取同一行内的逗号分隔整数：真实 megahit log 的下一行以日期 "2026-12-19 ..." 开头，
        # 旧正则 [0-9,\s]+ 会跨行吞掉 "2026"，把 k_list 污染成 8 档（CW-20261219-06 §9）。
        m = re.search(r'k list:\s*([0-9]+(?:,[0-9]+)*)', txt)
        if m:
            klist = m.group(1)
        m = re.search(r'k-max reset to:\s*(\d+)', txt)
        if m:
            kmax = m.group(1)
    if os.path.isfile(op):
        d = json.load(open(op, encoding='utf-8'))
        if not d.get('auto_k', False):
            fail(f'{op}: auto_k is not true; k-list registration contract broken')
        if klist == 'NA' and d.get('k_list'):
            klist = ','.join(str(x) for x in d['k_list'])
    return klist, kmax


def competitive_annotation(hits, sample, n_families):
    """P1 竞争式注释：同 gene 多 family 命中 -> best full-sequence score 唯一归属。

    返回 (g2f, ambiguity_rows, tie_qc_row)。平局按 family 字典序确定性打破（仅限注释层）。
    重复 (gene, family) 行属真·上游契约破坏 -> ABORT。
    """
    by_gene = defaultdict(dict)
    for gene, family, score in hits:
        if family in by_gene[gene]:
            fail(f'duplicate target/query row gene={gene} family={family} '
                 f'(genuine upstream contract violation)')
        by_gene[gene][family] = score

    g2f, amb, ties = {}, [], 0
    for gene in sorted(by_gene):
        ranked = sorted(by_gene[gene].items(), key=lambda kv: (-kv[1], kv[0]))
        best_family, best_score = ranked[0]
        n_tie = sum(1 for _, sc in ranked if sc == best_score)
        if n_tie > 1:
            ties += 1
        g2f[gene] = best_family
        if len(ranked) >= 2:
            runner_family, runner_score = ranked[1]
            amb.append(dict(sample=sample, gene_id=gene, n_families=len(ranked),
                            best_family=best_family, best_score=fmt6(best_score),
                            runner_up_family=runner_family,
                            runner_up_score=fmt6(runner_score),
                            family_list=';'.join(f for f, _ in ranked)))
    best_families = set(g2f.values())
    qc = dict(sample=sample, n_hit_genes=len(g2f), n_conflict_genes=len(amb),
              n_tie_genes=ties, n_best_families=len(best_families),
              n_never_best_families=n_families - len(best_families))
    return g2f, amb, qc


def do_one(a):
    p, out, manifest = resolve(a, HERE)
    run = a.one
    w = os.path.join(out, 'catalog', run)
    wgs = wgs_run_map(manifest)
    if run not in wgs:
        fail(f'run not a WGS row in manifest: {run}')
    sample = wgs[run]
    run2sample = sample_run_map(manifest)
    if sample not in set(run2sample.values()):
        fail(f'WGS sample {sample} has no paired RNA-Seq sample')
    eff, flag = qc_by_sample(out, run2sample)
    src = family_source(need_param(p, 'HMM_MANIFEST'))
    if len(src) != as_int(need_param(p, 'HMM_EXPECTED_TOTAL'), 'HMM_EXPECTED_TOTAL'):
        fail(f'HMM manifest families={len(src)} != HMM_EXPECTED_TOTAL')
    baie_min = as_float(need_param(p, 'BAIE_SCORE_MIN'), 'BAIE_SCORE_MIN')

    hits = (parse_tbl(os.path.join(w, 'hmm88.tbl'), '88', src, baie_min) +
            parse_tbl(os.path.join(w, 'hmm27.tbl'), '27', src, baie_min))
    g2f, amb_rows, tie_row = competitive_annotation(hits, sample, len(src))

    # -a / -d 必须同基因调用；gene_id 必须来自该样本基因目录（真·契约破坏仍 ABORT）
    prot = fasta_ids(os.path.join(w, 'proteins.faa'))
    nuc = fasta_ids(os.path.join(w, 'genes.fna'))
    if set(prot) != set(nuc):
        fail(f'-a/-d gene_id sets differ: proteins={len(prot)} genes.fna={len(nuc)}')
    gene_ids = set(prot)
    missing = set(g2f) - gene_ids
    if missing:
        fail(f'{len(missing)} tblout gene_id absent from gene catalog, e.g. {sorted(missing)[:3]}')
    total = len(prot)
    if total == 0:
        fail('predicted_genes = 0; DNA_abundance denominator undefined (do not write NA)')

    # 逐样本契约片段 1/3：family_gene_map.tsv（唯一映射，列结构一字未改）
    write_tsv(os.path.join(w, 'family_gene_map.tsv'), MAP_COLS,
              [dict(gene_id=g, family=f, sample=sample) for g, f in sorted(g2f.items())])

    # 逐样本契约片段 2/3：dna_matrix_row.tsv（8 列与冻结矩阵一致，只写命中行）
    n_by_family = defaultdict(int)
    for f in g2f.values():
        n_by_family[f] += 1
    rows = [dict(family=f, sample=sample, DNA_hit=1,
                 DNA_abundance=fmt6(n / total), RNA_hit='NA', RNA_reads='NA',
                 effective_mRNA_reads=eff[sample], qc_flag=flag[sample])
            for f, n in sorted(n_by_family.items())]
    write_tsv(os.path.join(w, 'dna_matrix_row.tsv'), MATRIX_COLS, rows)

    # 逐样本契约片段 3/3：s4_params.tsv 行（第 7 维与复现包的实测来源）
    contigs, n50 = contig_stats(os.path.join(w, 'megahit', 'final.contigs.fa'))
    klist, kmax = megahit_params(w)
    write_tsv(os.path.join(w, 's4_params_row.tsv'), PARAM_COLS,
              [dict(run=run, sample=sample, pair_bytes=as_int(a.pair_bytes, 'pair_bytes'),
                    k_list=klist, k_max_reset=kmax, contigs=contigs, N50=n50,
                    predicted_genes=total, elapsed_s=as_int(a.elapsed, 'elapsed'))])

    # P1 新增只读方法学产物 4/5、5/5（不进契约 §17、不进估计量）
    write_tsv(os.path.join(w, 'annotation_ambiguity.tsv'), AMB_COLS, amb_rows)
    write_tsv(os.path.join(w, 'annotation_tie_qc.tsv'), TIE_COLS, [tie_row])
    print(f'S4 ONE FRAGMENTS OK run={run} sample={sample} families={len(n_by_family)} '
          f'genes_mapped={len(g2f)} conflict_genes={len(amb_rows)} ties={tie_row["n_tie_genes"]} '
          f'never_best_families={tie_row["n_never_best_families"]} predicted_genes={total} '
          f'k_list={klist} k_max_reset={kmax} contigs={contigs} N50={n50}')


def do_aggregate(a):
    p, out, manifest = resolve(a, HERE)
    wgs = wgs_run_map(manifest)
    run2sample = sample_run_map(manifest)
    eff, flag = qc_by_sample(out, run2sample)
    src = family_source(need_param(p, 'HMM_MANIFEST'))
    families = sorted(src)
    samples = sorted(set(run2sample.values()))
    if len(src) != as_int(need_param(p, 'HMM_EXPECTED_TOTAL'), 'HMM_EXPECTED_TOTAL'):
        fail('HMM manifest family count != HMM_EXPECTED_TOTAL')
    if set(wgs.values()) != set(samples):
        fail(f'WGS/RNA sample sets differ: {sorted(set(wgs.values()) ^ set(samples))}')

    catalog = os.path.join(out, 'catalog')
    done = sorted(d for d in os.listdir(catalog)
                  if os.path.isfile(os.path.join(catalog, d, '.done')))
    if set(done) != set(wgs):
        fail(f'catalog .done runs != manifest WGS runs; missing={sorted(set(wgs)-set(done))}, '
             f'extra={sorted(set(done)-set(wgs))}')

    maps, hit_rows, param_rows, amb_rows, tie_rows = [], [], [], [], []
    for run in done:
        w = os.path.join(catalog, run)
        _, m = read_tsv(os.path.join(w, 'family_gene_map.tsv'), MAP_COLS)
        _, h = read_tsv(os.path.join(w, 'dna_matrix_row.tsv'), MATRIX_COLS)
        _, q = read_tsv(os.path.join(w, 's4_params_row.tsv'), PARAM_COLS)
        _, amb = read_tsv(os.path.join(w, 'annotation_ambiguity.tsv'), AMB_COLS)
        _, tie = read_tsv(os.path.join(w, 'annotation_tie_qc.tsv'), TIE_COLS)
        if len(q) != 1 or q[0]['run'] != run:
            fail(f's4_params_row.tsv malformed in {w}')
        if len(tie) != 1 or tie[0]['sample'] != wgs[run]:
            fail(f'annotation_tie_qc.tsv malformed in {w}')
        for r in m + h + amb + tie:
            if r['sample'] != wgs[run]:
                fail(f'sample mismatch in {w}: {r["sample"]} vs {wgs[run]}')
        maps.extend(m)
        hit_rows.extend(h)
        param_rows.extend(q)
        amb_rows.extend(amb)
        tie_rows.extend(tie)

    # gene_id 全局唯一（跨样本允许同 id，键取 (sample, gene_id)）
    # 注意：这是对「已产出的唯一映射」的完整性与防篡改复核，不是 U1.4 的旧硬 ABORT 前提。
    seen = {}
    for r in maps:
        k = (r['sample'], r['gene_id'])
        if k in seen:
            fail(f'gene {k} maps to multiple families in produced map: '
                 f'{seen[k]} vs {r["family"]} (map integrity)')
        seen[k] = r['family']
        if r['family'] not in src:
            fail(f'unknown family in gene map: {r["family"]}')

    # 115×17 全笛卡尔积；未命中写 0（实测为零），RNA 列写 NA（S5 未产出）
    hit_idx = {(r['family'], r['sample']): r for r in hit_rows}
    if len(hit_idx) != len(hit_rows):
        fail('duplicate (family,sample) key in dna_matrix_row fragments')
    matrix = []
    for f in families:
        for s in samples:
            h = hit_idx.get((f, s))
            if h is None:
                matrix.append(dict(family=f, sample=s, DNA_hit=0, DNA_abundance=0,
                                  RNA_hit='NA', RNA_reads='NA',
                                  effective_mRNA_reads=eff[s], qc_flag=flag[s]))
            else:
                v = as_float(h['DNA_abundance'], 'DNA_abundance')
                if not 0 < v <= 1:
                    fail(f'DNA_abundance out of (0,1]: {v} at {(f, s)}')
                matrix.append(dict(family=f, sample=s, DNA_hit=h['DNA_hit'],
                                  DNA_abundance=h['DNA_abundance'], RNA_hit='NA', RNA_reads='NA',
                                  effective_mRNA_reads=eff[s], qc_flag=flag[s]))
                if as_int(h['DNA_hit'], 'DNA_hit') != 1:
                    fail(f'hit row has DNA_hit != 1 at {(f, s)}')

    write_tsv(os.path.join(out, 'dna_family_matrix.tsv'), MATRIX_COLS, matrix)
    write_tsv(os.path.join(catalog, 'family_gene_map.tsv'), MAP_COLS, maps)
    write_tsv(os.path.join(out, 's4_params.tsv'), PARAM_COLS,
              [dict(run=r['run'], sample=r['sample'], pair_bytes=r['pair_bytes'],
                    k_list=r['k_list'], k_max_reset=r['k_max_reset'], contigs=r['contigs'],
                    N50=r['N50'], predicted_genes=r['predicted_genes'], elapsed_s=r['elapsed_s'])
               for r in sorted(param_rows, key=lambda x: x['run'])])
    # P1 只读方法学产物汇总（拼接，不重算、不改任何估计量）
    write_tsv(os.path.join(out, 'annotation_ambiguity.tsv'), AMB_COLS, amb_rows)
    write_tsv(os.path.join(out, 'annotation_tie_qc.tsv'), TIE_COLS,
              [dict(sample=r['sample'], n_hit_genes=r['n_hit_genes'],
                    n_conflict_genes=r['n_conflict_genes'], n_tie_genes=r['n_tie_genes'],
                    n_best_families=r['n_best_families'],
                    n_never_best_families=r['n_never_best_families'])
               for r in sorted(tie_rows, key=lambda x: x['sample'])])
    n_hit = sum(1 for r in matrix if str(r['DNA_hit']) == '1')
    kls = sorted({r['k_list'] for r in param_rows})
    print(f'S4 AGGREGATE OK runs={len(done)} matrix={len(matrix)} ({len(families)}x{len(samples)}) '
          f'DNA_hit_units={n_hit} gene_map={len(maps)} distinct_k_lists={len(kls)} '
          f'ambiguity_rows={len(amb_rows)} tie_genes={sum(int(r["n_tie_genes"]) for r in tie_rows)}')
    print('NOTE: k_list is per-sample measured (auto_k=true); not a frozen global constant.')
    print('NOTE: annotation_ambiguity.tsv / annotation_tie_qc.tsv are read-only methodological '
          'products; feed s4_sensitivity.py (pre-registered runner-up sensitivity).')


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--one', metavar='WGS_RUN')
    g.add_argument('--aggregate', action='store_true')
    ap.add_argument('--pair-bytes', default='0')
    ap.add_argument('--elapsed', default='0')
    a = ap.parse_args()
    if a.one:
        do_one(a)
    else:
        do_aggregate(a)


if __name__ == '__main__':
    run_main(main)
