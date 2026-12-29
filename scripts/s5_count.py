#!/usr/bin/env python3
"""F1-C S5 · RNA reads -> 同一样本特异基因集 -> 家族级转录证据（U1 实现）。

依据：设计 §2.3 路线 A；契约 G0-2（bowtie2 SAM 流式 + pandas，不用 samtools/bedtools）；
      CW-20261219-04 U1（7 条）；CW-20261219-05 §3.2/§4/§5；CW-20261218-04 §3.2 冻结列结构。
模式：
  --one <RNA_RUN>   bowtie2-build（缺则建）+ bowtie2 默认 best 模式 SAM 流式解析，
                    写 catalog/<WGS_RUN>/ 下的 rna_assign_row.tsv、rna_matrix_row.tsv、
                    rna_assignment_qc_row.tsv 三个片段；
  --aggregate       17 片段 -> rna_read_assignments.tsv（拼接）、rna_family_matrix.tsv
                    （115×17 全笛卡尔积）、rna_assignment_qc.tsv（17 行）。
U1：每行 SAM（QNAME + mate 位）= 一条 read；不启用 -k/-a；MAPQ==0 / FLAG&0x4 /
    缺 AS:i 一律不写入；family_gene_map 映射、同 gene 多 family 硬 ABORT；
    不引入 MAPQ/AS 数值阈值、不改 effective_mRNA_reads 分母。
coverage_frac = min(1, aligned_bases/gene_length)（aligned_bases 取 CIGAR 的 M/=/X），
    即 CW-20261219-04 §4 P1 登记的逐 read 近似，不等价于并集覆盖，不宣称等价。
CW-20261220-06 / 契约 §30：新增技术阳性对照产物 housekeeping_rna_signal.tsv 的生产者
    （A1 管家域注释 -> A2 复用 S5 SAM 流按同一 U1 判据累加 -> A3 68 行汇总），
    并新增分段计时 t_hmmsearch_annotation / t_bowtie2_parse / t_total_s。
    管家基因不进 115 家族归属、不进 rna_family_matrix.tsv 与任何估计量分母。
本文件随 CW-20261220-04 上传云端，按 CW-20261220-06 更新；全部阈值/路径取 s2_params.env，零硬编码。
"""
import argparse
import csv
import hashlib
import os
import re
import subprocess
import time
from collections import defaultdict

from f1c_common import (add_common_args, as_float, as_int, fail, fmt6, need_param,
                        family_source, read_tsv, resolve, run_main, sample_run_map,
                        write_tsv)

QC_COLS = ['run', 'raw', 'post_trim', 'post_host', 'post_rrna',
           'effective_mRNA', 'rRNA_residual_rate', 'qc_flag']
MATRIX_COLS = ['family', 'sample', 'DNA_hit', 'DNA_abundance', 'RNA_hit',
               'RNA_reads', 'effective_mRNA_reads', 'qc_flag']
ASG_COLS = ['read_id', 'sample', 'family', 'gene_id', 'coverage_frac']
MAP_COLS = ['gene_id', 'family', 'sample']
AQC_COLS = ['run', 'sample', 'aligned_mates', 'unique_mates',
            'ambiguous_mates', 'unassigned_mates']
# 契约 §30 新增接口：不属于 §17 冻结列结构，不进任何估计量分母
HK_COLS = ['gene_id', 'pfam_version']
HK_SIG_COLS = ['pfam_version', 'sample', 'RNA_reads', 'qc_flag']
HK_LIST = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 's3',
                       's3_housekeeping_hmm.tsv')
CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
HERE = os.path.dirname(os.path.abspath(__file__))


def wgs_run_map(manifest_path):
    cols, rows = read_tsv(manifest_path)
    for c in ('sample_alias', 'library_strategy', 'run_accession'):
        if c not in cols:
            fail(f'manifest missing required column {c}')
    m = {}
    for r in rows:
        if r['library_strategy'] == 'WGS':
            m.setdefault(r['sample_alias'], r['run_accession'])
    return m


def nuc_lengths(path):
    """genes.fna -> {gene_id: length}，供 coverage_frac 分母。"""
    out, cur, n = {}, None, 0
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('>'):
                if cur is not None:
                    out[cur] = n
                cur, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if cur is not None:
        out[cur] = n
    if not out:
        fail(f'no nucleotide genes in {path}')
    if any(v <= 0 for v in out.values()):
        fail(f'zero-length gene in {path}')
    return out


def aligned_bases(cigar):
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in 'M=X')


def hk_assets(p):
    """A1 前置：4 个管家 Pfam 域清单 -> [(pfam_version, sha256, hmm_path)]。

    目录由参数快照 F1C_REF 派生，清单由部署树的固定相对关系给出；
    资产 SHA 与 GA 行逐一校验，任一缺失/不符即 ABORT（不得静默改用 E-value）。
    """
    cols, rows = read_tsv(HK_LIST, ['pfam_acc', 'pfam_version', 'name', 'bytes',
                                    'sha256', 'url', 'role'])
    if not rows:
        fail(f'housekeeping HMM list empty: {HK_LIST}')
    d = os.path.join(need_param(p, 'F1C_REF'), 'housekeeping_hmm')
    out = []
    for r in rows:
        ver, sha, path = r['pfam_version'], r['sha256'], os.path.join(d, r['pfam_version'] + '.hmm')
        if not os.path.isfile(path):
            fail(f'housekeeping HMM asset missing: {path}')
        h = hashlib.sha256()
        with open(path, 'rb') as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b''):
                h.update(chunk)
        if h.hexdigest() != sha:
            fail(f'housekeeping HMM SHA mismatch: {path}')
        with open(path, encoding='utf-8') as fh:
            if not any(ln.startswith('GA ') for ln in fh):
                fail(f'housekeeping HMM has no GA line (cannot use --cut_ga): {path}')
        out.append((ver, sha, path))
    if len({v for v, _, _ in out}) != len(out):
        fail('duplicate pfam_version in housekeeping HMM list')
    return out


def run_hk_hmmsearch(p, cw, nice, assets, glen):
    """A1：对常驻 proteins.faa 用 4 个管家 HMM 跑 hmmsearch --cut_ga，写逐样本管家基因映射。

    --cut_ga 沿用既有 HMM88_MODE，不新增任何数值/阈值；只登记，不进 family_gene_map。
    """
    prot = os.path.join(cw, 'proteins.faa')
    if not os.path.isfile(prot) or os.path.getsize(prot) == 0:
        fail(f'prerequisite missing/empty: {prot}')
    mode = need_param(p, 'HMM88_MODE')
    g2v = {}
    for ver, _sha, hmm in assets:
        tbl = os.path.join(cw, f'hmmsearch_{ver}.tbl.tmp')
        cmd = ['nice', '-n', str(nice), 'hmmsearch', mode, '--noali', '-o', '/dev/null',
               '--tblout', tbl, hmm, prot]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0 or not os.path.isfile(tbl):
            fail(f'hmmsearch failed for {ver}: {r.stderr[-500:]}')
        with open(tbl, encoding='utf-8') as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                f = line.split()
                if len(f) < 6:
                    fail(f'malformed hmmsearch tblout row: {line[:160]!r}')
                g = f[0]
                if g in g2v and g2v[g] != ver:
                    fail(f'gene {g} maps to multiple housekeeping domains: {g2v[g]} vs {ver}')
                g2v[g] = ver
                if g not in glen:
                    fail(f'housekeeping gene {g} absent from genes.fna')
        os.remove(tbl)
    write_tsv(os.path.join(cw, 'housekeeping_gene_map.tsv'), HK_COLS,
              [dict(gene_id=g, pfam_version=v) for g, v in sorted(g2v.items())])
    return g2v


def hk_gene_map(p, cw, nice, glen, assets):
    """A1 包装：片段已存在则复用（断点续跑），否则跑注释；重复键/未知域/幽灵基因一律 ABORT。"""
    path = os.path.join(cw, 'housekeeping_gene_map.tsv')
    if not os.path.isfile(path):
        return run_hk_hmmsearch(p, cw, nice, assets, glen)
    _, rows = read_tsv(path, HK_COLS)
    versions = {v for v, _, _ in assets}
    g2v = {}
    for r in rows:
        g, v = r['gene_id'], r['pfam_version']
        if g in g2v:
            fail(f'duplicate housekeeping gene key: {g}')
        if v not in versions:
            fail(f'unknown housekeeping domain in map: {v}')
        if g not in glen:
            fail(f'housekeeping gene {g} absent from genes.fna')
        g2v[g] = v
    return g2v


def ensure_index(p, catalog_w, nice):
    prefix = os.path.join(catalog_w, 'bt2', 'genes')
    if os.path.isfile(prefix + '.1.bt2'):
        return prefix
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    src = os.path.join(catalog_w, 'genes.fna')
    if not os.path.isfile(src):
        fail(f'prerequisite missing: {src}')
    r = subprocess.run(['nice', '-n', str(nice), 'bowtie2-build', '--threads', '1',
                        src, prefix], capture_output=True, text=True)
    if r.returncode != 0 or not os.path.isfile(prefix + '.1.bt2'):
        fail(f'bowtie2-build failed: {r.stderr[-500:]}')
    return prefix


def sam_lines(cmd, log_path):
    """bowtie2 默认模式（不加 -k/-a）SAM 流式；stderr 落日志，stdout 逐行读。"""
    with open(log_path, 'w', encoding='utf-8') as lg:
        pr = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lg, text=True, bufsize=1)
        assert pr.stdout is not None
        for line in pr.stdout:
            yield line
        rc = pr.wait()
    if rc != 0:
        fail(f'bowtie2 exited {rc}; see {log_path}')


def do_one(a):
    t_total_start = time.monotonic()
    p, out, manifest = resolve(a, HERE)
    run = a.one
    nice = need_param(p, 'NICE_LEVEL')
    threads = need_param(p, 'BOWTIE2_THREADS')
    min_reads = as_int(need_param(p, 'RNA_HIT_MIN_READS'), 'RNA_HIT_MIN_READS')
    min_cov = as_float(need_param(p, 'RNA_HIT_MIN_COV_FRAC'), 'RNA_HIT_MIN_COV_FRAC')
    run2sample = sample_run_map(manifest)
    if run not in run2sample:
        fail(f'run not an RNA-Seq row in manifest: {run}')
    sample = run2sample[run]
    sample2wgs = wgs_run_map(manifest)
    wgs = sample2wgs.get(sample)
    if wgs is None:
        fail(f'RNA sample {sample} has no paired WGS run')
    cw = os.path.join(out, 'catalog', wgs)

    _, qc_rows = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    eff_by = {run2sample.get(r['run']): r for r in qc_rows}
    if sample not in eff_by or eff_by[sample] is None:
        fail(f'qc_table has no row for {sample}')
    eff = as_int(eff_by[sample]['effective_mRNA'], 'effective_mRNA')
    flag = eff_by[sample]['qc_flag']
    src = family_source(need_param(p, 'HMM_MANIFEST'))
    families = sorted(src)

    _, dna = read_tsv(os.path.join(out, 'dna_family_matrix.tsv'), MATRIX_COLS)
    dna_idx = {(r['family'], r['sample']): r for r in dna}
    if len(dna_idx) != len(dna):
        fail('duplicate (family,sample) key in dna_family_matrix.tsv')
    _, gmap = read_tsv(os.path.join(out, 'catalog', 'family_gene_map.tsv'), MAP_COLS)
    g2f = {}
    for r in gmap:
        if r['sample'] != sample:
            continue
        g = r['gene_id']
        if g in g2f and g2f[g] != r['family']:
            fail(f'gene {g} maps to multiple families: {g2f[g]} vs {r["family"]} (U1.4)')
        g2f[g] = r['family']
        if r['family'] not in src:
            fail(f'unknown family in gene map: {r["family"]}')

    glen = nuc_lengths(os.path.join(cw, 'genes.fna'))
    # A1 管家域注释（分段计时 t_hmmsearch_annotation；片段存在则复用，不重跑注释）
    t_ann_start = time.monotonic()
    assets = hk_assets(p)
    hk_versions = [v for v, _, _ in assets]
    hk_g2v = hk_gene_map(p, cw, nice, glen, assets)
    t_hmmsearch_annotation = time.monotonic() - t_ann_start
    overlap = set(hk_g2v) & set(g2f)
    t_bowtie2_start = time.monotonic()
    prefix = ensure_index(p, cw, nice)
    work = os.path.join(out, 'work', run)
    r1, r2 = os.path.join(work, 'mrna_1.fq.gz'), os.path.join(work, 'mrna_2.fq.gz')
    for f in (r1, r2):
        if not os.path.isfile(f) or os.path.getsize(f) == 0:
            fail(f'S2 chain-R product missing/empty: {f}')
    if not os.path.isfile(os.path.join(work, '.done')):
        fail(f'S2 work not .done: {work}')

    cmd = ['nice', '-n', str(nice), 'bowtie2', '-p', str(threads),
           '-x', prefix, '-1', r1, '-2', r2]
    asg_path = os.path.join(cw, 'rna_assign_row.tsv')
    tmp = asg_path + '.tmp'
    aligned = unique = ambiguous = unassigned = 0
    reads, covsum = defaultdict(int), defaultdict(float)
    hk_reads = defaultdict(int)      # A2：按 pfam_version 累加，与 115 家族计数完全隔离
    with open(tmp, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=ASG_COLS, delimiter='\t', lineterminator='\n',
                           extrasaction='raise')
        w.writeheader()
        for line in sam_lines(cmd, os.path.join(cw, f'bowtie2_{run}.log')):
            if line.startswith('@'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 11:
                fail(f'malformed SAM row: {line[:160]!r}')
            qname, flagv, rname, mapq, cigar = f[0], int(f[1]), f[2], int(f[4]), f[5]
            if flagv & 0x4:                       # U1.3 未比对
                unassigned += 1
                continue
            aligned += 1
            has_as = any(x.startswith('AS:i:') for x in f[11:])
            if mapq == 0 or not has_as:           # U1.3 歧义（0 是工具语义，非新阈值）
                ambiguous += 1
                continue
            fam = g2f.get(rname)
            if fam is None:                       # 比对上但无家族归属
                # A2：复用同一 SAM 流；到此已满足 U1.3（FLAG&0x4 排除、MAPQ!=0、有 AS:i）
                hv = hk_g2v.get(rname)
                if hv is not None:
                    if not (flagv & 0x40 or flagv & 0x80):
                        fail(f'SAM row without mate bit (U1.1): {line[:160]!r}')
                    gl = glen.get(rname)
                    if gl is None:
                        fail(f'SAM RNAME {rname} absent from genes.fna')
                    if min(1.0, aligned_bases(cigar) / gl) >= min_cov:
                        hk_reads[hv] += 1
                unassigned += 1
                continue
            if flagv & 0x40:
                mate = '/1'
            elif flagv & 0x80:
                mate = '/2'
            else:
                fail(f'SAM row without mate bit (U1.1): {line[:160]!r}')
            gl = glen.get(rname)
            if gl is None:
                fail(f'SAM RNAME {rname} absent from genes.fna')
            cf = min(1.0, aligned_bases(cigar) / gl)
            rid = qname + mate
            w.writerow(dict(read_id=rid, sample=sample, family=fam,
                            gene_id=rname, coverage_frac=fmt6(cf)))
            unique += 1
            reads[fam] += 1
            covsum[fam] += cf
    os.replace(tmp, asg_path)
    t_bowtie2_parse = time.monotonic() - t_bowtie2_start

    # rna_matrix_row.tsv：与 A1 的 100% 档同一命中判据，保证 S6 可复算一致
    rows = []
    for fam in families:
        n = reads.get(fam, 0)
        cov = covsum[fam] / n if n else 0.0
        hit = 1 if (n >= min_reads and cov >= min_cov) else 0
        d = dna_idx.get((fam, sample))
        if d is None:
            fail(f'dna_family_matrix.tsv missing key {(fam, sample)}')
        rows.append(dict(family=fam, sample=sample, DNA_hit=d['DNA_hit'],
                         DNA_abundance=d['DNA_abundance'], RNA_hit=hit, RNA_reads=n,
                         effective_mRNA_reads=eff, qc_flag=flag))
    write_tsv(os.path.join(cw, 'rna_matrix_row.tsv'), MATRIX_COLS, rows)
    write_tsv(os.path.join(cw, 'rna_assignment_qc_row.tsv'), AQC_COLS,
              [dict(run=run, sample=sample, aligned_mates=aligned, unique_mates=unique,
                    ambiguous_mates=ambiguous, unassigned_mates=unassigned)])
    # A2 片段：4 域 × 1 样本；无信号写 0、不省略行；非 PASS 样本不写信号
    write_tsv(os.path.join(cw, 'housekeeping_signal_row.tsv'), HK_SIG_COLS,
              [dict(pfam_version=v, sample=sample,
                    RNA_reads=(hk_reads.get(v, 0) if flag == 'PASS' else 0),
                    qc_flag=flag) for v in hk_versions])
    t_total_s = time.monotonic() - t_total_start
    timing = (f'S5_TIMING run={run} t_hmmsearch_annotation={t_hmmsearch_annotation:.3f}s '
              f't_bowtie2_parse={t_bowtie2_parse:.3f}s t_total_s={t_total_s:.3f}s '
              f'genes_fna_bytes={os.path.getsize(os.path.join(cw, "genes.fna"))} '
              f'hk_overlap_115={len(overlap)}')
    with open(os.path.join(cw, f'bowtie2_{run}.log'), 'a', encoding='utf-8') as lg:
        lg.write(timing + '\n')
    print(f'S5 ONE OK run={run} sample={sample} wgs={wgs} aligned={aligned} '
          f'unique={unique} ambiguous={ambiguous} unassigned={unassigned} '
          f'families_with_reads={len(reads)} RNA_hit_units={sum(1 for r in rows if r["RNA_hit"]==1)} '
          f'hk_signal_domains={sum(1 for v in hk_versions if hk_reads.get(v, 0) > 0)} '
          f'hk_overlap_115={len(overlap)}')
    print(timing)


def aggregate_hk_signal(out, p, run2sample, s2wgs):
    """A3：17 份 housekeeping_signal_row.tsv -> housekeeping_rna_signal.tsv（4 域 × 17 样本 = 68 行）。

    列/单位/缺失语义沿用契约 §16 与预注册补登记 §3.2，已冻结；无信号写 0、不省略行。
    """
    versions = [v for v, _, _ in hk_assets(p)]
    _, qc_rows = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    flags = {run2sample.get(r['run']): r['qc_flag'] for r in qc_rows}
    samples = sorted(set(run2sample.values()))
    rows, seen = [], set()
    for run in sorted(run2sample):
        sample, wgs = run2sample[run], s2wgs[run2sample[run]]
        path = os.path.join(out, 'catalog', wgs, 'housekeeping_signal_row.tsv')
        _, r = read_tsv(path, HK_SIG_COLS)
        if len(r) != len(versions):
            fail(f'housekeeping_signal_row.tsv missing/extra domain rows: {path}')
        for x in r:
            if x['sample'] != sample:
                fail(f'sample mismatch in {path}')
            if x['pfam_version'] not in versions:
                fail(f'unknown housekeeping domain in {path}: {x["pfam_version"]}')
            n = as_int(x['RNA_reads'], f'{path}:RNA_reads')
            if n < 0:
                fail(f'negative RNA_reads in {path}')
            flag = flags.get(sample)
            if flag is None:
                fail(f'qc_table.tsv has no qc_flag for {sample}')
            if str(x['qc_flag']) != str(flag):
                fail(f'qc_flag disagreement in {path}: {x["qc_flag"]} vs qc_table {flag}')
            if flag != 'PASS' and n != 0:
                fail(f'qc_flag != PASS sample written with signal in {path}')
            key = (x['pfam_version'], sample)
            if key in seen:
                fail(f'duplicate (pfam_version,sample) key: {key}')
            seen.add(key)
            rows.append(dict(pfam_version=x['pfam_version'], sample=sample,
                             RNA_reads=n, qc_flag=flag))
    if seen != {(v, s) for v in versions for s in samples}:
        fail('housekeeping_rna_signal.tsv does not cover 4 domains x full sample set')
    write_tsv(os.path.join(out, 'housekeeping_rna_signal.tsv'), HK_SIG_COLS,
              sorted(rows, key=lambda x: (x['pfam_version'], x['sample'])))
    return len(rows)


def do_aggregate(a):
    p, out, manifest = resolve(a, HERE)
    run2sample = sample_run_map(manifest)
    src = family_source(need_param(p, 'HMM_MANIFEST'))
    families, samples = sorted(src), sorted(set(run2sample.values()))
    s2wgs = wgs_run_map(manifest)
    if set(s2wgs) != set(samples):
        fail('WGS/RNA sample sets differ')
    _, dna = read_tsv(os.path.join(out, 'dna_family_matrix.tsv'), MATRIX_COLS)
    dna_idx = {(r['family'], r['sample']): r for r in dna}

    rows, aqcs, seen_runs = [], [], set()
    for run in sorted(run2sample):
        sample, wgs = run2sample[run], s2wgs[run2sample[run]]
        cw = os.path.join(out, 'catalog', wgs)
        _, r = read_tsv(os.path.join(cw, 'rna_matrix_row.tsv'), MATRIX_COLS)
        _, q = read_tsv(os.path.join(cw, 'rna_assignment_qc_row.tsv'), AQC_COLS)
        if len(q) != 1 or q[0]['run'] != run or q[0]['sample'] != sample:
            fail(f'rna_assignment_qc_row.tsv malformed in {cw}')
        for x in r:
            if x['sample'] != sample:
                fail(f'sample mismatch in {cw}/rna_matrix_row.tsv')
        rows.extend(r)
        aqcs.extend(q)
        seen_runs.add(run)
    if seen_runs != set(run2sample):
        fail('RNA run set mismatch between manifest and S5 fragments')

    ridx = {(r['family'], r['sample']): r for r in rows}
    if len(ridx) != len(rows):
        fail('duplicate (family,sample) key in rna_matrix_row fragments')
    if set(ridx) != {(f, s) for f in families for s in samples}:
        fail('rna_matrix_row fragments do not cover 115x17 full cartesian product')
    # 逐键复核与 dna 矩阵一致（DNA 侧列是复用既有实测，不是重算）
    out_rows = []
    for f in families:
        for s in samples:
            r, d = ridx[(f, s)], dna_idx.get((f, s))
            if d is None:
                fail(f'dna_family_matrix.tsv missing key {(f, s)}')
            for c in ('DNA_hit', 'DNA_abundance', 'qc_flag', 'effective_mRNA_reads'):
                if str(r[c]) != str(d[c]):
                    fail(f'DNA/RNA matrix disagreement at {(f, s)} column {c}')
            out_rows.append(dict(family=f, sample=s, DNA_hit=r['DNA_hit'],
                                 DNA_abundance=r['DNA_abundance'], RNA_hit=r['RNA_hit'],
                                 RNA_reads=r['RNA_reads'],
                                 effective_mRNA_reads=r['effective_mRNA_reads'],
                                 qc_flag=r['qc_flag']))
    write_tsv(os.path.join(out, 'rna_family_matrix.tsv'), MATRIX_COLS, out_rows)
    write_tsv(os.path.join(out, 'rna_assignment_qc.tsv'), AQC_COLS,
              [dict(run=q['run'], sample=q['sample'], aligned_mates=q['aligned_mates'],
                    unique_mates=q['unique_mates'], ambiguous_mates=q['ambiguous_mates'],
                    unassigned_mates=q['unassigned_mates']) for q in sorted(aqcs, key=lambda x: x['run'])])

    # rna_read_assignments.tsv 为流式拼接（表头只写一次），不动任何片段
    dst = os.path.join(out, 'rna_read_assignments.tsv')
    tmp = dst + '.tmp'
    n = 0
    with open(tmp, 'w', newline='', encoding='utf-8') as out_fh:
        out_fh.write('\t'.join(ASG_COLS) + '\n')
        for run in sorted(run2sample):
            wgs = s2wgs[run2sample[run]]
            path = os.path.join(out, 'catalog', wgs, 'rna_assign_row.tsv')
            with open(path, encoding='utf-8') as fh:
                hdr = fh.readline().rstrip('\n').split('\t')
                if hdr != ASG_COLS:
                    fail(f'column contract mismatch in {path}: {hdr}')
                for line in fh:
                    out_fh.write(line if line.endswith('\n') else line + '\n')
                    n += 1
    os.replace(tmp, dst)
    hk_n = aggregate_hk_signal(out, p, run2sample, s2wgs)
    print(f'S5 AGGREGATE OK runs={len(aqcs)} matrix={len(out_rows)} '
          f'({len(families)}x{len(samples)}) assignments={n} hk_signal_rows={hk_n}')


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--one', metavar='RNA_RUN')
    g.add_argument('--aggregate', action='store_true')
    a = ap.parse_args()
    if a.one:
        do_one(a)
    else:
        do_aggregate(a)


if __name__ == '__main__':
    run_main(main)
