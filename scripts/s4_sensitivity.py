#!/usr/bin/env python3
"""F1-C · P1 强制配套②：runner-up 家族归属敏感性检验（预注册，结果产出前冻结）。

依据：CW-20261220-01 §5 P1②③（用户 2026-12-20「按 P1 执行」授权）；
      CW-20261218-04 §3.2/§3.3 冻结列结构与 A1/A2/A3；S7 的四估计量定义。
性质：**只读重算**，不改任何契约产物、不重跑 bowtie2/组装/注释、不产生新的估计量主表。
      只回答一个问题：把每个冲突基因从 best-hit 改判为 runner-up family 后，
      DNA_hit / RNA_hit / ADR / CR / state 变动多少，是否触发预写的 P2 升级条件。

为什么可以只读重算：rna_read_assignments.tsv 逐 read 记录了 gene_id 与 coverage_frac，
      家族归属是 gene 层的一次确定性映射；改判归属只需重映射该列再按 A1 的命中判据
      （RNA_HIT_MIN_READS / RNA_HIT_MIN_COV_FRAC）与 S7 的 assessable/state 公式复算，
      不需要任何新的比对计算。

预注册升级触发条件（CW-20261220-01 §5 P1③，先于结果写入）：
  T1  |ΔADR| > 1/(N_PERMUTATIONS+1)  或  |ΔCR| > 1/(N_PERMUTATIONS+1)
      （20 次分层置换的描述性零分布分辨率 ≈ 0.0476；本脚本由 params 推导，不硬编码）
  T2  state 改变的 (family,sample) 单元占比 > STATE_CHANGE_FRAC_TRIGGER = 0.05
      （P1 原文「>5% 家族改变 state」的**预注册解释**：分母取 115×17 全笛卡尔积单元；
        另按家族数给出次要用量，只作报告不触发）
  任一成立 -> 结论对归属规则敏感，必须升级到 P2（多对多映射 + read 层显式歧义）。
  两个阈值均为 P1 授权时冻结的设计判定值；因 s2_params.env 的 SHA 派生 random_seed，
  **不得**把新数值塞进 s2_params.env，故在此显式具名并注明来源。

输入（全部为既有冻结产物，缺任一 ABORT，绝不静默降级）：
  annotation_ambiguity.tsv, catalog/family_gene_map.tsv, s4_params.tsv,
  rna_read_assignments.tsv, dna_family_matrix.tsv, rna_family_matrix.tsv,
  assessability_matrix.tsv, estimators.tsv, d90_by_family.tsv
输出（新增只读方法学产物，不进契约 §17）：
  sensitivity_runner_up.tsv, sensitivity_state_changes.tsv, sensitivity_escalation.tsv
  sensitivity_stratified_report.tsv（契约 §31 / CW-20261223-03：深度×复杂度描述性分层）
新增只读输入：qc_table.tsv（仅核对深度键与 S8 同源同值，见契约 §31）
状态：CW-20261220-03 上传云端资产并做负向闸门回归；**正式运行须待 S5/S6/S7 产物齐套**。
"""
import argparse
import os
from collections import defaultdict

from f1c_common import (add_common_args, as_float, as_int, fail, fmt6, is_na,
                        need_param, family_source, median, read_tsv, resolve,
                        run_main, sample_run_map, write_tsv)

QC_COLS = ['run', 'raw', 'post_trim', 'post_host', 'post_rrna',
           'effective_mRNA', 'rRNA_residual_rate', 'qc_flag']
STRAT_COLS = ['depth_bin', 'complexity_bin', 'n_samples', 'n_conflict_genes',
              'delta_ADR', 'delta_CR', 'state_changed_frac', 'T1', 'T2',
              'baseline_repro_ok', 'merge_reason']
MIN_STRATUM_SAMPLES = 3  # 契约 §31：单元 <3 例合并，不调切点、不换指标
MATRIX_COLS = ['family', 'sample', 'DNA_hit', 'DNA_abundance', 'RNA_hit',
               'RNA_reads', 'effective_mRNA_reads', 'qc_flag']
MAP_COLS = ['gene_id', 'family', 'sample']
PARAM_COLS = ['run', 'sample', 'pair_bytes', 'k_list', 'k_max_reset',
              'contigs', 'N50', 'predicted_genes', 'elapsed_s']
AMB_COLS = ['sample', 'gene_id', 'n_families', 'best_family', 'best_score',
            'runner_up_family', 'runner_up_score', 'family_list']
ASG_COLS = ['read_id', 'sample', 'family', 'gene_id', 'coverage_frac']
D90_COLS = ['family', 'n_calibration_samples', 'N_f_100', 'D90_reads', 'calibratable', 'note']
ASS_COLS = ['family', 'sample', 'DNA_hit', 'RNA_hit', 'effective_mRNA_reads',
            'D90_reads', 'qc_flag', 'positive_control_ok', 'assessable', 'state']
EST_COLS = ['estimator', 'value', 'n_numerator', 'n_denominator', 'stratum', 'note']
REPORT_COLS = ['metric', 'baseline', 'alternative', 'abs_delta', 'threshold', 'trigger', 'note']
STATE_COLS = ['family', 'sample', 'baseline_state', 'alternative_state']
ESC_COLS = ['decision', 'reason', 'n_conflict_genes', 'delta_ADR', 'delta_CR',
            'state_changed_frac', 'threshold_resolution', 'threshold_state_frac']

# P1③ 预写的设计判定值（非 s2_params.env 参数，改动须走设计变更）
STATE_CHANGE_FRAC_TRIGGER = 0.05
REPRO_TOL = 1e-6  # 仅用于核验「基线复算 == 已产出估计量」（%.6f 存储精度）
HERE = os.path.dirname(os.path.abspath(__file__))


def ratio(num, den):
    return (num / den if den else None)


def state_of(dh, rh, assessable):
    """与 s7_assess.py 完全同式（不可自行改判据）。"""
    if dh == 1 and rh == 1:
        return 'consistent'
    if dh == 1 and rh == 0:
        return 'candidate_silenced' if assessable else 'below_LOD'
    if dh == 0 and rh == 1:
        return 'annotation_gap'
    return 'uninformative'


def build_matrices(g2f, assignments, predicted_genes, min_reads, min_cov,
                   families, samples, eff, flag, d90):
    """按唯一 gene→family 映射复算 DNA_hit / RNA_hit / assessable / state / ADR / CR。"""
    gene_count = defaultdict(int)
    for (s, _g), f in g2f.items():
        gene_count[(f, s)] += 1
    reads, covsum = defaultdict(int), defaultdict(float)
    for r in assignments:
        f = g2f.get((r['sample'], r['gene_id']))
        if f is None:
            fail(f'assignment gene has no family mapping: {(r["sample"], r["gene_id"])}')
        key = (f, r['sample'])
        reads[key] += 1
        covsum[key] += as_float(r['coverage_frac'], 'coverage_frac')
    units = {}
    for f in families:
        for s in samples:
            key = (f, s)
            dh = 1 if gene_count[key] > 0 else 0
            n = reads.get(key, 0)
            cov = covsum[key] / n if n else 0.0
            rh = 1 if (n >= min_reads and cov >= min_cov) else 0
            d90v = d90.get(f)
            assessable = 1 if (dh == 1 and flag[s] == 'PASS' and d90v is not None
                               and eff[s] >= d90v) else 0
            units[key] = dict(DNA_hit=dh, RNA_hit=rh, assessable=assessable,
                              state=state_of(dh, rh, assessable))
    dp = [u for u in units.values() if u['DNA_hit'] == 1]
    assess = [u for u in units.values() if u['assessable'] == 1]
    adr = ratio(len(assess), len(dp))
    cr = ratio(sum(u['RNA_hit'] for u in assess), len(assess))
    return units, adr, cr


def stratified_report(eff, predicted, samples, families, g2f, alt, asg,
                      min_reads, min_cov, flag, d90, b_units, a_units, amb,
                      resolution, baseline_repro_ok):
    """契约 §31：深度×复杂度 2×2 描述性分层报告。

    纯新增：复用同一 build_matrices 与同一预注册阈值，只作描述性标记，
    不改全局 T1/T2/decision、不做多重比较、不出 p 值、不调切点。
    """
    if not samples:
        fail('no samples for stratified report')
    m_depth = median([eff[s] for s in samples])
    m_pred = median([predicted[s] for s in samples])
    if m_depth is None or m_pred is None:
        fail('stratification median undefined')
    cells = defaultdict(list)
    for s in samples:
        if s not in eff or s not in predicted:
            fail(f'stratification key missing for sample {s}')
        d = 'low' if eff[s] <= m_depth else 'high'
        c = 'low' if predicted[s] <= m_pred else 'high'
        cells[(d, c)].append(s)
    merged, reasons = defaultdict(list), defaultdict(list)
    for (d, c), ss in sorted(cells.items()):
        if len(ss) < MIN_STRATUM_SAMPLES:
            key = (d, 'unstratified_complexity')
            merged[key].extend(ss)
            reasons[key].append(f'merged({d}/{c},n={len(ss)})<{MIN_STRATUM_SAMPLES}')
        else:
            merged[(d, c)].extend(ss)
    amb_n = defaultdict(int)
    for r in amb:
        amb_n[r['sample']] += 1
    rows = []
    for (d, c), ss in sorted(merged.items()):
        us = sorted(ss)
        _bu, b_adr, b_cr = build_matrices(g2f, asg, predicted, min_reads, min_cov,
                                          families, us, eff, flag, d90)
        _au, a_adr, a_cr = build_matrices(alt, asg, predicted, min_reads, min_cov,
                                          families, us, eff, flag, d90)
        d_adr = None if (b_adr is None or a_adr is None) else a_adr - b_adr
        d_cr = None if (b_cr is None or a_cr is None) else a_cr - b_cr
        n_keys = len(families) * len(us)
        n_changed = sum(1 for f in families for s in us
                        if b_units[(f, s)]['state'] != a_units[(f, s)]['state'])
        sfrac = ratio(n_changed, n_keys)
        t1 = ((d_adr is not None and abs(d_adr) > resolution)
              or (d_cr is not None and abs(d_cr) > resolution))
        t2 = sfrac is not None and sfrac > STATE_CHANGE_FRAC_TRIGGER
        rows.append(dict(
            depth_bin=d, complexity_bin=c, n_samples=len(us),
            n_conflict_genes=sum(amb_n[s] for s in us),
            delta_ADR=fmt6(d_adr), delta_CR=fmt6(d_cr),
            state_changed_frac=fmt6(sfrac),
            T1=('YES_DESCRIPTIVE' if t1 else 'NO')
               if (d_adr is not None or d_cr is not None) else 'NA',
            T2=('YES_DESCRIPTIVE' if t2 else 'NO') if sfrac is not None else 'NA',
            baseline_repro_ok=baseline_repro_ok,
            merge_reason=';'.join(reasons[(d, c)]) if reasons[(d, c)] else 'none'))
    return rows


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    a = ap.parse_args()
    p, out, manifest = resolve(a, HERE)

    run2sample = sample_run_map(manifest)
    src = family_source(need_param(p, 'HMM_MANIFEST'))
    families, samples = sorted(src), sorted(set(run2sample.values()))
    if len(src) != as_int(need_param(p, 'HMM_EXPECTED_TOTAL'), 'HMM_EXPECTED_TOTAL'):
        fail('HMM manifest family count != HMM_EXPECTED_TOTAL')
    min_reads = as_int(need_param(p, 'RNA_HIT_MIN_READS'), 'RNA_HIT_MIN_READS')
    min_cov = as_float(need_param(p, 'RNA_HIT_MIN_COV_FRAC'), 'RNA_HIT_MIN_COV_FRAC')
    resolution = 1.0 / (as_int(need_param(p, 'N_PERMUTATIONS'), 'N_PERMUTATIONS') + 1)

    _, amb = read_tsv(os.path.join(out, 'annotation_ambiguity.tsv'), AMB_COLS)
    _, gmap = read_tsv(os.path.join(out, 'catalog', 'family_gene_map.tsv'), MAP_COLS)
    _, params = read_tsv(os.path.join(out, 's4_params.tsv'), PARAM_COLS)
    _, asg = read_tsv(os.path.join(out, 'rna_read_assignments.tsv'), ASG_COLS)
    _, dna = read_tsv(os.path.join(out, 'dna_family_matrix.tsv'), MATRIX_COLS)
    _, rna = read_tsv(os.path.join(out, 'rna_family_matrix.tsv'), MATRIX_COLS)
    _, ass = read_tsv(os.path.join(out, 'assessability_matrix.tsv'), ASS_COLS)
    _, est = read_tsv(os.path.join(out, 'estimators.tsv'), EST_COLS)
    _, d90rows = read_tsv(os.path.join(out, 'd90_by_family.tsv'), D90_COLS)

    predicted = {r['sample']: as_int(r['predicted_genes'], 'predicted_genes') for r in params}
    if sorted(predicted) != samples:
        fail('s4_params.tsv sample set != RNA sample set')
    eff, flag, d90 = {}, {}, {}
    for r in rna:
        eff[r['sample']] = as_int(r['effective_mRNA_reads'], 'effective_mRNA_reads')
        flag[r['sample']] = r['qc_flag']
    # 契约 §31：分层深度键须与 s8_permutation.py 的 qc_table.effective_mRNA 同源同值
    _, qc = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    qc_eff = {}
    for r in qc:
        s = run2sample.get(r['run'])
        if s is None:
            fail(f'qc_table run has no RNA-Seq manifest row: {r["run"]}')
        qc_eff[s] = as_int(r['effective_mRNA'], 'effective_mRNA')
    for s in samples:
        if qc_eff.get(s) != eff.get(s):
            fail(f'depth key mismatch (qc_table vs rna_family_matrix) at {s}; '
                 'stratification not comparable with S8')
    for r in d90rows:
        d90[r['family']] = None if is_na(r['D90_reads']) else as_int(r['D90_reads'], 'D90_reads')
    base_units = {(r['family'], r['sample']): r for r in ass}
    base_dna = {(r['family'], r['sample']): r for r in dna}
    base_rna = {(r['family'], r['sample']): r for r in rna}
    keys = {(f, s) for f in families for s in samples}
    for name, idx in (('assessability_matrix', base_units), ('dna_family_matrix', base_dna),
                      ('rna_family_matrix', base_rna)):
        if set(idx) != keys:
            fail(f'{name}.tsv key set != {len(families)}x{len(samples)} full cartesian product')

    g2f = {(r['sample'], r['gene_id']): r['family'] for r in gmap}
    if len(g2f) != len(gmap):
        fail('duplicate (sample, gene_id) in family_gene_map.tsv (map integrity)')

    # ---- 基线复算一致性核验：实现若与 S4/S5/S7 不一致，绝不能据此下升级结论 ----
    b_units, b_adr, b_cr = build_matrices(g2f, asg, predicted, min_reads, min_cov,
                                          families, samples, eff, flag, d90)
    for k in sorted(keys):
        b, u, d, r = base_units[k], b_units[k], base_dna[k], base_rna[k]
        if (as_int(u['DNA_hit'], 'DNA_hit') != as_int(d['DNA_hit'], 'DNA_hit')
                or as_int(u['RNA_hit'], 'RNA_hit') != as_int(r['RNA_hit'], 'RNA_hit')
                or u['state'] != b['state']
                or u['assessable'] != as_int(b['assessable'], 'assessable')):
            fail(f'baseline reproduction mismatch at {k}; sensitivity cannot be trusted')
    est_idx = {(r['estimator'], r['stratum']): r for r in est}
    for name, stratum, val in (('ADR', 'all', b_adr), ('CR', 'assessable_only', b_cr)):
        row = est_idx.get((name, stratum))
        got = None if row is None or is_na(row['value']) else as_float(row['value'], f'{name} value')
        if (got is None) != (val is None) or (got is not None and abs(got - val) > REPRO_TOL):
            fail(f'baseline {name} reproduction mismatch: estimators.tsv={got}, recomputed={val}')

    # ---- runner-up 改判：严格核对每个冲突基因的 best_family 后才替换 ----
    alt = dict(g2f)
    for r in amb:
        k = (r['sample'], r['gene_id'])
        if k not in alt or alt[k] != r['best_family']:
            fail(f'ambiguity row disagrees with produced map at {k}: '
                 f'{alt.get(k)} vs {r["best_family"]}')
        alt[k] = r['runner_up_family']
    a_units, a_adr, a_cr = build_matrices(alt, asg, predicted, min_reads, min_cov,
                                          families, samples, eff, flag, d90)

    changed = [(f, s, base_units[(f, s)]['state'], a_units[(f, s)]['state'])
               for f in families for s in samples
               if base_units[(f, s)]['state'] != a_units[(f, s)]['state']]
    state_frac = ratio(len(changed), len(keys))
    n_dna_change = sum(1 for k in keys if b_units[k]['DNA_hit'] != a_units[k]['DNA_hit'])
    n_rna_change = sum(1 for k in keys if b_units[k]['RNA_hit'] != a_units[k]['RNA_hit'])
    fam_changed = len({f for f, _s, _b, _x in changed})
    d_adr = None if (b_adr is None or a_adr is None) else a_adr - b_adr
    d_cr = None if (b_cr is None or a_cr is None) else a_cr - b_cr
    t1 = ((d_adr is not None and abs(d_adr) > resolution)
          or (d_cr is not None and abs(d_cr) > resolution))
    t2 = state_frac is not None and state_frac > STATE_CHANGE_FRAC_TRIGGER
    decision = 'ESCALATE_TO_P2' if (t1 or t2) else 'NO_ESCALATION'
    reason = ('T1 estimator shift exceeds permutation resolution'
              if t1 else ('T2 state changes exceed 5% of units' if t2
                          else 'both T1 and T2 below pre-registered triggers'))

    rows = []
    def add(metric, b, x, delta, threshold, trigger, note):
        rows.append(dict(metric=metric, baseline=fmt6(b) if isinstance(b, float) else b,
                         alternative=fmt6(x) if isinstance(x, float) else x,
                         abs_delta=fmt6(abs(delta)) if isinstance(delta, (int, float)) else 'NA',
                         threshold=fmt6(threshold) if isinstance(threshold, float) else (threshold or 'NA'),
                         trigger=trigger, note=note))
    add('ADR', b_adr, a_adr, d_adr, resolution, 'YES' if (d_adr is not None and abs(d_adr) > resolution) else 'NO',
        'T1: descriptive permutation resolution; not a significance claim')
    add('CR', b_cr, a_cr, d_cr, resolution, 'YES' if (d_cr is not None and abs(d_cr) > resolution) else 'NO',
        'T1: conditional on assessable units')
    add('DNA_hit_units', sum(1 for k in keys if b_units[k]['DNA_hit'] == 1),
        sum(1 for k in keys if a_units[k]['DNA_hit'] == 1), n_dna_change, 'NA', 'INFO',
        'units whose DNA_hit flips')
    add('RNA_hit_units', sum(1 for k in keys if b_units[k]['RNA_hit'] == 1),
        sum(1 for k in keys if a_units[k]['RNA_hit'] == 1), n_rna_change, 'NA', 'INFO',
        'units whose RNA_hit flips')
    add('state_changed_units', 0, len(changed), len(changed), 'NA', 'INFO',
        f'of {len(keys)} units')
    add('state_changed_frac', 0.0, state_frac, state_frac, STATE_CHANGE_FRAC_TRIGGER,
        'YES' if t2 else 'NO', 'T2: pre-registered denominator = full cartesian units')
    add('families_with_state_change', 0, fam_changed, fam_changed, 'NA', 'INFO',
        f'of {len(families)} families; secondary report only, not a trigger')
    add('reassigned_genes', 0, len(amb), len(amb), 'NA', 'INFO',
        'one conflict gene -> one runner-up family')

    write_tsv(os.path.join(out, 'sensitivity_runner_up.tsv'), REPORT_COLS, rows)
    write_tsv(os.path.join(out, 'sensitivity_state_changes.tsv'), STATE_COLS,
              [dict(family=f, sample=s, baseline_state=b, alternative_state=x)
               for f, s, b, x in changed])
    write_tsv(os.path.join(out, 'sensitivity_escalation.tsv'), ESC_COLS,
              [dict(decision=decision, reason=reason, n_conflict_genes=len(amb),
                    delta_ADR=fmt6(d_adr), delta_CR=fmt6(d_cr),
                    state_changed_frac=fmt6(state_frac),
                    threshold_resolution=fmt6(resolution),
                    threshold_state_frac=fmt6(STATE_CHANGE_FRAC_TRIGGER))])
    strat_rows = stratified_report(eff, predicted, samples, families, g2f, alt, asg,
                                   min_reads, min_cov, flag, d90, b_units, a_units,
                                   amb, resolution, 'PASS')
    write_tsv(os.path.join(out, 'sensitivity_stratified_report.tsv'), STRAT_COLS, strat_rows)
    print(f'SENSITIVITY STRATIFIED strata={len(strat_rows)} '
          f'samples={sum(r["n_samples"] for r in strat_rows)} '
          f'depth_median={fmt6(median([eff[s] for s in samples]))} '
          f'complexity_median={fmt6(median([predicted[s] for s in samples]))}')
    print(f'SENSITIVITY DONE conflict_genes={len(amb)} DNA_hit_changes={n_dna_change} '
          f'RNA_hit_changes={n_rna_change} ADR {fmt6(b_adr)}->{fmt6(a_adr)} '
          f'CR {fmt6(b_cr)}->{fmt6(a_cr)} state_changes={len(changed)}/{len(keys)} '
          f'({fmt6(state_frac)}) resolution={fmt6(resolution)} T1={t1} T2={t2}')
    print(decision + ': ' + reason)


if __name__ == '__main__':
    run_main(main)
