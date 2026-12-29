# Reproducibility package: detectability of transcriptional realization

**Manuscript:** "Detectability of transcriptional realization for 115 lipid and bile-acid gene families in paired gut metagenomes and metatranscriptomes" (submitted to *Microbiology Spectrum*).

This repository holds the frozen parameters, random seed, analysis scripts, result tables and per-file SHA256 checksums for the descriptive detectability benchmark reported in the manuscript. The package is read-only with respect to upstream results: packaging never modifies an upstream deliverable.

## Contents

- `scripts/` — 17 stage scripts (S4-S9) plus one shared helper (`f1c_common.py`), 18 files in total: gene-catalog probing, family counting, D90 calibration, assessability, the descriptive permutation null and package assembly. S2 inputs and run parameters are recorded in the root-level files listed below.
- Root-level TSV/JSON files — frozen result tables, run manifests, preflight reports and parameter/seed files.
- `S2_输入契约_v0.1_20261209.md` and `F1_预注册口径冻结与数据契约补登记_20261218.md` — frozen input-contract and pre-analysis specification records (in Chinese); both are part of the 38 deliverables.
- `deliverables.sha256` — SHA256 of all **38** reproduction-package deliverables.
- `pack_manifest.json` — package manifest: stage S9, random seed `1128035269`, 38 files plus 1 reference-only asset, parameter-file checksum `433c73c5ce7bf330e060841ef9cd230dd589ecb16762eff0d736c31efd110404`.
- `reference_only.sha256` — checksum of the single reference-only asset `s0/hmm_v0.1_manifest.json`, which is not redistributed here.

## One deliverable is archived outside GitHub

`rna_read_assignments.tsv` (235,203,713 bytes; SHA256 `3b4f81e900ce62831f21822c828ebc7c692f9f50d8446e361cce3413c05dbce3`) exceeds GitHub's 100 MB single-file limit. It is deposited in the Zenodo archive of this package (doi:10.5281/zenodo.25757769) as 24 gzip parts, `rna_read_assignments.tsv.gz.part01`-`rna_read_assignments.tsv.gz.part24` (30,332,408 bytes in total); reassemble with `cat rna_read_assignments.tsv.gz.part* > rna_read_assignments.tsv.gz; gunzip rna_read_assignments.tsv.gz`. Its checksum remains listed in `deliverables.sha256`, so the complete 38-file set is verifiable once the archived copy is retrieved and reassembled. No derived or split copy of this table is distributed in this repository.

## Data sources (all public)

- Primary paired DNA/RNA cohort: **PRJNA541981** (ENA/Sequence Read Archive; Peters et al.).
- Independent paired cohort: **PRJEB62473** (INTEGRATE; ENA).
- 88 Valk HMMs: Zenodo record `10.5281/zenodo.20795554` (v1, CC BY 4.0).
- 27 BileActome HMMs: GitHub `1362996609zby/BileActome`, commit `fd1510b97780a32b44767882ea5ce20da72935d2` (CC BY 4.0); all 27 files match the frozen per-file SHA256 checksums.
- Housekeeping Pfam HMMs via the InterPro/Pfam API.

The third-party 115-HMM panel is **not** redistributed in this repository; obtain it from the two resources above. No restricted or identifying individual-level data are included.

## Reproduction

1. Verify the 37 files present here: `sha256sum -c deliverables.sha256` (the 38th entry, `rna_read_assignments.tsv`, is retrieved from the Zenodo archive first).
2. Software versions and reference checksums are recorded in `s2_run_manifest.json`; the seed and parameter-file checksum are in `pack_manifest.json`.
3. Scripts in `scripts/` follow stage order from S4 through S9 (S2 inputs are supplied as the frozen root-level files); `scripts/s9_pack.py` and `scripts/s9_repro_pack.sh` rebuild the read-only package.
4. All steps are checkpointed and re-runnable. Result tables named in the manuscript are frozen with checksum records; the external-cohort results use an independent output root with the same file and column names.

## Citation and license

Please cite the accompanying manuscript. Analysis code is released under the MIT license (`LICENSE`); derived data are released under a CC0 1.0 waiver (`LICENSE-DATA`). Third-party HMM resources retain their CC BY 4.0 terms. A summary of AI-generated outputs is supplied as supplementary material to the manuscript.

**Zenodo archive DOI:** 10.5281/zenodo.25757769 (concept DOI 10.5281/zenodo.25757768; 50 files; CC0 1.0, open access).
