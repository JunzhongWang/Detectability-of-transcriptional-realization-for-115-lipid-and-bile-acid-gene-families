# Reproducibility card

Generated 2026-12-30 from the frozen 38-deliverable reproduction package. This card is a **read-only map** of how to rebuild the descriptive results from public inputs; it adds no new deliverable, changes no result, and does not authorize the deletion of any cloud volume.

- Repository: https://github.com/JunzhongWang/Detectability-of-transcriptional-realization-for-115-lipid-and-bile-acid-gene-families
- Frozen data/code archive: doi:10.5281/zenodo.25757769 (concept doi:10.5281/zenodo.25757768)
- Checksum ledger: `deliverables.sha256` (38 entries); package manifest: `pack_manifest.json`
- Deletion-gate interpretation: `F1_卷保留与G-DELETE删除闸门_20261209.md` §13 (retention through revision closure + explicit user approval; `G-DELETE HOLD` unchanged)

## 1. Software and reference versions

| Component | Exact version / identifier | Evidence |
|---|---|---|
| fastp | `fastp 0.23.4` | `s2_run_manifest.json` (captured at runtime) |
| bowtie2 | `/usr/bin/bowtie2-align-s version 2.5.2` | `s2_run_manifest.json` |
| HMMER / hmmscan | `# HMMER 3.4 (Aug 2023); http://hmmer.org/` | `s2_run_manifest.json` |
| MEGAHIT | `megahit 1.2.9-5` (MEGAHIT v1.2.9) | S2 input contract, tool-installation record |
| Prodigal | `prodigal 1:2.6.3-6` (V2.6.3), `-p meta` | S2 input contract, tool-installation record |
| rRNA reference | sortmerna v8.0.2 release `smr_v6.0.2_{fast,default,sensitive}_db.fasta.gz`; default is the primary reference; indexed with `bowtie2-build --threads 1` | `s2_params.env`, `s2_run_manifest.json` (gz SHA256 `9d14ff807d81eb579248c41ea0af6c4c15d1c60154b40bdf8a2e9a16a7de7105`) |
| HMM panel | 115 HMMs = 88 (Valk, `--cut_ga`) + 27 (BileActome, `E <= 1e-3`); manifest `s0/hmm_v0.1_manifest.json` (reference-only, not redistributed) | `s2_params.env`, `reference_only.sha256` |
| GT-Pro database | `20190723_881species` (name recorded in P1 stage logs) | P1 stage log filenames |
| DIAMOND (P1 upstream) | `diamond version 2.1.9` | read from `i-0c600f882a3945150` during the authorized 2026-12-30 read-only startup; the binary resides on the 60 GiB root volume, which is retained |

Python side: pandas / numpy (no version pinned in the frozen pack). Randomness is isolated in S8 via `random.Random(seed)` with the seed below; `f1c_common.deterministic_u` uses SHA256 rather than an RNG, so it is cross-platform reproducible.

## 2. Pre-registered parameters

Source: `s2_params.env` (SHA256 `433c73c5ce7bf330e060841ef9cd230dd589ecb16762eff0d736c31efd110404`, also `pack_manifest.json:params_sha256`).

| Parameter | Value |
|---|---|
| `QC_MIN_EFFECTIVE_MRNA_READS` | `1000000` |
| `RNA_HIT_MIN_READS` | `5` |
| `RNA_HIT_MIN_COV_FRAC` | `0.10` |
| `D90_TARGET_FRAC` | `0.90` |
| `DOWNSAMPLE_LEVELS` | `100 50 25 10 5` |
| `N_PERMUTATIONS` | `20` |
| `HMM88_MODE` | `--cut_ga` |
| `HMM27_EVALUE` | `1e-3` |
| `BAIE_SCORE_MIN` | `50` |
| `RRNA_ALIGN_MODE` | `--very-sensitive-local` |
| `MAX_PARALLEL` | `2` |
| `NICE_LEVEL` | `15` |
| `FASTP_THREADS` | `1` |
| `BOWTIE2_THREADS` | `1` |
| `HMM_EXPECTED_88` | `88` |
| `HMM_EXPECTED_27` | `27` |
| `HMM_EXPECTED_TOTAL` | `115` |

Random seed: `1128035269` (from `s2_seed.env`), derived as `int(sha256(s2_params.env)[:8],16)`; any change to the parameter snapshot changes the seed and requires re-approval. CPU discipline is part of the frozen design: `MAX_PARALLEL=2`, `nice -n 15`, explicit `-w 1` / `-p 1` rather than tool defaults, per-sample resume, and a load check 60 s after launch.

## 3. Public input sources

| Source | Content | Retrieval |
|---|---|---|
| `sra-pub-run-odp` (SRA S3 Open Data, anonymous, ~57 MB/s in us-east-1) | 50 P1 SRA runs, 344 G cap | P1 cloud-stage log; ENA direct link (~158 KB/s) was abandoned |
| `ftp.sra.ebi.ac.uk` via `s0/f1c_fastq_manifest.tsv` | primary cohort: 68 FASTQ files / 34 runs, 158.56 GiB hard upper bound, per-file md5 in the manifest | `https_url`, `fastq_md5` columns |
| `ftp.sra.ebi.ac.uk` via `stage2/stage2_fastq_manifest.tsv` | external cohort: 68 FASTQ files / 34 runs | `https_url`, `fastq_md5`, `download_status` columns |
| UCSC hg38 | host index (6 `.bt2` files) | built in the P1 cloud stage |
| uhgp-90 / 115 HMM panel | gene-family annotation | Valk88 Zenodo doi:10.5281/zenodo.20795554; BileActome27 commit-pinned GitHub repository |

The 1 TB cloud volume is only a scratch disk for these public inputs and regenerable intermediates. Re-downloading 1 TB over the same-region S3 path takes about 5 h; the historical full pipeline took 3-4 days. Ten upstream input tables that are **not** part of the 38-item public pack (annotation ambiguity, gene-to-family map, decoy hits, 115-HMM manifest, runner-up sensitivity outputs and the external saturation curve) were salvaged cloud-internally to the 30 GiB volume and locally on 2026-12-30, md5-identical across source / 30 GiB volume / local; see section 5.1.

## 4. Rerun order

Stage scripts are frozen in `scripts/` (18 entries listed in `deliverables.sha256`, including `f1c_common.py`). Run in this order; each stage consumes the previous stage's frozen tables and never modifies an upstream deliverable.

1. **S2** — QC / host depletion / rRNA residual (`s2_params.env`, `qc_table.tsv`, `s2_run_manifest.json`)
2. **S3** — technical positive-control gate (`s3_s3_control_report.tsv`, `housekeeping_rna_signal.tsv`)
3. **S4** — assembly + gene catalog (`s4_*.sh`, `s4_aggregate.py`, `s4_sensitivity.py`, `s4_params.tsv`)
4. **S5** — family counting + RNA read assignments (`s5_*.sh`, `s5_count.py`)
5. **S6** — D90 calibration (`s6_d90.py`, `d90_by_family.tsv`, `saturation_curve.tsv`)
6. **S7** — assessability matrix + ADR/CR/AGR + stratified report (`s7_assess.py`)
7. **S8** — 20 depth-stratified label permutations (`s8_permutation.py`)
8. **S9** — read-only package assembly (`s9_pack.py`, `s9_repro_pack.sh`)

## 5. Script-level recomputation dry-run (2026-12-30)

`p0_repro_dryrun_20261230.py` (single process, `nice -n 15`, read-only) independently rebuilt the chain from the frozen public pack, without any cloud call:

- all **38** deliverables matched their SHA256; `pack_manifest.json` seed / n_files consistent;
- `dna_family_matrix.tsv` + `rna_family_matrix.tsv` + `d90_by_family.tsv` + `qc_table.tsv` -> `assessability_matrix.tsv`: **1955 rows x 7 columns identical**;
- ADR / CR / AGR and all non-NA stratified ADR values reproduced exactly;
- **20/20** permutation `CR_null` values reproduced exactly with seed `1128035269`; min_resolution and CR_observed reproduced.
- Result: **20 PASS / 0 FAIL**; main text has 28 distinct six-decimal values (69 tokens).

**Historical baseline, SUPERSEDED by the 2026-12-30 upstream-chain verification (section 5.1); current coverage is 28/28.** Coverage at the first dry-run was 18/28, an honest boundary rather than a pass mark. Independently recomputed values: `0.000000`, `0.025342`, `0.047619`, `0.108925`, `0.568627`, `0.638336`, `0.641001`, `0.706044`, `0.709531`, `0.709632`, `0.709720`, `0.713450`, `0.777778`, `0.829341`, `0.845309`, `0.849301`, `0.853868`, `0.900804`.

The following 10 values are **not** derivable from the 38-item public pack; they come from S4 sensitivity outputs, external-cohort D90 tables and the two-cohort saturation-curve family sets that live in the supplementary PDF / local archive. Reviewers asking to recompute these require the upstream step, not just this pack:

```
0.002128 0.003773 0.019257 0.072464 0.086445 0.104348 0.667314 0.728889 0.845528 0.920792
```

Specifically, `0.920792 = 93/101` needs the external-cohort saturation table; the primary pack has 100 families / 69 detected / 68 calibratable. `0.667314` is the external/primary D90 ratio median, whose 63-row detail is carried in supplementary Table S7 rather than the Zenodo record. These gaps are recorded here rather than back-filled by copying manuscript text.

### 5.1 Upstream-chain verification (2026-12-30, v2)

The ten values listed above are still **not derivable from the 38-item public pack alone**; they need the ten upstream input tables salvaged in section 3. That chain has now been exercised on the local machine with the **unmodified original** `scripts/s4_sensitivity.py` (only `HMM_MANIFEST` was re-pointed in a working copy of `s2_params.env`):

- all four regenerated `sensitivity_*.tsv` outputs are **byte-identical** to the cloud-original copies;
- `0.920792` (93/101 family-set Jaccard) and `0.667314` (median of the 63 D90 ratios) were recomputed from local frozen tables alone;
- the remaining eight values were recomputed by the original script: `0.002128`, `0.003773`, `0.019257`, `0.072464`, `0.086445`, `0.104348`, `0.728889`, `0.845528`;
- **10/10 values reproduce exactly**, so coverage of the main text's 28 distinct six-decimal values is **28/28**;
- per-file md5 of 321 archived files matches between the local archive and the 30 GiB cloud volume (two independent locations), and the 10 salvaged inputs match between the 1 TB source, the 30 GiB volume and local; the 321 files also still match the 12-27 SHA256 ledger;
- verification result: **23 PASS / 0 FAIL** (`p0_b_upstream_verify_log_20261230.json`, `p0_md5_dual_location_20261230.json`).

This establishes that the A/B-class recomputation path is exercised, not merely described. It does **not** authorize deletion of any cloud volume: the gate is still `G-DELETE HOLD` (see `F1_卷保留与G-DELETE删除闸门_20261209.md` §13 and §14).

## 6. Checksum catalogue (38 deliverables)

| File | SHA256 |
|---|---|
| `s2_run_manifest.json` | `e45f2ad57de5784b713be3a470aa0c5e7054c97611c6d97da7ad96b748cc42a0` |
| `s2_preflight_report.tsv` | `ae096edb2361b33b451acf6939495cfaf6a072f3238b63a1ffddde24779315b6` |
| `qc_table.tsv` | `a42a0d481604f58aeb5d41efc241f3bbc7612e77e93ae9f6abbc0fbc899b8422` |
| `dna_family_matrix.tsv` | `a9a01222b6d0ef4ddedca58912ece5add06bfe1dfa1e81a7b0c6d41855067f92` |
| `rna_family_matrix.tsv` | `2ab949e1399fe731a00826fffc8410bac9cc2de88b6863ed4e4cae693eac72fd` |
| `rna_read_assignments.tsv` | `3b4f81e900ce62831f21822c828ebc7c692f9f50d8446e361cce3413c05dbce3` |
| `housekeeping_rna_signal.tsv` | `f9930dc314f315ac6b3c4681109687cc55dd5bb90c09a01208b8f5e7f52a0f1d` |
| `d90_by_family.tsv` | `9723df2cabf9892f8e05497caa50a04923c4cc0a986be38a8cc3780a1141ddbd` |
| `saturation_curve.tsv` | `772d84c43c93da7dceb55acb8f7a04de8a2d4387b9a4dd235aa1ba60d177d423` |
| `assessability_matrix.tsv` | `c86758c41be9712ef2ce782c43472847acf76c592df2de88f6fda7818915938b` |
| `estimators.tsv` | `38f159cb5383bd1113c1d68d33a0f621742c044873a464ec7674e185023b5134` |
| `stratified_report.tsv` | `d569267aaa58e94836e8a929285d56eaed350529da06e3bac8444d1b47d6635d` |
| `failure_list.tsv` | `6260d20f17e0e5f5827fe543bd642d974b2bc34529b6225cffc385481b2877ac` |
| `permutation_null.tsv` | `d940b0fe7887dab2cd75aebae786b253a4af3d01f05443dd39cc8a2f0bdd3563` |
| `permutation_summary.tsv` | `acde1a30f970d6f94e69289e5867ded1cf5d883e56053a2ab2b91a3df51bd7a9` |
| `s3_s3_control_report.tsv` | `0911764f4890cdf53caa6b6634b5886dbf7e294759cdcb2845c14c1dff6f8867` |
| `s2_params.env` | `433c73c5ce7bf330e060841ef9cd230dd589ecb16762eff0d736c31efd110404` |
| `s2_seed.env` | `e8d29785603b3bb753b47c39365a7428e5e6087a7e72977a07e27a4f0f808757` |
| `S2_输入契约_v0.1_20261209.md` | `ad90b236f76c9c2b0280556db53db5893cb0501e5aadd98bdf774064e7d34e1a` |
| `F1_预注册口径冻结与数据契约补登记_20261218.md` | `8f5def402156c69e33aec8369b3727b7602f7d033a5d0c2286b61cf50aeebf86` |
| `scripts/f1c_common.py` | `dbc282d2f6153bd7d4623f71ae22edb3e6ecc6ec662f03adf71fa09aba7e469c` |
| `scripts/s4_aggregate.py` | `669d3aefbd77886e2359ca1d0f3e9e517dcf25f1eb9d81a793d35d15be8980f5` |
| `scripts/s4_assembly_probe.sh` | `238d5b1ded56ec4a0abdcb6467e0b685b82f1bdddc4d3afc053a8d5ed3a0ee27` |
| `scripts/s4_gene_catalog.sh` | `bbbf14a51603d16b2a80a4961c27ecc04f14cae2140db780d200e79beaed3142` |
| `scripts/s4_one.sh` | `483a94345e26de7eb7723351c8815c9b7967ee5c76a094735adb975de9b0269a` |
| `scripts/s4_resume.sh` | `1b76d61955c98650e65028fdd2e55597111878fc5959fddce01f34bad88c52e0` |
| `scripts/s4_sensitivity.py` | `69b600dc99c331e4917e6dae9512adceebe3b77f2cda4eb4940cfa61a28e7c94` |
| `scripts/s5_count.py` | `af2814bb04ec61427c856bfbc3ba5b8efcb0ad32182e1d56d2edfb1347d8680c` |
| `scripts/s5_remaining.sh` | `488245240be7436806ec2715d466215e84549006a58310440169177ed4b7fce1` |
| `scripts/s5_rna_mapping.sh` | `8d64eba141f32ddaf4433401dc20458f3289d08a75169bf3bf6ffc7e7656d697` |
| `scripts/s6_d90.py` | `ce0dd6a347af50d241a3c8fa6e7cdc4d1619aa23d9488f218f8c2314a36d5fc6` |
| `scripts/s6_d90.sh` | `4dd73f3b64e8e72ba21f07d2ca1efcaa7655973a2243cdfab9090035c6733858` |
| `scripts/s7_assess.py` | `075a1eac3732c394266249975f3aef822154dd396f2b6530fa214fe488edf42f` |
| `scripts/s7_assessability.sh` | `e8004515ba43d3a932ffe82fbec1a6dc2cb4ffea89d2670f18532cb1eb9aa341` |
| `scripts/s8_permutation.py` | `8c26c7831182872329fe8062dc7e79932463fd7313c2d7cf8814866b8d96a006` |
| `scripts/s8_permutation.sh` | `f8a814088bb7cd35a94fe4bb5fff376080b80360e2af5fe62d09b7c498e7bd30` |
| `scripts/s9_pack.py` | `2ce5b57e1480756338a95bfd5557690b2b7fd8971543f7f3b8d1c17438961080` |
| `scripts/s9_repro_pack.sh` | `f83abe700976fb4f69bbea44fb1317d4bccba02dc7516b695bb7eed8ec79023f` |

## 7. Scope

This card does not modify the manuscript, the 38 frozen deliverables, the published Zenodo record (doi:10.5281/zenodo.25757769), or any AWS tag/resource. A published Zenodo record cannot be appended to; any reviewer-driven new table must be released as a new version under the concept doi, leaving the current DOI in the Data availability statement valid. The authorized 2026-12-30 startup was read-only for software versions and performed a cloud-internal salvage of ten upstream input tables; it did not detach or delete any volume, change any tag, modify the gate state, or alter the manuscript and the 38 frozen deliverables.
