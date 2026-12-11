# Replication study

Can the cleaned-up code, run in a fresh container, reproduce the leakage experiment (`leakage_20261210_121533`)?

**Verdict: yes.**
- **Data and features:** the rebuilt triplets, targets and encodings are byte-identical to the published ones.
- **Scores:** a rerun with a new seed reproduces every headline score to within 0.008. It also reproduces every paired leak comparison.
- **Least stable result:** the per-gene link between leak gain and the between-patient variance share.

**Setup.**
- **Image:** `st_predict:leakage`, built from the repo's `Dockerfile` and `environment.yml`.
- **Run with:** `replication/run.sh r1|r23|r4`, on Docker 29 with the NVIDIA runtime and one RTX 2060 SUPER.
- **Inputs:** the raw downloads, the published triplets and the published caches, all mounted read-only.
- **Outputs:** `results/replication/`.

## R1: phase 1 from the raw downloads

Eight sections, two from each source, were rebuilt from the raw files and compared file by file with the triplets the experiment used.

| Source | Sections | Spots | Identical |
|---|---|---|---|
| Legacy ST (HEST-1k) | SPA100 (He et al.), SPA119 (HER2ST) | 1,205 | all files |
| HEST Visium, no patient label | TENX13, NCBI776 | 8,782 | all files |
| GSE210616 (`.cloupe` full-resolution H&E) | GSM6433585, GSM6433627 | 2,413 | all files |
| Coutant (GEO + Zenodo) | GSM6592048, GSM6592061 | 4,726 | all files |

All 17,126 spots are byte-identical: every PNG, CSV and metadata file, plus each section's gene list and spot index (`results/replication/r1_comparison.tsv`).

**One discrepancy, found and fixed.** The first comparison failed for TENX13: its images and metadata matched, but its count files did not.
- The 8 HEST Visium sections of the published run were built on 2026-12-07.
- That was before the step mapping retired gene symbols to current ones (e.g. CYR61 → CCN1) was added on 2026-12-09.
- So the published triplets of these 8 sections keep about 350 retired symbols. All other sections use current symbols.
- `scripts/build_breast_triples.py` now builds these 8 sections the same way, so the published run is reproduced exactly.
- Effect on the experiment: these sections are never tested; they only take part in choosing the 258 target genes. A retired symbol in them can drop a gene from the set shared by all sections. Whether converting them would change the gene list or the normalisation totals has not been tested.

## R2 and R3: phases 2 and 3 from empty caches

`STP_SMOKE=1` with an empty cache directory: step A is recomputed from the triplets, and the 41 smoke-test sections are encoded with H-optimus-0 in the container (45,189 patches, 20 min). Each was compared with the published cache (`replication/compare_caches.R`).

| Check | Result |
|---|---|
| Target genes (step A) | Same 258 genes, in the same order; same 151,106 spots |
| Target values | Identical (max abs difference 0) |
| H-optimus-0 encodings, 41 sections | Identical (max abs difference 0, every cosine 1) |
| Smoke-test headline table (2 epochs, seed 0) | Identical to every printed digit to the host smoke run `smoke_leakage_20261210_103419` |

So phases 2 and 3 are bit-for-bit reproducible in the container, on the same GPU. On a different GPU or CUDA build, fp16 encodings would probably differ in the last bits.

Outputs: `results/replication/r23_comparison_{targets,embeddings}.tsv`, `results/replication/r23/results/smoke_leakage_20261210_232309_*`.

## R4: the whole experiment with a new seed

`STP_SEED=1 STP_STARTS=1`, on the published targets and encodings:
- other patient folds;
- other scored halves of each test section;
- other random starts;
- 1 start instead of 3.

| Mean within-section r (patients with 2+ sections) | patient | section | spot |
|---|---|---|---|
| Published (seed 0, 3 starts) | 0.139 | 0.164 | 0.185 |
| Replication (seed 1, 1 start) | 0.140 | 0.165 | 0.188 |

| Pooled over the test set | patient | section | spot |
|---|---|---|---|
| Published | 0.206 | 0.303 | 0.371 |
| Replication | 0.204 | 0.302 | 0.379 |

Paired by patient (within-section r):

| Comparison | Published: improved, Δ r | Replication: improved, Δ r (95% CI), p |
|---|---|---|
| Section leak vs patient held out | 51/53, +0.024 | 50/53, +0.024 (0.019–0.028), 5 × 10⁻¹⁰ |
| Spot leak vs patient held out | 62/65, +0.048 | 62/65, +0.049 (0.042–0.057), 5 × 10⁻¹² |
| Spot leak vs section leak | 48/53, +0.025 | 50/53, +0.027 (0.020–0.035), 2 × 10⁻⁹ |
| Visium: spot leak vs patient held out | 34/34, +0.067 | 34/34, +0.070 (0.060–0.079), 1 × 10⁻¹⁰ |
| Legacy ST: spot leak vs section leak | 25/30, +0.006 | 27/30, +0.007 (0.005–0.010), 1 × 10⁻⁵ |

Per gene:
- **Patient-held-out r:** correlates 0.99 (Visium 0.996, ST 0.993) between the two runs.
- **Gain from each leak:** correlates 0.79–0.97 between the runs.
- **Gain vs between-patient variance share:** the least stable result. The Spearman correlation is positive in both runs, but its size moves:

  | Technology | Published (section / spot) | Replication (section / spot) |
  |---|---|---|
  | Visium | 0.38 / 0.50 | 0.29 / 0.47 |
  | ST | 0.16 / 0.15 | 0.27 / 0.28 |

Outputs: `results/replication/r4/results/leakage_seed1_20261210_230013_*`.

## Bugs the replication found (fixed)

- **Figures:** the plots were drawn as top-level expressions, so Rscript also tried to print them to `Rplots.pdf` in the working directory. That fails in the container, where the code directory is read-only. The plots are now saved explicitly.
- **Open-file limit:** step A opens all of a section's spot files at once. Docker's default limit of 1,024 open files is too low, so the containers now run with `--ulimit nofile=65536:65536`.
- **Results without retraining:** `STP_RESULTS_ONLY=1` (new) recomputes the results from a saved run. R4's figures were redrawn this way after the first fix.
