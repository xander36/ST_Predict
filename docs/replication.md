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

## R5 and R6: are the head's untuned settings fine?

The head's input dropout (0.2) and hidden-layer width (512) were never tuned. 0.2 is the usual input-dropout default, and 512 is a widened version of the 128-unit layer of the course CNN the head started from.

- **R5:** input dropout 0, 0.1, 0.2 and 0.3, with width 512.
- **R6:** width 128, 256, 1024 and 2048, at the dropout chosen in R5.
- **Every run:** all three conditions, seed 0 (the published folds and test halves), 1 start, published caches. Command: `replication/run.sh r5` / `r6`. Comparison: `replication/compare_settings.R`.

**Decision rule, fixed before any result was seen:**
- Settings are chosen on **validation PCC**: the stopping fold, which always holds other patients, patient-held-out condition, mean over the 5 folds. Test scores are reported but never decide, since choosing on them would tune on the test set.
- The published run's validation PCC varied by SD 0.001 across its 3 starts (0.145, 0.144, 0.143). A new value replaces the published one only if it beats it by **more than 0.002**.
- If the chosen pair differs from 0.2 / 512, the main experiment is rerun with it (3 starts).

**Result: on 1 start each, the published settings stood (input dropout 0.2, width 512).** R7 then overturned the width: see below. Run overnight 2026-12-10/11 by `data_acquisition/run_logs/replication/night_chain.sh`, which applied the rule above automatically (log of each choice: `night_chain_decisions.txt`).

| Input dropout | Width | Validation PCC (patient) | Test: patient | section | spot | Gain, section | Gain, spot | Gain, spot (Visium) | Patients better with spot leakage |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 512 | 0.1376 | 0.135 | 0.156 | 0.181 | +0.020 | +0.051 | +0.077 | 62/65 |
| 0.1 | 512 | 0.1434 | 0.138 | 0.161 | 0.185 | +0.022 | +0.051 | +0.073 | 63/65 |
| **0.2** | **512** | **0.1452** | 0.140 | 0.162 | 0.186 | +0.021 | +0.048 | +0.068 | 63/65 |
| 0.3 | 512 | 0.1462 | 0.142 | 0.163 | 0.182 | +0.020 | +0.043 | +0.061 | 61/65 |
| 0.2 | 128 | 0.1470 | 0.141 | 0.163 | 0.179 | +0.022 | +0.040 | +0.056 | 63/65 |
| 0.2 | 256 | 0.1456 | 0.141 | 0.164 | 0.183 | +0.021 | +0.044 | +0.062 | 63/65 |
| 0.2 | 1024 | 0.1434 | 0.139 | 0.163 | 0.186 | +0.023 | +0.050 | +0.073 | 63/65 |
| 0.2 | 2048 | 0.1404 | 0.136 | 0.162 | 0.184 | +0.024 | +0.052 | +0.076 | 62/65 |

Test columns: mean within-section PCC over all test sections. Gains are leaked condition minus patient condition, all computed the same way by `compare_settings.R`. Bold: published settings. One start each, so differences of about 0.001 in validation PCC are within start-to-start noise.

- **Dropout:** 0.3 beat 0.2 by 0.0010 and width 128 beat 512 by 0.0018. Both are under the 0.002 margin, so 0.2 and 512 were kept. Removing input dropout costs about 0.008 validation PCC, so it does useful work. The optimum is flat between 0.2 and 0.3.
- **Width:** validation PCC falls steadily as the layer widens (0.147 at 128 to 0.140 at 2048), and wider layers stop earlier (29 epochs at 2048 against about 40). With 75,000 training spots, extra capacity overfits rather than helps.
- **The leakage effect does not depend on these settings.** At all eight settings, section leakage adds 0.020-0.024 and spot leakage 0.040-0.052 test PCC, and 61-63 of 65 patients score higher with spot leakage. The spot gain grows with capacity (+0.040 at width 128, +0.052 at 2048; +0.043 at dropout 0.3, +0.051 at 0): the more freely the head can fit its training spots, the more it profits from overlapping neighbours of the test spots. That is the mechanism the experiment proposes, and the published settings sit in the middle of the range.
- **Reproducibility:** R5's dropout-0.2 run is the published run's first start redone (same seed); its validation PCC, 0.1452, matches the published 0.145. It was run twice (see the run-name bug below), with identical validation PCC.

Outputs: `results/replication/r5/results/` and `results/replication/r6/results/` (`leakage_[indrop<d>_][hidden<w>_]<stamp>_*`); summary table `results/replication/r5/results/settings_summary.tsv`.

## R7: the narrow end, on 3 starts

R6's validation PCC rose steadily as the layer narrowed (2048 → 128), and width 128's lead over 512 (0.0018) fell just short of the margin on a single start. The narrow end was therefore checked properly: the whole experiment (3 starts, seed 0, all three conditions) at input dropout 0.2 and widths 64, 0 and 32. Width 0 means no hidden layer, a linear head: dropout 0.2 → 258 linear outputs, with the same loss, stopping rule and folds (`STP_HIDDEN_UNITS=0`). Command: `replication/run.sh r7`. Same rule as R5/R6: mean validation PCC over the 15 patient-condition models (5 folds × 3 starts) against the published run's 0.1440, margin 0.002.

| Width | Validation PCC (15 models) | Test: patient | section | spot | Gain, section | Gain, spot | Gain, spot (Visium) | Patients better with spot leakage |
|---|---|---|---|---|---|---|---|---|
| 0 (linear) | 0.1314 | 0.126 | 0.147 | 0.164 | +0.021 | +0.040 | +0.057 | 63/65 |
| 32 | 0.1478 (start 1 only) | | | | | | | |
| **64** | **0.1477** | 0.141 | 0.163 | 0.178 | +0.021 | +0.038 | +0.052 | 64/65 |
| 512 (published) | 0.1440 | 0.139 | 0.164 | 0.185 | +0.024 | +0.048 | +0.067 | 62/65 |

- **Width 64 passed:** +0.0038 over the published run, nearly twice the margin. Matched model by model (same fold, same start) it is higher in 13 of 15, ahead in all 3 starts (+0.0028, +0.0032, +0.0053) and all 5 folds (+0.0014 to +0.0052). Its test PCC agrees (0.141 against 0.139), though test scores did not decide.
- **Width 128 was dropped** (user's call) once 64 had passed. Its container was stopped 37 s into its run.
- **Width 32 was level with 64** on its first start (0.1478 against 0.1480 on the same 5 models) and was stopped at 35 of 111 models. The optimum is flat between 32 and 64; 64 was kept as the less extreme of the two.
- **Width 0 (linear) is clearly worse** (0.1314): the hidden layer's nonlinearity is worth about 0.016 validation PCC. Narrow helps, no hidden layer at all does not.
- **The linear head gains as much from leakage as the others** (+0.021 section, +0.040 spot, 63/65 patients). Most of the leak is therefore not memorisation by a flexible head: the encodings carry enough about each section for any model trained on its spots to learn its expression levels. Capacity adds a little on top (spot gain +0.048 at width 512).
- **Decision:** width 64 is the new default (`STP_HIDDEN_UNITS`, script header). Its R7 run uses the published folds, test halves and starts, so it is the main experiment at width 64; its outputs were copied to `results/leakage/` and its state linked to `cache/leakage/state_hidden64.rds`, and `docs/leakage_experiment.md` now reports it. `run.sh` pins r23, r4 and r5 to width 512, the default when they ran, so they still reproduce the same runs.

Outputs: `results/replication/r7/results/` (`leakage_hidden0_*`, `leakage_hidden64_*`). Run logs and every choice: `data_acquisition/run_logs/replication/r7_*.log`, `r7_decisions.txt`.

## R8: the chosen settings with a fresh seed

Width 64 was chosen on seed 0's validation folds, so the whole experiment was rerun at the chosen settings (input dropout 0.2, width 64, 3 starts, all three conditions, cached H-optimus-0 encodings) with seed 1: other patient folds, other test halves, other starts. Command: `replication/run.sh r8`. Output: `results/replication/r8/results/leakage_seed1_hidden64_20261211_205446_*`.

| | Seed 0 (main) | Seed 1 |
|---|---|---|
| Validation PCC, patient condition (15 models) | 0.1478 | 0.1478 |
| Within-section PCC, patient / section / spot (both technologies) | 0.141 / 0.163 / 0.178 | 0.144 / 0.164 / 0.179 |
| Visium | 0.171 / 0.195 / 0.231 | 0.173 / 0.196 / 0.232 |
| Legacy ST | 0.127 / 0.148 / 0.154 | 0.130 / 0.148 / 0.154 |
| Pooled over the test set | 0.199 / 0.261 / 0.308 | 0.202 / 0.259 / 0.308 |
| Section vs patient (patients better; difference, 95% CI) | 52/53; +0.021 (0.017-0.025) | 51/53; +0.019 (0.016-0.023) |
| Spot vs patient | 64/65; +0.038 (0.032-0.044) | 63/65; +0.037 (0.031-0.043) |
| Spot vs section | 49/53; +0.019 (0.014-0.024) | 48/53; +0.019 (0.014-0.024) |
| Visium, spot vs patient | 34/34; +0.052 | 34/34; +0.051 |
| Legacy ST, spot vs section | 26/30; +0.005 | 25/30; +0.005 |

Every score is within 0.003 of seed 0 and every leakage gain within 0.002, with all Wilcoxon p below 2e-6. The result does not depend on the folds, test halves or starts that width 64 was chosen on.

## Bugs the replication found (fixed)

- **Figures:** the plots were drawn as top-level expressions, so Rscript also tried to print them to `Rplots.pdf` in the working directory. That fails in the container, where the code directory is read-only. The plots are now saved explicitly.
- **Open-file limit:** step A opens all of a section's spot files at once. Docker's default limit of 1,024 open files is too low, so the containers now run with `--ulimit nofile=65536:65536`.
- **Run name at default settings (introduced and fixed during R5):** the run-name code built the tag with `paste0()` of optional parts; with every setting at its default it returned `character(0)`, not `""`, and the run crashed when saving, after training. R5's dropout-0.2 run lost its files this way (its log kept every validation PCC) and was rerun after the fix. The bug never reached a commit; the published run used the older naming code and was not affected.
- **Results without retraining:** `STP_RESULTS_ONLY=1` (new) recomputes the results from a saved run. R4's figures were redrawn this way after the first fix.
