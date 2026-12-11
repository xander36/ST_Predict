# Leakage experiment: does testing on patients seen in training overstate performance?

Script: [ST_Predict_leakage.R](../ST_Predict_leakage.R). Results: `results/leakage/`. Run logs and the exact script copies that ran: `data_acquisition/run_logs/leakage/` (local only). How to reproduce: [README.md](../README.md).

## Question

Many published models that predict gene expression from H&E are evaluated on patches from patients who are also in the training set:

- **Leave-one-section-out on HER2ST.** The held-out section's sister sections (serial sections of the same tumour) stay in training. Used by Hist2ST, HisToGene, THItoGene, HGGEP, mclSTExp and EGN.
- **Random splits of spots.** The training set holds each test spot's neighbours. Used by Magic (70/30) and DeepSpaCE's within-section CV.

**Hypothesis:** testing on patients who are also in the training set overstates how well a model predicts expression for a new patient, which is the clinically relevant case.

Prior evidence: DeepSpaCE's ESR1 correlation falls from 0.59 (within a section) to 0.32–0.36 (across patients). That is one gene, one model and different test spots in each setting. This experiment measures the effect on identical test spots, with matched training-set sizes, across all 258 genes and two technologies.

## Design

The pipeline has four phases (see the [README](../README.md)). Only the choice of training spots changes.

| Phase | Here |
|---|---|
| 1 Triplets | The breast cohort's PNG / CSV / TXT files |
| 2 Preprocessing | 258 target genes, chosen on expression alone over all 165 breast sections. Step A: log1p counts per 10k over the shared genes. Step B: scaling per technology, using each model's own training spots. |
| 3 Encoder | H-optimus-0, frozen; cached encodings |
| 4 Keras model | Version 3, narrowed: dropout 0.2 → dense 64 → dropout 0.5 → 258 linear outputs (dense 512 in the first run); one section per batch; loss MSE + (1 − r); stop on validation PCC (patience 5) |

**Data:** only sections whose patient is known.
- 158 sections, 65 patients, about 125k spots: Visium 58 sections / 34 patients, legacy ST 100 / 31.
- 53 patients have 2 or more sections.
- The 7 sections without a patient label are left out. If one of them shared a donor with a test section, the honest condition would leak too.

**Folds:** patients go to 5 folds, balanced by spot count. In fold *f*:
- the test patients are fold *f*;
- validation (for stopping) is fold *f*+1, which contains other patients, in every condition;
- the base training set is the other three folds.

**Fixed test spots:** a random half of each test section's spots is scored in every condition. The other half is available to leak.

**Conditions** (only the training set differs):

| Condition | Training set | Mimics |
|---|---|---|
| **patient** | Other patients only | Patient-level CV (ST-Net, HEST, SpatialBench, us) |
| **section** | + the test patient's other sections, whole. Round *j* scores the *j*-th section of every test patient with 2+ sections, and all their other sections are in training (leave-one-section-out within the fold). | Leave-one-section-out (Hist2ST and others) |
| **spot** | + the other half of every test section's spots. Neighbours are 100 µm apart and patches are 112 µm, so neighbouring patches overlap. | Random spot splits (Magic, DeepSpaCE) |

**Matched size:** each leaky training set is cut back to the size of the patient condition's set. Random spots of the other patients are dropped to make room for the leaked ones, so a gain cannot come from having more data.

**Random starts:** 3 per condition. Scores are averaged over the starts.

**Scores:**
- Within-section Pearson r per gene, our standard metric.
- Two pooled versions that some papers use:
  - over all of a patient's scored spots;
  - over all scored spots of a fold within one technology.
- Comparisons are paired by patient group: Wilcoxon signed-rank test and a 95% bootstrap interval. The section condition is compared on patients with 2+ sections only.
- **Per gene:** the gain from each leak, set against the share of the gene's variance that lies between patients.

### Differences from the protocols being mimicked

- **Section condition:** other patients' sections from the same test fold are also in training (as in real leave-one-section-out). With matched size, these replace other base patients' spots, so they add diversity, not volume.
- **Spot condition:** the split is 50/50 rather than 70/30, so the test spots can stay identical across conditions. Validation always uses other patients. A truly random-split paper would also stop on leaky validation spots, so its inflation could be larger than what we measure.

## Runs

| Date | Run | Outcome |
|---|---|---|
| 2026-12-10 | Smoke test 1 (3 patients per fold, 2 epochs, 1 start) | Training fine. The summary failed because the subset had no legacy ST patients. Fixed: the smoke subset now includes one ST patient per fold, and comparisons skip empty groups. |
| 2026-12-10 | Smoke test 2 | Training fine. One per-gene summary overwrote a column before using it. Fixed. The script now also saves its state (`cache/leakage/state.rds`) so results can be recomputed without retraining. |
| 2026-12-10 | Smoke test 3 | Passed end to end (all tables and figures written). The numbers are meaningless after 2 epochs. |
| 2026-12-10 | **Full run** (3 starts × 5 folds × 3 conditions) | Done: 111 models, 10:34–12:15 (about 100 min of training). Log: `run_logs/leakage/full_run.log`. Outputs: `results/leakage/leakage_20261210_121533_*`. The two figures were redrawn afterwards from the saved state (wrapped axis labels only; no numbers changed). |
| 2026-12-10 | **Replication in Docker** (`docs/replication.md`) | Phase 1 (8 sections), phases 2–3 (smoke size, empty caches) and a seed-1 rerun of the whole experiment. Triplets, targets and encodings are byte-identical. The seed-1 scores are within 0.008 of the published ones. |
| 2026-12-10/11 | **Head settings check** (R5, R6 in `docs/replication.md`): input dropout 0 / 0.1 / 0.2 / 0.3, width 128 / 256 / 512 / 1024 / 2048, 1 start each | Published 0.2 / 512 kept (no alternative beat it by > 0.002 validation PCC). The leakage gains hold at every setting: section +0.020-0.024, spot +0.040-0.052, 61-63 / 65 patients better with spot leakage. |
| 2026-12-11 | **Narrow heads, 3 starts** (R7 in `docs/replication.md`): width 64, width 0 (linear head), width 32 (stopped at 35 / 111 models) | Width 64 beat 512 by 0.0038 validation PCC (13 / 15 models higher) and became the default. Its run, `leakage_hidden64_20261211_162805`, is now the main result (copied to `results/leakage/`; state `cache/leakage/state_hidden64.rds`). The linear head is worse (0.131) but gains as much from leakage. Width 32 was level with 64 on its first start and was stopped. |
| 2026-12-11 | **Fresh seed at the chosen settings** (R8 in `docs/replication.md`): seed 1, width 64, 3 starts | Reproduces the main run: scores within 0.003, leakage gains within 0.002 (section +0.019, spot +0.037, 63 / 65 patients better with spot leakage). |

## Results

Run `leakage_hidden64_20261211_162805` (hidden width 64; see below). All scores are averages over the 3 starts.

**The hypothesis holds.** The test spots and training-set size were identical in every condition. Even so, letting the test patient into training raised every score, and the leakier the split, the larger the rise.

**Which head.** The first full run used width 512 (`leakage_20261210_121533`). Width and input dropout had never been tuned, so they were checked afterwards on validation PCC only ([replication.md](replication.md), R5-R7). Width 64 beat 512 by 0.0038 validation PCC over all 15 patient-condition models (13 of 15 higher), so it became the default and this run, which uses the same folds, test halves and starts, is now the main result. The conclusions are the same at width 512 (its numbers are given in brackets below where they matter).

### Headline: mean within-section PCC (patients with 2+ sections)

| Technology | patient | section | spot |
|---|---|---|---|
| Visium (47 sections) | 0.171 | 0.195 (+14%) | 0.231 (+35%) |
| Legacy ST (99 sections) | 0.127 | 0.148 (+16%) | 0.154 (+21%) |
| Both | 0.141 | 0.163 (+15%) | 0.178 (+26%) |

Width 512: Both 0.139 / 0.164 / 0.185.

### Paired by patient (mean over each patient's scored sections)

| Comparison | Patients better / total | Difference (95% CI) | Wilcoxon p |
|---|---|---|---|
| section vs patient | 52 / 53 | +0.021 (0.017–0.025) | 3e-10 |
| spot vs patient | 64 / 65 | +0.038 (0.032–0.044) | 3e-12 |
| spot vs section | 49 / 53 | +0.019 (0.014–0.024) | 4e-9 |
| Visium, spot vs patient | 34 / 34 | +0.052 (0.045–0.058) | 1e-10 |
| ST, spot vs section | 26 / 30 | +0.005 (0.003–0.008) | 5e-5 |

Width 512: section vs patient +0.024 (51 / 53), spot vs patient +0.048 (62 / 65). The comparisons table (`_comparisons.tsv`) has the per-technology rows and the pooled-within-patient rows. See `_patients.png`.

### The leak does not depend on the head

The same experiment with other heads (3 starts each, `docs/replication.md` R7): the gains from leakage barely change, even for a purely linear head.

| Head | Validation PCC | Test PCC, patient | Gain, section | Gain, spot | Patients better with spot leakage |
|---|---|---|---|---|---|
| Linear (no hidden layer) | 0.131 | 0.126 | +0.021 | +0.040 | 63 / 65 |
| Width 64 (main) | 0.148 | 0.141 | +0.021 | +0.038 | 64 / 65 |
| Width 512 (first run) | 0.144 | 0.139 | +0.024 | +0.048 | 62 / 65 |

A linear map from the frozen encodings gains as much as the deeper heads, so most of the leak is not memorisation by a flexible head. The encodings carry enough about each section (stain, batch, patient state) for any model trained on that section's spots to learn its expression levels. Extra capacity adds a little: the spot gain is largest at width 512, and it grows with width in R6 (+0.040 at 128 to +0.052 at 2048, 1 start each).

### The metric matters as much as the split

The same models and test spots, scored three ways (patients with 2+ sections):

| Score | patient | section | spot |
|---|---|---|---|
| Within section (ours) | 0.141 | 0.163 | 0.178 |
| Pooled within patient | 0.149 | 0.158 | 0.195 |
| Pooled over the test set (per fold × technology) | 0.199 | 0.261 | 0.308 |

- Pooling over the whole test set rewards getting differences *between* sections and patients right. It is also where leakage pays most:
  - the leakiest split plus the most generous metric scores 0.308;
  - the honest pairing scores 0.141, 2.2 times lower, for the same encoder and head.
  - (Width 512: 0.371 against 0.139, 2.7 times.)
- Visium pooled over the test set: 0.217 → 0.283 → 0.361.
- Genes with mean within-section PCC above 0.3 on Visium: 21 (patient) → 28 (section) → 47 (spot).
  - Above 0.5: 0 → 2 → 3.
  - These counts are the kind of headline some papers report.

### Which genes the leak helps

- A leak helps more when more of the gene's variance lies between patients.
- Spearman correlation, gene raise vs between-patient variance share (258 genes):

  | Technology | section raise | spot raise |
  |---|---|---|
  | Visium | 0.31 | 0.41 |
  | ST | 0.15 | 0.15 |

- The most-raised genes are patient-state genes:
  - complement / macrophage: C1QA, C1QB, CD74, LAPTM5;
  - interferon: IFITM3, IFI27;
  - stress / stroma: HSPB1, MGP, TIMP1, CLU, S100A6;
  - antigen presentation: B2M.
  - Several roughly double. For example, Visium MGP: 0.064 → 0.131 (section) → 0.181 (spot).
- Markers on Visium (patient → spot):
  - CD68 0.13 → 0.21
  - PTPRC 0.14 → 0.19
  - GATA3 0.09 → 0.13
  - ERBB2 0.16 → 0.20
- Interpretation: a leaky model partly learns "which patient is this, and what is that patient's level of gene X", not only "what does this tissue look like". See `_genes.png`.

### Visium vs legacy ST

- **On ST, most of the gain comes from the section leak; the spot leak adds little** (+0.006).
  - A likely reason: legacy ST spots are 200 µm apart, so neighbouring patches do not overlap.
  - Also, the multi-section ST patients mostly have serial sections, which are nearly the same tissue. A patient's other sections are then about as informative as the other half of the same section.
- **On Visium the spot leak adds much more than the section leak** (+0.050 on top).
  - Neighbouring patches overlap (100 µm spacing, 112 µm patches).
  - So the other half of a section is close to a copy of the test spots.
- These explanations are plausible, not tested.

### Caveats

- **Likely a lower bound:**
  - Validation (used for early stopping) always came from other patients. A real random-split study also stops on leaky validation spots.
  - A real random split uses 70/30 rather than 50/50, so more of each test section is in training.
- **Only one encoder** (H-optimus-0) **and one head.** Whether leakage changes the *ranking* of methods (the dropped step 4) is not tested.
- **Same-patient sections in public data are often serial sections.** So the section condition is "adjacent tissue", not "a different biopsy from the same person".

### Bottom line

- Under the honest protocol (patient held out, within-section PCC), H-optimus-0 + the v3 head scores **0.14** on these patients.
- With the same model and data:
  - leave-one-section-out reports **0.16**;
  - a random spot split reports **0.19**;
  - pooling the metric over the test set reports **0.30–0.37**.
- Published numbers from leaky protocols are therefore not comparable with patient-held-out numbers. The gap is largest for genes that vary by patient.
