# Toolbox: measuring how well an H&E → expression model works

These metrics come from the 35 papers used for dataset selection. Per-paper evidence is in [literature/paper_extracts.md](literature/paper_extracts.md); paper keys refer to that file. Each entry gives what the metric is, who uses it, what it tells us, its pitfalls, and how to compute it with what the model script has (`y`, `pred`, raw `counts`, `section_id`, `patient`, `organ`, `x_um`, `y_um`).

**Where we were when this was written** (the encoder-comparison script, since archived):
- **Metric:** per-gene Pearson correlation within each test section (sections with ≥30 spots), averaged over 276 genes and then over sections.
- **CV:** 5-fold, grouped by patient.
- **Tests:** paired Wilcoxon at section and patient level.

This metric is a sound core, and matches TRIPLEX, MISO and SpatialBench in spirit. What it lacks:
- a ceiling (what is the best achievable score?);
- baselines (what does a trivial model get?);
- gene-set splits (HVG/SVG, as everyone else reports);
- an outcome a user would care about.

---

## 1. Rules of the protocol (get these right before any metric)

| Rule | Why | Evidence |
|---|---|---|
| **Split by patient, never by spot or section** | Leave-one-*section*-out keeps the same patient's other sections in training. Random spot splits leak neighbouring spots. Both inflate scores. | Hist2ST, THItoGene, HGGEP and mclSTExp use leave-one-section-out. DeepSpaCE's ESR1 falls from 0.59 within a section to 0.32–0.36 across patients. Magic splits spots 70/30. SpatialBench, GHIST, TRIPLEX, ST-Net and HEST use patient-level splits. |
| **Compute correlation within a section, then aggregate** | Correlation pooled across sections rewards predicting the section mean (batch/organ), not within-tissue structure. | TRIPLEX (per slide → mean), MISO (per slide per gene), SpatialBench (image → patient → gene). We already centre features per section. |
| **Aggregate section → patient → gene (or organ)** | Patients with many sections otherwise dominate. Report breast separately. | SpatialBench, GHIST |
| **Never pick "top genes" on the test set** | TRIPLEX's PCC(H) ranks genes by *average rank across CV folds*, which is a mild leak. Choose gene sets from training data or from properties of the measured data (variance, Moran's I, noise ceiling). | TRIPLEX, EGN |
| **Choose checkpoints by validation correlation, not validation MSE** | Validation MSE keeps falling while median PCC falls after ~16 epochs. | TCGN §4.4; SpatialBench and TRIPLEX early-stop on validation PCC |
| **Validate any denoising or smoothing on independent data** | Imputation raised test PCC but lowered PCC on a replicate section. Smoothing predictions inflates spot-level PCC. | data-quality paper (Genome Biol 2026); ST-Net smoothing |
| **Hold out an external cohort or technology** | In-distribution CV overstates generalisation. Fresh-frozen → FFPE and cross-lab drops are large. | Xie OOD splits, STimage FF→FFPE, Path2Space external cohorts, MISO HEST-1k |

---

## 2. Core accuracy metrics

### 2.1 Per-gene within-section Pearson r (primary; we have it)
- **Definition:** r(y_g, ŷ_g) over the spots of one section. Average over genes, then sections, then patients.
- **Report three summaries** (EGN's PCC@F/S/M): **mean, median and first quartile** of the per-gene values. The first quartile shows whether the model is broadly useful or carried by a few genes.
- **Used by:** essentially all 35 papers.
- **Pitfall:** a gene that is constant in a section has undefined r. We drop these as NA; report how many.

### 2.2 Spearman ρ
- Rank version of 2.1. Robust to the skew of log counts and to a few outlier spots.
- **Used by:** MISO (headline), Xie, Hist2ST, iSCALE.
- **Cost:** a one-line addition. Report it next to Pearson.

### 2.3 Count of "significantly predicted" genes
- **ST-Net style:** a gene counts as predicted if r > 0 in ≥ k of n held-out patients, with k chosen from a binomial null and FDR control. ST-Net: 102/250 genes in ≥20/23 patients.
- **Thresholded versions:**
  - genes with mean r > 0.4 (Path2Space: 4,807 genes);
  - genes with r > 0.5 (MISO);
  - NGPC, the number of genes with positive correlation (HE2Gene).
- **Why it matters:** this is the most interpretable headline ("we can predict N genes"), and it is robust to averaging over noise genes.
- **For us:** per-gene sign test across *patients* (one-sided binomial), with BH-FDR across genes.

### 2.4 Error metrics: MSE, MAE, RMSE, NRMSE
- These are scale-dependent and decouple from correlation (TCGN; mclSTExp has the best PCC but worse MSE than Hist2ST).
- NRMSE = RMSE / (max − min) per gene (SpatialBench, data-quality paper) makes genes comparable.
- **Report alongside correlation**, because reviewers ask for it (HESpotEx peer review). Do not optimise for it.

### 2.5 Calibration of variance (does the model predict the *range*, not just the ordering?)
- BLEEP and retrieval models underestimate variance. SpatialBench saw near-constant predictions on Visium for many methods.
- **Metric:** ratio sd(ŷ_g)/sd(y_g) within a section. Also the regression slope of y on ŷ (1 means calibrated).

---

## 3. What a score means: ceilings and baselines

### 3.1 Noise ceiling: highest priority, cheap
- **MISO's Poisson ceiling:** for gene g in a section, with raw counts having mean μ and variance σ²:

  > R_max = 1 − μ / σ²  (clipped to [0, 1])

  If observed counts are Poisson around a true per-spot rate λ, then Var(y) = Var(λ) + E[λ]. R_max = Var(λ)/Var(y) is then the fraction of variance that is signal rather than shot noise. Even a perfect predictor of λ reaches a correlation of only **sqrt(R_max)** with the observed counts. MISO uses R_max to select genes and to interpret scores.
- **Normalised score:** r_g / sqrt(R_max,g), which reads as "fraction of the achievable correlation reached".
- **Caveats:**
  - Our targets are log1p CP10k, not raw counts, so the ceiling is approximate.
  - Extra-Poisson technical noise (capture efficiency, ambient RNA) makes the true ceiling *lower*, so this is an upper bound.
- **ST-Net's empirical ceiling:** correlation with **3×3-smoothed truth**. This simulates deeper sequencing.
- **Data-quality paper:** for the same tissue, Xenium labels give PCC 0.715 vs Visium 0.519, so Visium labels cap us hard.
- **For us:** we have raw `counts` per spot. Compute μ and σ² per gene per section on library-normalised counts (or raw counts for well-covered genes), giving `rmax` in `section_genes.tsv`.

### 3.2 Baselines (every headline needs at least one)

| Baseline | What it controls for | Evidence |
|---|---|---|
| **Constant / section mean** | trivial (r undefined → 0) | all |
| **Tissue-class baseline:** predict the training mean expression for the spot's tissue class (tumour vs normal) | "is the model only recognising tumour?" Our ERBB2 result (autoencoder 0.19 vs foundation models 0.22) suggests exactly this. | ST-Net: the pathologist tumour/normal label gets 35 genes vs ST-Net's 102 |
| **Unsupervised morphology-cluster baseline:** k-means on frozen embeddings within a section, then predict each cluster's training-set mean for its matched cluster | the same question without pathologist labels; the closest proxy we can build | adapted from ST-Net / DeepSpaCE |
| **Colour/intensity linear model:** mean RGB + brightness (+ optionally log total UMI) | stain/cellularity confound | DeepSpaCE (it sometimes matched the CNN, e.g. SPARC) |
| **Ridge on frozen features (HEST-Bench protocol)** | is the neural head adding anything over a linear probe? | HEST-1k, HESCAPE, HE2Gene (linear probe 0.125 vs fine-tuned 0.18) |
| **kNN retrieval (BLEEP-style, k = 50)** | is regression better than "copy similar spots"? Xie ranks BLEEP first. | BLEEP, Loki, mclSTExp |
| **Random weights / shuffled labels** | sanity check for the pipeline | HE2Gene "Random" row (0.001) |

---

## 4. Gene sets (report each separately)

| Set | Definition | Evidence |
|---|---|---|
| **All modelled genes** | our 276 | everyone, but SpatialBench argues against using it as the headline |
| **HVG** | top 10% (scran) or top 50 by normalised variance, computed on *training* sections | SpatialBench, GHIST, HEST (top 50) |
| **SVG** | spatially variable: SPARK-X adjusted p, or Moran's I, shared across most sections | SpatialBench, GHIST (SVG PCC 0.27 vs 0.16 all), Xie, MISO (0.370 vs 0.223) |
| **High-ceiling genes** | top 100 by R_max | MISO |
| **HEG** | top 50 by mean expression | BLEEP, mclSTExp, PSSD, TRIPLEX PCC(M) |
| **Sparse genes (HSG)** | zero fraction >0.6; expected to fail | SpatialBench |
| **Clinical markers** | ERBB2, ESR1, PGR, MKI67, plus breast-subtype panels such as PAM50 | ST-Net, DeepSpaCE, GHIST, Path2Space |
| **HEST-Bench-compatible** | top-50 HVG, patient-level folds, frozen encoder + ridge | for direct comparison with published encoder numbers |

Xie: PCC rises with a gene's Moran's I and mean, and falls with dropout. Report per-gene scores against those three properties, so readers can see that predictability follows signal.

---

## 5. Spatial and structural metrics (is the *map* right?)

| Metric | Definition | Evidence / pitfall |
|---|---|---|
| **SSIM** | structural similarity of predicted vs measured gene images, after scaling each to [0,1]. Needs rasterising spots onto a grid. | GHIST (0.10), SpatialBench (0.22), iStar and iSCALE (primary at high resolution, where PCC "had limited power") |
| **Moran's I of predictions** vs Moran's I of truth | does the prediction keep spatial autocorrelation, or over-smooth it? | Xie, STimage, FOCST (0.53). Over-smoothing inflates it. |
| **IoU of binarised maps** | z-score > 0, Gaussian smoothing σ = 1, then IoU of the high regions | STimage |
| **AUROC for high vs low expression** | binarise truth (>10 counts vs ≤10, or top vs bottom tercile); score with ŷ | SpatialBench (0.65), ST-Net (10x external 0.73). Clinically closer to "where is the marker?" |
| **MI / JS-divergence** | distribution agreement per gene | SpatialBench, HESpotEx (KL) |

---

## 6. Tissue-domain / clustering metrics

- **ARI / NMI / AMI** of k-means or Leiden on predicted expression vs pathologist regions (Hist2ST, THItoGene, mclSTExp, HGGEP, STPath, TransformerST).
- **Caveat:** several papers find *predicted* clusters agree with annotation better than *measured* ones (THItoGene, SpatialBench, Xie). This reflects smoothing, not accuracy.
- **For us:** we don't have region annotations for most sections. A cheaper check is ARI between clusters of predicted and of measured expression within a section, with the same k.

---

## 7. Slide- and patient-level usefulness

| Task | Metric | Evidence |
|---|---|---|
| **Pseudobulk vs bulk RNA** | mean of spot predictions per slide, correlated per gene with bulk RNA-seq (TCGA) | ST-Net: 177/249 genes positive. SpatialBench: 0.33–0.53. HESpotEx and STimage: 0.48. |
| **Subtype / receptor status** | AUROC of predicted pseudobulk for IDC vs ILC, ER/PR/HER2 status | ST-Net 0.83; HESCAPE mutation F1; STPath mutation AUC |
| **Survival** | C-index of a Cox model on predicted features; log-rank on a median split. **Use CV, not resubstitution.** | SpatialBench: significance mostly disappears under CV. GHIST C-index 0.57. Path2Space HR 2.04. |
| **Treatment response** | AUC | STimage 0.70 (vs 0.78 bulk); FOCST 0.79; Path2Space trastuzumab |
| **Biomarker vs IHC/FISH** | correlation with IHC score, concordance with HER2 FISH | DeepSpaCE ESR1 vs IHC r = 0.60; Path2Space SPAND vs FISH |

For us: within-slide marker maps (ERBB2 and others) are the realistic near-term use. Slide-level HER2/ER calls would need clinical labels we don't have, but TCGA-BRCA has them, along with bulk RNA and survival.

---

## 8. Uncertainty

- **Deep ensembles:** 5 or more seeds. Epistemic uncertainty = variance of the members' means. With an NB/Gaussian head, aleatoric uncertainty = mean predicted variance. Source: STimage, where aleatoric > epistemic.
- **Metrics:**
  - correlation between predicted uncertainty and absolute error (per spot, per gene);
  - coverage of predicted intervals;
  - accuracy vs fraction of spots kept when the most uncertain are dropped.
- **Recommended by:** Xie and Path2Space (whose limitations section notes the lack of calibrated uncertainty).

---

## 9. Statistics for comparing models

| Situation | Test | Evidence |
|---|---|---|
| Two models, same folds | **paired Wilcoxon signed-rank on patient-level means** (our current choice; keep it) | STPath, FOCST |
| Effect size + CI | **bootstrap over patients** (10,000 resamples) of the mean difference | MISO, STPath |
| Correlations as data | Fisher z before t-tests or averaging | MISO |
| Many models × datasets | Friedman + Nemenyi on ranks. Caution: blocks that share datasets aren't independent. | Xie |
| Many genes | BH-FDR | ST-Net, SpatialBench |
| Repeated random splits | median p × 2 | MISO |

Report the **difference with a 95% CI, not just p**. Our breast-only vs all-organ head comparison (p = 0.2) needs a CI to show whether the two are actually equivalent or the comparison is just underpowered.

---

## 10. Robustness checks

- **H&E quality dependence:** correlate per-section score with image QC (blur, stain intensity, tissue fraction). SpatialBench found DeepPT r = 0.53 with the QC principal component.
- **Stain normalisation on vs off:** STimage (helps); HESpotEx (ComBat/Harmony on expression did not help).
- **Technology / preservation / organ strata:** FF vs FFPE, Visium vs Visium HD bins, per organ. Our 426 sections allow this directly.
- **Section depth:** score vs median UMI per spot. This ties to the noise ceiling: the data-quality paper shows PCC falls monotonically with sparsity and noise.

---

## 11. Recommended scorecard for this project

**Tier 1: compute for every run.** Cheap; reuses what the script already has.
1. Per-gene within-section Pearson **and Spearman**: mean, median and first quartile; section → patient → organ aggregation; breast separately.
2. **Noise ceiling R_max** per gene per section, and the **ceiling-normalised score** r / sqrt(R_max).
3. Gene sets: all, training-HVG (top 50), SVG (top 50 by training Moran's I), top-100 R_max, breast markers.
4. **Number of genes predicted in ≥ k patients** (binomial, FDR 0.05), ST-Net style.
5. **Morphology-cluster baseline** and **ridge on the same frozen features**, with paired tests and bootstrap CIs against each.
6. NRMSE and the variance ratio sd(ŷ)/sd(y).

**Tier 2: compute per milestone.**

7. AUROC of high- vs low-expression spots for the breast markers (does the map find ERBB2-high regions?).
8. SSIM and Moran's I of predicted vs measured maps.
9. Per-section score vs QC, depth, technology and organ (robustness table).
10. External hold-out: a whole cohort never seen in CV (e.g. hold out HTAN or HEST breast).

**Tier 3: when a use case is chosen.**

11. TCGA-BRCA pseudobulk vs bulk; receptor-status AUROC; survival C-index under CV.
12. Ensemble uncertainty, checked for calibration.
13. A HEST-Bench-compatible run, so we can quote numbers next to the published encoder table.

---

## 12. Sketches in our R style

```r
# noise ceiling per gene per section (MISO: Rmax = 1 - mu / var), from raw counts
# counts: spots x genes sparse matrix for one section (x$counts in the script)
noise_ceiling = function(counts) {
  mu = colMeans(counts)
  v  = colMeans(counts^2) - mu^2
  pmin(pmax(1 - mu / v, 0), 1)
}

# genes predicted in >= k of n patients (ST-Net), binomial null p = 0.5
predicted_genes = section_genes %>%
  group_by(patient, gene) %>% summarise(pcc = mean(pcc, na.rm = TRUE), .groups = "drop") %>%
  group_by(gene) %>%
  summarise(n = sum(!is.na(pcc)), positive = sum(pcc > 0, na.rm = TRUE),
            p = binom.test(positive, n, 0.5, alternative = "greater")$p.value) %>%
  mutate(fdr = p.adjust(p, "BH"))

# bootstrap CI over patients for the difference between two versions
boot_diff = function(d, B = 10000) {          # d: one row per patient, column diff
  quantile(replicate(B, mean(sample(d$diff, replace = TRUE))), c(0.025, 0.975))
}
```
