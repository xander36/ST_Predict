# Results: patient leakage inflates histology-to-expression performance

*H-optimus-0 (frozen) with a dense head, predicting 258 genes from breast cancer tissue. The data are 158 sections from 65 patients (Visium and legacy ST). Each model was trained under one of three splits:*
- *the test patient held out;*
- *the test patient's other sections in training;*
- *the other half of the test section's spots in training.*

*Within each fold, every model is scored on the same test spots, and every training set has the same number of spots. All scores are averaged over 3 random starts and 5 folds.*

## 1. Leaky splits raise scores for almost every patient

Mean within-section Pearson r, for patients with 2 or more sections:

| | Patient held out | + other sections of the patient | + other spots of the section |
|---|---|---|---|
| Visium | 0.167 | 0.194 (+16%) | 0.244 (+46%) |
| Legacy ST | 0.125 | 0.150 (+20%) | 0.156 (+25%) |
| All | 0.139 | 0.164 (+18%) | 0.185 (+33%) |

Paired by patient (Wilcoxon signed-rank test, 95% bootstrap CI):

| Comparison | Patients improved | Δ r (95% CI) | p |
|---|---|---|---|
| Section leak vs patient held out | 51 / 53 | +0.024 (0.020–0.028) | 5 × 10⁻¹⁰ |
| Spot leak vs patient held out | 62 / 65 | +0.048 (0.041–0.055) | 4 × 10⁻¹² |
| Spot leak vs section leak | 48 / 53 | +0.025 (0.019–0.033) | 6 × 10⁻⁹ |
| Visium only: spot leak vs patient held out | 34 / 34 | +0.067 (0.059–0.076) | 1 × 10⁻¹⁰ |

![Per-patient scores under the three splits](../results/leakage/leakage_20261210_121533_patients.png)

## 2. Pooled metrics compound the inflation

The same predictions, scored three ways:

| Metric | Patient held out | Section leak | Spot leak |
|---|---|---|---|
| Within section | 0.139 | 0.164 | 0.185 |
| Pooled within patient | 0.147 | 0.155 | 0.205 |
| Pooled over the test set | 0.206 | 0.303 | 0.371 |

The leakiest split scored with the most generous metric reports **2.7×** the patient-held-out, within-section score.

On Visium, the number of genes with r > 0.3 rises from 18 (patient held out) to 28 (section leak) and 54 (spot leak).

Restricting the score to a subset of genes raises it further. All rows below are within-section r.

| Genes averaged | Technology | Patient held out | Section leak | Spot leak |
|---|---|---|---|---|
| All 258 | Visium | 0.17 | 0.19 | 0.24 |
| | ST | 0.13 | 0.15 | 0.16 |
| Top 50 by noise ceiling (chosen without looking at the predictions) | Visium | 0.24 | 0.27 | **0.32** |
| | ST | 0.20 | 0.22 | 0.23 |
| Top 50 by score | Visium | 0.29 | **0.33** | **0.37** |
| | ST | 0.24 | 0.26 | 0.27 |
| Top 10 by score | Visium | **0.39** | **0.44** | **0.47** |
| | ST | **0.31** | **0.33** | **0.34** |

- With all genes and patients held out, no setting reaches r = 0.3.
- Scores of 0.3 or higher (in bold) need a leaky split, a subset of genes chosen on the results, or both.
- The noise ceiling assumes Poisson counting noise is the only error. Its mean is 0.83 on Visium and 0.67 on legacy ST. With patients held out, the model reaches about 20% of it.

## 3. The inflation is concentrated in genes that vary between patients

- Per-gene gain from leakage correlates with the share of that gene's variance lying between patients (Spearman ρ):
  - Visium: 0.38 for the section leak, 0.50 for the spot leak.
  - Legacy ST: 0.16 and 0.15.
- The most-inflated genes reflect patient-level state rather than local morphology:
  - complement and macrophage genes: C1QA, C1QB, C3, CD74;
  - interferon-response genes: IFITM3, IFI27;
  - stromal and stress genes: MGP, TIMP1, NNMT, HSPB1.
  - Example: Visium MGP rises from 0.08 to 0.24.
- Breast markers on Visium, patient held out → spot leak:

  | Gene | Patient held out | Spot leak |
  |---|---|---|
  | CD68 | 0.13 | 0.23 |
  | PTPRC | 0.14 | 0.20 |
  | GATA3 | 0.08 | 0.14 |
  | ERBB2 | 0.15 | 0.19 |

![Gain from the section leak against between-patient variance share](../results/leakage/leakage_20261210_121533_genes.png)

## 4. Which leak matters depends on the platform

- **Legacy ST:** almost all of the gain comes from the patient's other sections. Adding spots from the test section adds only +0.006.
- **Visium:** adding spots from the test section adds a further +0.050 on top of the section leak.
