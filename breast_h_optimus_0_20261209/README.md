# Breast cohort: H-optimus-0 patch encodings + normalised expression vectors

151,106 spots from 165 breast sections (Visium 109,210 spots; legacy Spatial Transcriptomics 41,896 spots), 72 patient groups.
Row *i* is the same spot in every file.

| File | Contents |
|---|---|
| `encodings.npy` | float32 matrix, 151,106 x 1,536. H-optimus-0 (ViT-g/14, frozen) CLS token of each spot's image patch: 224 x 224 px at 0.5 um/px (112 um square, centred on the spot), H-optimus-0 colour normalisation. |
| `expression_log1p_cp10k.csv.gz` | `unit_id` + 258 gene columns. Normalised expression: log1p(counts per 10,000), where the total is taken over the 9,951 genes every section measured (so whole-transcriptome and probe-panel sections share one scale). |
| `genes.txt` | The 258 genes, in column order: genes varying most within sections (all organs + breast), plus breast markers (ERBB2, ESR1, GATA3, FOXA1, MKI67, ...). |
| `spots.csv.gz` | Per-spot metadata: `unit_id`, `section_id`, `barcode`, `technology`, `source`, `study`, `patient`, `patient_group`, `disease_state`, `preservation`, `x_um`, `y_um` (spot centre, um), `total_counts` (all genes), `shared_counts` (the normalisation total), `png` (patch file in the triplet folders). |

## Notes

- **Split by `patient_group`**, not by spot or section: sections from one patient are highly correlated. Spots whose patient is unknown get their own group per section (7 sections).
- **The two technologies differ**: legacy ST spots are 100 um across at 200 um pitch, Visium spots 55 um at 100 um pitch, so the same 112 um patch covers a different share of the measured area. In our runs we standardised each gene to mean 0 / SD 1 *per technology, using training spots only* (step B) before fitting; that step is fold-dependent, so it is not applied here.
- Spots with fewer than 100 total counts were already removed.
- Reference result (5-fold patient CV, dense head 1536 -> 512 -> 258, MSE + (1 - r) loss, one section per batch): mean within-section Pearson r 0.182 on Visium, 0.135 on legacy ST.

## Loading

R:
```r
library(reticulate); np = import("numpy")
X = np$load("encodings.npy")                                   # 151106 x 1536
Y = readr::read_csv("expression_log1p_cp10k.csv.gz")           # unit_id + 258 genes
spots = readr::read_csv("spots.csv.gz")
```

Python:
```python
import numpy as np, pandas as pd
X = np.load("encodings.npy")
Y = pd.read_csv("expression_log1p_cp10k.csv.gz", index_col="unit_id")
spots = pd.read_csv("spots.csv.gz")
```
