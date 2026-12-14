# ST_Predict: does testing on patients seen in training overstate H&E → expression performance?

Models that predict spot gene expression from H&E are often tested on patients who are also in their training set, through leave-one-section-out or random spot splits. This repository holds one experiment that measures how much that inflates the score.

The same model is trained on three splits of the same spots. In each split, every spot is tested once, and the training sets are about the same size:
- **patient**: the test patients are new;
- **section**: the test section's patient usually has other sections in training;
- **spot**: the test spot's neighbours, whose patches overlap it, are in training.

## The four scripts

Run them in order from the repo root:

| Script | What it does |
|---|---|
| [1_get_data.py](1_get_data.py) | Downloads the raw data (about 80 GB) and writes one triplet per spot into `data/triples_breast/`: `<barcode>.png` (224 px H&E patch, 112 µm), `.csv` (raw counts) and `.txt` (metadata). Then chooses the cohort: `cohort.tsv`, `gene_choice.tsv` (the sections used to choose genes) and `shared_genes.txt` (genes every cohort section measured). |
| [2_choose_genes.R](2_choose_genes.R) | Chooses the 250 most variable genes on the 18 breast sections outside the cohort and writes them to `metadata/target_genes.tsv`. |
| [3_encode.R](3_encode.R) | Encodes every patch of the cohort with H-optimus-0 (frozen, 1536 numbers per spot). Writes one `.rds` per section into `cache/embeddings/h_optimus_0/`. |
| [4_ST_Predict_leakage.R](4_ST_Predict_leakage.R) | Does the rest, in this order: the train/validation/test split, 3 ways × 5 folds; preprocessing of the expression vectors, fitted after the split; the neural network; the scores. Caches the raw counts of the target genes in `cache/counts.rds` and writes `results/leakage/`. |

**Split.** 5 folds per split; in each round one fold is the test set, the next is validation and the other 3 train, so every spot is tested once. Patients and sections are dealt to folds in random order, each to the fold with the fewest spots so far, so the folds hold about the same number of spots; spots are dealt to folds at random.

**Preprocessing**, after the split, inside every model: log1p(counts per 10k, out of the spot's total over the 260 target genes), then each gene centred and scaled with the mean and sd of the training spots of its technology (Visium or Spatial Transcriptomics). The encodings go in as they are.

**Network.** Encoding → dropout 0.2 → dense 64 (relu) → dropout 0.5 → one linear output per target gene (260). MSE loss, Adam (learning rate 1e-4), batches of 512 random training spots. After every epoch the validation r is computed; training stops after 10 epochs without a better one (at most 100), and the best epoch's weights are used. 5 random seeds, so 5 × 3 splits × 5 folds = 75 models.

**Target genes.** Two lists, the same for every split; 260 genes in all, as 2 are on both lists:
- [metadata/target_genes.tsv](metadata/target_genes.tsv): the 250 most variable genes, chosen on the 18 breast sections outside the cohort, so no spot that is ever tested helped choose them;
- [metadata/biomarker_genes.tsv](metadata/biomarker_genes.tsv): the 12 Oncotype DX cancer genes that every section measured (Paik et al. 2004, [DOI](https://doi.org/10.1056/NEJMoa041588)).

**Score.** Within each seed, every spot is predicted once, by the model it was a test spot for. For each gene, the Pearson r between prediction and truth over all spots, on the preprocessed scale (so the two technologies' different levels don't count); averaged over the seeds and then over the genes. It is computed on two gene sets:
- all 260 target genes;
- the 12 Oncotype DX biomarkers.

3 splits × 2 gene sets = 6 numbers, in `results/leakage/summary.tsv`; `genes_r.tsv` has the r of every gene and `runs.tsv` one row per model.

## Cohort

The cohort is breast cancer sections that:
- measured 15,000+ genes;
- have a known patient;
- come from patients with 2+ sections.

A patient is study + patient label, since labels are only unique within a study. Four patients appear in two studies under different labels: in the HER2-positive study (Andersson et al.) and He et al. 2020, which come from the same lab, Patients E, F, G and H have sections as alike as two sections of one patient to BC23567, BC23810, BC23903 and BC24044. They are merged (`SAME_PATIENT` in script 1).

Spots with fewer than 100 counts are dropped. That leaves 147 sections from 50 patients, with 104,131 spots:

| Source | Sections | Spots |
|---|---|---|
| Spatial Transcriptomics (HEST-1k) | 100 | 41,896 |
| Visium, Bassiouni et al. (GSE210616); full-resolution H&E from the `.cloupe` files | 42 | 55,936 |
| Visium, Coutant et al. (GSE213688); H&E and spot positions from Zenodo 20727406 | 5 | 6,299 |

`metadata/` holds the small tables the scripts need:
- the HEST-1k section ids and their rows of HEST's source table (v1.3.0);
- the GSE210616 sample titles, which give the patients;
- the gene-symbol maps (Ensembl → symbol, retired → current HGNC symbol);
- the two gene lists.

## Reproduce

Before you start:
- Use a GPU with ≥ 8 GB and an NVIDIA driver ≥ 580 (the image uses a CUDA 13 build of PyTorch).
- Have about 150 GB of free disk.
- Accept the terms of two gated datasets/models on Hugging Face, then run `huggingface-cli login`:
  - [HEST-1k](https://huggingface.co/datasets/MahmoodLab/hest)
  - [H-optimus-0](https://huggingface.co/bioptimus/H-optimus-0)

With Docker:

```bash
docker build -t st_predict .
run() { docker run --rm --gpus all --ulimit nofile=65536:65536 --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD/data:/opt/st_predict/data" -v "$PWD/cache:/opt/st_predict/cache" \
        -v "$PWD/metadata:/opt/st_predict/metadata" -v "$PWD/results:/opt/st_predict/results" -v "$HOME/.cache/huggingface:/hf" st_predict "$@"; }
run python 1_get_data.py
run Rscript 2_choose_genes.R      # writes metadata/target_genes.tsv (also in the repo, so this step can be skipped)
run Rscript 3_encode.R
run Rscript 4_ST_Predict_leakage.R
```

Without Docker:
1. Create the environment with `conda env create -f environment.yml`.
2. Install keras3 1.5.1 from CRAN; the Dockerfile has the exact command.
3. Run the same four commands from the repo root.

