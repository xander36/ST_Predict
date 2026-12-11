# ST_Predict: does testing on patients seen in training overstate H&E → expression performance?

Models that predict spot gene expression from H&E are often tested on patients who are also in their training set, through leave-one-section-out or random spot splits. This repository holds one experiment that measures how much that inflates the score.

- The same model, test spots and training-set size are used throughout.
- Only the source of the training spots changes:
  - **patient held out**: other patients only;
  - **+ the patient's other sections**;
  - **+ the other spots of the test section**.

Design and run log: [docs/leakage_experiment.md](docs/leakage_experiment.md). Results: [docs/leakage_results.md](docs/leakage_results.md).

## Pipeline

| Phase | What | Code |
|---|---|---|
| 0 | Download the raw data (about 110 GB) | `scripts/download_data.py` |
| 1 | One triplet per spot: `<barcode>.png` (224 px H&E patch, 112 µm), `.csv` (raw counts), `.txt` (metadata), in `data/triples_breast/` | `scripts/build_breast_triples.py`, using `scripts/triplets.py` and `scripts/coutant.py` |
| 2 | Target genes and step A (log1p counts per 10k), cached in `cache/targets/`. Step B (per-technology scaling on the training spots) runs inside every model. | `ST_Predict_leakage.R` |
| 3 | H-optimus-0 encodings (frozen), cached in `cache/embeddings/h_optimus_0/` | `ST_Predict_leakage.R` |
| 4 | Keras head (dropout → dense 512 → dropout → 258 linear outputs), 3 conditions × 5 folds × 3 random starts, then the scores | `ST_Predict_leakage.R` |

The cohort is breast cancer only. 165 sections pass the gene-panel filter:

| Source | Sections | Origin |
|---|---|---|
| Legacy ST | 100 | HEST-1k |
| Visium, Bassiouni et al. (GSE210616) | 43 | GEO; full-resolution H&E from the `.cloupe` files |
| Visium, Coutant et al. (GSE213688) | 15 | GEO; H&E and spot positions from Zenodo 20727406 |
| Visium, HEST-1k, no patient label | 7 | HEST-1k |

The 7 sections without a patient label are used only to choose the genes. The experiment tests the other 158 sections, which come from 65 patients.

`metadata/` holds the small tables the build needs:
- HEST-1k section ids and their rows of HEST's source table (v1.3.0);
- GSE210616 sample titles, which give the patients;
- gene-symbol maps (Ensembl → symbol; retired → current HGNC symbol).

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
        -v "$PWD/results:/opt/st_predict/results" -v "$HOME/.cache/huggingface:/hf" st_predict "$@"; }
run python scripts/download_data.py                                      # phase 0
run python scripts/build_breast_triples.py                               # phase 1
run env HF_HUB_OFFLINE=0 python -c "import timm; timm.create_model('hf-hub:bioptimus/H-optimus-0', pretrained=True)"   # fetch the weights once
run Rscript ST_Predict_leakage.R                                         # phases 2-4
```

Step A reads each section's spot files all at once (up to about 11,000), hence the raised open-file limit.

Without Docker, create the environment with `conda env create -f environment.yml`. Then install keras3 1.5.1 from CRAN; the Dockerfile has the exact command. Run the same commands from the repo root.

Approximate times on one RTX 2060 SUPER:

| Step | Time |
|---|---|
| Phase 1 | about 2 h |
| Step A (first run only) | about 40 min |
| Phase 3 (first run only) | several hours |
| Phase 4 (111 models) | about 100 min |

`STP_SMOKE=1` runs a quick end-to-end test. `STP_SEED=1 STP_STARTS=1` runs a replication with other folds, other test halves and other random starts. The replication study is in [docs/replication.md](docs/replication.md).
