# ST_Predict leakage experiment: R (tidyverse, keras3 on the torch backend) + Python (PyTorch, timm).
#
# Build:  docker build -t st_predict .            (or podman build)
# Run:    see README.md (data, cache and results are mounted from the host; GPU with --gpus all)
FROM docker.io/condaforge/miniforge3:latest

WORKDIR /opt/st_predict
COPY environment.yml .
# no GPU is visible while building, so tell the solver which CUDA the run-time driver offers
RUN CONDA_OVERRIDE_CUDA=13.0 mamba env create -f environment.yml && mamba clean -afy
ENV PATH=/opt/conda/envs/stp/bin:$PATH \
    RETICULATE_PYTHON=/opt/conda/envs/stp/bin/python \
    KERAS_BACKEND=torch \
    PYTHONNOUSERSITE=1 \
    HF_HOME=/hf
RUN Rscript -e 'options(repos = "https://cloud.r-project.org"); \
    remotes::install_version("dotty", "0.1.0", upgrade = "never"); \
    remotes::install_version("tfruns", "1.5.4", upgrade = "never"); \
    remotes::install_version("keras3", "1.5.1", upgrade = "never"); \
    library(keras3)'

COPY metadata metadata
COPY 1_get_data.py 2_choose_genes.R 3_encode.R 4_ST_Predict_leakage.R ./
