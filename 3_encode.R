# ST_Predict, step 3: encode the H&E patch of every spot of the cohort's sections with H-optimus-0 (frozen). One
# matrix per section, cache/embeddings/h_optimus_0/<section>.rds: one row per spot (row names = unit ids), 1536
# columns.
# Sections that already have a file are skipped. Needs a GPU. H-optimus-0 is gated on Hugging Face: accept its
# terms and run huggingface-cli login first.

library(tidyverse)
library(reticulate)

# the network (timm, PyTorch) and the authors' image normalisation; runs in half precision to fit in 8 GB
py_run_string("
import numpy as np, torch, timm
from PIL import Image

model = timm.create_model('hf-hub:bioptimus/H-optimus-0', pretrained=True, num_classes=0, init_values=1e-5,
                          dynamic_img_size=False).eval().cuda().half()
mean = torch.tensor([0.707223, 0.578729, 0.703617], device='cuda').view(1, 3, 1, 1) * 255
std = torch.tensor([0.211883, 0.230117, 0.177517], device='cuda').view(1, 3, 1, 1) * 255

def encode(paths):
    out = []
    for i in range(0, len(paths), 64):
        x = np.stack([np.asarray(Image.open(p).convert('RGB')) for p in paths[i:i + 64]])
        x = torch.from_numpy(x).cuda().float()
        x = (x.permute(0, 3, 1, 2) - mean) / std
        with torch.no_grad():
            out.append(model(x.half()).float().cpu().numpy())
    return np.concatenate(out)
")

dir.create("cache/embeddings/h_optimus_0", recursive = TRUE, showWarnings = FALSE)

# the sections of the cohort, chosen by 1_get_data.py
cohort = read_tsv("data/triples_breast/cohort.tsv", col_types = cols(.default = "c"))
sections = unique(cohort$section_id)

for (s in sections) {
  out_file = file.path("cache/embeddings/h_optimus_0", paste0(s, ".rds"))
  if (file.exists(out_file)) next

  spots = read_tsv(file.path("data/triples_breast", s, "section_index.tsv"), col_types = cols(.default = "c"))
  emb = py$encode(file.path("data/triples_breast", spots$png))
  rownames(emb) = spots$unit_id
  saveRDS(emb, out_file)

  print(paste(s, nrow(emb), "spots"))
}
