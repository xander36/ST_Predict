# ST_Predict, leakage experiment
#
# Question: models that predict gene expression from H&E are often tested on patches from patients who are
# also in the training set: leave-one-*section*-out on HER2ST (Hist2ST, HisToGene, THItoGene, HGGEP,
# mclSTExp, EGN), or random splits of spots (Magic, DeepSpaCE's within-section CV).
# Hypothesis: that overstates how well the model predicts expression for a new patient.
#
# The pipeline has four phases; only which spots the model is trained on changes between conditions:
#   1 triplets: scripts/build_breast_triples.py writes every spot of the breast cohort to data/triples_breast as
#     <barcode>.png (224 px H&E patch, 112 um of tissue) / .csv (raw counts) / .txt (metadata)
#   2 preprocessing: the target genes and step A (log1p counts per 10k over the genes every section measured),
#     computed once and cached in cache/targets; step B (each gene scaled with the mean and sd of the
#     *training* spots of its technology) in every model
#   3 encoder: H-optimus-0 (Bioptimus, ViT-g/14), frozen; each patch is encoded once (the CLS token, 1536
#     numbers) and cached in cache/embeddings/h_optimus_0
#   4 keras model: one patch's encoding in, the 258-gene vector out (dropout 0.2, dense 64, dropout 0.5,
#     linear); one section per batch, MSE + (1 - r), stop on validation PCC
#
# Design. Only sections whose patient is known are tested (158 sections, 65 patients): if a section without a
# patient label shared a donor with a test section, the patient-level condition would leak too. (The 7
# sections without one still count when the target genes are chosen; genes are chosen on expression only,
# never images.) Patients go to 5 folds, balanced by spot count. In every fold the *same test spots* are scored
# in all three conditions: a fixed random half of each test section's spots (the other half can be leaked).
# Validation (for stopping) is always the next fold, other patients, so only the training set changes:
#   patient  training = the other patients only (the honest setting; what we report)
#   section  + the test patients' other sections, whole (leave-one-section-out within the fold: in round j
#            the j-th section of every test patient with 2+ sections is scored, and all of their other
#            sections are in training). Only patients with 2+ sections are scored in this condition.
#   spot     + the other half of every test section's spots (a random spot split: the training set holds
#            each test spot's neighbours, whose 112 um patches overlap it, as the spots are 100 um apart)
# Every training set is cut to the size of the patient-condition one (random spots of the other patients
# are dropped to make room for the leaked ones), so a gain is not just more data. Each condition is trained
# with 3 random starts; scores are averaged over them.
#
# Scores (docs/toolbox_metrics.md): Pearson r of each gene within each test section (ours), and two pooled
# versions some papers use: over all of a patient's scored spots, and over all scored spots of a fold of one
# technology. Paired by patient group: Wilcoxon signed-rank test and a 95% bootstrap interval.
# Per gene: how much each leak raises r, against the share of the gene's variance that lies between patients.
#
# Run from the repo root, after phase 1 (see README.md):
#   Rscript ST_Predict_leakage.R                  the experiment
#   STP_SMOKE=1 Rscript ST_Predict_leakage.R      quick test: 3 patients per fold, 2 epochs, 1 start
#   STP_SEED=1 STP_STARTS=1 Rscript ST_Predict_leakage.R
#                                                 a replication: other folds, other test halves, other starts
#   STP_RESULTS_ONLY=1 Rscript ST_Predict_leakage.R
#                                                 the results again from a saved run (same settings), no training
#   STP_INPUT_DROPOUT=0.1 STP_STARTS=1 Rscript ST_Predict_leakage.R
#                                                 another dropout on the encoder features (default 0.2)
#   STP_HIDDEN_UNITS=1024 STP_STARTS=1 Rscript ST_Predict_leakage.R
#                                                 another hidden-layer width (default 64; 0 = no hidden layer:
#                                                 the dropped-out encoding straight to the 258 linear outputs)
# Other settings: STP_TRIPLES (default data/triples_breast), STP_CACHE (cache), STP_RESULTS (results/leakage).
# Results: <STP_RESULTS>/leakage_<stamp>_*.tsv(.gz) and figures; notes in docs/leakage_experiment.md

Sys.setenv(KERAS_BACKEND = "torch")
if (Sys.getenv("HF_HUB_OFFLINE") == "") Sys.setenv(HF_HUB_OFFLINE = "1")   # the encoder's weights are downloaded

library(tidyverse)
library(keras3)
library(Matrix)
library(furrr)
library(reticulate)
library(digest)

batch_size = 512
cohort = "breast"
triples_dir = Sys.getenv("STP_TRIPLES", "data/triples_breast")
cache_dir = Sys.getenv("STP_CACHE", "cache")
results_dir = Sys.getenv("STP_RESULTS", "results/leakage")
min_genes_measured = 15000             # sections with smaller gene panels are left out
min_counts = 100                       # spots with fewer total counts are left out
n_genes = 250                          # genes that vary most within sections ...
n_breast_genes = 50                    # ... (and a second list of 50, the same here: every section is breast) ...
min_detection = 0.05                   # ... among genes detected in at least 5% of spots, plus markers
marker_genes = c("ERBB2", "ESR1", "PGR", "MKI67", "GRB7", "KRT19", "CD3E", "CD8A", "CD68", "PTPRC",
                 "GATA3", "FOXA1", "KRT5")
n_folds = 5
encoder = "h_optimus_0"
smoke = Sys.getenv("STP_SMOKE") == "1"
seed = as.integer(Sys.getenv("STP_SEED", "0"))      # folds, test halves and random starts
n_starts = if (smoke) 1 else as.integer(Sys.getenv("STP_STARTS", "3"))
results_only = Sys.getenv("STP_RESULTS_ONLY") == "1"
input_dropout = as.numeric(Sys.getenv("STP_INPUT_DROPOUT", "0.2"))   # dropout on the encoder features
hidden_units = as.integer(Sys.getenv("STP_HIDDEN_UNITS", "64"))       # width of the hidden layer (512 until
#   2026-12-11; 64 validated best on 3 starts, docs/replication.md R7)
# run names: a width other than 512 (the first default) is in the name, so older names keep their meaning
run_tag = paste0("", if (seed != 0) paste0("seed", seed, "_"), if (input_dropout != 0.2) paste0("indrop", input_dropout, "_"),
                 if (hidden_units != 512) paste0("hidden", hidden_units, "_"))
max_epochs = if (smoke) 2 else 100
patience = 5
conditions = c(patient = "patient held out", section = "+ same patient's other sections",
               spot = "+ other spots of the same section")


### phase 2: preprocessing ###

# finished sections and every spot in them
sections = list.dirs(triples_dir, full.names = FALSE, recursive = FALSE)
sections = sections[file.exists(file.path(triples_dir, sections, ".done"))]
spots = read_tsv(file.path(triples_dir, sections, "section_index.tsv"),
                 col_types = cols(.default = "c", x_um = "d", y_um = "d", total_counts = "d", genes_detected = "d")) %>%
  filter(organ == "Breast")
sections = intersect(sections, unique(spots$section_id))
# some sections were mapped to a human + SARS-CoV-2 reference, so their human genes are named "GRCh38______ERBB2"
gene_name = function(g) str_remove(g, "^GRCh38_+")
section_genes = map(set_names(sections), function(s) gene_name(read_lines(file.path(triples_dir, s, "genes_measured.txt"))))
section_study = map_chr(set_names(sections), function(s) {
  txt = read_lines(file.path(triples_dir, filter(spots, section_id == s)$txt[1]))
  str_remove(str_subset(txt, "^dataset_title: "), "^dataset_title: ")
})
sections = sections[lengths(section_genes) >= min_genes_measured]
genes_shared = reduce(section_genes[sections], intersect)   # genes every section measured

# patient labels are only unique within a study; sections without one are each their own group
spots = spots %>%
  filter(section_id %in% sections, total_counts >= min_counts) %>%
  mutate(study = section_study[section_id],
         patient = if_else(str_trim(replace_na(patient, "")) %in% c("", "unknown", "nan"), "unknown", patient),
         group = if_else(patient == "unknown", paste(study, "| section", section_id), paste(study, "|", patient))) %>%
  arrange(section_id, unit_id)

# step A: raw counts of some spots of one section (one CSV per spot) -> log1p(counts per 10k), with totals over
# the shared genes only (so whole-transcriptome sections of different studies are on the same scale)
read_section = function(rows) {
  files = file.path(triples_dir, rows$csv)
  long = read_csv(files, id = "path", col_types = "fi", progress = FALSE)   # gene as a factor: fast to look up
  j = match(gene_name(levels(long$gene)), genes_shared)[as.integer(long$gene)]       # column of each gene (NA = not shared)
  keep = !is.na(j)
  counts = sparseMatrix(i = match(long$path, files)[keep], j = j[keep], x = long$count[keep],
                        dims = c(nrow(rows), length(genes_shared)))
  totals = rowSums(counts)
  log_norm = Diagonal(x = 1e4 / pmax(totals, 1)) %*% counts
  log_norm@x = log1p(log_norm@x)
  colnames(counts) = colnames(log_norm) = genes_shared
  list(counts = counts, log_norm = log_norm, totals = totals)
}

# The target genes and every spot's step A values. Reading every spot's CSV takes about 40 minutes, so the
# result is cached; the file's name depends on the sections and the gene settings.
target_key = digest(list(sort(unique(spots$section_id)), min_counts, n_genes, n_breast_genes, min_detection,
                         marker_genes, "within-section v1"))
target_file = file.path(cache_dir, "targets", paste0(cohort, "_", substr(target_key, 1, 12), ".rds"))
if (!file.exists(target_file)) {
  dir.create(dirname(target_file), recursive = TRUE, showWarnings = FALSE)
  # Genes are chosen on 300 random spots per section by their variance *within* sections. The random numbers
  # are drawn as the pipeline first drew them (seed 0, then one number per patient group for its fold
  # assignment, then the spots), so the same 258 genes come out.
  set.seed(0)
  invisible(runif(n_distinct(spots$group)))
  gene_spots = spots %>%
    group_by(section_id) %>%
    slice_sample(n = 300) %>%
    ungroup()
  plan(multisession, workers = 8)
  cat("Choosing genes on", nrow(gene_spots), "spots ...\n")
  section_stats = future_map(split(gene_spots, gene_spots$section_id), function(rows) {
    x = read_section(rows)
    n = nrow(rows)
    tibble(gene = genes_shared, n = n,
           within_ss = colSums(x$log_norm^2) - colSums(x$log_norm)^2 / n,   # sum of squares around the section mean
           detected = colSums(x$counts > 0),
           breast = rows$organ[1] == "Breast")
  }, .options = furrr_options(scheduling = 10, seed = TRUE)) %>%
    bind_rows()
  top_within = function(stats, n_top) {
    stats %>%
      group_by(gene) %>%
      summarise(within_var = sum(within_ss) / sum(n), detection = sum(detected) / sum(n)) %>%
      filter(detection >= min_detection, !str_detect(gene, "^MT-|^RP[SL][0-9]")) %>%   # not mitochondrial / ribosomal
      slice_max(within_var, n = n_top) %>%
      pull(gene)
  }
  genes = top_within(section_stats, n_genes) %>%
    union(top_within(filter(section_stats, breast), n_breast_genes)) %>%
    union(intersect(marker_genes, genes_shared))
  cat("Reading", nrow(spots), "spot CSVs ...\n")
  values = future_map(split(spots, spots$section_id), function(rows) {
    x = read_section(rows)
    bind_cols(tibble(unit_id = rows$unit_id, shared_counts = x$totals), as_tibble(as.matrix(x$log_norm[, genes, drop = FALSE])))
  }, .options = furrr_options(scheduling = 10)) %>%
    bind_rows()
  plan(sequential)                     # free the reading workers' memory
  saveRDS(list(genes = genes, values = values), target_file)
  rm(values, section_stats)
}
cached = readRDS(target_file)
genes = cached$genes

# only sections with a known patient are tested; patients go to folds balanced by spot count
set.seed(seed)
spots = filter(spots, patient != "unknown")
groups = spots %>%
  count(group, name = "n") %>%
  mutate(r = runif(n())) %>%
  arrange(desc(n), r) %>%
  mutate(fold = NA)
fold_total = numeric(n_folds)
for (i in seq_len(nrow(groups))) {
  f = order(fold_total)[1]
  groups$fold[i] = f
  fold_total[f] = fold_total[f] + groups$n[i]
}
targets = spots %>%
  mutate(fold = groups$fold[match(group, groups$group)]) %>%
  inner_join(cached$values, by = "unit_id") %>%
  filter(shared_counts > 0) %>%
  arrange(section_id, unit_id)
rm(cached)
if (smoke) {                           # per fold the 2 largest patients and the largest legacy ST one
  group_tech = distinct(spots, group, technology)
  keep = groups %>%
    left_join(group_tech, by = "group") %>%
    group_by(fold) %>%
    filter(row_number() <= 2 | group == group[technology != "Visium"][1]) %>%
    pull(group)
  targets = filter(targets, group %in% keep)
}

# the test spots: a fixed random half of every section's spots, scored in all three conditions
targets = targets %>%
  group_by(section_id) %>%
  mutate(scored = sample(rep(c(TRUE, FALSE), length.out = n()))) %>%
  ungroup()
# each patient's sections numbered 1, 2, ... (for the rounds of the section condition)
section_number = targets %>%
  distinct(group, section_id) %>%
  arrange(group, section_id) %>%
  group_by(group) %>%
  mutate(number = row_number(), sections_of_patient = n()) %>%
  ungroup()
targets = left_join(targets, section_number, by = c("group", "section_id"))

Y = as.matrix(targets[, genes])
targets = select(targets, -all_of(genes))
print(targets %>% group_by(fold) %>%
        summarise(spots = n(), sections = n_distinct(section_id), patients = n_distinct(group),
                  multi_section_patients = n_distinct(group[sections_of_patient > 1]),
                  visium = n_distinct(section_id[technology == "Visium"])))
cat(nrow(targets), "spots,", n_distinct(targets$section_id), "sections,", n_distinct(targets$group), "patients,",
    length(genes), "target genes\n")


### phase 3: the frozen encoder ###

# Each patch goes through H-optimus-0 once; its CLS token is saved per section (every spot of the section,
# row names = unit ids). Sections already in the cache are skipped. On a GPU the network runs in half
# precision (fits in 8 GB); on a CPU in single precision (slow: about a second per patch).
emb_dir = file.path(cache_dir, "embeddings", encoder)
dir.create(emb_dir, recursive = TRUE, showWarnings = FALSE)
todo = setdiff(unique(targets$section_id), str_remove(list.files(emb_dir, pattern = "[.]rds$"), "[.]rds$"))
if (length(todo) > 0 && !results_only) {
  enc = py_run_string("
import numpy as np, torch, timm
from concurrent.futures import ThreadPoolExecutor
from PIL import Image

class HOptimus0:
    MEAN, STD = (0.707223, 0.578729, 0.703617), (0.211883, 0.230117, 0.177517)   # the authors' normalisation
    def __init__(self):
        self.device = 'cuda' if torch.cuda.is_available() else 'cpu'
        self.half = self.device == 'cuda'
        net = timm.create_model('hf-hub:bioptimus/H-optimus-0', pretrained=True, num_classes=0,
                                init_values=1e-5, dynamic_img_size=False).eval().to(self.device)
        self.net = net.half() if self.half else net
        self.mean = torch.tensor(self.MEAN, device=self.device).view(1, 3, 1, 1) * 255
        self.std = torch.tensor(self.STD, device=self.device).view(1, 3, 1, 1) * 255
        self.pool = ThreadPoolExecutor(8)
    def encode(self, paths, batch_size=64):     # PNG files (224 x 224 RGB) -> n x 1536 float32
        read = lambda p: np.asarray(Image.open(p).convert('RGB'))
        out = []
        for s in range(0, len(paths), batch_size):
            x = torch.from_numpy(np.stack(list(self.pool.map(read, paths[s:s + batch_size])))).to(self.device).float()
            x = (x.permute(0, 3, 1, 2) - self.mean) / self.std
            with torch.no_grad():
                out.append(self.net(x.half() if self.half else x).float().cpu().numpy())
        return np.concatenate(out)
")
  backbone = enc$HOptimus0()
  cat("Encoding", sum(spots$section_id %in% todo), "patches in", length(todo), "sections on", backbone$device, "...\n")
  t0 = Sys.time()
  for (k in seq_along(todo)) {
    rows = filter(spots, section_id == todo[k])
    emb = backbone$encode(file.path(triples_dir, rows$png))
    rownames(emb) = rows$unit_id
    saveRDS(emb, file.path(emb_dir, paste0(todo[k], ".rds")))
    if (k %% 10 == 0 || k == length(todo)) {
      cat(k, "/", length(todo), "sections,", round(as.numeric(difftime(Sys.time(), t0, units = "mins"))), "min\n")
    }
  }
  rm(backbone)
  invisible(import("gc")$collect())
  import("torch")$cuda$empty_cache()
}



### phase 4: keras model ###

np = import("numpy", convert = FALSE)
helpers = py_run_string("
import numpy as np, keras

def put(X, start, block):
    X[start:start + block.shape[0]] = block

def column_stats(X, idx, step=256):    # mean and sd of each column over rows idx
    idx = np.asarray(idx, np.int64).reshape(-1)
    m = np.empty(X.shape[1], np.float32)
    s = np.empty(X.shape[1], np.float32)
    for j in range(0, X.shape[1], step):
        block = X[idx, j:j + step].astype(np.float32)
        m[j:j + step] = block.mean(axis=0)
        s[j:j + step] = block.std(axis=0) + 1e-6
    return m, s

def scaled(Y, tech, mean, sd):         # step B: each spot scaled with its technology's mean and sd
    t = np.asarray(tech, np.int64).reshape(-1)
    return ((Y - np.asarray(mean, np.float32)[t]) / np.asarray(sd, np.float32)[t]).astype(np.float32)

class Spots(keras.utils.PyDataset):
    # batches of spots (rows idx): each spot's own features, standardised, and its gene values if Y is given;
    # by_section: every batch holds spots of one section only; shuffled every epoch if shuffle
    def __init__(self, T, mean, sd, SEC, idx, Y=None, batch_size=512, by_section=False, shuffle=False, seed=0):
        super().__init__(workers=4, use_multiprocessing=False, max_queue_size=16)
        self.T, self.mean, self.sd, self.Y = T, mean, sd, Y
        self.idx = np.asarray(idx, np.int64).reshape(-1)
        self.batch_size, self.by_section, self.shuffle = int(batch_size), by_section, shuffle
        self.rng = np.random.default_rng(int(seed))
        sec = np.asarray(SEC)[self.idx]
        self.groups = [np.flatnonzero(sec == s) for s in np.unique(sec)]
        self.make_batches()
    def make_batches(self):
        if self.by_section:
            b = []
            for g in self.groups:
                g = self.rng.permutation(g) if self.shuffle else g
                b += np.array_split(g, int(np.ceil(len(g) / self.batch_size)))
            if self.shuffle:
                b = [b[i] for i in self.rng.permutation(len(b))]
        else:
            p = self.rng.permutation(len(self.idx)) if self.shuffle else np.arange(len(self.idx))
            b = [p[j:j + self.batch_size] for j in range(0, len(p), self.batch_size)]
        self.batches = b
    def __len__(self):
        return len(self.batches)
    def on_epoch_end(self):
        if self.shuffle:
            self.make_batches()
    def __getitem__(self, i):
        j = self.idx[self.batches[i]]
        x = (self.T[j].astype(np.float32) - self.mean) / self.sd
        return x if self.Y is None else (x, self.Y[j])
", convert = FALSE)

if (!results_only) {
  n_emb = ncol(readRDS(file.path(emb_dir, paste0(targets$section_id[1], ".rds"))))
  cat("Building the feature table (", n_emb, "features ) ...\n")
  Tab = np$empty(tuple(nrow(targets), n_emb), dtype = "float16")
  targets_by_section = split(seq_len(nrow(targets)), targets$section_id)
  for (s in unique(targets$section_id)) {
    i = targets_by_section[[s]]
    helpers$put(Tab, i[1] - 1L, np$array(readRDS(file.path(emb_dir, paste0(s, ".rds")))[targets$unit_id[i], , drop = FALSE], dtype = "float32"))
  }
}
SEC = np$array(match(targets$section_id, unique(targets$section_id)), dtype = "int64")
technologies = sort(unique(targets$technology))
TECH = match(targets$technology, technologies)
Y_np = np$array(Y, dtype = "float32")
invisible(gc())

# noise ceiling of each gene in each section (MISO), on the scored spots
ceilings = map_dfr(split(which(targets$scored), targets$section_id[targets$scored]), function(i) {
  counts = round(expm1(Y[i, , drop = FALSE]) * targets$shared_counts[i] / 1e4)
  mu = colMeans(counts)
  v = colMeans(counts^2) - mu^2
  tibble(section_id = targets$section_id[i[1]], gene = genes,
         rmax = if_else(v > 0, pmin(pmax(1 - mu / v, 0), 1), NA_real_))
})

build_model = function(n_out = length(genes)) {
  patch = keras_input(shape = n_emb, name = "patch")
  out = patch %>% layer_dropout(rate = input_dropout)
  if (hidden_units > 0) {   # STP_HIDDEN_UNITS=0: a linear head, no hidden layer
    out = out %>%
      layer_dense(units = hidden_units, activation = "relu") %>%
      layer_dropout(rate = 0.5)
  }
  out = out %>% layer_dense(units = n_out)
  keras_model(inputs = patch, outputs = out)
}

mse_and_correlation = function(y_true, y_pred) {
  yt = op_subtract(y_true, op_mean(y_true, axis = 1, keepdims = TRUE))
  yp = op_subtract(y_pred, op_mean(y_pred, axis = 1, keepdims = TRUE))
  r = op_divide(op_sum(op_multiply(yt, yp), axis = 1),
                op_sqrt(op_add(op_multiply(op_sum(op_square(yt), axis = 1), op_sum(op_square(yp), axis = 1)), 1e-8)))
  op_add(op_mean(op_square(op_subtract(y_true, y_pred))), op_subtract(1, op_mean(r)))
}

column_cor = function(a, b) {
  a = sweep(a, 2, colMeans(a))
  b = sweep(b, 2, colMeans(b))
  r = colSums(a * b) / sqrt(colSums(a^2) * colSums(b^2))
  r[!is.finite(r)] = NA
  r
}

mean_section_pcc = function(y, pred, section) {
  map_dbl(split(seq_len(nrow(y)), section), function(i) {
    if (length(i) < 30) NA else mean(column_cor(y[i, , drop = FALSE], pred[i, , drop = FALSE]), na.rm = TRUE)
  }) %>%
    mean(na.rm = TRUE)
}

as_index = function(i) np$array(as.integer(i - 1L), dtype = "int64")

# One version-3 model trained on the spots tr (stopping on va) -> its predictions for the spots te, back in
# log1p counts per 10k. Step B and the feature standardisation use tr, whatever it holds.
run_model = function(tr, va, te, seed) {
  y_mean = t(sapply(seq_along(technologies), function(k) colMeans(Y[tr[TECH[tr] == k], , drop = FALSE])))
  y_sd = t(sapply(seq_along(technologies), function(k) pmax(apply(Y[tr[TECH[tr] == k], , drop = FALSE], 2, sd), 1e-6)))
  Y_scaled = helpers$scaled(Y_np, TECH - 1L, y_mean, y_sd)
  feat = helpers$column_stats(Tab, as_index(tr))
  data = function(i, y = NULL, shuffle = FALSE, by_section = FALSE) {
    helpers$Spots(Tab, py_get_item(feat, 0L), py_get_item(feat, 1L), SEC, as_index(i), Y = y,
                  batch_size = batch_size, by_section = by_section, shuffle = shuffle, seed = seed)
  }
  set_random_seed(seed)
  mod = build_model()
  compile(mod, optimizer = optimizer_adam(learning_rate = 1e-4), loss = mse_and_correlation)
  train = data(tr, Y_scaled, shuffle = TRUE, by_section = TRUE)
  val_inputs = data(va)
  best = -Inf
  best_weights = get_weights(mod)
  wait = 0
  epochs = 0
  repeat {                             # keep the epoch with the best validation PCC
    epochs = epochs + 1
    fit(mod, train, epochs = 1, verbose = 0)
    score = mean_section_pcc(Y[va, , drop = FALSE], predict(mod, val_inputs, verbose = 0), targets$section_id[va])
    if (is.finite(score) && score > best) {
      best = score
      best_weights = get_weights(mod)
      wait = 0
    } else {
      wait = wait + 1
    }
    if (wait >= patience || epochs >= max_epochs) break
  }
  set_weights(mod, best_weights)
  pred = predict(mod, data(te), verbose = 0)
  tt = TECH[te]
  pred = pred * y_sd[tt, , drop = FALSE] + y_mean[tt, , drop = FALSE]
  rm(mod, train, val_inputs, Y_scaled, feat)
  invisible(gc())
  invisible(import("gc")$collect())
  list(pred = pred, epochs = epochs, val = best)
}

# training spots of the leaky conditions: the leaked spots, plus random spots of the other patients so that
# the total is the size of the patient condition's training set
matched = function(base, leak, seed) {
  set.seed(seed)
  sort(c(sample(base, length(base) - length(leak)), leak))
}


### train and test: 3 conditions x 5 folds x 3 random starts ###

scored_rows = which(targets$scored)
row_of = match(seq_len(nrow(targets)), scored_rows)         # row of a target spot in the prediction tables
predictions = list()
runs = list()
for (start in seq_len(if (results_only) 0 else n_starts)) {
  pred = map(conditions, ~ matrix(NA_real_, length(scored_rows), length(genes), dimnames = list(NULL, genes)))
  for (f in seq_len(n_folds)) {
    val_fold = f %% n_folds + 1
    base = which(!targets$fold %in% c(f, val_fold))
    va = which(targets$fold == val_fold)
    test = which(targets$fold == f)
    te = test[targets$scored[test]]
    model_seed = 100000L * seed + 1000L * start + 10L * f      # seed 0: the seeds of the published run
    log_run = function(condition, round, tr, te, fit, t0) {
      runs[[length(runs) + 1]] <<- tibble(start = start, fold = f, condition = condition, round = round,
                                          training_spots = length(tr), leaked_spots = sum(targets$fold[tr] == f),
                                          test_spots = length(te), epochs = fit$epochs, val_pcc = fit$val,
                                          minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
      cat(sprintf("start %d fold %d %-8s round %d: %6d training spots (%5d leaked), %5d test spots, %3d epochs, val PCC %.3f\n",
                  start, f, condition, round, length(tr), sum(targets$fold[tr] == f), length(te), fit$epochs, fit$val))
    }

    # patient held out
    t0 = Sys.time()
    fit = run_model(base, va, te, model_seed + 1L)
    pred$patient[row_of[te], ] = fit$pred
    log_run("patient", 1, base, te, fit, t0)

    # same patient's other sections in training: round j scores the j-th section of every test patient
    # with 2+ sections; their other sections (whole) are in training
    multi = test[targets$sections_of_patient[test] > 1]
    for (j in seq_len(max(c(0, targets$number[multi])))) {
      t0 = Sys.time()
      scored_now = multi[targets$number[multi] == j]
      te_j = scored_now[targets$scored[scored_now]]
      leak = setdiff(multi, scored_now)
      tr = matched(base, leak, model_seed + 2L + j)
      fit = run_model(tr, va, te_j, model_seed + 2L)
      pred$section[row_of[te_j], ] = fit$pred
      log_run("section", j, tr, te_j, fit, t0)
    }

    # the other half of every test section's spots in training
    t0 = Sys.time()
    leak = test[!targets$scored[test]]
    tr = matched(base, leak, model_seed + 3L)
    fit = run_model(tr, va, te, model_seed + 3L)
    pred$spot[row_of[te], ] = fit$pred
    log_run("spot", 1, tr, te, fit, t0)
  }
  predictions[[start]] = pred
}
# everything the results need, so they can be recomputed without training again (STP_RESULTS_ONLY=1)
state_file = file.path(cache_dir, "leakage", paste0(if (smoke) "smoke_" else "", "state", if (run_tag != "") paste0("_", sub("_$", "", run_tag)), ".rds"))
if (results_only) {
  state = readRDS(state_file)
  stopifnot(identical(state$targets$unit_id, targets$unit_id), identical(state$targets$scored, targets$scored))
  predictions = state$predictions
  runs = state$runs
  rm(state)
} else {
  runs = bind_rows(runs)
  dir.create(dirname(state_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(targets = targets, Y = Y, genes = genes, predictions = predictions, runs = runs, ceilings = ceilings),
          state_file, compress = FALSE)
}


### results ###

# Pearson r of each gene within each group of scored spots (groups with at least 30 spots)
score_by = function(key, keep = rep(TRUE, length(scored_rows))) {
  rows = targets[scored_rows, ]
  y = Y[scored_rows, , drop = FALSE]
  imap_dfr(predictions, function(pred, start) {
    imap_dfr(pred, function(p, condition) {
      ok = keep & !is.na(p[, 1])
      map_dfr(split(which(ok), key[ok]), function(i) {
        if (length(i) < 30) return(NULL)
        tibble(start = start, condition = condition, unit = key[i[1]], group = rows$group[i[1]],
               technology = rows$technology[i[1]], spots = length(i), gene = genes,
               pcc = column_cor(y[i, , drop = FALSE], p[i, , drop = FALSE]))
      })
    })
  }) %>%
    group_by(condition, unit, group, technology, spots, gene) %>%      # average over the random starts
    summarise(pcc = mean(pcc), .groups = "drop") %>%
    mutate(condition = factor(condition, names(conditions)))
}
srows = targets[scored_rows, ]
multi_spot = srows$sections_of_patient > 1                  # spots every condition scores
within_section = score_by(srows$section_id) %>%
  left_join(ceilings, by = c("unit" = "section_id", "gene"))
within_patient_pooled = score_by(srows$group, multi_spot)
test_set_pooled = score_by(paste("fold", srows$fold, "|", srows$technology), multi_spot)

# one number per unit (mean over genes), then per patient group
unit_means = function(scores) {
  scores %>%
    group_by(condition, unit, group, technology) %>%
    summarise(pcc = mean(pcc, na.rm = TRUE), .groups = "drop")
}
patient_means = function(scores) {
  unit_means(scores) %>%
    group_by(condition, group, technology) %>%
    summarise(pcc = mean(pcc), .groups = "drop")
}

# paired by patient group: condition b against a
compare = function(scores, a, b, label, tech = NULL) {
  techs = if (is.null(tech)) technologies else tech
  d = patient_means(scores) %>%
    filter(condition %in% c(a, b), technology %in% techs) %>%
    select(condition, group, pcc) %>%
    pivot_wider(names_from = condition, values_from = pcc) %>%
    drop_na()
  if (nrow(d) < 2 || !all(c(a, b) %in% names(d))) return(NULL)
  diff = d[[b]] - d[[a]]
  boot = replicate(10000, mean(sample(diff, replace = TRUE)))
  tibble(score = label, technology = if (is.null(tech)) "both" else tech, comparison = paste(b, "vs", a),
         patients = length(diff), better = sum(diff > 0), mean_a = mean(d[[a]]), mean_b = mean(d[[b]]),
         difference = mean(diff), ci_low = quantile(boot, 0.025), ci_high = quantile(boot, 0.975),
         p = wilcox.test(diff)$p.value)
}
pairs = list(c("patient", "section"), c("patient", "spot"), c("section", "spot"))
comparisons = bind_rows(
  map(pairs, ~ compare(within_section, .x[1], .x[2], "within section")),
  map(pairs, ~ compare(within_section, .x[1], .x[2], "within section", "Visium")),
  map(pairs, ~ compare(within_section, .x[1], .x[2], "within section", "Spatial Transcriptomics")),
  map(pairs, ~ compare(within_patient_pooled, .x[1], .x[2], "pooled within patient")))

print("Scored sections per condition: mean within-section PCC (sections of patients with 2+ sections: all conditions)")
headline = unit_means(within_section) %>%
  left_join(srows %>% distinct(section_id, sections_of_patient), by = c("unit" = "section_id")) %>%
  group_by(condition, technology) %>%
  summarise(sections = n(), mean_pcc = mean(pcc),
            multi_sections = sum(sections_of_patient > 1), mean_pcc_multi = mean(pcc[sections_of_patient > 1]),
            .groups = "drop")
print(headline, width = 200)
print("Paired by patient group (mean over each patient's scored sections)")
print(comparisons, n = 50, width = 250)

print("Pooled over all scored spots of a fold of one technology (patients with 2+ sections), mean over folds")
pooled_summary = unit_means(test_set_pooled) %>%
  group_by(condition, technology) %>%
  summarise(folds = n(), mean_pcc = mean(pcc), min = min(pcc), max = max(pcc), .groups = "drop")
print(pooled_summary, width = 200)

print("The same spots and models, scored three ways (patients with 2+ sections)")
score_ways = bind_rows(
  unit_means(filter(within_section, unit %in% srows$section_id[multi_spot])) %>% mutate(score = "within section"),
  unit_means(within_patient_pooled) %>% mutate(score = "pooled within patient"),
  unit_means(test_set_pooled) %>% mutate(score = "pooled over the test set")) %>%
  group_by(score, condition) %>%
  summarise(pcc = mean(pcc), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = pcc)
print(score_ways, width = 200)

# per gene: the raise from each leak (within-section r, sections every condition scores), against the share
# of the gene's variance that lies between patients (step A values, within each technology, all spots)
between_share = map_dfr(technologies, function(tech) {
  i = which(targets$technology == tech)
  y = Y[i, , drop = FALSE]
  g = factor(targets$group[i])
  centred = sweep(y, 2, colMeans(y))
  patient_mean = rowsum(centred, g) / as.vector(table(g))
  tibble(technology = tech, gene = genes,
         between = colSums(patient_mean[as.integer(g), , drop = FALSE]^2) / colSums(centred^2))
})
gene_raise = within_section %>%
  filter(unit %in% srows$section_id[multi_spot]) %>%
  group_by(condition, technology, gene) %>%
  summarise(pcc = mean(pcc, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = pcc) %>%
  mutate(section_raise = section - patient, spot_raise = spot - patient) %>%
  left_join(between_share, by = c("technology", "gene"))
print("Per gene: does a leak help more when more of the gene's variance lies between patients? (Spearman)")
print(gene_raise %>%
        group_by(technology) %>%
        summarise(genes = n(),
                  r_section = cor(section_raise, between, method = "spearman", use = "complete.obs"),
                  r_spot = cor(spot_raise, between, method = "spearman", use = "complete.obs"),
                  mean_section_raise = mean(section_raise, na.rm = TRUE),
                  mean_spot_raise = mean(spot_raise, na.rm = TRUE)))
print("Breast markers (within-section PCC, sections every condition scores)")
print(gene_raise %>% filter(gene %in% marker_genes) %>% arrange(technology, gene), n = 30, width = 200)
print("Genes most raised by the section leak")
print(gene_raise %>% group_by(technology) %>% slice_max(section_raise, n = 8), n = 30, width = 200)

print("Genes with mean within-section PCC above 0.3 / 0.5 (headline counts some papers report)")
print(within_section %>%
        filter(unit %in% srows$section_id[multi_spot]) %>%
        group_by(condition, technology, gene) %>%
        summarise(pcc = mean(pcc, na.rm = TRUE), .groups = "drop") %>%
        group_by(condition, technology) %>%
        summarise(above_0.3 = sum(pcc > 0.3), above_0.5 = sum(pcc > 0.5), .groups = "drop"))
print(runs %>% group_by(condition) %>% summarise(models = n(), mean_epochs = mean(epochs), minutes = sum(minutes)))

# keep the full tables, the first start's predictions, and two figures
stamp = format(Sys.time(), "%Y%m%d_%H%M%S")
out = file.path(results_dir, paste0(if (smoke) "smoke_" else "", "leakage_", run_tag, stamp))
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(within_section, paste0(out, "_within_section_genes.tsv.gz"))
write_tsv(within_patient_pooled, paste0(out, "_pooled_patient_genes.tsv.gz"))
write_tsv(test_set_pooled, paste0(out, "_pooled_test_set_genes.tsv.gz"))
write_tsv(comparisons, paste0(out, "_comparisons.tsv"))
write_tsv(headline, paste0(out, "_headline.tsv"))
write_tsv(score_ways, paste0(out, "_score_ways.tsv"))
write_tsv(gene_raise, paste0(out, "_gene_raise.tsv"))
write_tsv(runs, paste0(out, "_runs.tsv"))
write_tsv(targets %>% select(unit_id, section_id, group, technology, fold, scored, number, sections_of_patient),
          paste0(out, "_spots.tsv.gz"))
saveRDS(list(rows = scored_rows, unit_id = targets$unit_id[scored_rows], predictions = predictions[[1]]),
        paste0(out, "_predictions_start1.rds"))

# each patient's mean within-section PCC under the three conditions (patients with 2+ sections)
fig = patient_means(filter(within_section, unit %in% srows$section_id[multi_spot]))
p = ggplot(fig, aes(x = condition, y = pcc, group = group)) +
  geom_line(alpha = 0.3) +
  geom_point(alpha = 0.6, size = 1) +
  stat_summary(aes(group = 1), fun = mean, geom = "line", colour = "firebrick", linewidth = 1.2) +
  facet_wrap(~ technology) +
  scale_x_discrete(labels = function(x) str_wrap(conditions[x], 20)) +
  theme_bw() + theme(panel.spacing.x = unit(1.5, "lines")) +
  labs(x = NULL, y = "Mean within-section PCC (one line per patient)",
       title = "The same test spots, scored after three ways of choosing the training spots")
ggsave(paste0(out, "_patients.png"), width = 10, height = 5, plot = p)
p = ggplot(gene_raise, aes(x = between, y = section_raise)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(alpha = 0.5, size = 1) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "firebrick") +
  facet_wrap(~ technology) +
  theme_bw() + theme(panel.spacing.x = unit(1.5, "lines")) +
  labs(x = "Share of the gene's variance between patients", y = "PCC raise from the same patient's other sections",
       title = "Which genes the section leak helps")
ggsave(paste0(out, "_genes.png"), width = 10, height = 5, plot = p)
cat("written", out, "\n")
