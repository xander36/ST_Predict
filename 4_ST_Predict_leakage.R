# ST_Predict, step 4: does testing on patients (or sections, or spots) that are also in the training set inflate
# the score of an H&E -> gene expression model?
#
# Cohort (chosen by 1_get_data.py): breast sections with a known patient, from patients with 2+ sections, that
# measured 15,000+ genes; spots with 100+ counts. 147 sections, 50 patients, 104,131 spots.
# Genes: metadata/target_genes.tsv (the 250 most variable genes, from 2_choose_genes.R) and
# metadata/biomarker_genes.tsv (the 12 Oncotype DX cancer genes every section measured) = 260 genes.
# Split: 5 folds, three ways: by patient, by section, by spot. Every spot is tested once,
# by a model trained on 3 folds and stopped on the 4th.
# Preprocessing of the gene expression vectors, all after the split, inside every model: log1p(counts per 10k,
# out of the spot's total over the 260 genes), then each gene scaled with the mean and sd of the training spots
# of its technology (Visium or Spatial Transcriptomics). The encodings go in as they are.
# Model: H-optimus-0 encoding (1536) -> dropout 0.2 -> dense 64, relu -> dropout 0.5 -> 260 linear outputs.
# MSE loss, Adam 1e-4, batches of 512; keeps the epoch with the best validation r (patience 10, at most 100
# epochs); 5 random seeds.
# Score: Pearson r of each gene over all the spots (each predicted by the model it was a test spot for), on the
# preprocessed scale, so the technologies' different levels don't count; averaged over the seeds, then the
# genes; for all 260 genes and for the 12 biomarkers.

Sys.setenv(KERAS_BACKEND = "torch")

library(tidyverse)
library(keras3)
library(Matrix)

set.seed(1)


# ------------------------------------------------------------------------------
# Cohort
# ------------------------------------------------------------------------------

# chosen by 1_get_data.py: the spots with 100+ counts of the breast sections that measured 15,000+ genes, from
# patients with 2+ sections (group = study | patient; 4 patients found in two studies are merged)
spots = read_tsv("data/triples_breast/cohort.tsv", col_types = cols(.default = "c", total_counts = "d"))
spots = arrange(spots, section_id, unit_id)

sections = unique(spots$section_id)
genes_shared = read_lines("data/triples_breast/shared_genes.txt")   # measured in every cohort section

print(paste(nrow(spots), "spots,", length(sections), "sections,", n_distinct(spots$group), "patients"))


# ------------------------------------------------------------------------------
# Target genes
# ------------------------------------------------------------------------------

variable_genes = read_tsv("metadata/target_genes.tsv", comment = "#")$gene
biomarker_genes = read_tsv("metadata/biomarker_genes.tsv", comment = "#")$gene

genes = union(variable_genes, biomarker_genes)
stopifnot(all(genes %in% genes_shared))

print(paste(length(genes), "target genes"))


# ------------------------------------------------------------------------------
# Split: 5 folds by patient, by section and by spot
# ------------------------------------------------------------------------------

# patients or sections to folds: in a random order, each to the fold with the fewest spots so far
random_folds = function(unit) {
  sizes = table(unit)
  fold = c()
  fold_spots = rep(0, 5)
  for (u in sample(names(sizes))) {
    f = which.min(fold_spots)
    fold[u] = f
    fold_spots[f] = fold_spots[f] + sizes[[u]]
  }
  unname(fold[unit])
}

spots = mutate(spots, fold_patient = random_folds(group), fold_section = random_folds(section_id))
spots = mutate(spots, fold_spot = sample(rep_len(1:5, n())))   # spots to folds at random, slides ignored

print(count(spots, fold_patient))
print(count(spots, fold_section))
print(count(spots, fold_spot))


# ------------------------------------------------------------------------------
# Raw counts of the target genes. Reading every spot's CSV is slow, so they are cached.
# ------------------------------------------------------------------------------

counts_file = "cache/counts.rds"

if (file.exists(counts_file)) {
  raw = readRDS(counts_file)
}

if (!file.exists(counts_file) || !all(genes %in% colnames(raw)) || !all(spots$unit_id %in% raw$unit_id)) {
  raw = list()
  for (s in sections) {
    rows = filter(spots, section_id == s)
    files = file.path("data/triples_breast", rows$csv)
    long = read_csv(files, id = "path", col_types = "ci", progress = FALSE)
    long = mutate(long, gene = str_remove(gene, "^GRCh38_+"))
    long = filter(long, gene %in% genes)
    counts = sparseMatrix(i = match(long$path, files), j = match(long$gene, genes), x = long$count,
                          dims = c(nrow(rows), length(genes)), dimnames = list(NULL, genes))
    raw[[s]] = bind_cols(unit_id = rows$unit_id, as_tibble(as.matrix(counts)))
    print(s)
  }
  raw = bind_rows(raw)
  saveRDS(raw, counts_file)
}

counts = as.matrix(raw[match(spots$unit_id, raw$unit_id), genes])
total = rowSums(counts)                  # each spot's total over the 260 genes
stopifnot(!anyNA(counts), all(total > 0))


# ------------------------------------------------------------------------------
# Encodings: one H-optimus-0 vector (1536 numbers) per spot, from 3_encode.R
# ------------------------------------------------------------------------------

E = matrix(NA, nrow(spots), 1536)
for (s in sections) {
  rows = which(spots$section_id == s)
  E[rows, ] = readRDS(file.path("cache/embeddings/h_optimus_0", paste0(s, ".rds")))[spots$unit_id[rows], ]
}
stopifnot(!anyNA(E))


# ------------------------------------------------------------------------------
# Train and test: 5 seeds x 3 splits x 5 folds
# ------------------------------------------------------------------------------

# mean over genes of the Pearson r over all the spots
mean_r = function(truth, pred) {
  mean(suppressWarnings(diag(cor(truth, pred))), na.rm = TRUE)   # a constant prediction has no r
}

predictions = list()   # per seed and split: every spot's prediction, from the model it was a test spot for
truth = list()         # per split: every spot's true values, preprocessed like that model's training spots
runs = tibble()

for (seed in 1:5) {
  predictions[[seed]] = list()

  for (split in c("patient", "section", "spot")) {
    predictions[[seed]][[split]] = matrix(NA, nrow(spots), length(genes), dimnames = list(NULL, genes))
    truth[[split]] = matrix(NA, nrow(spots), length(genes), dimnames = list(NULL, genes))
    fold = spots[[paste0("fold_", split)]]

    for (f in 1:5) {
      te = which(fold == f)
      va = which(fold == f %% 5 + 1)
      tr = which(fold != f & fold != f %% 5 + 1)

      # preprocessing of the gene expression vectors: log1p(counts per 10k, out of the spot's 260-gene total),
      # then each gene scaled with the mean and sd of the training spots of its technology
      Y = log1p(counts / total * 1e4)
      center = matrix(NA, nrow(Y), ncol(Y))
      spread = matrix(NA, nrow(Y), ncol(Y))
      for (tech in unique(spots$technology)) {
        rows = which(spots$technology == tech)
        train_rows = intersect(tr, rows)
        center[rows, ] = rep(colMeans(Y[train_rows, ]), each = length(rows))
        spread[rows, ] = rep(pmax(apply(Y[train_rows, ], 2, sd), 1e-6), each = length(rows))
      }
      Y_scaled = (Y - center) / spread

      set_random_seed(1000 * seed + 10 * match(split, c("patient", "section", "spot")) + f)

      mod = keras_model_sequential(input_shape = 1536) %>%
        layer_dropout(rate = 0.2) %>%
        layer_dense(units = 64, activation = "relu") %>%
        layer_dropout(rate = 0.5) %>%
        layer_dense(units = length(genes))

      compile(mod, optimizer = optimizer_adam(learning_rate = 1e-4), loss = "mse")

      # after every epoch: the validation r; keep the weights of the best epoch, stop after 10 without a better one
      best_r = -Inf
      best_weights = NULL
      wait = 0
      epochs = 0
      keep_best = callback_lambda(on_epoch_end = function(epoch, logs) {
        epochs <<- epochs + 1
        r = mean_r(Y_scaled[va, ], predict(mod, E[va, ], verbose = 0))
        if (r > best_r) {
          best_r <<- r
          best_weights <<- get_weights(mod)
          wait <<- 0
        } else {
          wait <<- wait + 1
          if (wait >= 10) mod$stop_training = TRUE
        }
      })

      fit(mod, E[tr, ], Y_scaled[tr, ], batch_size = 512, epochs = 100, callbacks = list(keep_best), verbose = 0)

      set_weights(mod, best_weights)
      predictions[[seed]][[split]][te, ] = predict(mod, E[te, ], verbose = 0)
      truth[[split]][te, ] = Y_scaled[te, ]

      runs = bind_rows(runs, tibble(seed = seed, split = split, fold = f, training_spots = length(tr),
                                    epochs = epochs, validation_r = best_r))
      print(tail(runs, 1))
    }
  }
}


# ------------------------------------------------------------------------------
# Score: Pearson r of each gene over all the spots
# ------------------------------------------------------------------------------

genes_r = tibble()
for (seed in 1:5) {
  for (split in c("patient", "section", "spot")) {
    r = diag(cor(truth[[split]], predictions[[seed]][[split]]))
    genes_r = bind_rows(genes_r, tibble(seed = seed, split = split, gene = genes, r = r))
  }
}

genes_r = genes_r %>%
  group_by(split, gene) %>%
  summarise(r = mean(r), .groups = "drop")

summary = genes_r %>%
  group_by(split) %>%
  summarise(all_260_genes = mean(r), biomarkers_12_genes = mean(r[gene %in% biomarker_genes]))
print(summary)

dir.create("results/leakage", recursive = TRUE, showWarnings = FALSE)
write_tsv(summary, "results/leakage/summary.tsv")
write_tsv(genes_r, "results/leakage/genes_r.tsv")
write_tsv(runs, "results/leakage/runs.tsv")
saveRDS(list(spots = spots, genes = genes, truth = truth, predictions = predictions), "results/leakage/predictions.rds")
