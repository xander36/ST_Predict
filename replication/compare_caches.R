# R2/R3 check: step A and the H-optimus-0 encodings computed afresh in the container against the published caches.
# Usage: Rscript replication/compare_caches.R <published cache dir> <new cache dir> <out prefix>
suppressMessages(library(tidyverse))
args = commandArgs(trailingOnly = TRUE)
old_dir = args[1]; new_dir = args[2]; out = args[3]

# phase 2: the target genes and every spot's step A values
f = basename(list.files(file.path(new_dir, "targets"), "^breast_[0-9a-f]+[.]rds$"))
stopifnot(length(f) == 1, file.exists(file.path(old_dir, "targets", f)))   # same name: same sections and settings
old = readRDS(file.path(old_dir, "targets", f))
new = readRDS(file.path(new_dir, "targets", f))
v_old = as.matrix(old$values[match(new$values$unit_id, old$values$unit_id), -1])
v_new = as.matrix(new$values[, -1])
targets = tibble(cache_file = f, genes_identical = identical(old$genes, new$genes), genes = length(new$genes),
                 spots_old = nrow(old$values), spots_new = nrow(new$values),
                 same_spots = setequal(old$values$unit_id, new$values$unit_id),
                 max_abs_difference = max(abs(v_old - v_new)), identical_values = identical(unname(v_old), unname(v_new)))
print(targets, width = 200)
write_tsv(targets, paste0(out, "_targets.tsv"))

# phase 3: encodings of the sections encoded afresh
emb = map_dfr(list.files(file.path(new_dir, "embeddings/h_optimus_0"), "[.]rds$"), function(s) {
  a = readRDS(file.path(old_dir, "embeddings/h_optimus_0", s))
  b = readRDS(file.path(new_dir, "embeddings/h_optimus_0", s))
  a = a[rownames(b), , drop = FALSE]
  cosine = rowSums(a * b) / sqrt(rowSums(a^2) * rowSums(b^2))
  tibble(section = str_remove(s, "[.]rds$"), spots = nrow(b), max_abs_difference = max(abs(a - b)),
         mean_abs_value = mean(abs(a)), min_cosine = min(cosine), median_cosine = median(cosine))
})
print(emb, n = 50)
print(summarise(emb, sections = n(), spots = sum(spots), max_abs_difference = max(max_abs_difference),
                min_cosine = min(min_cosine), median_cosine = median(median_cosine)))
write_tsv(emb, paste0(out, "_embeddings.tsv"))
