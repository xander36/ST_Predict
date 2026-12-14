# ST_Predict, step 2: choose the 250 most variable genes on the breast sections that are NOT in the experiment's
# cohort (their patient has only that section, or no patient label; listed by 1_get_data.py in gene_choice.tsv),
# so no spot that is ever tested helps choose the genes. Writes metadata/target_genes.tsv.
#
# Eligible genes: measured in every cohort section and every outside section; detected in 5%+ of the spots; not
# mitochondrial (MT-) or ribosomal (RPS/RPL). Ranked by the within-section variance of log1p(counts per 10k),
# pooled over the sections.

library(tidyverse)
library(Matrix)


# ------------------------------------------------------------------------------
# The sections outside the cohort (chosen by 1_get_data.py) and the eligible genes
# ------------------------------------------------------------------------------

spots = read_tsv("data/triples_breast/gene_choice.tsv", col_types = cols(.default = "c", total_counts = "d"))
outside = sort(unique(spots$section_id))

eligible = read_lines("data/triples_breast/shared_genes.txt")   # measured in every cohort section
for (s in outside) {
  measured = str_remove(read_lines(file.path("data/triples_breast", s, "genes_measured.txt")), "^GRCh38_+")
  eligible = intersect(eligible, measured)
}

print(paste(length(outside), "outside sections:"))
print(outside)
print(paste(length(eligible), "eligible genes"))


# ------------------------------------------------------------------------------
# Variance of every eligible gene within each outside section
# ------------------------------------------------------------------------------

stats = tibble()
for (s in outside) {
  rows = filter(spots, section_id == s)
  files = file.path("data/triples_breast", rows$csv)
  long = read_csv(files, id = "path", col_types = "ci", progress = FALSE)
  long = mutate(long, gene = str_remove(gene, "^GRCh38_+"))
  long = filter(long, gene %in% eligible)
  counts = sparseMatrix(i = match(long$path, files), j = match(long$gene, eligible), x = long$count,
                        dims = c(nrow(rows), length(eligible)))
  x = log1p(counts / pmax(rowSums(counts), 1) * 1e4)
  stats = bind_rows(stats, tibble(gene = eligible, n = nrow(rows),
                                  within_ss = colSums(x^2) - colSums(x)^2 / nrow(rows),   # sum of squares around the section mean
                                  detected = colSums(counts > 0)))
  print(s)
}

top = stats %>%
  group_by(gene) %>%
  summarise(within_var = sum(within_ss) / sum(n), detection = sum(detected) / sum(n)) %>%
  filter(detection >= 0.05, !str_detect(gene, "^MT-|^RP[SL][0-9]")) %>%
  arrange(desc(within_var)) %>%
  head(250)

print(top, n = 250)


# ------------------------------------------------------------------------------
# Write the list
# ------------------------------------------------------------------------------

header = c(
  "# Target genes: the 250 most variable genes, chosen by 2_choose_genes.R on breast sections OUTSIDE the cohort, so",
  "# no spot that is ever tested helped choose them. The model predicts these plus metadata/biomarker_genes.tsv.",
  paste("# Sections:", paste(outside, collapse = " ")),
  paste("# Eligible genes:", length(eligible), "(measured in every cohort and outside section); detected in 5%+ of",
        "spots; no MT-/RPS/RPL."),
  "# within_var: within-section variance of log1p(counts per 10k), pooled; detection: fraction of spots with 1+ counts.")

write_lines(header, "metadata/target_genes.tsv")
write_tsv(top, "metadata/target_genes.tsv", append = TRUE, col_names = TRUE)
