# Compares runs of ST_Predict_leakage.R that differ in one head setting (input dropout, hidden-layer width).
# The setting to keep is chosen on validation PCC (the stopping fold: other patients, never the test patients),
# using the honest condition only; test scores are reported for every setting but do not decide.
# Usage: Rscript replication/compare_settings.R <results dir> [<results dir> ...]  -> <first dir>/settings_summary.tsv

library(tidyverse)

dirs = commandArgs(trailingOnly = TRUE)
runs_files = list.files(dirs, pattern = "^leakage_.*_runs\\.tsv$", full.names = TRUE)

setting_of = function(f) {
  b = basename(f)
  tibble(input_dropout = as.numeric(str_match(b, "indrop([0-9.]+)_")[, 2] %|% "0.2"),
         hidden_units = as.integer(str_match(b, "hidden([0-9]+)_")[, 2] %|% "512"),
         stamp = str_match(b, "(\\d{8}_\\d{6})_runs")[, 2],
         prefix = str_remove(f, "_runs\\.tsv$"))
}
`%|%` = function(a, b) if_else(is.na(a), b, a)

runs = map_dfr(runs_files, setting_of) %>%
  filter(!str_detect(basename(prefix), "seed")) %>%            # seed 0 only: the published folds and halves
  group_by(input_dropout, hidden_units) %>% slice_max(stamp, n = 1) %>% ungroup()

summary = runs %>% pmap_dfr(function(input_dropout, hidden_units, stamp, prefix) {
  r = read_tsv(paste0(prefix, "_runs.tsv"), show_col_types = FALSE)
  h = read_tsv(paste0(prefix, "_headline.tsv"), show_col_types = FALSE)
  cmp = read_tsv(paste0(prefix, "_comparisons.tsv"), show_col_types = FALSE) %>% filter(score == "within section")
  test = h %>% group_by(condition) %>%
    summarise(r = weighted.mean(mean_pcc_multi, multi_sections), .groups = "drop") %>%
    deframe()
  d = function(tech, comp) cmp %>% filter(technology == tech, comparison == comp) %>% pull(difference)
  tibble(input_dropout, hidden_units, run = basename(prefix),
         val_pcc_patient = mean(r$val_pcc[r$condition == "patient"]),
         mean_epochs_patient = mean(r$epochs[r$condition == "patient"]),
         test_patient = test[["patient"]], test_section = test[["section"]], test_spot = test[["spot"]],
         gain_section = d("both", "section vs patient"), gain_spot = d("both", "spot vs patient"),
         gain_spot_visium = d("Visium", "spot vs patient"),
         patients_better_spot = cmp %>% filter(technology == "both", comparison == "spot vs patient") %>%
           transmute(paste0(better, "/", patients)) %>% pull())
}) %>% arrange(input_dropout, hidden_units)

options(width = 200)
print(summary %>% select(-run), n = Inf, width = Inf)
best = summary %>% slice_max(val_pcc_patient, n = 1)
cat("\nHighest validation PCC (patient held out): input dropout", best$input_dropout,
    ", hidden units", best$hidden_units, "\n")
write_tsv(summary, file.path(dirs[1], "settings_summary.tsv"))
