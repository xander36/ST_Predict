# Download and decrypt the HER2ST spatial transcriptomics dataset.
#
# Andersson et al. 2021, Nature Communications. CC BY 4.0.
# Data: https://doi.org/10.5281/zenodo.4751624
# Code: https://github.com/almaan/her2st
#
# Usage, from the repo root:
#   Rscript scripts/download_her2st.R [output_dir]
#
# Output defaults to data/her2st, which is gitignored. Finished steps are
# skipped, so the script can be re-run after an interruption.
#
# Needs the curl R package, plus 7-Zip or bsdtar (the built-in tar on Windows
# and macOS) for decryption.

zenodo_url <- "https://zenodo.org/api/records/4751624/files"
max_attempts <- 10

# code.zip (~1 GB of analysis code) is deliberately left out.
archives <- c(
  "count-matrices.zip" = "d0dd522b61892435d21ac437af289ae5",
  "images.zip" = "383e23ac398790dbdb408ec7b8b5d3b2",
  "meta.zip" = "57d358398d7f8cc1410398aa032ff029",
  "spot-selections.zip" = "edd47d57c97d9563ca9f3ccc70767c7b"
)

# Published by the authors: the first in the Zenodo record, both in the GitHub
# README, which lists the second for meta and spot-selections.
passwords <- c("zNLXkYk3Q9znUseS", "yUx44SzG6NdB32gY")

find_extractor <- function() {
  seven_zip <- Sys.which(c("7z", "7za"))
  seven_zip <- c(seven_zip[nzchar(seven_zip)],
                 "C:/Program Files/7-Zip/7z.exe",
                 "C:/Program Files (x86)/7-Zip/7z.exe")
  seven_zip <- seven_zip[file.exists(seven_zip)]
  if (length(seven_zip) > 0) {
    exe <- shQuote(seven_zip[[1]])
    return(function(zip, dest, password) {
      system2(exe, c("x", "-y", paste0("-p", password), paste0("-o", shQuote(dest)), shQuote(zip)),
              stdout = FALSE, stderr = FALSE)
    })
  }

  if (nzchar(Sys.which("tar")) &&
      any(grepl("bsdtar", system2("tar", "--version", stdout = TRUE)))) {
    return(function(zip, dest, password) {
      system2("tar", c("-xf", shQuote(zip), "-C", shQuote(dest), "--passphrase", password),
              stdout = FALSE, stderr = FALSE)
    })
  }

  stop("Need 7-Zip or bsdtar to decrypt the archives. Install 7-Zip from https://7-zip.org")
}

download_archive <- function(name, md5, out_dir) {
  path <- file.path(out_dir, name)
  if (file.exists(path)) {
    if (unname(tools::md5sum(path)) == md5) {
      message(name, ": already downloaded")
      return(path)
    }
    message(name, ": checksum mismatch, downloading again")
  }

  # Zenodo drops long connections, so retry and resume from the partial file.
  part <- paste0(path, ".part")
  url <- paste0(zenodo_url, "/", name, "/content")
  for (attempt in seq_len(max_attempts)) {
    message(name, ": downloading (attempt ", attempt, " of ", max_attempts, ")")
    result <- curl::multi_download(url, part, resume = TRUE, progress = FALSE,
                                   low_speed_limit = 1024, low_speed_time = 120)
    if (isTRUE(result$success)) {
      if (unname(tools::md5sum(part)) == md5) {
        file.rename(part, path)
        return(path)
      }
      message(name, ": checksum mismatch, restarting")
      unlink(part)
    }
    Sys.sleep(30)
  }
  stop(name, ": download failed after ", max_attempts, " attempts. Re-run to resume.")
}

extract_archive <- function(path, dest, extractor) {
  name <- basename(path)
  if (dir.exists(dest)) {
    message(name, ": already extracted")
    return(invisible())
  }

  tmp <- paste0(dest, ".tmp")
  for (password in passwords) {
    unlink(tmp, recursive = TRUE)
    dir.create(tmp)
    if (extractor(path, tmp, password) == 0) {
      file.rename(tmp, dest)
      message(name, ": extracted to ", dest)
      return(invisible())
    }
  }
  unlink(tmp, recursive = TRUE)
  stop(name, ": could not decrypt with any known password")
}

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else file.path("data", "her2st")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)

extractor <- find_extractor()

for (name in names(archives)) {
  path <- download_archive(name, archives[[name]], out_dir)
  extract_archive(path, file.path(out_dir, tools::file_path_sans_ext(name)), extractor)
}

message("Done: ", out_dir)
