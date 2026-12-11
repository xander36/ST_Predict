#!/usr/bin/env python3
"""Download the raw data of the breast cohort into data/raw/ (about 110 GB). Re-running resumes.

    data/raw/hest/<id>/{metadata/<id>.json, st/<id>.h5ad, patches/<id>.h5}
                     116 HEST-1k sections (metadata/hest_sections.tsv) from Hugging Face (MahmoodLab/hest).
                     HEST-1k is gated: accept its terms on Hugging Face and log in (huggingface-cli login) first.
    data/raw/GSE210616/GSE210616_RAW.tar        GEO, Bassiouni et al. 2023 (about 36 GB)
    data/raw/GSE213688/GSE213688_RAW.tar        GEO, Coutant et al. (counts; 0.65 GB)
    data/raw/zenodo_20727406/                   Zenodo, Coutant et al. full-resolution H&E TIFFs and the spot
                                                position workbook (about 31 GB)

Usage (from the repo root):
    python scripts/download_data.py [--only hest|gse210616|gse213688|zenodo]
"""
import argparse
import csv
import json
import os
import time
import urllib.request

GEO = {"gse210616": ("GSE210616", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210616/suppl/GSE210616_RAW.tar"),
       "gse213688": ("GSE213688", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213688/suppl/GSE213688_RAW.tar")}
ZENODO = "https://zenodo.org/api/records/20727406"
HEST_FILES = {"metadata": ".json", "st": ".h5ad", "patches": ".h5"}


def fetch(url, path, size=None):
    """Download url to path (resuming a partial file); skipped when the file is complete."""
    have = os.path.getsize(path) if os.path.exists(path) else 0
    if size is not None and have == size:
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
    try:
        with urllib.request.urlopen(req) as r, open(path, "ab" if have and r.status == 206 else "wb") as f:
            while chunk := r.read(1 << 24):
                f.write(chunk)
    except urllib.error.HTTPError as e:
        if e.code != 416:      # 416: nothing left to fetch
            raise
    print(f"{path}: {os.path.getsize(path) / 1e9:.2f} GB", flush=True)


def hest(raw):
    from huggingface_hub import hf_hub_download
    with open("metadata/hest_sections.tsv") as f:
        ids = [r["id"] for r in csv.DictReader(f, delimiter="\t")]
    for n, sid in enumerate(ids, 1):
        for sub, ext in HEST_FILES.items():
            if os.path.exists(os.path.join(raw, "hest", sid, sub, sid + ext)):
                continue
            for attempt in range(6):
                try:
                    hf_hub_download("MahmoodLab/hest", f"{sub}/{sid}{ext}", repo_type="dataset",
                                    local_dir=os.path.join(raw, "hest", sid))
                    break
                except Exception as e:  # network hiccups: retry with a pause
                    print(f"{sid}: retry {sub} ({type(e).__name__})", flush=True)
                    time.sleep(30 * (attempt + 1))
            else:
                raise RuntimeError(f"{sid}: could not download {sub}")
        print(f"HEST {n}/{len(ids)} {sid}", flush=True)


def zenodo(raw):
    out = os.path.join(raw, "zenodo_20727406")
    os.makedirs(out, exist_ok=True)
    with urllib.request.urlopen(ZENODO) as r:
        record = json.load(r)
    with open(os.path.join(out, "record.json"), "w") as f:
        json.dump(record, f, indent=1)
    for entry in record["files"]:
        fetch(entry["links"]["self"], os.path.join(out, entry["key"]), entry["size"])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--only", choices=["hest", "gse210616", "gse213688", "zenodo"])
    p.add_argument("--raw", default="data/raw")
    a = p.parse_args()
    if a.only in (None, "hest"):
        hest(a.raw)
    for key, (acc, url) in GEO.items():
        if a.only in (None, key):
            fetch(url, os.path.join(a.raw, acc, os.path.basename(url)))
    if a.only in (None, "zenodo"):
        zenodo(a.raw)


if __name__ == "__main__":
    main()
