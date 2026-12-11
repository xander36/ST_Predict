#!/usr/bin/env python3
"""Phase 1: spot triplets (<barcode>.png / .csv / .txt) for every section of the breast cohort, in data/triples_breast.

Sources (downloaded by scripts/download_data.py into <raw>/):
    legacy_st     108 Spatial Transcriptomics sections (100 um spots, 200 um apart) from HEST-1k: He et al. 2020
                  (ST-Net), HER2ST (Andersson et al. 2021) and Stahl et al. 2016. HEST section folders
                  (<raw>/hest/<id>/: counts with Ensembl ids, 224 px patches at 0.5 um/px); every measured gene is
                  kept and gets its current symbol (older studies use retired names). The patient comes from each
                  section's HEST metadata (HEST's source table leaves most of them blank).
    hest_visium   8 breast Visium sections from HEST-1k without a patient label (10x demo data and NCBI776). They
                  are not tested (a section without a patient might share a donor with a test section), but they
                  count when the target genes are chosen.
    gse210616     43 fresh-frozen Visium sections of triple-negative breast cancer, 22 patients (Bassiouni et al.).
                  GEO shares only a 2000 px image per section, so the full-resolution H&E is read from each
                  section's .cloupe file. The GEO archive is read as a stream, one section at a time.
    coutant       15 Visium sections of metaplastic / claudin-low-like breast cancer (Coutant et al., GEO GSE213688
                  counts + Zenodo 20727406 full-resolution H&E and positions); see scripts/coutant.py.

Which HEST ids belong to which source: metadata/hest_sections.tsv. Re-running skips finished sections
(<out>/<section>/.done).

Usage (from the repo root):
    python scripts/build_breast_triples.py [--only legacy_st|hest_visium|gse210616|coutant] [--sections ID,ID,...]
"""
import argparse
import csv
import gzip
import os
import shutil
import sys
import tarfile
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coutant  # noqa: E402
import triplets  # noqa: E402

SOURCES = ("legacy_st", "hest_visium", "gse210616", "coutant")
GSE210616_META = [
    ("source", "Bassiouni et al. 2023 (GEO GSE210616)"),
    ("dataset_title", "Spatial transcriptomics of triple negative breast cancer"),
    ("organ", "Breast"), ("tissue", "Breast"), ("disease_state", "Cancer"), ("oncotree_code", "TNBC"),
    ("technology", "Visium"), ("preservation", "Fresh Frozen"), ("spot_diameter_um", 55.0), ("spot_spacing_um", 100.0),
    ("study_link", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210616"), ("license", "GEO public"),
    ("patch_px", triplets.PATCH_PX), ("patch_um", triplets.PATCH_UM),
    ("patch_um_per_px", triplets.PATCH_UM / triplets.PATCH_PX)]
NEEDED = ("cloupe.gz", "filtered_feature_bc_matrix.h5", "scalefactors_json.json.gz", "tissue_positions_list.csv.gz")
COUTANT_META = [
    ("source", "Coutant et al. (GEO GSE213688 + Zenodo 20727406)"),
    ("dataset_title", "Coutant breast cancer Visium (metaplastic and claudin-low-like tumours)"),
    ("organ", "Breast"), ("tissue", "Breast"), ("disease_state", "Cancer"), ("oncotree_code", ""),
    ("technology", "Visium"), ("preservation", "Fresh Frozen"), ("spot_diameter_um", 55.0),
    ("spot_spacing_um", 100.0), ("study_link", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213688"),
    ("license", "GEO public; Zenodo record CC BY 4.0"), ("patch_px", 224), ("patch_um", 112.0),
    ("patch_um_per_px", 0.5)]


def wanted(sid, out, only):
    return (only is None or sid in only) and not os.path.exists(os.path.join(out, sid, ".done"))


def hest_patient(hest_dir, sid):
    """The patient of a HEST section as its metadata gives it (the section id when missing)."""
    import json
    import math
    with open(os.path.join(hest_dir, sid, "metadata", sid + ".json")) as f:
        p = json.load(f).get("patient")
    return sid if p in (None, "", "NaN") or (isinstance(p, float) and math.isnan(p)) else p


def build_hest(kind, hest_dir, ids_table, hest_table, out, gene_map, workers, only):
    with open(ids_table) as f:
        ids = sorted(r["id"] for r in csv.DictReader(f, delimiter="\t") if r["source"] == kind)
    with open(hest_table) as f:
        rows = {r["id"]: r for r in csv.DictReader(f)}
    for sid in ids:
        if not wanted(sid, out, only):
            continue
        row = dict(rows.get(sid) or {})
        if kind == "legacy_st":
            row["patient"] = hest_patient(hest_dir, sid)
        spots = triplets.build_hest_section(os.path.join(hest_dir, sid), out, gene_map, row, workers=workers)
        open(os.path.join(out, sid, ".done"), "w").close()
        print(f"{kind} {sid}: {spots} spots", flush=True)


def build_gse210616(tar_path, titles_path, out, gene_map, workers, only, tmp_root):
    with open(titles_path) as f:
        patient = {r["gsm"]: r["patient"] for r in csv.DictReader(f, delimiter="\t")}
    tmp = tempfile.mkdtemp(prefix="gse210616_", dir=tmp_root)
    files = {}
    try:
        with tarfile.open(tar_path, "r|") as tar:
            for member in tar:
                gsm = member.name.split("_")[0]
                kind = next((k for k in NEEDED if member.name.endswith(k)), None)
                if kind is None or not wanted(gsm, out, only):
                    continue
                path = os.path.join(tmp, member.name[:-3] if kind.endswith(".gz") else member.name)
                with tar.extractfile(member) as src, open(path, "wb") as dst:
                    shutil.copyfileobj(gzip.GzipFile(fileobj=src) if kind.endswith(".gz") else src, dst, 1 << 24)
                files.setdefault(gsm, {})[kind] = path
                if len(files[gsm]) == len(NEEDED):
                    f = files.pop(gsm)
                    image = triplets.read_cloupe_image(f["cloupe.gz"])
                    meta = GSE210616_META + [("patient", f"patient {patient[gsm]}")]
                    spots = triplets.build_spaceranger_section(
                        gsm, f["filtered_feature_bc_matrix.h5"], f["tissue_positions_list.csv.gz"],
                        f["scalefactors_json.json.gz"], image, out, meta, gene_map, workers=workers)
                    open(os.path.join(out, gsm, ".done"), "w").close()
                    print(f"gse210616 {gsm} (patient {patient[gsm]}): {spots} spots, image {image.shape[1]} x "
                          f"{image.shape[0]} px", flush=True)
                    del image
                    for p in f.values():
                        os.remove(p)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def build_coutant(geo_tar, zenodo_dir, work, out, workers, only):
    src, layout = os.path.join(work, "coutant_inputs"), os.path.join(work, "coutant_layout")
    if not os.path.exists(os.path.join(layout, "units.tsv")):
        coutant.prepare_inputs(geo_tar, zenodo_dir, src)
        coutant.convert(src, layout)
    with open(os.path.join(layout, "units.tsv")) as f:
        labels = {u["sample"]: u["patient"] for u in csv.DictReader(f, delimiter="\t")}
    for sample, patient in sorted(labels.items()):
        if not wanted(sample, out, only):
            continue
        meta = COUTANT_META + [("patient", patient.split("|")[-1].strip())]
        spots = triplets.build_layout_section(layout, sample, out, meta, workers=workers)
        open(os.path.join(out, sample, ".done"), "w").close()
        print(f"coutant {sample}: {spots} spots", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--only", choices=SOURCES)
    p.add_argument("--sections", help="comma-separated section ids: build only these")
    p.add_argument("--raw", default="data/raw", help="the downloads of scripts/download_data.py")
    p.add_argument("--work", default="data/work", help="intermediate files (Coutant's inputs and patch layout)")
    p.add_argument("--out", default="data/triples_breast")
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args()
    only = set(a.sections.split(",")) if a.sections else None
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)
    gene_map = triplets.load_gene_map()
    # The HEST Visium sections of the published run were built before the retired -> current symbol map
    # existed, so they keep a few hundred retired symbols (e.g. CYR61 for CCN1). They are rebuilt the same way
    # so that the published run is reproduced exactly; they are only used to choose the target genes.
    gene_map_hest_visium = triplets.load_gene_map(previous="")
    run = SOURCES if a.only is None else (a.only,)
    for kind in ("legacy_st", "hest_visium"):
        if kind in run:
            build_hest(kind, os.path.join(a.raw, "hest"), "metadata/hest_sections.tsv",
                       "metadata/hest_v1_3_0_breast_rows.csv", a.out,
                       gene_map if kind == "legacy_st" else gene_map_hest_visium, a.workers, only)
    if "gse210616" in run:
        build_gse210616(os.path.join(a.raw, "GSE210616", "GSE210616_RAW.tar"), "metadata/gse210616_sample_titles.tsv",
                        a.out, gene_map, a.workers, only, a.work)
    if "coutant" in run:
        build_coutant(os.path.join(a.raw, "GSE213688", "GSE213688_RAW.tar"), os.path.join(a.raw, "zenodo_20727406"),
                      a.work, a.out, a.workers, only)
    print(f"collected {triplets.collect_index(a.out)} sections into {a.out}/index.tsv")


if __name__ == "__main__":
    main()
