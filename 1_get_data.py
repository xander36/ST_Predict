#!/usr/bin/env python3
"""Download the breast cohort and write one triplet per spot into data/triples_breast/<section>/:

    <barcode>.png   H&E patch centred on the spot: 224 px at 0.5 um/px = 112 um of tissue
    <barcode>.csv   raw counts, header "gene,count", one row per gene with count > 0
    <barcode>.txt   metadata, one "key: value" per line
plus, per section, genes_measured.txt (every gene the section measured), section_index.tsv (one row per spot)
and .done; at the end every section_index.tsv is collected into data/triples_breast/index.tsv.

Finally the cohort is chosen (see choose_cohort) and written to data/triples_breast/: cohort.tsv (the spots of the
experiment), gene_choice.tsv (the spots used to choose the target genes) and shared_genes.txt.

Sources (about 80 GB of downloads into data/raw/):
    HEST-1k     108 Spatial Transcriptomics sections (ids in metadata/hest_sections.tsv), Hugging Face
                MahmoodLab/hest. Gated: accept its terms on Hugging Face and run `huggingface-cli login` first.
                HEST already ships 224 px patches at 0.5 um/px; the patient comes from each section's metadata.
    GSE210616   43 Visium sections, 22 patients (Bassiouni et al. 2023). GEO has only a 2000 px image, so the
                full-resolution H&E is read from each section's .cloupe file.
    Coutant     15 Visium sections (GEO GSE213688 counts; Zenodo 20727406 full-resolution TIFFs and spot
                positions). The tumour label is used as the patient.

Gene names: Ensembl ids and retired symbols become current symbols (metadata/gene_maps/); counts of genes that end
up with the same symbol are summed. Re-running resumes downloads and skips finished sections.

Usage (from the repo root):  python 1_get_data.py
"""
import csv
import glob
import gzip
import io
import json
import math
import os
import re
import shutil
import tarfile
import tempfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None          # whole-slide images are large on purpose
PATCH_PX, PATCH_UM = 224, 112.0
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/{0}nnn/{1}/suppl/{1}_RAW.tar"
ZENODO = "https://zenodo.org/api/records/20727406"
RAW = "data/raw"                       # downloads
OUT = "data/triples_breast"            # triplets
WORKERS = 8
INDEX_COLUMNS = ["unit_id", "section_id", "barcode", "source", "organ", "disease_state", "patient", "technology",
                 "preservation", "x_um", "y_um", "total_counts", "genes_detected", "png", "csv", "txt"]
VISIUM = dict(organ="Breast", tissue="Breast", disease_state="Cancer", technology="Visium",
              preservation="Fresh Frozen", spot_diameter_um=55.0, spot_spacing_um=100.0)
GSE210616 = dict(VISIUM, source="Bassiouni et al. 2023 (GEO GSE210616)", oncotree_code="TNBC",
                 dataset_title="Spatial transcriptomics of triple negative breast cancer",
                 study_link="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210616", license="GEO public")
COUTANT = dict(VISIUM, source="Coutant et al. (GEO GSE213688 + Zenodo 20727406)", oncotree_code="",
               dataset_title="Coutant breast cancer Visium (metaplastic and claudin-low-like tumours)",
               study_link="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213688",
               license="GEO public; Zenodo record CC BY 4.0")


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"))


HEST_IDS = [r["id"] for r in read_tsv("metadata/hest_sections.tsv") if r["source"] == "legacy_st"]
GENE_MAP = {r["ensembl"]: r["symbol"] for r in read_tsv("metadata/gene_maps/ensembl_to_symbol.tsv")}
GENE_MAP.update({r["previous"]: r["symbol"] for r in read_tsv("metadata/gene_maps/previous_to_current_symbol.tsv")})


# ----------------------------------------------------------------------------------------------------- download

def fetch(url, path, size=None):
    """Download url to path, resuming a partial file; skipped when the file is complete."""
    have = os.path.getsize(path) if os.path.exists(path) else 0
    if size is not None and have == size:
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
    try:
        with urllib.request.urlopen(req) as r, open(path, "ab" if have and r.status == 206 else "wb") as f:
            shutil.copyfileobj(r, f, 1 << 24)
    except urllib.error.HTTPError as e:
        if e.code != 416:              # 416: nothing left to fetch
            raise
    print(f"{path}: {os.path.getsize(path) / 1e9:.2f} GB", flush=True)


def download():
    from huggingface_hub import hf_hub_download
    for sid in HEST_IDS:
        for sub, ext in (("metadata", ".json"), ("st", ".h5ad"), ("patches", ".h5")):
            for attempt in range(6):
                if os.path.exists(os.path.join(RAW, "hest", sid, sub, sid + ext)):
                    break
                try:
                    hf_hub_download("MahmoodLab/hest", f"{sub}/{sid}{ext}", repo_type="dataset",
                                    local_dir=os.path.join(RAW, "hest", sid))
                except Exception as e:  # network hiccups: retry after a pause
                    print(f"{sid}: retrying {sub} ({type(e).__name__})", flush=True)
                    time.sleep(30 * (attempt + 1))
            else:
                raise RuntimeError(f"{sid}: could not download {sub}")
    for acc in ("GSE210616", "GSE213688"):
        fetch(GEO.format(acc[:6], acc), os.path.join(RAW, acc, acc + "_RAW.tar"))
    with urllib.request.urlopen(ZENODO) as r:
        record = json.load(r)
    for entry in record["files"]:
        fetch(entry["links"]["self"], os.path.join(RAW, "zenodo_20727406", entry["key"]), entry["size"])


# ----------------------------------------------------------------------------------------------------- triplets

def dense_to_csr(X):
    r, c = np.nonzero(X)
    return X[r, c], c, np.r_[0, np.cumsum(np.bincount(r, minlength=X.shape[0]))]


def crop(image, box, resample):
    """The box (x0, y0, x1, y1) of image (white outside it), resized to PATCH_PX."""
    x0, y0, x1, y1 = box
    out = np.full((y1 - y0, x1 - x0, 3), 255, dtype=np.uint8)
    sx0, sy0, sx1, sy1 = max(x0, 0), max(y0, 0), min(x1, image.shape[1]), min(y1, image.shape[0])
    if sx1 > sx0 and sy1 > sy0:
        out[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = image[sy0:sy1, sx0:sx1, :3]
    return np.asarray(Image.fromarray(out).resize((PATCH_PX, PATCH_PX), resample))


def write_spot(base, img, genes, counts, meta):
    Image.fromarray(np.ascontiguousarray(img[..., :3])).save(base + ".png", compress_level=3)
    with open(base + ".csv", "w") as f:
        f.write("gene,count\n" + "".join(f"{g},{c}\n" for g, c in zip(genes, counts)))
    with open(base + ".txt", "w") as f:
        f.write("".join(f"{k}: {v}\n" for k, v in meta.items()))


def write_section(sid, meta, counts, names, keep, barcodes, xy_px, um_px, patch):
    """Write the triplets of the spots `keep` (row numbers) of one section. counts: (data, indices, indptr) of a
    spots x features CSR matrix; names: feature names (None: leave the feature out); xy_px: spot centres in
    full-resolution pixels; patch(i): the 224 px patch of spot i."""
    data, indices, indptr = counts
    symbols = [GENE_MAP.get(n, n) for n in names if n is not None]
    genes = list(dict.fromkeys(symbols))                   # counts of features with the same symbol are summed
    column = {g: j for j, g in enumerate(genes)}
    to_gene = np.array([len(genes) if n is None else column[GENE_MAP.get(n, n)] for n in names])
    folder = os.path.join(OUT, sid)
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "genes_measured.txt"), "w") as f:
        f.write("\n".join(genes) + "\n")
    meta = dict(section_id=sid, **meta, patch_px=PATCH_PX, patch_um=PATCH_UM, patch_um_per_px=PATCH_UM / PATCH_PX,
                genes_measured=len(genes))
    rows, jobs = [], []
    with ThreadPoolExecutor(WORKERS) as pool:
        for i in keep:
            b, s, e = barcodes[i], indptr[i], indptr[i + 1]
            v = np.bincount(to_gene[indices[s:e]], weights=data[s:e], minlength=len(genes) + 1)[:-1]
            nz = np.flatnonzero(v > 0)
            x_um, y_um = round(xy_px[i, 0] * um_px, 1), round(xy_px[i, 1] * um_px, 1)
            spot = dict(unit_id=f"{sid}_{b}", barcode=b, **meta, x_px_fullres=int(xy_px[i, 0]),
                        y_px_fullres=int(xy_px[i, 1]), x_um=x_um, y_um=y_um, total_counts=int(np.rint(v.sum())),
                        genes_detected=len(nz))
            jobs.append(pool.submit(write_spot, os.path.join(folder, b), patch(i), [genes[j] for j in nz],
                                    np.rint(v[nz]).astype(np.int64), spot))
            rows.append({**spot, "png": f"{sid}/{b}.png", "csv": f"{sid}/{b}.csv", "txt": f"{sid}/{b}.txt"})
        for job in jobs:
            job.result()
    with open(os.path.join(folder, "section_index.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, INDEX_COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    open(os.path.join(folder, ".done"), "w").close()
    print(f"{sid} ({meta['patient']}): {len(rows)} spots", flush=True)


def read_10x(h5_path):
    """filtered_feature_bc_matrix.h5 -> (counts with spots as CSR rows, feature names, barcodes); features other
    than gene expression get the name None."""
    with h5py.File(h5_path, "r") as f:
        m = f["matrix"]
        types = m["features"]["feature_type"].asstr()[:]
        names = [n if t == "Gene Expression" else None for n, t in zip(m["features"]["name"].asstr()[:], types)]
        return (m["data"][:], m["indices"][:], m["indptr"][:]), names, list(m["barcodes"].asstr()[:])


def clean(v):
    return "" if v is None or (isinstance(v, float) and math.isnan(v)) else str(v).replace("\n", " ").strip()


def hest_sections(todo):
    with open("metadata/hest_v1_3_0_breast_rows.csv") as f:
        table = {r["id"]: r for r in csv.DictReader(f)}
    for sid in filter(todo, HEST_IDS):
        d = os.path.join(RAW, "hest", sid)
        with open(os.path.join(d, "metadata", sid + ".json")) as f:
            info = json.load(f)
        patient = clean(info.get("patient")) or sid           # sections without one are their own patient
        info.update({k: v for k, v in table.get(sid, {}).items() if v not in ("", None)})
        meta = dict(source="HEST-1k", dataset_title=clean(info.get("dataset_title")), organ=clean(info.get("organ")),
                    tissue=clean(info.get("tissue")), disease_state=clean(info.get("disease_state")),
                    oncotree_code=clean(info.get("oncotree_code")), patient=patient,
                    technology=clean(info.get("st_technology")), preservation=clean(info.get("preservation_method")),
                    spot_diameter_um=clean(info.get("spot_diameter")), spot_spacing_um=clean(info.get("inter_spot_dist")),
                    study_link=clean(info.get("study_link")), license=clean(info.get("license")))
        with h5py.File(os.path.join(d, "st", sid + ".h5ad"), "r") as f:
            obs, var = f["obs"], f["var"]
            barcodes = list(obs[obs.attrs.get("_index", "_index")].asstr()[:])
            names = list(var[var.attrs.get("_index", "_index")].asstr()[:])
            counts = dense_to_csr(f["X"][:])                       # dense in every HEST section used here
            xy = (np.c_[obs["pxl_col_in_fullres"][:], obs["pxl_row_in_fullres"][:]] if "pxl_col_in_fullres" in obs
                  else f["obsm"]["spatial"][:, :2])
        with h5py.File(os.path.join(d, "patches", sid + ".h5"), "r") as f:
            imgs = f["img"][:]
            where = {b: i for i, b in enumerate(f["barcode"].asstr()[:].ravel())}
        keep = [i for i, b in enumerate(barcodes) if b in where]          # spots HEST has a patch for
        um_px = float(info.get("pixel_size_um_estimated") or info.get("pixel_size_um_embedded"))
        write_section(sid, meta, counts, names, keep, barcodes, xy, um_px, lambda i: imgs[where[barcodes[i]]])


def read_cloupe_image(path):
    """The full-resolution H&E inside a 10x Loupe file, as an RGB array. A 4 kB JSON header points to a gzipped
    JSON index; the image is a pyramid of 512 px PNG tiles with a 1 px overlap, the top level at full resolution."""
    with open(path, "rb") as f:
        block = json.loads(f.read(4096).rstrip(b"\x00"))["indexBlock"]
        f.seek(block["Start"])
        image = json.loads(gzip.decompress(f.read(block["End"] - block["Start"])))["SpatialImageTiles"][0]
        width, height = image["Dims"]
        size, top = image["TileSize"], max(int(k.split("/")[0]) for k in image["Tiles"])
        out = np.full((height, width, 3), 255, dtype=np.uint8)
        for key, entry in image["Tiles"].items():
            level, name = key.split("/")
            if int(level) != top:
                continue
            i, j = (int(v) for v in name.split(".")[0].split("_"))   # column, row
            f.seek(entry["Start"])
            tile = np.asarray(Image.open(io.BytesIO(f.read(entry["End"] - entry["Start"]))).convert("RGB"))
            x0, y0 = i * size - (i > 0), j * size - (j > 0)            # the overlap pixel sits before each tile
            out[y0:y0 + tile.shape[0], x0:x0 + tile.shape[1]] = tile[:height - y0, :width - x0]
    return out


def gse210616_sections(todo):
    """The GEO archive (36 GB) is read as a stream, one section's four files at a time."""
    patient = {r["gsm"]: "patient " + r["patient"] for r in read_tsv("metadata/gse210616_sample_titles.tsv")}
    needed = ("cloupe.gz", "filtered_feature_bc_matrix.h5", "scalefactors_json.json.gz", "tissue_positions_list.csv.gz")
    tmp, files = tempfile.mkdtemp(prefix="gse210616_", dir=OUT), {}
    try:
        with tarfile.open(os.path.join(RAW, "GSE210616", "GSE210616_RAW.tar"), "r|") as tar:
            for member in tar:
                gsm, kind = member.name.split("_")[0], next((k for k in needed if member.name.endswith(k)), None)
                if kind is None or not todo(gsm):
                    continue
                path = os.path.join(tmp, member.name)
                with tar.extractfile(member) as src, open(path, "wb") as dst:
                    shutil.copyfileobj(gzip.GzipFile(fileobj=src) if kind.endswith(".gz") else src, dst, 1 << 24)
                files.setdefault(gsm, {})[kind] = path
                if len(files[gsm]) < len(needed):
                    continue
                p = files.pop(gsm)
                counts, names, barcodes = read_10x(p["filtered_feature_bc_matrix.h5"])
                with open(p["tissue_positions_list.csv.gz"]) as f:
                    position = {r[0]: (float(r[5]), float(r[4])) for r in csv.reader(f) if r and r[0] != "barcode"}
                with open(p["scalefactors_json.json.gz"]) as f:
                    # spot_diameter_fullres spans a "theoretical 65 um spot" (10x docs), not the 55 um capture spot
                    um_px = 65.0 / json.load(f)["spot_diameter_fullres"]
                keep = [i for i, b in enumerate(barcodes) if b in position]
                xy = np.array([position.get(b, (np.nan, np.nan)) for b in barcodes])
                image = read_cloupe_image(p["cloupe.gz"])
                n = int(round(PATCH_UM / um_px))

                def patch(i):
                    x0, y0 = int(round(xy[i, 0] - n / 2)), int(round(xy[i, 1] - n / 2))
                    return crop(image, (x0, y0, x0 + n, y0 + n), Image.LANCZOS)
                write_section(gsm, dict(GSE210616, patient=patient[gsm]), counts, names, keep, barcodes, xy,
                              um_px, patch)
                for path in p.values():
                    os.remove(path)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def coutant_sections(todo):
    """Positions come from the Zenodo workbook (one sheet per section, named <GSM>_<M>_<tumour label>), images
    from the Zenodo TIFFs ("<slide> - M<n>[b].tif"), counts from the GEO archive."""
    import openpyxl
    import tifffile
    zen = os.path.join(RAW, "zenodo_20727406")
    tiffs = {re.search(r" - (M\d+)b?\.tif$", t).group(1): t for t in glob.glob(os.path.join(zen, "*.tif"))}
    book = openpyxl.load_workbook(os.path.join(zen, "Tissue_Positionson_Full_resolution_Image.xlsx"),
                                  read_only=True, data_only=True)
    with tarfile.open(os.path.join(RAW, "GSE213688", "GSE213688_RAW.tar")) as tar:
        h5s = {m.name.split("_")[0]: m for m in tar.getmembers() if m.name.endswith("_filtered_feature_bc_matrix.h5")}
        for sheet in sorted(book.worksheets, key=lambda s: s.title):
            gsm, m, label = sheet.title.split("_", 2)
            if not todo(gsm):
                continue
            rows = sheet.iter_rows(values_only=True)
            header = [str(h) for h in next(rows)]
            position = {r["barcode"]: (float(r["pixel_x"]), float(r["pixel_y"]))
                        for r in (dict(zip(header, v)) for v in rows) if r["barcode"] and r["selected"] in (1, "1")}
            counts, names, barcodes = read_10x(io.BytesIO(tar.extractfile(h5s[gsm]).read()))
            keep = [i for i, b in enumerate(barcodes) if b in position]
            xy = np.array([position.get(b, (np.nan, np.nan)) for b in barcodes])
            # pixel size from the spot spacing: the median nearest-neighbour distance is 100 um
            on = xy[keep]
            nn = [np.sort(np.hypot(*(on - p).T))[1] for p in on[::max(1, len(on) // 500)]]
            um_px = 100.0 / float(np.median(nn))
            image = tifffile.TiffFile(tiffs[m]).pages[0].asarray()
            # the workbook's x / y are transposed for some sections: use the orientation that puts more spots on
            # tissue (grey < 215 on a 1/16 thumbnail)
            grey = image[::16, ::16].astype(np.float32).mean(axis=2)

            def on_tissue(p):
                ij = (p / 16).astype(int)
                ok = (ij[:, 0] >= 0) & (ij[:, 0] < grey.shape[1]) & (ij[:, 1] >= 0) & (ij[:, 1] < grey.shape[0])
                return np.mean(ok & (grey[np.clip(ij[:, 1], 0, grey.shape[0] - 1),
                                          np.clip(ij[:, 0], 0, grey.shape[1] - 1)] < 215))
            if on_tissue(on[:, ::-1]) > on_tissue(on):
                xy = xy[:, ::-1].copy()
            half = PATCH_UM / um_px / 2

            def patch(i):
                x, y = xy[i]
                box = (int(round(x - half)), int(round(y - half)), int(round(x + half)), int(round(y + half)))
                return crop(image, box, Image.BILINEAR)
            write_section(gsm, dict(COUTANT, patient=label), counts, names, keep, barcodes, xy, um_px, patch)
            del image


# ------------------------------------------------------------------------------------------------------- cohort

# The same patients under two names: the HER2-positive study and He et al. 2020 come from the same lab, and these
# patients' sections are as alike as two sections of one patient (r ~0.85-0.9 between their pseudo-bulk expression
# profiles, after removing the profile all sections share; unrelated patients ~0).
HER2ST = "Spatial deconvolution of HER2-positive breast cancer delineates tumor-associated cell type interactions"
HE2020 = "Integrating spatial gene expression and breast tumour morphology via deep learning"
SAME_PATIENT = {f"{HER2ST} | Patient E": f"{HE2020} | BC23567",
                f"{HER2ST} | Patient F": f"{HE2020} | BC23810",
                f"{HER2ST} | Patient G": f"{HE2020} | BC23903",
                f"{HER2ST} | Patient H": f"{HE2020} | BC24044"}


def choose_cohort():
    """Cohort: breast sections that measured 15,000+ genes, with a known patient who has 2+ sections; spots with 100+
    counts. Patient labels are only unique within a study, so a patient is study + label, and the patients in
    SAME_PATIENT are merged. The other breast sections with 15,000+ genes (their patient has one section, or no
    label) are used to choose the target genes."""
    sections = {}
    for path in sorted(glob.glob(os.path.join(OUT, "*", "section_index.tsv"))):
        rows = read_tsv(path)
        sid = rows[0]["section_id"]
        with open(os.path.join(OUT, sid, "genes_measured.txt")) as f:
            genes = [re.sub("^GRCh38_+", "", g) for g in f.read().split()]
        with open(os.path.join(OUT, rows[0]["txt"])) as f:
            study = next(line[len("dataset_title: "):].strip() for line in f if line.startswith("dataset_title: "))
        patient = rows[0]["patient"].strip()
        group = SAME_PATIENT.get(f"{study} | {patient}", f"{study} | {patient}")
        if rows[0]["organ"] == "Breast" and len(genes) >= 15000:
            sections[sid] = dict(rows=rows, genes=genes, group=group, known=patient not in ("", "unknown", "nan"))
    n = {}
    for x in sections.values():
        if x["known"]:
            n[x["group"]] = n.get(x["group"], 0) + 1
    cohort = [sid for sid, x in sections.items() if x["known"] and n[x["group"]] > 1]
    outside = [sid for sid in sections if sid not in cohort]
    for name, chosen in (("cohort.tsv", cohort), ("gene_choice.tsv", outside)):
        with open(os.path.join(OUT, name), "w", newline="") as f:
            w = csv.DictWriter(f, INDEX_COLUMNS + ["group"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            for sid in chosen:
                w.writerows(dict(r, group=sections[sid]["group"]) for r in sections[sid]["rows"]
                            if float(r["total_counts"]) >= 100)
    shared = set.intersection(*(set(sections[sid]["genes"]) for sid in cohort))
    with open(os.path.join(OUT, "shared_genes.txt"), "w") as f:
        f.write("\n".join(sorted(shared)) + "\n")
    print(f"cohort: {len(cohort)} sections, {len({sections[s]['group'] for s in cohort})} patients; "
          f"gene choice: {len(outside)} sections; {len(shared)} genes measured in every cohort section")


def todo(sid):                         # sections not built yet
    return not os.path.exists(os.path.join(OUT, sid, ".done"))


if __name__ == "__main__":
    download()
    os.makedirs(OUT, exist_ok=True)
    hest_sections(todo)
    gse210616_sections(todo)
    coutant_sections(todo)
    sections = sorted(glob.glob(os.path.join(OUT, "*", "section_index.tsv")))
    with open(os.path.join(OUT, "index.tsv"), "w") as out:
        out.write("\t".join(INDEX_COLUMNS) + "\n")
        for s in sections:
            with open(s) as f:
                out.writelines(f.readlines()[1:])
    print(f"{len(sections)} sections in {OUT}/index.tsv")
    choose_cohort()
