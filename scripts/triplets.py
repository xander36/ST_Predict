#!/usr/bin/env python3
"""Phase 1 helpers: turn one breast section into spot triplets <barcode>.png / .csv / .txt.

Output, one folder per section:
    <out>/<section_id>/<barcode>.png    H&E patch centred on the spot (224 px at 0.5 um/px = 112 um of tissue)
    <out>/<section_id>/<barcode>.csv    gene expression: header "gene,count", one row per gene with count > 0
                                        (raw counts; genes not listed were measured with count 0)
    <out>/<section_id>/<barcode>.txt    metadata, one "key: value" per line
    <out>/<section_id>/genes_measured.txt   every gene this section measured (so 0 and "not measured" differ)
    <out>/<section_id>/section_index.tsv    one row per spot (collected into <out>/index.tsv)

Readers (used by scripts/build_breast_triples.py):
    build_hest_section          a HEST-1k section folder: st/<id>.h5ad, patches/<id>.h5 (224 px, 0.5 um/px),
                                metadata/<id>.json (legacy ST and the HEST Visium sections)
    build_spaceranger_section   Space Ranger outputs plus a full-resolution image (GSE210616, image from the .cloupe)
    build_layout_section        a folder in the standard layout of scripts/coutant.py (Coutant et al.)

Gene ids: Ensembl ids are translated to symbols with metadata/gene_maps/ensembl_to_symbol.tsv when possible (unmapped
ids are kept as they are), and older symbols to current ones with metadata/gene_maps/previous_to_current_symbol.tsv;
counts of duplicated symbols are summed.
"""
import csv
import gzip
import json
import os
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
from PIL import Image

PATCH_PX, PATCH_UM = 224, 112.0
INDEX_COLUMNS = ["unit_id", "section_id", "barcode", "source", "organ", "disease_state", "patient", "technology",
                 "preservation", "x_um", "y_um", "total_counts", "genes_detected", "png", "csv", "txt"]


def load_gene_map(path="metadata/gene_maps/ensembl_to_symbol.tsv",
                  previous="metadata/gene_maps/previous_to_current_symbol.tsv"):
    """Ensembl id -> symbol, plus older symbols (e.g. ATP5A1, SEPP1 in legacy ST data) -> the symbol used here."""
    gene_map = {}
    if os.path.exists(path):
        with open(path) as f:
            gene_map.update({r["ensembl"]: r["symbol"] for r in csv.DictReader(f, delimiter="\t")})
    if previous and os.path.exists(previous):     # previous="": Ensembl ids only
        with open(previous) as f:
            gene_map.update({r["previous"]: r["symbol"]
                             for r in csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t")})
    return gene_map


def _strings(ds):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in ds[:].ravel()]


def _index(group):
    return _strings(group[group.attrs.get("_index", "_index")])


def _clean(value):
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return str(value).replace("\n", " ").strip()


def _write_spot(folder, barcode, img, genes, counts, meta_lines):
    base = os.path.join(folder, barcode)
    Image.fromarray(np.ascontiguousarray(img[..., :3])).save(base + ".png", compress_level=3)
    with open(base + ".csv", "w") as f:
        f.write("gene,count\n")
        f.write("".join(f"{g},{c}\n" for g, c in zip(genes, counts)))
    with open(base + ".txt", "w") as f:
        f.write("".join(f"{k}: {v}\n" for k, v in meta_lines))


def _symbol_columns(names, gene_map):
    """Map each column to a symbol and return (symbols in output order, column -> output position)."""
    symbols = [gene_map.get(n, n) for n in names]
    order, position = [], {}
    col_to_out = np.empty(len(symbols), dtype=np.int64)
    for i, s in enumerate(symbols):
        if s not in position:
            position[s] = len(order)
            order.append(s)
        col_to_out[i] = position[s]
    return order, col_to_out


def _spot_vectors(data, indices, indptr, row, col_to_out, n_out):
    """Counts of one spot (CSR row) summed onto the output gene positions; returns (positions, counts) with count > 0."""
    s, e = indptr[row], indptr[row + 1]
    v = np.bincount(col_to_out[indices[s:e]], weights=data[s:e], minlength=n_out)
    nz = np.flatnonzero(v > 0)
    return nz, np.rint(v[nz]).astype(np.int64)


def build_hest_section(section_dir, out_root, gene_map, hest_row=None, workers=8):
    """One HEST section folder -> triplets. Returns the number of spots written."""
    sid = os.path.basename(os.path.normpath(section_dir))
    folder = os.path.join(out_root, sid)
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(section_dir, "metadata", sid + ".json")) as f:
        meta = json.load(f)
    row = dict(meta)
    row.update({k: v for k, v in (hest_row or {}).items() if v not in ("", None)})

    with h5py.File(os.path.join(section_dir, "st", sid + ".h5ad"), "r") as f:
        barcodes = _index(f["obs"])
        names = _index(f["var"])
        X = f["X"]
        if isinstance(X, h5py.Group):
            data, indices, indptr = X["data"][:], X["indices"][:], X["indptr"][:]
        else:  # dense: convert to CSR arrays
            dense = X[:]
            indptr = np.r_[0, np.cumsum((dense > 0).sum(axis=1))]
            r, c = np.nonzero(dense)
            data, indices = dense[r, c], c
        if "pxl_col_in_fullres" in f["obs"]:
            px = np.c_[f["obs"]["pxl_col_in_fullres"][:], f["obs"]["pxl_row_in_fullres"][:]]
        else:
            px = f["obsm"]["spatial"][:, :2]
    order, col_to_out = _symbol_columns(names, gene_map)
    with open(os.path.join(folder, "genes_measured.txt"), "w") as f:
        f.write("\n".join(order) + "\n")

    with h5py.File(os.path.join(section_dir, "patches", sid + ".h5"), "r") as f:
        patch_barcodes = _strings(f["barcode"])
        imgs = f["img"][:]
    where = {b: i for i, b in enumerate(patch_barcodes)}

    um_px = float(row.get("pixel_size_um_estimated") or row.get("pixel_size_um_embedded") or "nan")
    patient = _clean(row.get("patient")) or "unknown"
    section_meta = [
        ("section_id", sid), ("source", "HEST-1k"), ("dataset_title", _clean(row.get("dataset_title"))),
        ("organ", _clean(row.get("organ"))), ("tissue", _clean(row.get("tissue"))),
        ("disease_state", _clean(row.get("disease_state"))), ("oncotree_code", _clean(row.get("oncotree_code"))),
        ("patient", patient), ("technology", _clean(row.get("st_technology"))),
        ("preservation", _clean(row.get("preservation_method"))),
        ("spot_diameter_um", _clean(row.get("spot_diameter"))), ("spot_spacing_um", _clean(row.get("inter_spot_dist"))),
        ("study_link", _clean(row.get("study_link"))), ("license", _clean(row.get("license"))),
        ("patch_px", PATCH_PX), ("patch_um", PATCH_UM), ("patch_um_per_px", PATCH_UM / PATCH_PX),
        ("genes_measured", len(order)),
    ]
    index_rows, futures = [], []
    with ThreadPoolExecutor(workers) as pool:
        for i, b in enumerate(barcodes):
            if b not in where:
                continue
            nz, counts = _spot_vectors(data, indices, indptr, i, col_to_out, len(order))
            x_um, y_um = round(px[i, 0] * um_px, 1), round(px[i, 1] * um_px, 1)
            total = int(np.rint(data[indptr[i]:indptr[i + 1]].sum()))
            lines = [("unit_id", f"{sid}_{b}"), ("barcode", b)] + section_meta + [
                ("x_px_fullres", int(px[i, 0])), ("y_px_fullres", int(px[i, 1])), ("x_um", x_um), ("y_um", y_um),
                ("total_counts", total), ("genes_detected", len(nz))]
            futures.append(pool.submit(_write_spot, folder, b, imgs[where[b]], [order[k] for k in nz], counts, lines))
            index_rows.append([f"{sid}_{b}", sid, b, "HEST-1k", dict(section_meta)["organ"],
                               dict(section_meta)["disease_state"], patient, dict(section_meta)["technology"],
                               dict(section_meta)["preservation"], x_um, y_um, total, len(nz),
                               f"{sid}/{b}.png", f"{sid}/{b}.csv", f"{sid}/{b}.txt"])
        for fut in futures:
            fut.result()
    _write_index(folder, index_rows)
    return len(index_rows)


_LAYOUT_CACHE = {}


def _read_layout(layout_dir):
    """Units, genes and per-unit (gene, count) lists of a standard-layout folder; parsed once and cached."""
    if layout_dir not in _LAYOUT_CACHE:
        with open(os.path.join(layout_dir, "units.tsv")) as f:
            units = list(csv.DictReader(f, delimiter="\t"))
        with open(os.path.join(layout_dir, "genes.tsv")) as f:
            genes = [g.strip() for g in f if g.strip()]
        # numpy arrays rather than Python lists: large sections sets have 10^8 nonzero counts
        import pandas as pd
        m = pd.read_csv(os.path.join(layout_dir, "counts.mtx.gz"), sep=" ", skiprows=2, header=None,
                        names=["gene", "unit", "count"], dtype=np.int32).to_numpy()
        if (np.diff(m[:, 1]) < 0).any():                              # usually written unit by unit already
            m = m[np.argsort(m[:, 1], kind="stable")]
        starts = np.searchsorted(m[:, 1], np.arange(1, len(units) + 2))
        per_unit = _PerUnit(m[:, 0] - 1, m[:, 2], starts)
        _LAYOUT_CACHE[layout_dir] = (units, genes, per_unit)
    return _LAYOUT_CACHE[layout_dir]


class _PerUnit:
    """per_unit[k]: the (gene index, count) pairs of unit k, from arrays sorted by unit."""
    def __init__(self, gene, count, starts):
        self.gene, self.count, self.starts = gene, count, starts

    def __getitem__(self, k):
        s, e = self.starts[k], self.starts[k + 1]
        return list(zip(self.gene[s:e].tolist(), self.count[s:e].tolist()))


def build_layout_section(layout_dir, sample, out_root, section_meta, workers=8):
    """One sample from our standard layout (images/, units.tsv, genes.tsv, counts.mtx.gz) -> triplets."""
    units, genes, per_unit = _read_layout(layout_dir)
    columns = [i for i, u in enumerate(units) if u["sample"] == sample]
    per_spot = [per_unit[c] for c in columns]
    section_meta = list(section_meta) + [("genes_measured", len(genes))]

    folder = os.path.join(out_root, sample)
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "genes_measured.txt"), "w") as f:
        f.write("\n".join(genes) + "\n")
    meta = dict(section_meta)
    index_rows, futures = [], []
    with ThreadPoolExecutor(workers) as pool:
        for k, col in enumerate(columns):
            u = units[col]
            b = u["unit_id"][len(sample) + 1:]
            entries = sorted(per_spot[k])
            img = np.asarray(Image.open(os.path.join(layout_dir, "images", u["unit_id"] + ".png")).convert("RGB"))
            lines = [("unit_id", u["unit_id"]), ("barcode", b), ("section_id", sample)] + section_meta + [
                ("x_um", u["x_um"]), ("y_um", u["y_um"]), ("total_counts", u["total_counts"]),
                ("genes_detected", len(entries))]
            futures.append(pool.submit(_write_spot, folder, b, img, [genes[g] for g, _ in entries],
                                       [c for _, c in entries], lines))
            index_rows.append([u["unit_id"], sample, b, meta["source"], meta["organ"], meta["disease_state"],
                               meta["patient"], meta["technology"], meta["preservation"], u["x_um"], u["y_um"],
                               u["total_counts"], len(entries), f"{sample}/{b}.png", f"{sample}/{b}.csv",
                               f"{sample}/{b}.txt"])
        for fut in futures:
            fut.result()
    _write_index(folder, index_rows)
    return len(index_rows)


def _write_index(folder, rows):
    with open(os.path.join(folder, "section_index.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(INDEX_COLUMNS)
        w.writerows(rows)


def collect_index(out_root):
    """Concatenate every section_index.tsv into <out_root>/index.tsv."""
    sections = sorted(d for d in os.listdir(out_root)
                      if os.path.exists(os.path.join(out_root, d, "section_index.tsv")))
    with open(os.path.join(out_root, "index.tsv"), "w") as out:
        out.write("\t".join(INDEX_COLUMNS) + "\n")
        for s in sections:
            with open(os.path.join(out_root, s, "section_index.tsv")) as f:
                next(f)
                out.writelines(f)
    return len(sections)


# ---------------------------------------------------------------------------- Space Ranger outputs + .cloupe image

def read_cloupe_image(path):
    """The full-resolution H&E inside a 10x Loupe file (.cloupe), as an RGB uint8 array (height, width, 3).

    Some GEO records (e.g. GSE210616) share only a 2000 px 'hires' image, but their .cloupe files keep the original
    image as a pyramid of 512 px PNG tiles with a 1 px overlap; the highest level is full resolution.
    The file starts with a 4 kB JSON header that points to a gzipped JSON index of all blocks."""
    import io
    with open(path, "rb") as f:
        header = json.loads(f.read(4096).rstrip(b"\x00").decode())
        block = header["indexBlock"]
        f.seek(block["Start"])
        index = json.loads(gzip.decompress(f.read(block["End"] - block["Start"])))
        image = index["SpatialImageTiles"][0]
        width, height = image["Dims"]
        size = image["TileSize"]
        top = max(int(k.split("/")[0]) for k in image["Tiles"])
        out = np.full((height, width, 3), 255, dtype=np.uint8)
        for key, entry in image["Tiles"].items():
            level, name = key.split("/")
            if int(level) != top:
                continue
            i, j = (int(v) for v in name.split(".")[0].split("_"))     # column, row
            f.seek(entry["Start"])
            tile = np.asarray(Image.open(io.BytesIO(f.read(entry["End"] - entry["Start"]))).convert("RGB"))
            x0, y0 = i * size - (i > 0), j * size - (j > 0)              # the overlap pixel sits before each tile
            out[y0:y0 + tile.shape[0], x0:x0 + tile.shape[1]] = tile[:height - y0, :width - x0]
    return out


def _crop(image, x, y, size_px):
    """A size_px x size_px square of image centred on (x, y) (white outside the image), resized to PATCH_PX."""
    half = size_px / 2
    x0, y0 = int(round(x - half)), int(round(y - half))
    n = int(round(size_px))
    crop = np.full((n, n, 3), 255, dtype=np.uint8)
    sx0, sy0 = max(x0, 0), max(y0, 0)
    sx1, sy1 = min(x0 + n, image.shape[1]), min(y0 + n, image.shape[0])
    if sx1 > sx0 and sy1 > sy0:
        crop[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = image[sy0:sy1, sx0:sx1]
    return np.asarray(Image.fromarray(crop).resize((PATCH_PX, PATCH_PX), Image.LANCZOS))


def build_spaceranger_section(sid, h5_path, positions_path, scalefactors_path, image, out_root, section_meta,
                              gene_map, workers=8):
    """One Visium section from Space Ranger outputs (filtered_feature_bc_matrix.h5, tissue_positions(_list).csv,
    scalefactors_json.json) and its full-resolution image -> triplets. Returns the number of spots written."""
    folder = os.path.join(out_root, sid)
    os.makedirs(folder, exist_ok=True)
    with h5py.File(h5_path, "r") as f:
        m = f["matrix"]
        barcodes = _strings(m["barcodes"])
        names = _strings(m["features"]["name"])
        data, indices, indptr = m["data"][:], m["indices"][:], m["indptr"][:]   # genes x spots, CSC = spots as rows
    order, col_to_out = _symbol_columns(names, gene_map)
    with open(os.path.join(folder, "genes_measured.txt"), "w") as f:
        f.write("\n".join(order) + "\n")
    with open(scalefactors_path) as f:
        # Space Ranger's spot_diameter_fullres spans a "theoretical 65 um spot" (10x docs), not the 55 um capture
        # spot; with 65, neighbouring spots come out 100 um apart, as they are
        um_px = 65.0 / json.load(f)["spot_diameter_fullres"]
    with open(positions_path) as f:
        rows = [r for r in csv.reader(f) if r and r[0] != "barcode"]
    position = {r[0]: (float(r[5]), float(r[4])) for r in rows}      # barcode -> (x, y) = (pxl_col, pxl_row)

    section_meta = [("section_id", sid)] + list(section_meta) + [("genes_measured", len(order))]
    meta = dict(section_meta)
    index_rows, futures = [], []
    with ThreadPoolExecutor(workers) as pool:
        for i, b in enumerate(barcodes):
            if b not in position:
                continue
            x, y = position[b]
            nz, counts = _spot_vectors(data, indices, indptr, i, col_to_out, len(order))
            x_um, y_um = round(x * um_px, 1), round(y * um_px, 1)
            total = int(np.rint(data[indptr[i]:indptr[i + 1]].sum()))
            lines = [("unit_id", f"{sid}_{b}"), ("barcode", b)] + section_meta + [
                ("x_px_fullres", int(x)), ("y_px_fullres", int(y)), ("x_um", x_um), ("y_um", y_um),
                ("total_counts", total), ("genes_detected", len(nz))]
            img = _crop(image, x, y, PATCH_UM / um_px)
            futures.append(pool.submit(_write_spot, folder, b, img, [order[k] for k in nz], counts, lines))
            index_rows.append([f"{sid}_{b}", sid, b, meta["source"], meta["organ"], meta["disease_state"],
                               meta["patient"], meta["technology"], meta["preservation"], x_um, y_um, total, len(nz),
                               f"{sid}/{b}.png", f"{sid}/{b}.csv", f"{sid}/{b}.txt"])
        for fut in futures:
            fut.result()
    _write_index(folder, index_rows)
    return len(index_rows)
