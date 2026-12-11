#!/usr/bin/env python3
"""Coutant et al. breast Visium (GEO GSE213688 + Zenodo 20727406): raw downloads -> our standard patch layout.

Two steps, both called by scripts/build_breast_triples.py:

  prepare_inputs   from the GEO archive and the Zenodo record, assemble <src>/:
                       geo/<GSM>_<M>_filtered_feature_bc_matrix.h5   counts (from GSE213688_RAW.tar)
                       positions/<GSM>_<M>_<label>.tsv                 full-resolution spot positions, one sheet of
                                                                       the Zenodo workbook each (barcode, selected,
                                                                       x, y, pixel_x, pixel_y)
                       tiffs/<GSM>.tif                                 link to the Zenodo full-resolution H&E
                   The workbook's sheets are named <GSM>_<M>_<tumour label>; TIFFs are named "<slide> - <M>.tif"
                   (M13-M16 are M13b-M16b there).
  convert          <src>/ -> <out>/ in the standard layout: images/<unit_id>.png (224 px patch, 112 um, centred
                   on the spot), units.tsv, genes.tsv, counts.mtx.gz (raw counts, genes x units), info.json.
                   scripts/triplets.py's build_layout_section then writes the triplets from it.

The tumour label (e.g. CL_like3) is used as the patient: some labels occur on several sections.
"""
import csv
import glob
import gzip
import json
import os
import re
import tarfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None  # whole-slide images are large on purpose
PATCH_PX, PATCH_UM = 224, 112.0


# ---------------------------------------------------------------------------- raw downloads -> <src>/

def prepare_inputs(geo_tar, zenodo_dir, src):
    """Extract the count matrices, export the workbook's position sheets and link the TIFFs (skips what exists)."""
    import openpyxl
    for sub in ("geo", "positions", "tiffs"):
        os.makedirs(os.path.join(src, sub), exist_ok=True)
    with tarfile.open(geo_tar) as tar:
        for m in tar.getmembers():
            if m.name.endswith("_filtered_feature_bc_matrix.h5"):
                target = os.path.join(src, "geo", os.path.basename(m.name))
                if not os.path.exists(target):
                    with tar.extractfile(m) as f, open(target, "wb") as out:
                        out.write(f.read())
    book = os.path.join(zenodo_dir, "Tissue_Positionson_Full_resolution_Image.xlsx")
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    tiffs = {re.search(r" - (M\d+)b?\.tif$", os.path.basename(t)).group(1): t
             for t in glob.glob(os.path.join(zenodo_dir, "*.tif"))}
    for ws in wb.worksheets:
        gsm, m = ws.title.split("_")[:2]
        target = os.path.join(src, "positions", ws.title + ".tsv")
        if not os.path.exists(target):
            rows = ws.iter_rows(values_only=True)
            header = [str(h) for h in next(rows)]
            with open(target, "w", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(header)
                for r in rows:
                    if r[0] is not None:
                        w.writerow(["" if v is None else (int(v) if isinstance(v, float) and v.is_integer() else v)
                                    for v in r])
        link = os.path.join(src, "tiffs", gsm + ".tif")
        if m in tiffs and not os.path.lexists(link):
            os.symlink(os.path.abspath(tiffs[m]), link)
    print(f"Coutant inputs in {src}: {len(wb.worksheets)} sections")


# ---------------------------------------------------------------------------- <src>/ -> standard layout

class DatasetWriter:
    """Collects units and their counts, writes patches as they come, then the tables at the end."""

    def __init__(self, out_dir, patch_px, patch_um, info):
        self.out_dir = out_dir
        self.patch_px = patch_px
        self.patch_um = patch_um
        self.info = info
        os.makedirs(os.path.join(out_dir, "images"), exist_ok=True)
        self.genes = None
        self.units = []
        self.entries = []  # (gene_index, unit_index, count) blocks, 0-based
        self.pool = ThreadPoolExecutor(max_workers=8)
        self.pending = []

    def set_genes(self, genes):
        if self.genes is None:
            self.genes = list(genes)
        elif list(genes) != self.genes:
            raise ValueError("all samples in one dataset must use the same gene list (re-index first)")

    def add_sample(self, image, um_per_px, centres_px, unit_rows, counts):
        """image: HxWx3 uint8 array; centres_px: (n, 2) x/y in image pixels; unit_rows: list of dicts;
        counts: (gene_idx, unit_idx_within_sample, count) arrays."""
        offset = len(self.units)
        half = self.patch_um / um_per_px / 2
        h, w = image.shape[:2]
        for i, row in enumerate(unit_rows):
            x, y = centres_px[i]
            box = (int(round(x - half)), int(round(y - half)), int(round(x + half)), int(round(y + half)))
            row["in_image"] = int(box[0] >= 0 and box[1] >= 0 and box[2] <= w and box[3] <= h)
            path = os.path.join(self.out_dir, "images", row["unit_id"] + ".png")
            self.pending.append(self.pool.submit(save_patch, image, box, self.patch_px, path))
            self.units.append(row)
        gene_idx, unit_idx, values = counts
        self.entries.append((gene_idx, unit_idx + offset, values))
        for f in self.pending:
            f.result()
        self.pending = []

    def finish(self):
        self.pool.shutdown()
        cols = ["unit_id", "sample", "patient", "platform", "x_um", "y_um", "total_counts", "in_image"]
        with open(os.path.join(self.out_dir, "units.tsv"), "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            for u in self.units:
                w.writerow([u[c] for c in cols])
        with open(os.path.join(self.out_dir, "genes.tsv"), "w") as f:
            f.write("\n".join(self.genes) + "\n")
        n_entries = sum(len(v) for _, _, v in self.entries)
        with gzip.open(os.path.join(self.out_dir, "counts.mtx.gz"), "wt", compresslevel=3) as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n")
            f.write(f"{len(self.genes)} {len(self.units)} {n_entries}\n")
            for g, u, v in self.entries:
                f.write("".join(f"{a + 1} {b + 1} {c}\n" for a, b, c in zip(g.tolist(), u.tolist(), v.tolist())))
        info = dict(self.info, n_units=len(self.units), n_genes=len(self.genes),
                    patch_px=self.patch_px, patch_um=self.patch_um,
                    patch_um_per_px=self.patch_um / self.patch_px)
        with open(os.path.join(self.out_dir, "info.json"), "w") as f:
            json.dump(info, f, indent=2)
        print(f"wrote {len(self.units)} units x {len(self.genes)} genes to {self.out_dir}")


def save_patch(image, box, patch_px, path):
    """Crop box (x0, y0, x1, y1) from the image, padding with white outside it, resize and save."""
    x0, y0, x1, y1 = box
    h, w = image.shape[:2]
    crop = np.full((y1 - y0, x1 - x0, 3), 255, dtype=np.uint8)
    sx0, sy0, sx1, sy1 = max(x0, 0), max(y0, 0), min(x1, w), min(y1, h)
    if sx1 > sx0 and sy1 > sy0:
        crop[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = image[sy0:sy1, sx0:sx1, :3]
    Image.fromarray(crop).resize((patch_px, patch_px), Image.BILINEAR).save(path, compress_level=3)


def read_10x_counts(h5_path):
    """10x filtered_feature_bc_matrix.h5 -> (genes, barcodes, gene_idx, spot_idx, values, totals); only the
    'Gene Expression' features."""
    import h5py
    h5 = h5py.File(h5_path, "r")["matrix"]
    names = [x.decode() for x in h5["features"]["name"][:]]
    types = [x.decode() for x in h5["features"]["feature_type"][:]]
    barcodes = [x.decode() for x in h5["barcodes"][:]]
    keep = [i for i, t in enumerate(types) if t == "Gene Expression"]
    data, indices, indptr = h5["data"][:], h5["indices"][:], h5["indptr"][:]
    cell_idx = np.repeat(np.arange(len(barcodes)), np.diff(indptr))
    new_row = np.full(len(names), -1)
    new_row[keep] = np.arange(len(keep))
    mask = new_row[indices] >= 0
    gene_idx, cell_idx, values = new_row[indices[mask]], cell_idx[mask], data[mask].astype(np.int64)
    totals = np.bincount(cell_idx, weights=values, minlength=len(barcodes)).astype(np.int64)
    return [names[i] for i in keep], barcodes, gene_idx, cell_idx, values, totals


def convert(src, out):
    """<src>/geo, positions, tiffs -> standard layout in <out>. Pixel size comes from the spot spacing (Visium
    spots are 100 um apart)."""
    import tifffile
    writer = DatasetWriter(out, PATCH_PX, PATCH_UM,
                           dict(source="Coutant et al., GSE213688 + Zenodo 20727406", platform="Visium", unit="spot (55 um)",
                                input=src, patches_only_for=None))
    for pos_file in sorted(glob.glob(os.path.join(src, "positions", "*.tsv"))):
        sheet = os.path.basename(pos_file)[:-4]
        gsm, label = sheet.split("_")[0], "_".join(sheet.split("_")[2:])
        tif = os.path.join(src, "tiffs", gsm + ".tif")
        if not os.path.exists(tif):
            print(f"{gsm}: no TIFF yet, skipped")
            continue
        with open(pos_file) as f:
            pos = {r["barcode"]: r for r in csv.DictReader(f, delimiter="\t") if r["selected"] in ("1", "1.0")}
        genes, barcodes, gene_idx, cell_idx, values, totals = read_10x_counts(
            glob.glob(os.path.join(src, "geo", gsm + "_*_filtered_feature_bc_matrix.h5"))[0])
        writer.set_genes(genes)
        keep = [i for i, b in enumerate(barcodes) if b in pos]
        px = np.array([[float(pos[barcodes[i]]["pixel_x"]), float(pos[barcodes[i]]["pixel_y"])] for i in keep])

        # spot spacing -> um per pixel (median nearest-neighbour distance = 100 um)
        nn = [np.sort(np.hypot(*(px - p).T))[1] for p in px[:: max(1, len(px) // 500)]]
        um_per_px = 100.0 / float(np.median(nn))

        image = tifffile.TiffFile(tif).pages[0].asarray()
        # the workbook's pixel_x / pixel_y are transposed relative to the TIFF for (at least) M1, so each
        # section uses whichever orientation puts more spots on tissue (checked on a 1/16 grey thumbnail)
        grey = image[::16, ::16].astype(np.float32).mean(axis=2)

        def on_tissue(xy):
            ij = (xy / 16).astype(int)
            ok = (ij[:, 0] >= 0) & (ij[:, 0] < grey.shape[1]) & (ij[:, 1] >= 0) & (ij[:, 1] < grey.shape[0])
            return float(np.mean(ok & (grey[np.clip(ij[:, 1], 0, grey.shape[0] - 1),
                                            np.clip(ij[:, 0], 0, grey.shape[1] - 1)] < 215)))
        as_given, swapped = on_tissue(px), on_tissue(px[:, ::-1])
        if swapped > as_given:
            px = px[:, ::-1].copy()
        remap = np.full(len(barcodes), -1)
        remap[keep] = np.arange(len(keep))
        m = remap[cell_idx] >= 0
        unit_rows = [dict(unit_id=f"{gsm}_{barcodes[i]}", sample=gsm, patient=f"Coutant | {label}", platform="Visium",
                          x_um=round(px[k, 0] * um_per_px, 1), y_um=round(px[k, 1] * um_per_px, 1),
                          total_counts=int(totals[i]))
                     for k, i in enumerate(keep)]
        writer.add_sample(image, um_per_px, px, unit_rows, (gene_idx[m], remap[cell_idx[m]], values[m]))
        print(f"{gsm} ({label}): {len(keep)} spots, {um_per_px:.4f} um/px, positions "
              f"{'swapped' if swapped > as_given else 'as given'}", flush=True)
        del image
    writer.finish()
