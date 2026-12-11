#!/usr/bin/env python3
"""R1 check: are rebuilt triplets identical to the published ones? CSV, TXT, genes_measured.txt and section_index.tsv
byte for byte; PNGs pixel for pixel (decoded), and byte for byte.

Usage: python replication/compare_triplets.py <published triples dir> <rebuilt triples dir> <out tsv>"""
import hashlib
import os
import sys

import numpy as np
from PIL import Image

published, rebuilt, out = sys.argv[1:4]


def same_bytes(a, b):
    with open(a, "rb") as f, open(b, "rb") as g:
        return hashlib.sha256(f.read()).digest() == hashlib.sha256(g.read()).digest()


rows = []
for sid in sorted(d for d in os.listdir(rebuilt) if os.path.exists(os.path.join(rebuilt, d, ".done"))):
    a, b = os.path.join(published, sid), os.path.join(rebuilt, sid)
    files_a = sorted(f for f in os.listdir(a) if not f.startswith("."))
    files_b = sorted(f for f in os.listdir(b) if not f.startswith("."))
    n = {"csv": 0, "txt": 0, "png": 0, "tables": 0}
    same = {k: 0 for k in n}
    png_pixels_same = 0
    for f in files_b:
        kind = "tables" if f in ("genes_measured.txt", "section_index.tsv") else f.rsplit(".", 1)[-1]
        n[kind] += 1
        if not os.path.exists(os.path.join(a, f)):
            continue
        if same_bytes(os.path.join(a, f), os.path.join(b, f)):
            same[kind] += 1
            if kind == "png":
                png_pixels_same += 1
        elif kind == "png":
            png_pixels_same += bool(np.array_equal(np.asarray(Image.open(os.path.join(a, f))),
                                                   np.asarray(Image.open(os.path.join(b, f)))))
    rows.append([sid, len(files_a) == len(files_b), n["png"], same["png"], png_pixels_same, n["csv"], same["csv"],
                 n["txt"], same["txt"], n["tables"], same["tables"]])
    print(sid, rows[-1][1:], flush=True)
with open(out, "w") as f:
    f.write("section\tsame_file_list\tpng\tpng_bytes_identical\tpng_pixels_identical\tcsv\tcsv_identical\ttxt\t"
            "txt_identical\ttables\ttables_identical\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
