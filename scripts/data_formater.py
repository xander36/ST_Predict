import json
from pathlib import Path

import anndata as ad
import cv2
import h5py
import numpy as np
import pandas as pd

### if cv2 not installed, run pip install opencv-python in working directory terminal ###

#apply to tibble for new column (ymin, ymax, xmin, xmax)
def get_crop_box(centerX, centerY, radius):
    centerX = round(centerX)
    centerY = round(centerY)
    return [centerY, centerY + 2 * radius, centerX, centerX + 2 * radius] # everything is shifted because of padding

def store_patch(image, box, storage_path, radius):
    crop_view = image[box[0]:box[1], box[2]:box[3]]
    assert crop_view.shape[:2] == (radius * 2, radius * 2)
    cv2.imwrite(f"{storage_path}.jpg", crop_view)

def store_expression(row, storage_path):
    array = np.array(row, dtype= np.int32)
    np.save(storage_path, array)

def store_patches_from_img(image_path, coordinate_path, storage_dir, heading_map, radius):
    image = cv2.imread(str(image_path))

    #padding ensures we don't crop a patch out of bounds
    image = cv2.copyMakeBorder(
        image, top=radius, bottom=radius, left=radius, right=radius, 
        borderType=cv2.BORDER_CONSTANT, value=(0, 0, 0))

    coor_tibble = pd.read_csv(str(coordinate_path), sep = '\t')
    coor_tibble['box'] = coor_tibble.apply(lambda row : get_crop_box(row['pixel_x'], row['pixel_y'], radius), axis = 1)
    for row in coor_tibble.itertuples():
        store_patch(image, row.box, f"{storage_dir}_{image_path.stem}/_x{row.x}_y{row.y}_r{radius}", radius)

def log2norm(expressions_tibble):
    expressions_tibble_log = np.log2(expressions_tibble + 1)
    avg = expressions_tibble_log.mean(axis = 1)
    stand = np.std(expressions_tibble_log, axis = 1).replace(0, 1)
    return expressions_tibble_log, avg, stand

def store_expressions_for_img(gene_selection, expression_path, storage_path, heading_map, radius):
    expressions_tibble = pd.read_csv(str(expression_path), sep = "\t")

    expressions_tibble = expressions_tibble.set_index(expressions_tibble.columns[0]) 

    # expressions_tibble, avg, stand = log2norm(expressions_tibble)

    expressions_tibble = expressions_tibble[gene_selection]
    # expressions_tibble[expressions_tibble.columns[0]] = expressions_tibble[expressions_tibble.columns[0]].apply(lambda x: int("0".join(x.split("x"))))
    # expressions_tibble = expressions_tibble[[expressions_tibble.columns[0], *gene_selection]].set_index(expressions_tibble.columns[0]).transpose()
    # expressions_tibble = expressions_tibble.reset_index()
    # expressions_tibble = expressions_tibble.rename(columns={expressions_tibble.columns[0]: 0})
    for row in expressions_tibble.itertuples(index = True):
        x, y = row[0].split("x")
        # log2norm = (row[1:] - avg[row[0]]) / stand[row[0]]
        store_expression(row[1:], f"{storage_path}/_x{x}_y{y}_r{radius}")
    # expressions_tibble.to_parquet(f"{storage_path}.parquet", index = True)

def store_dataset_reg(image_dir, expression_dir, coordinate_dir, storage_dir, radius, gene_selection):
    print(f"Storing {storage_dir} dataset")
    #ensure storage_dir exists
    
    #identifies the coordinate and expression files from the image ID
    coor_path_from_ID = { path.stem.split("_")[0]: path for path in Path(coordinate_dir).iterdir() }
    expression_path_from_ID = { path.stem.split(".")[0]: path for path in Path(expression_dir).iterdir() }
    #stores every patch in every image for a given directory
    for image_path in Path(image_dir).iterdir():
        Path(f"patches/{storage_dir}_{image_path.stem}").mkdir(parents = True, exist_ok = True)
        Path(f"expressions/{storage_dir}_{image_path.stem}").mkdir(parents = True, exist_ok = True)
        store_patches_from_img(
            image_path, 
            coor_path_from_ID[image_path.stem], 
            f"patches/{storage_dir}",
            {},
            radius
            )
        store_expressions_for_img(
            gene_selection, 
            expression_path_from_ID[image_path.stem], 
            f"expressions/{storage_dir}_{image_path.stem}",
            {},
            radius
            )
    print(f"Patch and Expression storage for the {storage_dir} dataset complete")


def yet_to_define(image_dir, expression_dir, coordinate_dir, storage_dir, radius, gene_selection):
    #stores each patch
    for source in [path for path in  Path(image_dir).iterdir()]: 
        Path(f"patches/{storage_dir}_{source.stem}").mkdir(parents = True, exist_ok = True)
        Path(f"expressions/{storage_dir}_{source.stem}").mkdir(parents = True, exist_ok = True)
        print(source)
        with h5py.File(str(source)) as origin:
            print("Top-level keys:", list(origin.keys()))
            barcode = origin["barcode"][:].astype(str) 
            # coords = origin["coords"][:,:]
            img = origin['img'][:,:]
            for bar, im in zip(barcode, img):
                x, y = bar[0].split("x")
                assert np.shape(im)[0] // 2 >= radius # capped at radius of 112
                h, w = np.shape(im)[:2]
                start_y = (h - radius * 2) // 2
                start_x = (w - radius * 2) // 2
                center_crop = im[start_y : start_y + radius * 2, start_x : start_x + radius * 2]
                cv2.imwrite(f"patches/{storage_dir}_{source.stem}/_x{x}_y{y}_r{radius}.jpg", center_crop)

    #stores each expression row
    for source in [path for path in  Path(expression_dir).iterdir()]:
        print(source)
        adata = ad.read_h5ad(source).to_df()#[gene_selection]
        # adata, avg, stand = log2norm(adata)
        adata = adata[gene_selection]
        # genes = adata.columns
        # print(*genes, sep="\n")
        for row in adata.itertuples(index = True):
            x, y = row[0].split("x")
            # log2norm = (row[1:] - avg[row[0]]) / stand[row[0]]
            store_expression(row[1:], f"expressions/{storage_dir}_{source.stem}/_x{x}_y{y}_r{radius}")

def get_dataset_paths():
    with open("scripts/data_format.json", mode="r", encoding="utf-8") as file:
        data = json.load(file)
    return data

call_procedure = {"annoying" : yet_to_define, "split" : store_dataset_reg}

datasetpaths = get_dataset_paths()
for dataset in datasetpaths:
    print(dataset)
    call_procedure.get(dataset.get("method"))(dataset.get("image_dir"), dataset.get("count_dir"), dataset.get("coor_dir"), dataset.get("storage_dir"), 112, ["ENAH", "KRT8"])

#NOSTRIN
# ENAH
# KRT8
# CCDC80
# G0S2
# ITGB1
# CD14
# TRBC1
# RGS5
# SNAI1
# IL17A
# MYH11
# print(datasetpaths[0])
# test_json = [{
#     "storage_dir" : "her2st",
#     "image_dir" : "data/her2st/images/images/HE",
#     "count_dir" : "data/her2st/count-matrices/count-matrices",
#     "coor_dir" : "data/her2st/spot-selections",
# }]

# with open("data_format.json", mode="w", encoding="utf-8") as file:
#     json.dump(test_json, file, indent=4)

# store_dataset("data/her2st/images/images/HE", "data/her2st/count-matrices/count-matrices", "data/her2st/spot-selections", "her2st", 50, ["KLHL17", "NOC2L"])

# {
#         "storage_dir": "hest_data",
#         "method": "annoying",
#         "image_dir": "data/hest_data/patches",
#         "count_dir": "data/hest_data/st",
#         "coor_dir": "data/hest_data/transcripts/"
#     },