from pathlib import Path

import cv2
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
        store_patch(image, row.box, f"{storage_dir}/{image_path.stem}_x{row.x}_y{row.y}_r{radius}", radius)

def store_expressions_for_img(gene_selection, expression_path, storage_path, heading_map, radius):
    expressions_tibble = pd.read_csv(str(expression_path), sep = "\t")
    expressions_tibble = expressions_tibble[[expressions_tibble.columns[0], *gene_selection]]
    # expressions_tibble[expressions_tibble.columns[0]] = expressions_tibble[expressions_tibble.columns[0]].apply(lambda x: int("0".join(x.split("x"))))
    # expressions_tibble = expressions_tibble[[expressions_tibble.columns[0], *gene_selection]].set_index(expressions_tibble.columns[0]).transpose()
    # expressions_tibble = expressions_tibble.reset_index()
    # expressions_tibble = expressions_tibble.rename(columns={expressions_tibble.columns[0]: 0})
    for row in expressions_tibble.itertuples(index = False):
        x, y = row[0].split("x")
        store_expression(row[1:], f"{storage_path}_x{x}_y{y}_r{radius}")
    expressions_tibble.to_parquet(f"{storage_path}.parquet", index = True)


def get_dataset_paths():
    pass

datasetpaths = get_dataset_paths()
def store_dataset(image_dir, expression_dir, coordinate_dir, storage_dir, radius, gene_selection):
    print(f"Storing {storage_dir} dataset")
    #ensure storage_dir exists
    Path(f"patches/{storage_dir}").mkdir(parents = True, exist_ok = True)
    Path(f"expressions/{storage_dir}").mkdir(parents = True, exist_ok = True)
    #identifies the coordinate and expression files from the image ID
    coor_path_from_ID = { path.stem.split("_")[0]: path for path in Path(coordinate_dir).iterdir() }
    expression_path_from_ID = { path.stem.split(".")[0]: path for path in Path(expression_dir).iterdir() }
    #stores every patch in every image for a given directory
    for image_path in Path(image_dir).iterdir():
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
            f"expressions/{storage_dir}/{image_path.stem}",
            {},
            radius
            )
    print(f"Patch and Expression storage for the {storage_dir} dataset complete")

store_dataset("data/her2st/images/images/HE", "data/her2st/count-matrices/count-matrices", "data/her2st/spot-selections", "her2st", 50, ["KLHL17", "NOC2L"])