from pathlib import Path

# pyrefly: ignore[missing-import]
import cv2
import pandas as pd

### if cv2 not installed, run pip install opencv-python in working directory terminal

#apply to tibble for new column (ymin, ymax, xmin, xmax)
def get_crop_box(centerX, centerY, radius):
    centerX = round(centerX)
    centerY = round(centerY)
    return [centerY, centerY + 2 * radius, centerX, centerX + 2 * radius] # everything is shifted because of padding

def store_patch(image, box, storage_path, radius):
    crop_view = image[box[0]:box[1], box[2]:box[3]]
    assert crop_view.shape[:2] == (radius * 2, radius * 2)
    cv2.imwrite(f"{storage_path}.jpg", crop_view)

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

def store_expressions(gene_selection, expression_tibble, path):
    pass

def get_dataset_paths():
    pass

datasetpaths = get_dataset_paths()
def store_dataset(image_dir, expression_dir, coordinate_dir, storage_dir, radius):
    coor_path_from_ID = { path.stem.split("_")[0]: path for path in Path(coordinate_dir).iterdir() }
    for image_path in Path(image_dir).iterdir():
        store_patches_from_img(
            image_path, 
            coor_path_from_ID[image_path.stem], 
            storage_dir,
            {},
            radius
            )

test = "data/her2st/images/images/HE/A1.jpg"
# img = cv2.imread(test)
# box = get_crop_box(3000, 4000, 50)
# store_patch(img, box, "patches/x50_y50_r100", 50)

# store_patches_from_img(test, "data/her2st/spot-selections/A1_selection.tsv.gz", "patches/her2st", {}, 50)

store_dataset("data/her2st/images/images/HE", "data/her2st/count-matrices/count-matrices", "data/her2st/spot-selections", "patches/her2st", 50)