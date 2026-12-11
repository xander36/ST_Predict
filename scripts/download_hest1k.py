access_token = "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"

# pyrefly: ignore[missing-import]
from huggingface_hub import login

login(token=access_token)

import os
import zipfile

import datasets

# pyrefly: ignore[missing-import]
from huggingface_hub import snapshot_download
from tqdm import tqdm


def download_hest(patterns, local_dir):
    repo_id = 'MahmoodLab/hest'
    snapshot_download(repo_id=repo_id, allow_patterns=patterns, repo_type="dataset", local_dir=local_dir)

    seg_dir = os.path.join(local_dir, 'cellvit_seg')
    if os.path.exists(seg_dir):
        print('Unzipping cell vit segmentation...')
        for filename in tqdm([s for s in os.listdir(seg_dir) if s.endswith('.zip')]):
            path_zip = os.path.join(seg_dir, filename)
                        
            with zipfile.ZipFile(path_zip, 'r') as zip_ref:
                zip_ref.extractall(seg_dir)


local_dir='data/hest_data' # hest will be dowloaded to this folder

# Note that the full dataset is around 1TB of data
# download_hest('*', local_dir)

local_dir='data/hest_data' # hest will be dowloaded to this folder

ids_to_query = ['TENX96'] # list of ids to query

list_patterns = [f"*{id}[_.]**" for id in ids_to_query]
download_hest(list_patterns, local_dir)