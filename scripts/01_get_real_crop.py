"""
Step 1 of the mini-project: download the real reference data from the cloud.

Reads crop113 of the HeLa cell jrc_hela-2 (OpenOrganelle / CellMap, public S3 bucket):
the EM image and the expert annotations of mito, nucleus and ER, and saves them as local Zarr arrays in data/, with their metadata.

Run once:  python scripts/01_get_real_crop.py
"""

from pathlib import Path
import numpy as np
import zarr

# 1. Folders
project = Path(__file__).parent.parent
out = project / "data"
out.mkdir(exist_ok=True)

# 2. Real data on the cloud (public bucket, no account needed)
# crop113: a small 3D region of the cell (about 1.3 x 2 x 2 µm), annotated voxel by voxel by experts,
# and the only crop with mito, nucleus and ER in balanced amounts.
crop_name = "crop113"
cloud = "s3://janelia-cosem-datasets/jrc_hela-2/jrc_hela-2.zarr/recon-1"
em_url = f"{cloud}/em/fibsem-uint8"
crop_url = f"{cloud}/labels/groundtruth/{crop_name}"       

em = zarr.open_group(em_url, mode="r", storage_options={"anon": True})
crop = zarr.open_group(crop_url, mode="r", storage_options={"anon": True})

# 3. Annotations of the 3 organelles
# Level s1 of the annotations has the same voxel size as level s0 of the EM (5.24 x 4 x 4 nm)
wanted = ["mito", "nuc", "er"]
labels = {} 
for organelle in wanted:
    labels[organelle] = crop[organelle]["s1"][:] 
    print(f"{organelle}: shape {labels[organelle].shape}")

# 4. Voxel size and position of the annotations (s1) and of the EM image (s0)
def scale_and_translation(group, path):
    """Voxel size and position (nm) of one pyramid level, read from the OME-Zarr metadata."""
    for level in group.attrs["multiscales"][0]["datasets"]:
        if level["path"] == path:
            t = level["coordinateTransformations"]
            return np.array(t[0]["scale"]), np.array(t[1]["translation"]) if len(t) > 1 else np.zeros(3)

crop_scale, crop_pos = scale_and_translation(crop["mito"], "s1")
em_scale, em_pos = scale_and_translation(em, "s0")
print("Crop s1: voxel", crop_scale, "nm, position", crop_pos, "nm")
print("EM s0:   voxel", em_scale, "nm, position", em_pos, "nm")

# 5. The matching EM region: crop position converted from nm to EM voxels
start = np.round((crop_pos - em_pos) / em_scale).astype(int)        # Start of the region, in voxels
stop = start + np.array(labels["mito"].shape)                       # End: the start plus the crop shape
em_crop = em["s0"][start[0]:stop[0], start[1]:stop[1], start[2]:stop[2]]
print("EM region:", start, "->", stop, "| shape", em_crop.shape)

# 6. Save everything in data/, with the metadata needed by the next scripts
chunk_size = (50, 50, 50)     # 50 divides 250 and 500: 5 x 10 x 10 = 500 blocks, no partial block at the edge

def save(name, data, chunks, attrs):
    """Save a NumPy array as a local Zarr array, with its metadata."""
    z = zarr.create_array(store=str(out / name), shape=data.shape, chunks=chunks, dtype=data.dtype, overwrite=True)
    z[:] = data
    z.attrs.update(attrs)
    print(f"Saved {name}: shape {data.shape}, {data.nbytes / 1e6:.0f} MB")

save(f"em_{crop_name}.zarr", em_crop, chunk_size,
     {"voxel_size_nm": em_scale.tolist(), "position_nm": crop_pos.tolist(), "source": em_url})

# Save each annotation (mito, nuc, er) in its own Zarr file, with its metadata
for organelle, data in labels.items():
    save(f"{organelle}_{crop_name}.zarr", data, chunk_size,
         {"voxel_size_nm": crop_scale.tolist(), "position_nm": crop_pos.tolist(), 
          "source": f"{crop_url}/{organelle}/s1"})

