"""
Step 4 of the mini-project: Compute the volume fraction of each organelle (nuc, mito, er) in the real and simulated crops.

- Input: the labels stored in real_crop113.ome.zarr and sim_crop113.ome.zarr
- Fraction = number of organelle voxels / total number of voxels
- Computed at each pyramid level (s0, s1, s2), to check that the downsampling keeps the fractions
"""

from pathlib import Path
import zarr

# 1. Paths and opening of the two OME-Zarr files
project = Path(__file__).parent.parent 
data_dir = project / "data"
real_group = zarr.open_group(str(data_dir / "real_crop113.ome.zarr"), mode="r")
sim_group = zarr.open_group(str(data_dir / "sim_crop113.ome.zarr"), mode="r")

# 2. Volume fraction of each organelle, at each pyramid level (s0, s1, s2)
for organelle in ["nuc", "mito", "er"]:
    for level in ["s0", "s1", "s2"]:
        real_label = real_group["labels"][organelle][level][:]
        sim_label = sim_group["labels"][organelle][level][:]
        real_fraction = (real_label > 0).sum() / real_label.size
        sim_fraction = (sim_label > 0).sum() / sim_label.size
        print(f"{organelle} {level}: real {real_fraction:.2%}, sim {sim_fraction:.2%}")


