"""
Step 3 of the mini-project: Write the real and simulated crops as OME-Zarr files (image + labels, with a pyramid).

- EM image: pyramid s0, s1, s2 (/2, /4), reduced with the local mean
- Labels (nuc, mito, er): stored inside the image, in labels/, reduced with nearest neighbour
- Metadata: axes z, y, x in nanometers, voxel size read from the attributes

Outputs in data/: real_crop113.ome.zarr, sim_crop113.ome.zarr
"""

from pathlib import Path
import numpy as np
import zarr
import dask.array as da
from ome_zarr import OMEZarrImage, OMEZarrMultiscale, OMEZarrLabels

# 1. Paths and voxel size (read from the attributes)
project = Path(__file__).parent.parent 
data_dir = project / "data"

real_em = zarr.open_array(str(data_dir / "em_crop113.zarr"), mode="r")
voxel_size = np.array(real_em.attrs["voxel_size_nm"])

# 2. Common settings for all volumes
axes = ["z", "y", "x"]
scales = {"z": voxel_size[0], "y": voxel_size[1], "x": voxel_size[2]}
units = {"z": "nanometer", "y": "nanometer", "x": "nanometer"}

scale_factors = [
    {"z": 2, "y": 2, "x": 2},
    {"z": 4, "y": 4, "x": 4},
]

# 3. Real crop
# EM image: open it and describe it (axes, voxel size, units)
real_em_data = da.from_zarr(data_dir / "em_crop113.zarr")
real_image = OMEZarrImage(data=real_em_data, axes=axes, scale=scales, axes_units=units, name="em")

# Labels: one pyramid per organelle, reduced with nearest neighbour (no mixed label values)
real_label = {}
for organelle in ["nuc", "mito", "er"]:
    label_data = da.from_zarr(data_dir / f"{organelle}_crop113.zarr")
    label_image = OMEZarrImage(data=label_data, axes=axes, scale=scales, axes_units=units, name=organelle)
    label_pyramid = OMEZarrLabels(image=label_image, scale_factors=scale_factors)
    real_label[organelle] = label_pyramid

# Image pyramid with the labels inside, then write the OME-Zarr file
real_multiscale = OMEZarrMultiscale(image=real_image, scale_factors=scale_factors, labels=real_label, method="local_mean")
real_multiscale.to_ome_zarr(str(data_dir / "real_crop113.ome.zarr"), version="0.5", storage_options={"chunks": (50, 50, 50)}, overwrite=True)

# Simulated crop: same steps as for the real crop
# This block repeats step 3, it could become a function called twice
sim_em_data = da.from_zarr(data_dir / "sim_em.zarr")
sim_image = OMEZarrImage(data=sim_em_data, axes=axes, scale=scales, axes_units=units, name="em")

sim_label = {}
for organelle in ["nuc", "mito", "er"]:
    label_data = da.from_zarr(data_dir / f"sim_{organelle}.zarr")
    label_image = OMEZarrImage(data=label_data, axes=axes, scale=scales, axes_units=units, name=organelle)
    label_pyramid = OMEZarrLabels(image=label_image, scale_factors=scale_factors)
    sim_label[organelle] = label_pyramid

sim_multiscale = OMEZarrMultiscale(image=sim_image, scale_factors=scale_factors, labels=sim_label, method="local_mean")
sim_multiscale.to_ome_zarr(str(data_dir / "sim_crop113.ome.zarr"), version="0.5", storage_options={"chunks": (50, 50, 50)}, overwrite=True)


