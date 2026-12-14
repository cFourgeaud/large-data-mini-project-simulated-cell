# Simulated cell volume vs real FIB-SEM crop

Small project done during the "Large-data tools" crash course (Zarr, OME-Zarr, Dask, cloud data, napari).

The goal: put into practice what I learned over the last weeks about handling, creating and displaying large data.
To do this, I used a real annotated crop of a HeLa cell from OpenOrganelle (Janelia, dataset `jrc_hela-2`) and built a simple simulated volume with the same size.
This simulated volume was a way to get familiar with generating random structures whose geometry tries to look like the real ones.
Then I compared the two, with volume fractions and side-by-side images.

## Data

- Source: public bucket `s3://janelia-cosem-datasets/jrc_hela-2/jrc_hela-2.zarr`, read anonymously (no account needed)
- Crop 113, ground-truth labels at level `s1`: 250 x 500 x 500 voxels, voxel size 5.24 x 4 x 4 nm (z, y, x)
- Organelles used: nucleus (`nuc`), mitochondria (`mito`), endoplasmic reticulum (`er`)
- The EM image is cut from the full cell at the same position as the crop

The `data/` folder is not versioned: scripts 1 and 2 rebuild it (download + simulation with a fixed seed).

## Pipeline

| Script | What it does | Output (in `data/`) |
|---|---|---|
| `01_get_real_crop.py` | Downloads the crop labels and the matching EM region from the cloud | `em_crop113.zarr`, `nuc_crop113.zarr`, `mito_crop113.zarr`, `er_crop113.zarr` |
| `02_simulate_volume.py` | Simulates a volume of the same size: nucleus (sphere cap), 5 mitochondria and 20 ER sheets (ellipsoids placed without overlap, rejection method), then an EM image calibrated on the real grey levels + Gaussian noise | `sim_em.zarr`, `sim_nuc.zarr`, `sim_mito.zarr`, `sim_er.zarr` |
| `03_write_ome_zarr.py` | Writes both crops as OME-Zarr: EM image + labels inside, pyramid s0/s1/s2, voxel size in nm | `real_crop113.ome.zarr`, `sim_crop113.ome.zarr` |
| `04_compare_fractions.py` | Volume fraction of each organelle, real vs simulated, at each pyramid level | printed in the terminal |
| `05_view_napari.py` | Shows the two crops side by side in napari (grid mode, linked views) | napari window |

## How to run

```
pip install -r requirements.txt
python scripts/01_get_real_crop.py
python scripts/02_simulate_volume.py
python scripts/03_write_ome_zarr.py
python scripts/04_compare_fractions.py
python scripts/05_view_napari.py
```

The paths are built from the script location (`Path(__file__)`), so the scripts can be run from any folder.

## Results (seed 598)

Volume fraction at full resolution of the crop (level s0 of our OME-Zarr files, which is level s1 of the cloud dataset):

| Organelle | Real | Simulated |
|---|---|---|
| Nucleus | 7.89 % | 8.68 % |
| Mitochondria | 6.34 % | 5.37 % |
| ER | 9.39 % | 6.51 % |

- The real fractions measured on these `s1` files are the same as the ones measured on the full resolution `s0` data from the cloud (7.90 %, 6.34 %, 9.40 %).
- Along the pyramid (s0, s1, s2), the fractions change by less than 0.3 point: a quick estimate can be done on s2, with 64 times fewer voxels.
- The mean and standard deviation of the simulated image match the real one (157.4 vs 157.3, 12.6 vs 12.8), but only because the image was calibrated on these values.

![Real (left) vs simulated (right)](results/real_vs_sim.png)

![Same view without labels](results/real_vs_sim_no_labels.png)

Without the labels, the simulated organelles are almost invisible: their grey levels are too close to the background compared to the noise.

## Limitations

- No contact between objects. The ER cannot be modelled as a network like in reality, and it cannot surround the nucleus. The more the volume fills up, the more candidates are rejected: 314 attempts were needed to place 20 sheets. This explains a lower fraction than in the real crop: 6.51 % vs 9.39 %.
- Simple image model. The organelles are almost invisible without labels, because their grey level differs from the background by only 5 to 13 levels, while the noise has a standard deviation of 11.8. In the real image, organelles are recognised by their membranes, which form a darker outline around them.
- Label colours. When writing the OME-Zarr files, the `ome-zarr` library stores a random colour for each label value, including the background (0). In napari, the labels then hide the whole EM image, so script 5 sets a transparent background and one fixed colour per organelle.

## Possible next steps

- Improve the random generation of structures. For now, the mitochondria and the ER sheets are generated along the axes, so they look aligned in the viewer. To make the simulation more realistic, a random rotation around one or more axes could be added to avoid this alignment.
- Build an ER network around the nucleus. For now, no structure can touch another one. But in the real data, the ER forms a connected network around the nucleus.
- Make the simulated image more realistic. The current image is only one mean grey level per structure plus Gaussian noise. In the real image, organelles are mostly recognised by their membranes and texture. A physics-based simulator such as Parakeet (which simulates cryo-electron microscopy images) would give images much closer to reality.
- Use the simulated volumes for segmentation. In a simulated volume, the ground truth is known exactly, voxel by voxel. These volumes could be used to test a segmentation model, or to add to its training data.
- Clean up script 2 the mitochondria and ER loops are almost the same, so they could become one function called twice (with different sizes).

## Project structure

```
mini_project_simulated_cell/
├── scripts/        the 5 scripts above
├── data/           real and simulated volumes (not versioned)
├── results/        napari screenshots
├── README.md
└── requirements.txt
```
