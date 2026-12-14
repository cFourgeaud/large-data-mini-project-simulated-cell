"""
Final step of the mini-project: Show the real and simulated crops side by side in napari.

- Input: real_crop113.ome.zarr and sim_crop113.ome.zarr (EM image + labels nuc, mito, er),
  opened with the napari-ome-zarr plugin
- EM images shown in grey (the plugin opens them in cyan), like a real EM image
- Labels: transparent background and one fixed colour per organelle, the same for both crops
- Grid mode: one square per crop, with linked zoom and z slider
"""

from pathlib import Path
import napari

# 1. Paths
project = Path(__file__).parent.parent
data_dir = project / "data"

# 2. Real image
viewer = napari.Viewer()
real_layers = viewer.open(str(data_dir / "real_crop113.ome.zarr"), plugin="napari-ome-zarr")
for layer in real_layers:
    layer.name = f"real {layer.name}"
    layer.visible = True

viewer.layers["real em: Channel 0"].colormap = "gray"

# 3. Simulated image
sim_layers = viewer.open(str(data_dir / "sim_crop113.ome.zarr"), plugin="napari-ome-zarr")
for layer in sim_layers:
    layer.name = f"sim {layer.name}"
    layer.visible = True

viewer.layers["sim em: Channel 0"].colormap = "gray"

# Label colours: background (0) transparent, one fixed colour per organelle
label_colors = {"nuc": "blue", "mito": "yellow", "er": "magenta"}
for organelle, color in label_colors.items():
    viewer.layers[f"real labels/labels/{organelle}"].colormap = {0: "transparent", None: color}
    viewer.layers[f"sim labels/labels/{organelle}"].colormap = {0: "transparent", None: color}

# 4. Side by side: grid mode, 4 layers per square (em + 3 labels)
viewer.grid.enabled = True
viewer.grid.stride = 4

viewer.scale_bar.visible = True

napari.run()


