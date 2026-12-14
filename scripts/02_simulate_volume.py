"""
Step 2 of the mini-project: Simulate a synthetic cell volume with the same size and voxel size as the real crop 113.

- Nucleus: one large sphere, only its edge is inside the volume
- Mitochondria: 5 random ellipsoids, placed without overlap (rejection method)
- ER: 20 thin flat ellipsoids, also without overlap
- EM image: one grey level per structure, measured on the real image, plus Gaussian noise

Outputs in data/: sim_em.zarr, sim_nuc.zarr, sim_mito.zarr, sim_er.zarr
"""

from pathlib import Path
import numpy as np
import zarr

seed = 598

# 1. Metadata of the real crop (from data/)
project = Path(__file__).parent.parent 
data_dir = project / "data"
data_dir.mkdir(exist_ok=True)

real_em = zarr.open_array(str(data_dir / "em_crop113.zarr"), mode="r")
shape = real_em.shape
voxel_size = np.array(real_em.attrs["voxel_size_nm"])
physical_size = np.array(shape) * voxel_size

print(f"shape: {shape}, voxel size: {voxel_size} nm, physical size: {physical_size} nm")

# 2. Random generator (fixed seed)
rng = np.random.default_rng(seed)

# 3. Generate a nucleus outside the volume, so that only a part of it (a cap) overlaps the volume
z, y, x = np.ogrid[0:shape[0], 0:shape[1], 0:shape[2]]
z_nm = z * voxel_size[0]
y_nm = y * voxel_size[1]
x_nm = x * voxel_size[2]

R_nuc = rng.uniform(3000, 5000)
h_deep = rng.uniform(150, 300)
print(f"Nucleus: radius {R_nuc:.0f} nm, depth {h_deep:.0f} nm")

zc = rng.uniform(0, physical_size[0])
yc = rng.uniform(0, physical_size[1])
xc = h_deep - R_nuc
print(f"Centre: z {zc:.0f}, y {yc:.0f}, x {xc:.0f} nm")

distance = np.sqrt((z_nm - zc)**2 + (y_nm - yc)**2 + (x_nm - xc)**2)
nucleus = distance < R_nuc
nuc_fraction = nucleus.mean()
print(f"Nucleus fraction: {nuc_fraction:.2%}")

# 4. Mitochondria: ellipsoids with random sizes and positions, placed by rejection (Monte Carlo)
number_mito = 5
mito = np.zeros(shape, dtype="uint8")

mito_placed = 0
mito_attempts = 0
max_attempts = 250

# A candidate is drawn at random; it is rejected if it touches the nucleus or a mitochondrion
# already placed, and a new one is drawn, until number_mito mitochondria are placed.
while mito_placed < number_mito and mito_attempts < max_attempts:
    mito_attempts += 1

    # Random semi-axes: three short ones, then one of them (chosen at random)
    # is replaced by a longer one, to get an elongated ellipsoid
    semi_axis = rng.uniform(150, 250, size=3)
    long_axis = rng.integers(0, 3)
    semi_axis[long_axis] = rng.uniform(300, 500)

    # Random centre, at least one semi-axis away from each edge: the mitochondrion stays fully inside
    center = rng.uniform(semi_axis, physical_size - semi_axis)

    # Ellipsoid: (dz/a_z)² + (dy/a_y)² + (dx/a_x)² < 1, with distances in nm (voxels are not cubic)
    candidate = (((z_nm - center[0])/semi_axis[0])**2 
                + ((y_nm - center[1])/semi_axis[1])**2 
                + ((x_nm - center[2])/semi_axis[2])**2) < 1
    
    # Overlap test: does the candidate touch a voxel already taken (nucleus or mitochondrion)?
    occupied = nucleus | (mito > 0)
    conflict = candidate & occupied
    overlap = conflict.any()
    
    # Reject the candidate if it touches the nucleus or another mitochondrion
    if overlap:
        print(f"attempt {mito_attempts}: rejected (overlap)")
        continue

    # Otherwise, accept it: paint it in the label volume with its own number (1, 2, 3, ...)
    mito_placed += 1
    mito[candidate] = mito_placed
    print(f"attempt {mito_attempts}: mitochondrion {mito_placed} placed, {candidate.sum()} voxels")

# Check: fraction of the volume taken by the mitochondria (real crop113: 6.34 %)
mito_fraction = (mito > 0).mean()
print(f"{mito_placed} mitochondria placed in {mito_attempts} attempts, mito fraction: {mito_fraction:.2%}")

# 5. Endoplasmic reticulum: same method as for the mitochondria (flat ellipsoids = ER sheets)
# Note: this loop is almost the same as the mitochondria loop.
# It could be turned into a function (called twice, with different sizes) to avoid repeating code.
number_er = 20
er = np.zeros(shape, dtype="uint8")
er_placed = 0
er_attempts = 0
er_max_attempts = 500

while er_placed < number_er and er_attempts < er_max_attempts:
    er_attempts += 1

    semi_axis = rng.uniform(300, 600, size=3) 
    short_axis = rng.integers(0, 3)
    semi_axis[short_axis] = rng.uniform(20, 30)

    center = rng.uniform(semi_axis, physical_size - semi_axis)

    candidate = (((z_nm - center[0])/semi_axis[0])**2 
                + ((y_nm - center[1])/semi_axis[1])**2 
                + ((x_nm - center[2])/semi_axis[2])**2) < 1
    
    occupied = nucleus | (mito > 0) | (er > 0) 
    conflict = candidate & occupied
    overlap = conflict.any()

    if overlap:
        continue

    er_placed += 1
    er[candidate] = 1
    print(f"attempt {er_attempts}: ER sheet {er_placed} placed, {candidate.sum()} voxels")

er_fraction = (er > 0).mean()
print(f"{er_placed} ER sheets placed in {er_attempts} attempts, ER fraction: {er_fraction:.2%}")

# 6. Simulated EM image, calibrated on the real image
# Load the real image and annotations (saved in data/ by script 1)
real_em_np = real_em[:]
real_labels = {}
for organelle in ["mito", "nuc", "er"]:
    file_name = f"{organelle}_crop113.zarr"
    real_labels[organelle] = zarr.open_array(str(data_dir / file_name), mode="r")[:]
    print(f"real {organelle}: shape {real_labels[organelle].shape}")

# Measure the mean grey level of each structure in the real image
mito_mask = real_labels["mito"] > 0
grey_mito = real_em_np[mito_mask].mean()

nuc_mask = real_labels["nuc"] > 0
grey_nuc = real_em_np[nuc_mask].mean()

er_mask = real_labels["er"] > 0
grey_er = real_em_np[er_mask].mean()

# And the noise
background_mask = ~(mito_mask | nuc_mask | er_mask)
grey_background = real_em_np[background_mask].mean()
noise_std = real_em_np[background_mask].std()

print(f"Real grey levels: background {grey_background:.1f}, nucleus {grey_nuc:.1f}, "
      f"mito {grey_mito:.1f}, ER {grey_er:.1f}, noise std {noise_std:.1f}")

# Build the simulated image: one measured grey level per structure
sim_em = np.full(shape, grey_background)
sim_em[nucleus] = grey_nuc
sim_em[mito > 0] = grey_mito
sim_em[er > 0] = grey_er

print(f"Nucleus share in image: {(sim_em == grey_nuc).mean():.2%}")
print(f"Mito share in image: {(sim_em == grey_mito).mean():.2%}")
print(f"Er share in image: {(sim_em == grey_er).mean():.2%}")

# Noise 
noise = rng.normal(0, noise_std, size=shape)
sim_em = sim_em + noise
sim_em = np.clip(sim_em, 0, 255)
sim_em = np.around(sim_em).astype("uint8")

print(sim_em.dtype, sim_em.min(), sim_em.max())
print(f"Simulated mean: {sim_em.mean():.1f}  |  real mean: {real_em_np.mean():.1f}")
print(f"Simulated std:  {sim_em.std():.1f}  |  real std:  {real_em_np.std():.1f}")

# 7. Save the simulated image and labels in data/
def save(name, data, chunks, attrs):
    """Save a NumPy array as a local Zarr array, with its metadata."""
    z = zarr.create_array(store=str(data_dir / name), shape=data.shape, chunks=chunks, dtype=data.dtype, overwrite=True)
    z[:] = data
    z.attrs.update(attrs)
    print(f"Saved {name}: shape {data.shape}, {data.nbytes / 1e6:.0f} MB")

chunk_size = (50, 50, 50)
sim_attrs = {"voxel_size_nm": voxel_size.tolist(), "seed": seed, "source": "simulation"}

save("sim_em.zarr", sim_em, chunk_size, sim_attrs)
save("sim_nuc.zarr", nucleus.astype("uint8"), chunk_size, sim_attrs)
save("sim_mito.zarr", mito, chunk_size, sim_attrs)
save("sim_er.zarr", er, chunk_size, sim_attrs)