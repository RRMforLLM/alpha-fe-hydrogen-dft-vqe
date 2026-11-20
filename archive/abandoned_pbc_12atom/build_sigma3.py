import numpy as np
from ase.build import bulk, surface
from ase.io import write

# Define BCC Iron bulk lattice
a = 2.87
fe_bulk = bulk('Fe', 'bcc', a=a)

# Construct (112) oriented slab
# The (112) plane is the coherent twin plane for BCC Sigma 3
grain1 = surface(fe_bulk, (1, 1, 2), layers=6, vacuum=None)
grain1.center(axis=2)

# 3. Construct the twin grain by mirroring
grain2 = grain1.copy()
grain2.positions[:, 2] = -grain2.positions[:, 2]

# 4. Align and stack the grains
z_max = grain1.positions[:, 2].max()
z_min = grain2.positions[:, 2].min()
interlayer_spacing = a / np.sqrt(6)

grain2.translate((0, 0, z_max - z_min + interlayer_spacing))

gb_supercell = grain1 + grain2

# 5. Define periodic boundary conditions and cell dimensions
gb_supercell.set_pbc((True, True, False))
gb_supercell.center(vacuum=5.0, axis=2)

# 6. Export coordinates
write('sigma3_gb.xyz', gb_supercell)
print("Geometry constructed. Output saved as sigma3_gb.xyz")
