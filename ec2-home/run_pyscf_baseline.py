from ase.io import read
from pyscf.pbc import gto, dft, scf

# 1. Cargar geometría
gb = read('sigma3_gb_H.xyz')
atom_list = [[atom.symbol, atom.position] for atom in gb]

# 2. Configurar celda periódica
cell = gto.Cell()
cell.a = gb.get_cell()
cell.atom = atom_list
cell.basis = 'def2-svp'
cell.spin = 1
cell.verbose = 4
cell.max_memory = 28000  # Asigna memoria para la generación de tensores GDF
cell.build()

# 3. DFT No Restringido (UKS) con ajuste de densidad gaussiana (GDF)
mf = dft.UKS(cell).density_fit()
mf.xc = 'pbe'

# 4. Estabilizadores de convergencia metálica
mf = scf.addons.smearing_(mf, sigma=0.01, method='fermi')
mf.level_shift = 0.2
mf.diis_space = 12
mf.max_cycle = 100
mf.max_memory = 28000
mf.conv_tol = 1e-5

print("Iniciando cálculo UKS con Fermi smearing...")
energy = mf.kernel()

print(f"\nEnergía UKS convergida: {energy} Hartree")
