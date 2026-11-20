import numpy as np
from ase.io import read, write
from ase import Atom

# Cargar la supercelda del límite de grano
gb = read('sigma3_gb.xyz')

# Identificar el plano del límite de grano a lo largo del eje Z
z_coords = gb.positions[:, 2]
z_boundary = (np.max(z_coords) + np.min(z_coords)) / 2.0

# Calcular el centroide en los ejes X e Y para la posición intersticial
x_center = np.mean(gb.positions[:, 0])
y_center = np.mean(gb.positions[:, 1])

# Insertar el átomo de hidrógeno en la interfaz
h_atom = Atom('H', position=(x_center, y_center, z_boundary))
gb.append(h_atom)

# Exportar las nuevas coordenadas
write('sigma3_gb_H.xyz', gb)
print("Átomo de hidrógeno insertado. Archivo guardado como sigma3_gb_H.xyz")
