import numpy as np

# Read the 3x3 cell matrix from boxXYZ
cell = np.loadtxt("boxXYZ")
a, b, c = cell[0], cell[1], cell[2]

# Convert to lower-triangular form
lx = np.linalg.norm(a)
a_hat = a / lx

xy = np.dot(b, a_hat)
ly = np.sqrt(np.dot(b, b) - xy**2)

xz = np.dot(c, a_hat)
yz = (np.dot(b, c) - xy * xz) / ly
lz = np.sqrt(np.dot(c, c) - xz**2 - yz**2)

lower_tri = np.array([
    [lx, 0.0, 0.0],
    [xy, ly,  0.0],
    [xz, yz,  lz]
])

# Print and save to file
np.set_printoptions(precision=10, suppress=True)
print(lower_tri)
np.savetxt("lower_tri_cell.txt", lower_tri, fmt="%.10f")

