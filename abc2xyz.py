import numpy as np


def cell_to_matrix(a, b, c, alpha, beta, gamma):
  alpha_r, beta_r, gamma_r = np.radians([alpha, beta, gamma])
  cos_a, cos_b, cos_g = np.cos([alpha_r, beta_r, gamma_r])
  sin_g = np.sin(gamma_r)

  va = [a, 0.0, 0.0]
  vb = [b * cos_g, b * sin_g, 0.0]
  cx = c * cos_b
  cy = c * (cos_a - cos_b * cos_g) / sin_g
  cz = np.sqrt(max(0.0, c**2 - cx**2 - cy**2))
  vc = [cx, cy, cz]

  return np.array([va, vb, vc])


# Read parameters and compute 3x3 matrix
a, b, c, alpha, beta, gamma = np.loadtxt("boxABC")
lattice_matrix = cell_to_matrix(a, b, c, alpha, beta, gamma)

# Save 3x3 matrix to matrix.txt
np.savetxt("matrix.txt", lattice_matrix, fmt="%.6f")

