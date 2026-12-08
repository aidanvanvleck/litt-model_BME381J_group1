"""
The shared axisymmetric (r, z) grid, with a 1D radial mode.

Every module uses this one grid, so the absorbed-power map from Monte Carlo
can be handed straight to the heat solver as an array, with no interpolation.

Geometry (2D)
-------------
- The fiber lies along the z-axis; everything is rotationally symmetric.
- The tissue domain starts at the outer wall of the catheter (r = r_c) and
  runs out to r_max. Inside r < r_c is the catheter, filled with coolant.
- z runs from -z_max to +z_max, with the diffuser centered on z = 0.
- Cell (i, j) spans r in [r_c + i*dr, r_c + (i+1)*dr] and
  z in [-z_max + j*dz, -z_max + (j+1)*dz]. Values live at cell centers.

1D radial mode (Grid.radial)
----------------------------
- Assumes an infinitely long diffuser: nothing varies along z, so light and
  heat only move radially. Arrays keep the shape (nr, 1) so every module runs
  unchanged.
- The single z "cell" has length dz = diffuser length, so the power per unit
  length is P / L, the same as at the middle of a real diffuser.
- Use it for fast development of the dynamic loop. It overestimates heating
  relative to a finite diffuser (no losses off the ends), so validate in 2D.
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Grid:
    r_c: float = 0.775e-3   # m, catheter outer radius (start of tissue)
    r_max: float = 30e-3    # m, outer radial boundary
    z_max: float = 30e-3    # m, half-length of domain in z (2D only)
    dr: float = 0.2e-3      # m  (Cao2023 used ~0.2 mm node spacing)
    dz: float = 0.2e-3      # m  (in 1D mode: the diffuser length)
    one_d: bool = False     # True = infinite-line radial model

    nr: int = field(init=False)
    nz: int = field(init=False)

    def __post_init__(self):
        self.nr = int(round((self.r_max - self.r_c) / self.dr))
        self.r_max = self.r_c + self.nr * self.dr  # snap to a cell edge
        if self.one_d:
            self.nz = 1
            self.z_max = 0.5 * self.dz
        else:
            self.nz = int(round(2 * self.z_max / self.dz))
            self.z_max = 0.5 * self.nz * self.dz

    @classmethod
    def radial(cls, r_c=0.775e-3, r_max=30e-3, dr=0.1e-3, diffuser_length=10e-3):
        """1D radial grid for an infinitely long diffuser."""
        return cls(r_c=r_c, r_max=r_max, dr=dr, dz=diffuser_length, one_d=True)

    # Cell edges and centers -------------------------------------------------
    @property
    def r_edges(self):
        return self.r_c + self.dr * np.arange(self.nr + 1)

    @property
    def z_edges(self):
        return -self.z_max + self.dz * np.arange(self.nz + 1)

    @property
    def r_centers(self):
        e = self.r_edges
        return 0.5 * (e[:-1] + e[1:])

    @property
    def z_centers(self):
        e = self.z_edges
        return 0.5 * (e[:-1] + e[1:])

    @property
    def shape(self):
        return (self.nr, self.nz)

    def ring_areas(self):
        """Cross-sectional area of each radial ring, shape (nr,), m^2."""
        e = self.r_edges
        return np.pi * (e[1:] ** 2 - e[:-1] ** 2)

    def cell_volumes(self):
        """Volume of each ring-shaped cell, shape (nr, nz), in m^3."""
        return np.repeat(self.ring_areas()[:, None] * self.dz, self.nz, axis=1)

    def mesh(self):
        """(R, Z) arrays of cell centers, shape (nr, nz), for plotting."""
        return np.meshgrid(self.r_centers, self.z_centers, indexing="ij")

    def uniform(self, value):
        """A (nr, nz) array filled with one value (e.g. a tissue property)."""
        return np.full(self.shape, float(value))

    def midplane_index(self):
        """Index of the z cell closest to z = 0 (middle of the diffuser)."""
        return int(np.argmin(np.abs(self.z_centers)))
