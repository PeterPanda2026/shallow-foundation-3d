"""Shallow foundation analysis (3D and 2D): limit-equilibrium (LEM) and finite-element (FEM) methods.

Modules
-------
lem         Classical limit-equilibrium bearing-capacity theory (methods classic,
            general_a/b/c, Eurocode 7 Annex D, undrained chart) for rectangular / square /
            circular footings with depth, inclination, eccentricity and groundwater.
fem         3D elasto-plastic finite-element solver (8-node B-bar hexahedra,
            Mohr-Coulomb / Tresca plasticity, displacement-controlled rigid footing).
fem2d       2D plane-strain (strip) and axisymmetric (circle) solver with 4-/8-node
            quadrilaterals, sharing the material model and Newton solver of ``fem``.
mesh        Structured graded hexahedral meshes for quarter-symmetric 3D footings and
            plane-strain slices.
material    Mohr-Coulomb return mapping in principal stress space.
analytical  Closed-form reference solutions used for verification
            (elastic half-space, finite layer, exact strip, published FE/limit-analysis values).
"""

from . import analytical, lem, material, mesh, fem, fem2d  # noqa: F401

__version__ = "1.1.0"
