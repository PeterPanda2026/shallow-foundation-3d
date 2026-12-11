"""D6: where does the plastic deformation concentrate, and how wide are the slip bands
relative to the element size?  Smooth strip, Tresca, uniform hex8 meshes, s = 0.08 B."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shallow_foundation.fem import FootingFEM
from shallow_foundation.material import MohrCoulomb, principal_values
from shallow_foundation.mesh import HexMesh, structured_hex

mat = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)
fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
for ax, h in zip(axes[:2], (0.1, 0.05)):
    xc = np.linspace(0, 3.0, int(round(3 / h)) + 1)
    zc = np.linspace(-2.0, 0, int(round(2 / h)) + 1)
    nodes, elems = structured_hex(xc, np.array([0, 0.05]), zc)
    m = HexMesh(nodes, elems, xc, np.array([0, 0.05]), zc, (0.5, 0.05), plane_strain=True)
    fem = FootingFEM(m, mat, rough=False)
    r = fem.rigid_footing(0.08, nsteps=16, growth=1.15)
    eps = fem.el.strain(r.u).mean(axis=1)  # element averages
    pv = principal_values(eps * np.array([1, 1, 1, .5, .5, .5]))  # tensor shear components
    gam = pv[:, 0] - pv[:, 2]  # max shear strain
    cen = fem.el.xg.mean(axis=1)
    X = cen[:, 0].reshape(len(zc) - 1, len(xc) - 1)
    Z = cen[:, 2].reshape(len(zc) - 1, len(xc) - 1)
    G = gam.reshape(len(zc) - 1, len(xc) - 1)
    pc = ax.pcolormesh(xc, zc, G, shading="flat", cmap="magma_r", vmax=np.percentile(gam, 99.5))
    ax.plot([0, 0.5], [0, 0], "c", lw=4)
    # classical strip mechanism (smooth strip): active wedge, fan centred at the edge, passive wedge
    b = 0.5
    r0 = b * np.sqrt(2)
    th = np.radians(np.linspace(225, 315, 40))
    kw = dict(color="c", ls="--", lw=1.0)
    ax.plot([0, b], [-b, 0], **kw)
    ax.plot(b + r0 * np.cos(th), r0 * np.sin(th), **kw)
    ax.plot([b, 2 * b, 3 * b], [0, -b, 0], **kw)
    ax.set(xlim=(0, 2.2), ylim=(-1.2, 0.02), aspect="equal", xlabel="x / B", ylabel="z / B",
           title=f"max shear strain, h = B/{round(1/h)}  (Nc = {r.q_ult:.3f})")
    fig.colorbar(pc, ax=ax, shrink=0.8)
    # band width: profile along the vertical line x = b + 0.5B (crosses the fan boundary)
    col = np.argmin(np.abs(X[0] - 1.0))
    prof = G[:, col]
    zz = Z[:, col]
    k = np.argmax(prof)
    half = prof[k] / 2
    above = np.flatnonzero(prof >= half)
    width = (zz[above].max() - zz[above].min()) + h
    print(f"h = B/{round(1/h)}: Nc = {r.q_ult:.4f}; band FWHM at x = 1.0B: {width:.3f}B = {width/h:.1f} elements; "
          f"peak shear strain {prof[k]:.3f} at z = {zz[k]:.2f}B", flush=True)
    axes[2].plot(prof / prof.max(), zz, label=f"h = B/{round(1/h)}")
axes[2].set(xlabel="normalised max shear strain", ylabel="z / B", ylim=(-1.2, 0),
            title="profile through slip band at x = 1.0B")
axes[2].legend()
fig.tight_layout()
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "shear_bands.png"), dpi=120)
