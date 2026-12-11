"""Mohr-Coulomb / Tresca elasto-plasticity: vectorised return mapping in principal space.

Sign convention: tension positive. Principal stresses are ordered s1 >= s2 >= s3.

Yield function     f = k s1 - s3 - sigma_c,   k = (1 + sin phi)/(1 - sin phi),
                                               sigma_c = 2 c sqrt(k)
Plastic potential  g = m s1 - s3,             m = (1 + sin psi)/(1 - sin psi)

phi = 0 gives the Tresca criterion (s1 - s3 = 2 c_u).

Because f and g are linear in principal stress space, the return to the main plane,
to either edge (triaxial compression s1 = s2, triaxial extension s2 = s3) and to the
apex is exact and closed form (principal-space return algorithms).
"""

from __future__ import annotations

import numpy as np

# Voigt order: xx, yy, zz, xy, yz, zx (engineering shear strains)
_VOIGT_IJ = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))


def elastic_matrix(E: float, nu: float) -> np.ndarray:
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    G = E / (2 * (1 + nu))
    D = np.zeros((6, 6))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] += 2 * G
    D[3, 3] = D[4, 4] = D[5, 5] = G
    return D


def voigt_to_tensor(s: np.ndarray) -> np.ndarray:
    T = np.empty(s.shape[:-1] + (3, 3))
    T[..., 0, 0], T[..., 1, 1], T[..., 2, 2] = s[..., 0], s[..., 1], s[..., 2]
    T[..., 0, 1] = T[..., 1, 0] = s[..., 3]
    T[..., 1, 2] = T[..., 2, 1] = s[..., 4]
    T[..., 2, 0] = T[..., 0, 2] = s[..., 5]
    return T


def tensor_to_voigt(T: np.ndarray) -> np.ndarray:
    return np.stack([T[..., 0, 0], T[..., 1, 1], T[..., 2, 2],
                     T[..., 0, 1], T[..., 1, 2], T[..., 2, 0]], axis=-1)


def principal_values(s: np.ndarray) -> np.ndarray:
    """Closed-form principal stresses (N, 3), sorted s1 >= s2 >= s3 (Lode-angle form)."""
    p = (s[:, 0] + s[:, 1] + s[:, 2]) / 3.0
    dx, dy, dz = s[:, 0] - p, s[:, 1] - p, s[:, 2] - p
    sxy, syz, szx = s[:, 3], s[:, 4], s[:, 5]
    J2 = 0.5 * (dx * dx + dy * dy + dz * dz) + sxy * sxy + syz * syz + szx * szx
    J3 = dx * dy * dz + 2 * sxy * syz * szx - dx * syz * syz - dy * szx * szx - dz * sxy * sxy
    r = np.sqrt(np.maximum(J2, 0.0) / 3.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        c3 = np.where(J2 > 1e-30, J3 / (2.0 * r ** 3), 0.0)
    th = np.arccos(np.clip(c3, -1.0, 1.0)) / 3.0
    out = np.empty((len(s), 3))
    out[:, 0] = p + 2 * r * np.cos(th)
    out[:, 1] = p + 2 * r * np.cos(th - 2 * np.pi / 3)
    out[:, 2] = p + 2 * r * np.cos(th + 2 * np.pi / 3)
    return out


class MohrCoulomb:
    """Linear elastic - perfectly plastic Mohr-Coulomb material."""

    def __init__(self, E: float, nu: float, c: float, phi: float, psi: float | None = None):
        self.E, self.nu, self.c, self.phi = E, nu, c, phi
        self.psi = phi if psi is None else psi  # associated flow by default
        self.D = elastic_matrix(E, nu)
        sp, sq = np.sin(np.radians(self.phi)), np.sin(np.radians(self.psi))
        self.k = (1 + sp) / (1 - sp)
        self.m = (1 + sq) / (1 - sq)
        self.sigc = 2.0 * c * np.sqrt(self.k)
        lam = E * nu / ((1 + nu) * (1 - 2 * nu))
        G = E / (2 * (1 + nu))
        self.Dp = np.full((3, 3), lam) + 2 * G * np.eye(3)  # principal-space stiffness

    def yield_value(self, s_principal: np.ndarray) -> np.ndarray:
        return self.k * s_principal[..., 0] - s_principal[..., 2] - self.sigc

    def _principal_tangents(self):
        """Constant consistent tangents (3x3, principal space) for the four return types."""
        k, m, Dp = self.k, self.m, self.Dp
        a1, b1 = np.array([k, 0, -1.0]), np.array([m, 0, -1.0])
        a2, b2 = np.array([0, k, -1.0]), np.array([0, m, -1.0])
        a3, b3 = np.array([k, -1.0, 0]), np.array([m, -1.0, 0])

        def proj(A, Bm):
            DB = Dp @ Bm
            return Dp - DB @ np.linalg.solve(A.T @ DB, A.T @ Dp)

        return np.stack([
            proj(a1[:, None], b1[:, None]),
            proj(np.column_stack([a1, a2]), np.column_stack([b1, b2])),
            proj(np.column_stack([a1, a3]), np.column_stack([b1, b3])),
            np.zeros((3, 3)),
        ])

    def return_map(self, sig_trial: np.ndarray, tangent: bool = False):
        """Return-map trial stresses (N, 6).

        Returns (stress (N, 6), plastic mask (N,)) and, if ``tangent``, also the
        consistent tangent of the plastic points (n_plastic, 6, 6) in Cartesian Voigt form
        (engineering shear strains).
        """
        sig = sig_trial.copy()
        k, m, sc, Dp = self.k, self.m, self.sigc, self.Dp
        s_all = principal_values(sig_trial)
        f_all = k * s_all[:, 0] - s_all[:, 2] - sc
        scale = max(sc, 1e-12 * self.E, 1e-12)
        pl = f_all > 1e-10 * scale
        if not np.any(pl):
            return (sig, pl, np.zeros((0, 6, 6))) if tangent else (sig, pl)
        # eigenvectors only where needed
        w, V = np.linalg.eigh(voigt_to_tensor(sig_trial[pl]))  # ascending
        sp = w[:, ::-1].copy()  # s1 >= s2 >= s3
        V = V[:, :, ::-1]
        fp = k * sp[:, 0] - sp[:, 2] - sc
        a1, b1 = np.array([k, 0, -1.0]), np.array([m, 0, -1.0])
        a2, b2 = np.array([0, k, -1.0]), np.array([0, m, -1.0])  # s1 = s2 edge
        a3, b3 = np.array([k, -1.0, 0]), np.array([m, -1.0, 0])  # s2 = s3 edge
        Db1, Db2, Db3 = Dp @ b1, Dp @ b2, Dp @ b3
        rtype = np.zeros(len(sp), int)  # 0 plane, 1 edge s1=s2, 2 edge s2=s3, 3 apex

        # 1) return to the main plane
        snew = sp - (fp / (a1 @ Db1))[:, None] * Db1
        ok = (snew[:, 0] >= snew[:, 1]) & (snew[:, 1] >= snew[:, 2])
        out = snew.copy()

        # 2) return to an edge
        bad = ~ok
        if np.any(bad):
            sb = sp[bad]
            f1 = k * sb[:, 0] - sb[:, 2] - sc
            use12 = snew[bad, 1] > snew[bad, 0]
            res = np.empty_like(sb)
            rt = np.where(use12, 1, 2)
            valid = np.zeros(len(sb), bool)
            for flag, (a2_, Db2_, idx_chk) in ((True, (a2, Db2, (1, 2))), (False, (a3, Db3, (0, 1)))):
                sel = use12 == flag
                if not np.any(sel):
                    continue
                ss = sb[sel]
                f2 = a2_ @ ss.T - sc
                M = np.array([[a1 @ Db1, a1 @ Db2_], [a2_ @ Db1, a2_ @ Db2_]])
                dl = np.linalg.solve(M, np.vstack([f1[sel], f2]))
                se = ss - np.outer(dl[0], Db1) - np.outer(dl[1], Db2_)
                res[sel] = se
                valid[sel] = (se[:, idx_chk[0]] >= se[:, idx_chk[1]] - 1e-9 * scale) & (dl.min(0) >= -1e-12)
            # 3) apex return (only exists for phi > 0)
            if np.any(~valid) and self.k > 1.0 + 1e-12:
                res[~valid] = sc / (k - 1.0)
                rt[~valid] = 3
            # for Tresca an invalid edge return cannot occur; the edge result is kept
            out[bad] = res
            rtype[bad] = rt

        # rebuild Cartesian stresses with the trial principal directions
        Tn = np.matmul(V * out[:, None, :], np.swapaxes(V, 1, 2))
        sig[pl] = tensor_to_voigt(Tn)
        if not tangent:
            return sig, pl
        return sig, pl, self._cartesian_tangent(V, sp, out, rtype)

    def _cartesian_tangent(self, V, s_tr, s_new, rtype):
        """Consistent tangent: principal-space block + spin (shear) terms, rotated to x,y,z."""
        if not hasattr(self, "_Cp"):
            self._Cp = self._principal_tangents()
        n = len(V)
        G = self.E / (2 * (1 + self.nu))
        Dpr = np.zeros((n, 6, 6))
        Dpr[:, :3, :3] = self._Cp[rtype]
        for c, (i, j) in zip((3, 4, 5), ((0, 1), (1, 2), (2, 0))):
            dtr = s_tr[:, i] - s_tr[:, j]
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(np.abs(dtr) > 1e-12 * (np.abs(s_tr).max(1) + 1e-30),
                                 (s_new[:, i] - s_new[:, j]) / dtr, 1.0)
            Dpr[:, c, c] = G * ratio
        # T_eps: engineering-strain Voigt transformation Cartesian -> principal frame
        Te = np.empty((n, 6, 6))
        for J, (i, j) in enumerate(_VOIGT_IJ):
            E = np.zeros((3, 3))
            if i == j:
                E[i, i] = 1.0
            else:
                E[i, j] = E[j, i] = 0.5
            Ep = np.matmul(np.swapaxes(V, 1, 2) @ E, V)  # V^T E V
            Te[:, 0, J], Te[:, 1, J], Te[:, 2, J] = Ep[:, 0, 0], Ep[:, 1, 1], Ep[:, 2, 2]
            Te[:, 3, J], Te[:, 4, J], Te[:, 5, J] = 2 * Ep[:, 0, 1], 2 * Ep[:, 1, 2], 2 * Ep[:, 2, 0]
        return np.matmul(np.swapaxes(Te, 1, 2), np.matmul(Dpr, Te))
