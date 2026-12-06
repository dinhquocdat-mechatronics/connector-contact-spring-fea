"""Cantilever contact spring of a connector terminal: beam theory and 2-D FEA.

Units: mm, N, MPa (= N/mm^2).

Geometry (side view, x along the beam, y through the thickness):

    clamp |=================================|  <- tip pushed down by delta
          0                                 L       thickness h, width b

The mating pin pushes the free end down by `delta`. We want the contact
normal force F (reaction at the tip) and the bending stress at the root.
"""
from dataclasses import dataclass

import numpy as np
from skfem import (Basis, BilinearForm, ElementTriP2, ElementVector, MeshTri,
                   asm, condense, solve)
from skfem.helpers import ddot, sym_grad, trace, eye

# ---------------------------------------------------------------- material
@dataclass(frozen=True)
class Material:
    name: str = "Phosphor bronze C51900 (CuSn6), H04 temper"
    E: float = 110e3      # MPa  Young's modulus
    nu: float = 0.34      # -    Poisson's ratio
    Sy: float = 586.0     # MPa  0.2 % yield strength


CUSN6 = Material()


# ---------------------------------------------------------------- beam theory
def beam_theory(L, h, b, delta, mat=CUSN6):
    """Euler-Bernoulli cantilever with a prescribed tip deflection.

    Returns (F [N], sigma_root [MPa]):
        F          = 3 E I delta / L^3,   I = b h^3 / 12
        sigma_root = 6 F L / (b h^2)      (top fibre at the clamp)
    """
    I = b * h**3 / 12.0
    F = 3.0 * mat.E * I * delta / L**3
    sigma = 6.0 * F * L / (b * h**2)
    return F, sigma


def beam_sigma_x(x, L, h, b, F):
    """Bending stress on the top fibre at position x (Euler-Bernoulli)."""
    return 6.0 * F * (L - x) / (b * h**2)


# ---------------------------------------------------------------- FEA
@dataclass
class FEAResult:
    F: float              # N, tip reaction force
    sigma_root: float     # MPa, root stress extrapolated from x in [h, 3h]
    x_top: np.ndarray     # mm, sample points on the top fibre
    sx_top: np.ndarray    # MPa, sigma_x on the top fibre
    n_dofs: int
    mesh: MeshTri
    u: np.ndarray
    basis: Basis


def solve_fea(L, h, b, delta, nx=200, ny=8, mat=CUSN6):
    """Plane-stress FEA with quadratic triangles (P2).

    Clamp: all displacements fixed at x = 0.
    Load : uniform vertical displacement -delta on the tip edge x = L
           (the edge may still rotate and slide in x).
    """
    m = MeshTri.init_tensor(np.linspace(0, L, nx + 1), np.linspace(0, h, ny + 1))
    e = ElementVector(ElementTriP2())
    ib = Basis(m, e, intorder=4)

    # plane-stress constitutive law
    lam = mat.E * mat.nu / (1 - mat.nu**2)
    mu = mat.E / (2 * (1 + mat.nu))

    @BilinearForm
    def stiffness(u, v, w):
        eps_u, eps_v = sym_grad(u), sym_grad(v)
        sig = 2 * mu * eps_u + lam * eye(trace(eps_u), 2)
        return ddot(sig, eps_v)

    K = asm(stiffness, ib) * b                      # width b out of plane

    left = ib.get_dofs(lambda x: np.isclose(x[0], 0.0))
    tip = ib.get_dofs(lambda x: np.isclose(x[0], L))
    tip_y = np.concatenate([tip.nodal["u^2"], tip.facet.get("u^2", np.array([], int))])

    u = np.zeros(K.shape[0])
    u[tip_y] = -delta
    D = np.unique(np.concatenate([left.flatten(), tip_y]))
    u = solve(*condense(K, np.zeros(K.shape[0]), x=u, D=D))

    F = float(-(K @ u)[tip_y].sum())                 # reaction, N (pushes up)

    # sigma_x on the top fibre, sampled away from the clamp singularity
    x_top = np.linspace(h, L - h, 60)
    pts = np.vstack([x_top, np.full_like(x_top, h * (1 - 1e-9))])
    sx_top = _sigma_x_at(ib, u, pts, lam, mu)

    # linear extrapolation of the top-fibre stress from x in [h, 3h] to x = 0
    sel = x_top <= 3 * h + 1e-12
    if sel.sum() < 2:
        sel = np.argsort(x_top)[:2]
    a1, a0 = np.polyfit(x_top[sel], sx_top[sel], 1)
    sigma_root = float(a0)

    return FEAResult(F, sigma_root, x_top, sx_top, K.shape[0], m, u, ib)


def _sigma_x_at(ib, u, pts, lam, mu):
    """sigma_x = (lam + 2 mu) eps_xx + lam eps_yy at arbitrary points."""
    # finite-difference the interpolated displacement (robust and simple)
    P = ib.probes(pts)
    eps = 1e-6 * max(np.ptp(pts[0]), 1.0)
    Px = ib.probes(pts + np.array([[eps], [0.0]]))
    Pxm = ib.probes(pts - np.array([[eps], [0.0]]))
    Py = ib.probes(pts - np.array([[0.0], [eps]]))
    n = pts.shape[1]
    # probes returns stacked (u1 at pts, u2 at pts)
    U = (P @ u).reshape(2, n)
    Uxp, Uxm = (Px @ u).reshape(2, n), (Pxm @ u).reshape(2, n)
    Uym = (Py @ u).reshape(2, n)
    exx = (Uxp[0] - Uxm[0]) / (2 * eps)
    eyy = (U[1] - Uym[1]) / eps
    return (lam + 2 * mu) * exx + lam * eyy
