"""Contact-spring design study: one command, from FEA runs to the PDF report.

    python run_all.py

Steps
  1. Mesh-convergence study on the baseline design.
  2. Validation of the FEA against Euler-Bernoulli beam theory.
  3. Parameter sweep over length L and thickness h (one FEA per design).
  4. Design map with tolerance on the deflection:
        force  checked at the smallest deflection  (worst case for contact)
        stress checked at the largest deflection   (worst case for yielding)
  5. Figures, CSV tables and an automatically generated PDF report.
"""
import csv
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.tri import Triangulation

from spring.model import CUSN6, beam_theory, beam_sigma_x, solve_fea

ROOT = Path(__file__).resolve().parents[1]
RES, FIG, REP = ROOT / "results", ROOT / "figures", ROOT / "report"
for d in (RES, FIG, REP):
    d.mkdir(exist_ok=True)

# ------------------------------------------------------------ requirements
B = 1.00                      # mm, spring width (fixed by the terminal pitch)
DELTA_NOM, DELTA_TOL = 0.30, 0.05   # mm, deflection imposed by the mating pin
D_MIN, D_MAX = DELTA_NOM - DELTA_TOL, DELTA_NOM + DELTA_TOL
F_MIN = 0.5                   # N, minimum contact normal force (assumed target)
SF = 1.25                     # safety factor on yield
S_ALLOW = CUSN6.Sy / SF       # MPa
L_GRID = np.round(np.arange(3.0, 7.0 + 1e-9, 0.25), 3)     # mm
H_GRID = np.round(np.arange(0.15, 0.40 + 1e-9, 0.01), 3)   # mm
BASE = dict(L=5.0, h=0.25)    # mm, baseline design for convergence/validation

plt.rcParams.update({"font.family": "serif", "font.size": 10,
                     "axes.grid": True, "grid.alpha": 0.3})


def mesh_for(L, h, ny=6):
    """Element size dy = h/ny through the thickness, aspect ratio 2 along x."""
    return int(np.ceil(L / (2 * h / ny))), ny


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


# ------------------------------------------------------------ 1. convergence
def convergence():
    L, h = BASE["L"], BASE["h"]
    F_b, s_b = beam_theory(L, h, B, DELTA_NOM)
    rows = []
    for ny in (2, 3, 4, 6, 8, 12, 16):
        nx, _ = mesh_for(L, h, ny)
        r = solve_fea(L, h, B, DELTA_NOM, nx, ny)
        # raw stress very close to the clamp corner (a singular point)
        x0 = 0.25 * L / nx
        from spring.model import _sigma_x_at
        lam = CUSN6.E * CUSN6.nu / (1 - CUSN6.nu**2)
        mu = CUSN6.E / (2 * (1 + CUSN6.nu))
        s_corner = float(_sigma_x_at(r.basis, r.u, np.array([[x0], [h * (1 - 1e-9)]]),
                                     lam, mu)[0])
        rows.append([ny, nx, r.n_dofs, r.F, r.sigma_root, s_corner])
    write_csv(RES / "mesh_convergence.csv",
              ["ny", "nx", "dofs", "F_N", "sigma_root_extrap_MPa", "sigma_corner_raw_MPa"], rows)
    return np.array(rows, float), F_b, s_b


# ------------------------------------------------------------ 2+3. sweep
def sweep():
    rows = []
    t0 = time.perf_counter()
    for L in L_GRID:
        for h in H_GRID:
            nx, ny = mesh_for(L, h)
            r = solve_fea(L, h, B, 1.0, nx, ny)      # unit deflection
            F1, s1 = r.F, r.sigma_root               # linear model: scale by delta
            Fb1, sb1 = beam_theory(L, h, B, 1.0)
            F_lo, s_hi = F1 * D_MIN, s1 * D_MAX
            ok = (F_lo >= F_MIN) and (s_hi <= S_ALLOW)
            margin = min(F_lo / F_MIN, S_ALLOW / s_hi)
            rows.append([L, h, F1 * DELTA_NOM, s1 * DELTA_NOM, F_lo, s_hi,
                         Fb1 * DELTA_NOM, sb1 * DELTA_NOM, int(ok), margin, r.n_dofs])
    dt = time.perf_counter() - t0
    header = ["L_mm", "h_mm", "F_nom_N", "sigma_nom_MPa", "F_at_dmin_N", "sigma_at_dmax_MPa",
              "F_beam_nom_N", "sigma_beam_nom_MPa", "feasible", "min_margin", "dofs"]
    write_csv(RES / "design_sweep.csv", header, rows)
    return np.array(rows, float), header, dt


# ------------------------------------------------------------ figures
def fig_convergence(C, F_b, s_b):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), constrained_layout=True)
    ax[0].semilogx(C[:, 2], 100 * (C[:, 3] - F_b) / F_b, "o-", color="#2c7fb8",
                   label="contact force F")
    ax[0].semilogx(C[:, 2], 100 * (C[:, 4] - s_b) / s_b, "s-", color="#1a9850",
                   label=r"root stress (extrapolated from $x\in[h,3h]$)")
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].set(xlabel="degrees of freedom", ylabel="difference to beam theory [%]",
              title="(a) converged quantities")
    ax[0].legend(fontsize=8)
    ax[1].semilogx(C[:, 2], C[:, 5], "^-", color="#c0392b",
                   label="raw stress next to the clamp corner")
    ax[1].axhline(s_b, color="k", ls="--", lw=1, label="beam theory at the root")
    ax[1].set(xlabel="degrees of freedom", ylabel=r"$\sigma_x$ [MPa]",
              title="(b) singular point: keeps rising with refinement")
    ax[1].legend(fontsize=8)
    fig.savefig(FIG / "fig1_mesh_convergence.png", dpi=200)
    return fig


def fig_validation(S):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), constrained_layout=True)
    eF = 100 * (S[:, 2] - S[:, 6]) / S[:, 6]
    es = 100 * (S[:, 3] - S[:, 7]) / S[:, 7]
    slender = S[:, 0] / S[:, 1]
    ax[0].plot(S[:, 6], S[:, 2], ".", color="#2c7fb8", ms=4)
    lim = [0, S[:, 6].max() * 1.05]
    ax[0].plot(lim, lim, "k--", lw=1)
    ax[0].set(xlabel="beam theory F [N]", ylabel="FEA F [N]",
              title=f"(a) contact force, {len(S)} designs")
    ax[1].plot(slender, eF, ".", color="#2c7fb8", ms=4, label="force")
    ax[1].plot(slender, es, ".", color="#1a9850", ms=4, label="root stress")
    ax[1].axhline(0, color="k", lw=0.8)
    ax[1].set(xlabel="slenderness L/h", ylabel="FEA − beam theory [%]",
              title="(b) difference vs slenderness (shear deformation)")
    ax[1].legend(fontsize=8)
    fig.savefig(FIG / "fig2_validation.png", dpi=200)
    return fig, eF, es


def fig_design_map(S, best):
    nL, nh = len(L_GRID), len(H_GRID)
    F_lo = S[:, 4].reshape(nL, nh).T
    s_hi = S[:, 5].reshape(nL, nh).T
    margin = S[:, 9].reshape(nL, nh).T
    LL, HH = np.meshgrid(L_GRID, H_GRID)
    fig, ax = plt.subplots(figsize=(7.2, 4.6), constrained_layout=True)
    ax.contourf(LL, HH, margin, levels=[1.0, margin.max() + 1], colors=["#c7e9c0"])
    cF = ax.contour(LL, HH, F_lo, levels=[0.25, 0.5, 1.0, 2.0], colors="#2c7fb8", linewidths=1)
    ax.clabel(cF, fmt="%.2g N", fontsize=8)
    cs = ax.contour(LL, HH, s_hi, levels=[300, S_ALLOW, 700], colors="#c0392b",
                    linewidths=1, linestyles="--")
    ax.clabel(cs, fmt="%.0f MPa", fontsize=8)
    ax.plot(best[0], best[1], "k*", ms=14, clip_on=False, label=f"selected: L = {best[0]:.2f} mm, h = {best[1]:.2f} mm")
    ax.set(xlabel="spring length L [mm]", ylabel="thickness h [mm]",
           title=(f"Design map — green: feasible  (F ≥ {F_MIN:.1f} N at δ = {D_MIN:.2f} mm, "
                  f"σ ≤ {S_ALLOW:.0f} MPa at δ = {D_MAX:.2f} mm)"))
    ax.title.set_fontsize(9)
    ax.plot([], [], color="#2c7fb8", label="contact force at δ_min")
    ax.plot([], [], color="#c0392b", ls="--", label="root stress at δ_max")
    ax.legend(fontsize=8, loc="upper left")
    fig.savefig(FIG / "fig3_design_map.png", dpi=200)
    return fig


def fig_stress_field(L, h):
    nx, ny = mesh_for(L, h, 8)
    r = solve_fea(L, h, B, D_MAX, nx, ny)
    m, ib, u = r.mesh, r.basis, r.u
    # nodal displacements and sigma_x on mesh vertices
    from spring.model import _sigma_x_at
    lam = CUSN6.E * CUSN6.nu / (1 - CUSN6.nu**2)
    mu = CUSN6.E / (2 * (1 + CUSN6.nu))
    pts = m.p.copy()
    pts[0] = np.clip(pts[0], 1e-4, L - 1e-4)
    pts[1] = np.clip(pts[1], 1e-4, h - 1e-9)
    s = _sigma_x_at(ib, u, pts, lam, mu)
    U = (ib.probes(pts) @ u).reshape(2, -1)
    scale = 1.0
    tri = Triangulation(m.p[0] + scale * U[0], m.p[1] + scale * U[1], m.t.T)
    fig, ax = plt.subplots(figsize=(9, 2.8), constrained_layout=True)
    lim = np.percentile(np.abs(s), 99.5)
    tp = ax.tripcolor(tri, s, shading="gouraud", cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.plot([0, L], [0, 0], color="0.6", lw=0.8, ls=":")
    ax.plot([0, L], [h, h], color="0.6", lw=0.8, ls=":")
    fig.colorbar(tp, ax=ax, label=r"$\sigma_x$ [MPa]")
    ax.set_aspect("equal")
    ax.set(xlabel="x [mm]", ylabel="y [mm]",
           title=f"Selected design at δ_max = {D_MAX:.2f} mm (true scale; dotted: undeformed)")
    ax.grid(False)
    fig.savefig(FIG / "fig4_stress_field.png", dpi=200)
    return fig, r


# ------------------------------------------------------------ report
def text_page(pdf, title, lines):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.08, 0.94, title, fontsize=16, weight="bold")
    fig.text(0.08, 0.90, "\n".join(lines), fontsize=10, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def main():
    t0 = time.perf_counter()
    C, F_b, s_b = convergence()
    S, header, t_sweep = sweep()
    f1 = fig_convergence(C, F_b, s_b)
    f2, eF, es = fig_validation(S)

    feas = S[S[:, 8] == 1]
    best = feas[np.argmax(feas[:, 9])]
    f3 = fig_design_map(S, best)
    f4, rbest = fig_stress_field(best[0], best[1])
    total = time.perf_counter() - t0

    summary = [
        f"Material        : {CUSN6.name}",
        f"                  E = {CUSN6.E/1e3:.0f} GPa, nu = {CUSN6.nu}, Sy = {CUSN6.Sy:.0f} MPa",
        f"Width           : b = {B:.2f} mm",
        f"Deflection      : {DELTA_NOM:.2f} ± {DELTA_TOL:.2f} mm",
        f"Requirements    : F >= {F_MIN:.1f} N at delta_min, "
        f"sigma <= Sy/{SF} = {S_ALLOW:.0f} MPa at delta_max",
        "",
        "Mesh convergence (baseline L = 5.00 mm, h = 0.25 mm, delta = 0.30 mm):",
        f"  beam theory : F = {F_b:.4f} N,  sigma_root = {s_b:.1f} MPa",
    ] + [f"  {int(r[2]):6d} dofs : F = {r[3]:.4f} N,  sigma_root = {r[4]:.1f} MPa,"
         f"  raw corner = {r[5]:.0f} MPa" for r in C] + [
        "",
        f"Validation over {len(S)} designs (L/h = {S[:,0].min()/S[:,1].max():.0f}..{S[:,0].max()/S[:,1].min():.0f}):",
        f"  force  : FEA - beam = {eF.min():+.2f} .. {eF.max():+.2f} %",
        f"  stress : FEA - beam = {es.min():+.2f} .. {es.max():+.2f} %",
        "",
        f"Sweep           : {len(S)} FEA runs in {t_sweep:.1f} s",
        f"Feasible designs: {len(feas)} / {len(S)}",
        "",
        "Selected design (largest worst-case margin):",
        f"  L = {best[0]:.2f} mm, h = {best[1]:.2f} mm",
        f"  F at delta_min     = {best[4]:.2f} N   (margin {best[4]/F_MIN:.2f})",
        f"  sigma at delta_max = {best[5]:.0f} MPa (margin {S_ALLOW/best[5]:.2f})",
        f"  F at delta_nom     = {best[2]:.2f} N",
        "",
        f"Total run time  : {total:.1f} s",
    ]
    print("\n".join(summary))
    (RES / "summary.txt").write_text("\n".join(summary) + "\n")

    with PdfPages(REP / "contact_spring_report.pdf") as pdf:
        text_page(pdf, "Contact spring — automated design study", summary)
        for f in (f1, f2, f3, f4):
            pdf.savefig(f)
    plt.close("all")


if __name__ == "__main__":
    main()
