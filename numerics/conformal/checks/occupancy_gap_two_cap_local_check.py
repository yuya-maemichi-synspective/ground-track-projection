"""Floating point: the Hessian of the minimum of the variance over the two cap points, as a function of the band
coordinates (t1, t2, theta) of identification.md, section 2, in two ways. From the blocks of
formalization/attainment-gap/check_two_cap_local.py at a point, with its closed forms in the cap coefficients and
the block of the band coordinates of formalization/attainment-gap/check.py; and from the general evaluation of the variance of the
notes: the cap points that minimize it by a descent, the Hessian in the seven coordinates by central differences,
and the Schur complement of its cap block. Also the cap points themselves, in both ways. No enclosure is computed.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_two_cap_local_check.py; needs python-flint.

    uv run --locked python conformal/checks/occupancy_gap_two_cap_local_check.py > conformal/checks/occupancy_gap_two_cap_local_check.log
"""
import pathlib, sys
import numpy as np
import flint
from flint import arb, acb, arb_mat
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq
from numerics.conformal.checks.occupancy_gap_neighbourhood_check import Y, hess
from numerics.conformal.checks.occupancy_gap_neighbourhood_branch_check import branch, BAND, CAP

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / "formalization" / "attainment-gap"))
import check_two_cap_local as local

def program(L, k1, k2, theta):
    """the Schur complement and the cap coordinates (t3, t4, lambda3, lambda4) from the blocks of the program, at
    the edges k1, k2 of its cells of t and the angle theta"""
    th = arb(theta); bn, dn = L.band((k1, k1), (k2, k2), th); z0 = L.guess(bn); z = [acb(v.real, v.imag) for v in z0]
    Hzz = arb_mat(L.hessian(bn, z)); Hzb = arb_mat(L.mixed(dn, z)); caps = []
    for k in range(2):
        turned = -z[k]; caps.append((-abs(z[k]).log() if k == 0 else abs(z[k]).log(), local.PI + (turned.imag / turned.real).atan()))
    cells = [L.edges[k + local.CELLS] for k in (k1, k2)]
    H = local.base.hessian(local.S, [cells[0], cells[1], caps[0][0], caps[1][0]], [th, -th, caps[0][1], caps[1][1]], local.PANELS)
    A = arb_mat([[H[i, j] for j in (0, 1, 4)] for i in (0, 1, 4)]) - Hzb.transpose() * Hzz.solve(Hzb)
    return np.array([[float(A[i, j].mid()) for j in range(3)] for i in range(3)]), np.array([float(caps[0][0].mid()), float(caps[1][0].mid()), float(caps[0][1].mid()), float(caps[1][1].mid())])

if __name__ == "__main__":
    flint.ctx.prec = 88; worst = [0.0, 0.0]
    for s in (0.7775, 0.7786, 0.779):
        local.S = arb(s); local.BETA = local.S.atanh(); L = local.Local(); rho, c, v_pair_min = eq.minimum(s); ye = Y(-np.log(rho), np.arccos(c))
        for k1, k2, theta in ((0, 0, float(ye[4])), (10, -5, 1.14), (30, -30, 1.05), (40, 40, 1.17), (40, -40, 1.04)):
            A, caps = program(L, k1, k2, theta)
            y = ye.copy(); y[0], y[1], y[4] = k1 / 500, k2 / 500, theta; y = branch(s, y); H = hess(s, y)
            S = H[np.ix_(BAND, BAND)] - H[np.ix_(BAND, CAP)] @ np.linalg.solve(H[np.ix_(CAP, CAP)], H[np.ix_(CAP, BAND)])
            worst = [max(worst[0], np.abs(A - S).max()), max(worst[1], np.abs(caps - y[CAP]).max())]
            print(f"s = {s}, t1 = {k1 / 500}, t2 = {k2 / 500}, theta = {theta:.4f}: eigenvalues of the Schur complement {np.round(np.linalg.eigvalsh(A), 4)} from the program, {np.round(np.linalg.eigvalsh(S), 4)} by differences; cap coordinates differ by {np.abs(caps - y[CAP]).max():.1e}", flush=True)
    print(f"largest difference of an entry of the Schur complement {worst[0]:.1e}; of a cap coordinate {worst[1]:.1e}")
