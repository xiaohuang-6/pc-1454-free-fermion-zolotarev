#!/usr/bin/env python3
"""Independent verifier for the PC-1454 free-fermion Zolotarev area-law bounds.

Checks:
  1. Exact rational (fractions.Fraction) proof tests of the Schur-nullity
     off-diagonal rank lemma, including singular diagonal blocks and asymmetric
     off-diagonal ranks.
  2. Certified flint.arb (50-digit) constants, integral identity, Beckermann-
     Townsend Eq. (9) and Theorem 3 product formulas, and direct evaluation of
     Zolotarev's extremal rational approximation r_k(z) (Eq. 12 of arXiv:1609.09494).
  3. Exact rational (fractions.Fraction) verification of the 4-site k=1
     sharpness family achieving sigma_1 = sigma_2 = (1-delta)/(2(1+delta)).
  4. Singular-value and entropy bounds across diverse 1D finite-range models:
     dimerized XX, uniform XX (+ exact Dirichlet kernel and Frobenius lower bound),
     folded periodic dimerized XX (even and odd p), rainbow, disordered non-chiral,
     complex Hermitian multi-orbital/higher-range, canonical fixed-N shifted,
     inhomogeneous TFIM/Kitaev Majorana-BdG (with exact many-body check), and
     finite-L extremal symmetric chiral chains.
  5. Exact flint.arb checks of elementary helper inequalities:
     h_2(nu) >= (4 ln 2) nu (1 - nu) and eta(x) for the dimerized XX lower bound.

Exits 0 and prints a final JSON summary line on success.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction

import flint
from flint import arb, ctx
import numpy as np
import scipy.linalg as la


# ---------------------------------------------------------------------------
# 1. Exact rational linear algebra helpers
# ---------------------------------------------------------------------------

def frac_rref_rank(mat: list[list[Fraction]]) -> int:
    """Exact rank of a matrix over Q via Gaussian elimination."""
    if not mat or not mat[0]:
        return 0
    rows = len(mat)
    cols = len(mat[0])
    A = [row[:] for row in mat]
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [v / pv for v in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def frac_inv(mat: list[list[Fraction]]) -> list[list[Fraction]]:
    """Exact inverse of a square matrix over Q."""
    n = len(mat)
    aug = [
        mat[i][:] + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if aug[i][c] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("Matrix is singular")
        aug[c], aug[piv] = aug[piv], aug[c]
        pv = aug[c][c]
        aug[c] = [v / pv for v in aug[c]]
        for i in range(n):
            if i != c and aug[i][c] != 0:
                fac = aug[i][c]
                aug[i] = [aug[i][j] - fac * aug[c][j] for j in range(2 * n)]
    return [row[n:] for row in aug]


def frac_matmul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    rows = len(A)
    mid = len(B)
    cols = len(B[0])
    out = [[Fraction(0) for _ in range(cols)] for _ in range(rows)]
    for i in range(rows):
        for k in range(mid):
            aik = A[i][k]
            if aik == 0:
                continue
            for j in range(cols):
                out[i][j] += aik * B[k][j]
    return out


def frac_sub(M: list[list[Fraction]], rows: list[int], cols: list[int]) -> list[list[Fraction]]:
    return [[M[i][j] for j in cols] for i in rows]


def check_nullity_rank_lemma() -> dict:
    # Includes singular M_AA, singular M_BB, and asymmetric cross-ranks.
    def F(m):
        return [[Fraction(x) for x in r] for r in m]

    cases = [
        # Singular M_AA (nullity 1), asymmetric ranks (rank M_AB = 1, rank M_BA = 2)
        (
            F([
                [1, 0, 0, 0],
                [0, 0, 1, 0],
                [1, 0, 0, 1],
                [0, 1, 1, 0],
            ]),
            [0, 1],
            [2, 3],
        ),
        # Tridiagonal with singular leading block M_AA = [[0, 1], [1, 0]]? Make M_AA = [[1,0,0],[0,0,0],[0,0,1]]
        (
            F([
                [1, 0, 0, 0, 0],
                [0, 0, 0, 1, 0],
                [0, 0, 1, 0, 1],
                [0, 1, 0, 0, 1],
                [1, 0, 1, 1, 0],
            ]),
            [0, 1, 2],
            [3, 4],
        ),
        # Pure off-diagonal 4x4 (M_AA = 0, M_BB = 0)
        (
            F([
                [0, 0, 1, 2],
                [0, 0, 3, 5],
                [7, 1, 0, 0],
                [2, 4, 0, 0],
            ]),
            [0, 1],
            [2, 3],
        ),
        # Symmetric tridiagonal invertible 6x6
        (
            F([
                [0, 1, 0, 0, 0, 0],
                [1, 0, 2, 0, 0, 0],
                [0, 2, 0, 3, 0, 0],
                [0, 0, 3, 0, 5, 0],
                [0, 0, 0, 5, 0, 7],
                [0, 0, 0, 0, 7, 0],
            ]),
            [0, 1, 2],
            [3, 4, 5],
        ),
        # Block-singular 4x4 with rank(M_AB)=1 and rank(M_AA)=1
        (
            F([
                [0, 0, 1, 0],
                [0, 2, 0, 0],
                [0, 1, 0, 1],
                [1, 0, 1, 0],
            ]),
            [0, 1],
            [2, 3],
        ),
    ]
    checked = 0
    for M, A, B in cases:
        Minv = frac_inv(M)
        r_Mab = frac_rref_rank(frac_sub(M, A, B))
        r_Gab = frac_rref_rank(frac_sub(Minv, A, B))
        r_Mba = frac_rref_rank(frac_sub(M, B, A))
        r_Gba = frac_rref_rank(frac_sub(Minv, B, A))
        assert r_Gab == r_Mab, f"Expected equality r_Gab={r_Gab}, r_Mab={r_Mab}"
        assert r_Gba == r_Mba, f"Expected equality r_Gba={r_Gba}, r_Mba={r_Mba}"
        checked += 1
    return {"cases_checked": checked, "exact_equality_all": True}


# ---------------------------------------------------------------------------
# 2. Certified flint.arb elliptic & Zolotarev routines
# ---------------------------------------------------------------------------

def ellipk_agm(k: arb) -> arb:
    """Complete elliptic integral K(k) = pi / (2 AGM(1, sqrt(1 - k^2))), k in [0, 1)."""
    a = arb(1)
    b = (arb(1) - k * k).sqrt()
    for _ in range(120):
        a2 = (a + b) / 2
        b2 = (a * b).sqrt()
        if (a2 - b2).abs_upper() < arb(10) ** (-ctx.dps + 8):
            a = a2.union(b2)
            break
        a, b = a2, b2
    return arb.pi() / (2 * a)


def mu_gr(lam: arb) -> arb:
    """Groetzsch ring function mu(lam) = (pi/2) K(sqrt(1-lam^2)) / K(lam)."""
    kp = (arb(1) - lam * lam).sqrt()
    return (arb.pi() / 2) * ellipk_agm(kp) / ellipk_agm(lam)


def jacobi_sn_agm(u: arb, k: arb) -> arb:
    """Jacobi elliptic function sn(u; k) via descending Landen (AGM) transformation."""
    # Store AGM sequence a_0..a_m, c_0..c_m
    a = [arb(1)]
    b = [(arb(1) - k * k).sqrt()]
    c = [k]
    tol = arb(10) ** (-ctx.dps + 8)
    for _ in range(80):
        a_next = (a[-1] + b[-1]) / 2
        b_next = (a[-1] * b[-1]).sqrt()
        c_next = (a[-1] - b[-1]) / 2
        a.append(a_next)
        b.append(b_next)
        c.append(c_next)
        if c_next.abs_upper() < tol:
            break
    m = len(a) - 1
    phi = (arb(2) ** m) * a[m] * u
    for n in range(m, 0, -1):
        phi = (phi + (c[n] / a[n] * phi.sin()).asin()) / 2
    return phi.sin()


def Z_k_arb(k: int, lam: arb) -> tuple[arb, arb]:
    """Z_k([-1, -lam], [lam, 1]) via Beckermann-Townsend Theorem 3."""
    mu = mu_gr(lam)
    rho = (arb.pi() ** 2 / (2 * mu)).exp()
    prod = arb(1)
    tol = arb(10) ** (-ctx.dps + 8)
    # Truncation bound: for tau >= T, each factor is in (1 - 4*r^(4k-8Tk)/(1+...), 1)
    for tau in range(1, 300):
        e_num = -8 * tau * k
        e_den = 4 * k - 8 * tau * k
        num = (1 + rho ** e_num) ** 4
        den = (1 + rho ** e_den) ** 4
        fac = num / den
        prod *= fac
        if (1 - fac).abs_upper() < tol:
            # Rigorous tail enclosure: prod_{tau>=T+1} fac in [1 - tail, 1]
            # since ln(fac) >= -4 * rho^{e_den} (as ln(1+x) <= x)
            r_step = rho ** (-8 * k)
            tail = 4 * (rho ** (4 * k - 8 * (tau + 1) * k)) / (1 - r_step)
            prod *= (arb(1) - tail).union(arb(1))
            break
    return 4 * rho ** (-2 * k) * prod, rho


def zolotarev_rk_eval(k: int, lam: arb, z: arb) -> arb:
    """Unscaled Zolotarev rational function r_k(z)/M from Eq. (12) of arXiv:1609.09494."""
    kp = (arb(1) - lam * lam).sqrt()
    Kk = ellipk_agm(kp)
    cs_even = []
    cs_odd = []
    for j in range(1, k):
        sn = jacobi_sn_agm(arb(j) * Kk / k, kp)
        c = lam * lam * (sn * sn) / (1 - sn * sn)
        assert c > 0
        if j % 2 == 0:
            cs_even.append(c)
        else:
            cs_odd.append(c)
    y = z * z
    num = z
    for c in cs_even:
        num *= (y + c)
    den = arb(1)
    for c in cs_odd:
        den *= (y + c)
    return num / den


def check_arb_certificates() -> dict:
    ctx.dps = 55
    pi = arb.pi()
    ln2 = arb(2).log()

    # Exact constants
    C_zol = arb(1) / 6 + 2 * ln2 * ln2 / (pi * pi)
    c_low = 2 * ln2 / (pi * pi)
    ratio_16 = 6 * C_zol
    ratio_elem = C_zol / c_low

    # Certify integral int_0^inf h_2(1/(1+e^{2y})) dy = pi^2/12
    def g_integrand(y, _):
        # g(y) = ln(1 + e^{-2y}) + 2y / (1 + e^{2y})
        em = (-2 * y).exp()
        return (1 + em).log() + 2 * y * em / (1 + em)

    I_num = flint.acb.integral(g_integrand, 0, 40)
    assert I_num.imag.contains(0)
    # Tail for y >= 40: ln(1+e^{-2y}) <= e^{-2y}, 2y e^{-2y} <= (2y)e^{-2y}
    # int_40^inf (1 + 2y) e^{-2y} dy = (1/2 + 40 + 1/2) e^{-80} = 41 e^{-80}
    tail = 41 * arb(-80).exp()
    I_total = I_num.real + arb(0).union(tail)
    I_exact = pi * pi / 12
    assert I_total.overlaps(I_exact)
    I_err = float((I_total - I_exact).abs_upper())

    # Verify Beckermann-Townsend Eq. (9), Theorem 3, Z_k < 4 rho^{-2k}, mu(lam) < ln(4/lam),
    # and k=1 exact formula 2 sqrt(Z_1)/(1+Z_1) = (1-lam)/(1+lam)
    max_eq9_err = 0.0
    max_k1_err = 0.0
    lam_list = [arb("0.5"), arb("0.1"), arb("0.01"), arb("0.001"), arb("0.00001")]
    for lam in lam_list:
        mu = mu_gr(lam)
        assert mu < (4 / lam).log()
        q = (-2 * mu).exp()
        lp = 4 * q.sqrt()
        for tau in range(1, 200):
            fac = ((1 + q ** (2 * tau)) ** 4) / ((1 + q ** (2 * tau - 1)) ** 4)
            assert not (fac > 1)
            lp *= fac
            if (1 - fac).abs_upper() < arb(10) ** (-48):
                break
        max_eq9_err = max(max_eq9_err, float((lp - lam).abs_upper()))
        Z1, rho1 = Z_k_arb(1, lam)
        err1 = 2 * Z1.sqrt() / (1 + Z1)
        exact1 = (1 - lam) / (1 + lam)
        max_k1_err = max(max_k1_err, float((err1 - exact1).abs_upper()))
        for k in [1, 2, 3, 5, 8]:
            Zk, rho = Z_k_arb(k, lam)
            assert not (Zk > 4 * rho ** (-2 * k))
            if k <= 5 and lam >= arb("0.001"):
                assert Zk < 4 * rho ** (-2 * k)

    # Verify Zolotarev extremal rational function Eq. (12) against 2 sqrt(Z_k)/(1+Z_k)
    # Check equioscillation extrema: for odd/even k, u_j = j K(kp)/k gives z_j = lam / dn(u_j) ...
    # Simpler: sample finely on [lam, 1] with log-spacing and include endpoints lam, 1!
    zolo_checks = []
    for lam_s in ["0.1", "0.01"]:
        lam = arb(lam_s)
        kp = (arb(1) - lam * lam).sqrt()
        Kk = ellipk_agm(kp)
        for k in [1, 2, 3, 4, 5, 6]:
            # Poles are purely imaginary +/- i sqrt(c_{2j-1}), strictly distinct and positive c_j
            cs = []
            for j in range(1, k):
                sn = jacobi_sn_agm(arb(j) * Kk / k, kp)
                c = lam * lam * (sn * sn) / (1 - sn * sn)
                assert c > 0
                if cs:
                    assert c > cs[-1]
                cs.append(c)
            # Sample [lam, 1] densely (in log space) to check range of |f_raw(z)|
            vals = []
            Ngrid = 160
            for idx in range(Ngrid + 1):
                z = lam * ((1 / lam) ** (arb(idx) / Ngrid))
                if idx == 0:
                    z = lam
                elif idx == Ngrid:
                    z = arb(1)
                vals.append(float(zolotarev_rk_eval(k, lam, z).mid()))
            vmin, vmax = min(vals), max(vals)
            assert vmin > 0
            err_grid = (vmax - vmin) / (vmax + vmin)
            Zk, rho = Z_k_arb(k, lam)
            err_exact = float((2 * Zk.sqrt() / (1 + Zk)).mid())
            ub_simple = float((2 * (2 * rho ** (-k)) / (1 + 4 * rho ** (-2 * k))).mid())
            # err_grid is a lower bound on sup, so must be <= err_exact (up to tiny sampling) and very close
            assert err_grid <= err_exact * (1 + 1e-12)
            assert abs(err_grid - err_exact) < 5e-4 * max(err_exact, 1e-4)
            assert err_exact <= ub_simple
            zolo_checks.append((lam_s, k, err_exact, err_grid, ub_simple))

    # Certify elementary bound: h_2(nu) >= (4 ln 2) nu (1 - nu) on [0, 1]
    # Note symmetry about 1/2, equals 0 at 0, 1/2, 1.
    # Let phi(nu) = h_2(nu) - (4 ln 2) nu (1 - nu).
    # phi''(nu) = -1/(nu(1-nu)) + 8 ln 2, strictly increasing on (0, 1/2],
    # changes sign exactly once at nu_* where nu_*(1-nu_*) = 1/(8 ln 2).
    # Hence phi'(nu) goes + -> - -> +? Wait: phi'(0+) = +inf, phi'(1/2) = 0!
    # Since phi'' changes sign once from - to + on (0, 1/2], phi' starts at +inf, decreases to a unique
    # minimum, then increases to phi'(1/2) = 0!
    # Thus phi' > 0 on (0, nu_1) and phi' < 0 on (nu_1, 1/2), so phi increases from phi(0)=0 to a peak,
    # then decreases to phi(1/2)=0, hence phi(nu) >= 0 on ALL of [0, 1/2] (and by symmetry [0, 1])!
    # Only numerical condition needed: phi''(1/2) = -4 + 8 ln 2 > 0!
    assert -4 + 8 * ln2 > 0

    # Certify eta(x) bound values for the dimerized XX Fourier lower bound
    c_val = 2 / pi

    def eta_arb(x: arb) -> arb:
        return (x * x / 2) * (1 + (1 + (1 / x).log()) / (c_val * c_val)) + (
            x / (c_val * c_val)
        ) * (1 + (4 * c_val / x + 1).log() / c_val)

    eta_1_50 = eta_arb(arb(1) / 50)
    eta_1_200 = eta_arb(arb(1) / 200)
    assert eta_1_50 < arb(1) / 2
    assert eta_1_200 < arb(1) / 5

    # Certify cos(1) > 1/2 (used in I_2 integral split)
    assert arb(1).cos() > arb(1) / 2

    return {
        "C_Zol": C_zol.str(20),
        "c_low": c_low.str(20),
        "ratio_C_Zol_to_1_6": ratio_16.str(15),
        "ratio_C_Zol_to_c_low": ratio_elem.str(15),
        "integral_check_err": I_err,
        "max_eq9_err": max_eq9_err,
        "max_k1_err": max_k1_err,
        "zolo_pairs_checked": len(zolo_checks),
        "eta_1_50": eta_1_50.str(10),
        "eta_1_200": eta_1_200.str(10),
        "h2_second_deriv_half": (-4 + 8 * ln2).str(12),
    }


# ---------------------------------------------------------------------------
# 3. Exact rational verification of the 4-site k=1 sharpness family
# ---------------------------------------------------------------------------

def check_k1_sharpness_exact() -> dict:
    # For integer s >= 2, delta = 1/s^2, t = s/(s^2 - 1):
    # h = [[0, t, 0, 0], [t, 0, 1, 0], [0, 1, 0, t], [0, 0, t, 0]].
    # Exact eigenvalues: +/- s^2/(s^2 - 1) and +/- 1/(s^2 - 1).
    # Exact orthogonal eigenvectors for negative eigenvalues:
    #   v1 = (-s, s^2, -s^2, s) / sqrt(2 s^2 (s^2 + 1))   [eig -s^2/(s^2-1)]
    #   v2 = (s^2, -s, -s, s^2) / sqrt(2 s^2 (s^2 + 1))   [eig -1/(s^2-1)]
    # Wait: check signs directly!
    verified = []
    for s in [2, 3, 5, 10, 100]:
        delta = Fraction(1, s * s)
        t = Fraction(s, s * s - 1)
        h = [
            [Fraction(0), t, Fraction(0), Fraction(0)],
            [t, Fraction(0), Fraction(1), Fraction(0)],
            [Fraction(0), Fraction(1), Fraction(0), t],
            [Fraction(0), Fraction(0), t, Fraction(0)],
        ]
        # Candidate negative eigenvectors (unnormalized, norm^2 = N2 = 2 s^2 (s^2 + 1))
        # Check parity-odd: (-1, s, -s, 1) -> h*v = (st, -1-s^2, 1+s^2, -st)
        #   -s^2/(s^2-1) * (-1, s, -s, 1) -> wait: st = s^2/(s^2-1), -(1+s^2) wait no!
        # Let v = (a, b, -b, -a): row1 = tb, row2 = ta - b.
        # Need tb = lam*a and ta - b = lam*b => a = t*b/lam => t^2/lam - 1 = lam => lam^2 + lam - t^2 = 0!
        # With t = s/(s^2-1): lam = (-1 +/- sqrt(1 + 4 t^2))/2 = (-1 +/- (s^2+1)/(s^2-1))/2
        #   => lam_1 = -s^2/(s^2-1), lam_2 = +1/(s^2-1)!
        # For lam_1 = -s^2/(s^2-1): a/b = t/lam_1 = -1/s => v1 = (1, -s, s, -1)!
        # Symmetric v = (a, b, b, a): row1 = tb, row2 = ta + b => lam^2 - lam - t^2 = 0
        #   => lam = (1 +/- (s^2+1)/(s^2-1))/2 => lam_3 = -1/(s^2-1), lam_4 = +s^2/(s^2-1)!
        # For lam_3 = -1/(s^2-1): a/b = t/lam_3 = -s => v2 = (-s, 1, 1, -s)!
        v1 = [Fraction(1), Fraction(-s), Fraction(s), Fraction(-1)]
        v2 = [Fraction(-s), Fraction(1), Fraction(1), Fraction(-s)]
        lam1 = Fraction(-s * s, s * s - 1)
        lam2 = Fraction(-1, s * s - 1)
        # Verify h v_j = lam_j v_j
        for v, lam in [(v1, lam1), (v2, lam2)]:
            hv = [sum(h[i][j] * v[j] for j in range(4)) for i in range(4)]
            assert hv == [lam * x for x in v]
        # Verify orthogonality and equal norm^2
        assert sum(v1[i] * v2[i] for i in range(4)) == 0
        N2 = sum(x * x for x in v1)
        assert N2 == sum(x * x for x in v2) == 2 * (s * s + 1)
        # Verify trace of h^2 = 2*(lam1^2 + lam2^2) so remaining eigenvalues are -lam1, -lam2
        tr_h2 = sum(h[i][j] ** 2 for i in range(4) for j in range(4))
        assert tr_h2 == 2 * (lam1 * lam1 + lam2 * lam2)
        # Exact negative spectral projector P_- = (v1 v1^T + v2 v2^T) / N2
        P = [[(v1[i] * v1[j] + v2[i] * v2[j]) / N2 for j in range(4)] for i in range(4)]
        assert frac_matmul(P, P) == P
        # Off-diagonal block P_AB (A={0,1}, B={2,3})
        P_AB = frac_sub(P, [0, 1], [2, 3])
        P_AB_T = [[P_AB[j][i] for j in range(2)] for i in range(2)]
        gram = frac_matmul(P_AB, P_AB_T)
        target = (1 - delta) / (2 * (1 + delta))
        assert gram == [[target * target, Fraction(0)], [Fraction(0), target * target]]
        # Verify rank(h_AB) == 1 and Delta/M == delta
        assert frac_rref_rank(frac_sub(h, [0, 1], [2, 3])) == 1
        assert (-lam2) / (-lam1) == delta
        verified.append({"s": s, "delta": str(delta), "sigma": str(target), "t": str(t)})
    return {"exact_rational_cases": verified}


# ---------------------------------------------------------------------------
# 4. Upper bound evaluators (certified arb for given Delta/M and b)
# ---------------------------------------------------------------------------

def ub_sum_arb(delta_f: float, b: float) -> float:
    ctx.dps = 55
    lam = arb(delta_f)
    mu = mu_gr(lam)
    lnrho = arb.pi() ** 2 / (2 * mu)
    ln2 = arb(2).log()
    tot = arb(0)
    for k in range(20000):
        yk = k * lnrho - ln2
        y = yk if yk > 0 else arb(0)
        if y > 60:
            # tail bound: sum_{j>=k} (1 + 2y_j) e^{-2y_j}
            em = (-2 * y).exp()
            rem = (1 + 2 * y + 2 * lnrho) * em / (1 - (-2 * lnrho).exp())
            tot += arb(0).union(rem)
            break
        em = (-2 * y).exp()
        tot += (1 + em).log() + 2 * y * em / (1 + em)
    return float((arb(b) * tot).upper())


def ub_int_arb(delta_f: float, b: float) -> float:
    ctx.dps = 55
    lam = arb(delta_f)
    mu = mu_gr(lam)
    ln2 = arb(2).log()
    C = arb(1) / 6 + 2 * ln2 * ln2 / (arb.pi() ** 2)
    return float((arb(b) * (C * mu + ln2)).upper())


def ub_log4_arb(delta_f: float, b: float) -> float:
    ctx.dps = 55
    lam = arb(delta_f)
    ln2 = arb(2).log()
    C = arb(1) / 6 + 2 * ln2 * ln2 / (arb.pi() ** 2)
    return float((arb(b) * (C * (4 / lam).log() + ln2)).upper())


def zolo_sv_bound(delta_f: float, b: int, m: int) -> np.ndarray:
    """Upper bound on sigma_1..sigma_m (1-indexed j -> k = (j-1)//b)."""
    ctx.dps = 40
    lam = arb(delta_f)
    mu = mu_gr(lam)
    lnrho = arb.pi() ** 2 / (2 * mu)
    ln2 = arb(2).log()
    out = np.empty(m)
    for j in range(1, m + 1):
        k = (j - 1) // b
        yk = k * lnrho - ln2
        y = yk if yk > 0 else arb(0)
        val = 1 / (2 * y.cosh())
        out[j - 1] = float(val.upper())
    return out


def h2_np(x: np.ndarray) -> float:
    xc = np.clip(x, 0.0, 1.0)
    pos = xc > 0
    neg = xc < 1
    out = 0.0
    out -= float(np.sum(xc[pos] * np.log(xc[pos])))
    out -= float(np.sum((1.0 - xc[neg]) * np.log(1.0 - xc[neg])))
    return out


def check_chain(name: str, h: np.ndarray, cut: int, maj: bool = False, shift_mu: float | None = None) -> dict:
    assert np.allclose(h, h.conj().T, atol=1e-12)
    h_use = h if shift_mu is None else (h - shift_mu * np.eye(h.shape[0]))
    E, U = la.eigh(h_use)
    M = float(np.max(np.abs(E)))
    D = float(np.min(np.abs(E)))
    assert D > 0
    lam = D / M
    neg = E < 0
    U_neg = U[:, neg]
    P_AB = U_neg[:cut, :] @ U_neg[cut:, :].conj().T
    P_AA = U_neg[:cut, :] @ U_neg[:cut, :].conj().T
    ev = la.eigvalsh(P_AA).clip(0.0, 1.0)
    S_proj = h2_np(ev)
    S = 0.5 * S_proj if maj else S_proj
    sv = la.svdvals(P_AB)
    b = int(np.linalg.matrix_rank(h_use[:cut, cut:], tol=1e-12))
    assert b >= 1
    sv_ub = zolo_sv_bound(lam, b, len(sv))
    assert np.all(sv <= sv_ub + 1e-12), f"{name}: sv violation {np.max(sv - sv_ub)}"
    b_eff = 0.5 * b if maj else float(b)
    ub_s = ub_sum_arb(lam, b_eff)
    ub_i = ub_int_arb(lam, b_eff)
    ub_l = ub_log4_arb(lam, b_eff)
    assert S <= ub_s + 1e-12 <= ub_i + 1e-12 <= ub_l + 1e-12, (
        f"{name}: S={S} vs ub_s={ub_s}, ub_i={ub_i}, ub_l={ub_l}"
    )
    return {
        "name": name,
        "n": int(h.shape[0]),
        "b": b,
        "maj": maj,
        "delta_over_M": lam,
        "S": S,
        "ub_sum": ub_s,
        "ub_int": ub_i,
        "ub_log4": ub_l,
        "S_over_ub_sum": S / ub_s,
    }


def make_tridiag(diag: np.ndarray, off: np.ndarray) -> np.ndarray:
    return np.diag(diag) + np.diag(off, 1) + np.diag(off.conj(), -1)


def check_models() -> dict:
    results = []
    rng = np.random.default_rng(20261219)

    # A. Open dimerized XX chains (weak and strong cuts)
    for L, d in [(128, 0.2), (256, 0.05), (512, 0.01)]:
        off = -(1.0 + d * (-1.0) ** np.arange(L - 1))
        h = make_tridiag(np.zeros(L), off)
        results.append(check_chain(f"dimer_XX_wk_L{L}_d{d}", h, L // 2))
        results.append(check_chain(f"dimer_XX_st_L{L}_d{d}", h, L // 2 - 1))

    # B. Open uniform XX chains + exact Dirichlet kernel & Frobenius lower bound
    dirichlet_max_err = 0.0
    for m in [16, 64, 128]:
        L = 2 * m
        h = make_tridiag(np.zeros(L), -np.ones(L - 1))
        res = check_chain(f"uniform_XX_m{m}", h, m)
        results.append(res)
        E, U = la.eigh(h)
        P_AB = U[:m, :m] @ U[m:, :m].T
        j = np.arange(1, m + 1)[:, None]
        k = np.arange(m + 1, 2 * m + 1)[None, :]
        P_ex = (1.0 / (2 * (2 * m + 1))) * (
            np.sin(0.5 * np.pi * (k - j)) / np.sin(0.5 * np.pi * (k - j) / (2 * m + 1))
            - np.sin(0.5 * np.pi * (k + j)) / np.sin(0.5 * np.pi * (k + j) / (2 * m + 1))
        )
        dirichlet_max_err = max(dirichlet_max_err, float(np.max(np.abs(P_AB - P_ex))))
        # Elementary Frobenius lower bound
        frob2 = float(np.sum(P_AB ** 2))
        lb_frob2 = (1.0 / (2 * np.pi ** 2)) * math.log(m + 1) - math.sqrt(2.0) / (3 * np.pi)
        assert frob2 >= lb_frob2
        assert res["S"] >= 4 * math.log(2) * lb_frob2

    # C. Folded periodic dimerized XX chains (k=2, R=1, b=2, BOTH even and odd p!)
    folded_checks = []
    for p in [10, 11, 40, 41]:
        d = 0.05
        N = 4 * p
        h_ring = np.zeros((N, N))
        for x in range(N):
            w = -(1.0 + d) if x % 2 == 0 else -(1.0 - d)
            h_ring[x, (x + 1) % N] = w
            h_ring[(x + 1) % N, x] = w
        perm = [idx for s in range(2 * p) for idx in (s, N - 1 - s)]
        hf = h_ring[np.ix_(perm, perm)]
        # Verify open block-tridiagonal (range R=1, k=2 orbitals per super-site)
        for s1 in range(2 * p):
            for s2 in range(2 * p):
                if abs(s1 - s2) > 1:
                    assert np.all(hf[2 * s1 : 2 * s1 + 2, 2 * s2 : 2 * s2 + 2] == 0)
        res = check_chain(f"folded_dimer_p{p}_d{d}", hf, 2 * p)
        assert res["b"] == 2
        assert abs(res["delta_over_M"] - d) < 1e-12
        results.append(res)
        # Verify exact Frobenius norm identity & lower bound (both even and odd p)
        E, U = la.eigh(hf)
        P_AB = U[: 2 * p, : 2 * p] @ U[2 * p :, : 2 * p].T
        frob2 = float(np.sum(P_AB ** 2))
        Mcells_p = 2 * p
        ks_p = 2.0 * np.pi * np.arange(Mcells_p) / Mcells_p
        z_p = (1.0 + d) + (1.0 - d) * np.exp(1j * ks_p)
        ck_p = np.fft.fft(-0.5 * z_p / np.abs(z_p)) / Mcells_p
        q_p = p // 2
        if p % 2 == 0:
            rhs_p = 2.0 * sum(
                r * (abs(ck_p[r]) ** 2 + abs(ck_p[(Mcells_p - r) % Mcells_p]) ** 2)
                for r in range(1, q_p + 1)
            )
        else:
            rhs_p = (
                2.0 * abs(ck_p[0]) ** 2
                + 2.0 * sum((r + 1) * abs(ck_p[(Mcells_p - r) % Mcells_p]) ** 2 for r in range(1, q_p + 1))
                + 2.0 * sum((r - 1) * abs(ck_p[r]) ** 2 for r in range(2, q_p + 1))
            )
        uni_p = 2.0 * sum(
            r * (abs(ck_p[r]) ** 2 + abs(ck_p[(Mcells_p - r) % Mcells_p]) ** 2)
            for r in range(1, q_p + 1)
        ) - 0.5
        assert frob2 >= rhs_p - 1e-12
        assert frob2 >= uni_p - 1e-12
        folded_checks.append({"p": p, "frob2": frob2, "rhs": float(rhs_p), "S": res["S"]})

    # Also verify exact dimerized XX Fourier integral formula and eta bound numerically at d=0.002
    d_test = 0.002
    u = np.linspace(0, np.pi / 2, 120000)
    denom = np.sqrt(np.sin(u) ** 2 + (d_test * np.cos(u)) ** 2)
    c_const = 2.0 / np.pi
    def eta_f(x):
        return (x * x / 2) * (1 + (1 + math.log(1 / x)) / (c_const ** 2)) + (
            x / (c_const ** 2)
        ) * (1 + math.log(4 * c_const / x + 1) / c_const)
    # Match discrete FFT (p=1024 -> 2048 cells) to integral for r = -5..5
    Mcells = 2048
    ks = np.linspace(0, 2 * np.pi, Mcells, endpoint=False)
    z = (1 + d_test) + (1 - d_test) * np.exp(1j * ks)
    ck = np.fft.fft(-0.5 * z / np.abs(z)) / Mcells
    for r in range(-5, 6):
        m = 2 * r - 1
        val = ((-1) ** r) * float(np.trapezoid((np.sin(u) * np.sin(m * u) - d_test * np.cos(u) * np.cos(m * u)) / denom, u)) / np.pi
        assert abs(val - ck[r % Mcells].real) < 1e-6
        if abs(m) * d_test <= 0.02:
            rel_err = abs(abs(val) - 1.0 / (math.pi * abs(m))) * math.pi * abs(m)
            assert rel_err <= eta_f(abs(m) * d_test)

    # D. Rainbow chain (inhomogeneous)
    for h_par in [0.05, 0.1]:
        L = 120
        js = np.arange(L - 1)
        off = -np.exp(-h_par * np.abs(js - (L // 2 - 1)))
        results.append(check_chain(f"rainbow_h{h_par}_L{L}", make_tridiag(np.zeros(L), off), L // 2))

    # E. Disordered non-chiral chain (with random V_j and hoppings)
    for trial in range(3):
        L = 80
        V = rng.uniform(-1.0, 1.0, L)
        t = rng.uniform(-1.0, 1.0, L - 1)
        results.append(check_chain(f"disordered_nc_{trial}", make_tridiag(V, t), L // 2))

    # F. Topological SSH chain with edge modes inside h_AA (interior cut) & shifted canonical sector
    L = 80
    d_ssh = 0.25
    # Weak end bonds (topological phase with end zero modes, but periodic or strong cut in bulk)
    off_ssh = -(1.0 - d_ssh * (-1.0) ** np.arange(L - 1))
    # Periodic ring so global gap is 2*d_ssh while open cut h_AA has mid-gap edge modes!
    h_ssh_ring = make_tridiag(np.zeros(L), off_ssh)
    h_ssh_ring[0, L - 1] = h_ssh_ring[L - 1, 0] = -(1.0 + d_ssh)
    # Verify h_AA actually has eigenvalues inside (-Delta, Delta)
    E_all = la.eigvalsh(h_ssh_ring)
    E_sub = la.eigvalsh(h_ssh_ring[: L // 2, : L // 2])
    assert np.min(np.abs(E_sub)) < np.min(np.abs(E_all))  # edge mode strictly inside global gap!
    results.append(check_chain("SSH_ring_edgemode_cut", h_ssh_ring, L // 2))

    # G. Complex Hermitian multi-orbital (k=2) range R=2 (b=4) with canonical shift mu
    L = 40
    k_orb = 2
    n_tot = L * k_orb
    hc = np.zeros((n_tot, n_tot), dtype=complex)
    for x in range(L):
        blk = rng.normal(size=(k_orb, k_orb)) + 1j * rng.normal(size=(k_orb, k_orb))
        hc[k_orb * x : k_orb * (x + 1), k_orb * x : k_orb * (x + 1)] = 0.5 * (blk + blk.conj().T)
        for r in (1, 2):
            if x + r < L:
                bmat = 0.4 * (rng.normal(size=(k_orb, k_orb)) + 1j * rng.normal(size=(k_orb, k_orb))) / r
                hc[k_orb * x : k_orb * (x + 1), k_orb * (x + r) : k_orb * (x + r + 1)] = bmat
                hc[k_orb * (x + r) : k_orb * (x + r + 1), k_orb * x : k_orb * (x + 1)] = bmat.conj().T
    Ec = la.eigvalsh(hc)
    # Shift to midpoint between level 34 and 35 (non-half-filling canonical sector!)
    mu_shift = 0.5 * (Ec[34] + Ec[35])
    results.append(check_chain("complex_k2_R2_canonical", hc, 20 * k_orb, shift_mu=float(mu_shift)))

    # H. Inhomogeneous Majorana / BdG: exact many-body check on 4-site inhomogeneous TFIM
    L_mb = 4
    Js = [0.7, 1.1, 0.5]
    gs = [1.3, 0.9, 1.4, 1.2]
    A4 = np.zeros((2 * L_mb, 2 * L_mb))
    for j in range(L_mb):
        A4[2 * j, 2 * j + 1] = 2 * gs[j]
        A4[2 * j + 1, 2 * j] = -2 * gs[j]
    for j in range(L_mb - 1):
        A4[2 * j + 1, 2 * j + 2] = 2 * Js[j]
        A4[2 * j + 2, 2 * j + 1] = -2 * Js[j]
    I2 = np.eye(2)
    X = np.array([[0, 1], [1, 0]])
    Z = np.array([[1, 0], [0, -1]])

    def kron_site(op, site):
        mats = [I2] * L_mb
        mats[site] = op
        out = mats[0]
        for mm in mats[1:]:
            out = np.kron(out, mm)
        return out

    H_mb = sum(-gs[j] * kron_site(Z, j) for j in range(L_mb))
    H_mb += sum(-Js[j] * (kron_site(X, j) @ kron_site(X, j + 1)) for j in range(L_mb - 1))
    ev_mb, V_mb = la.eigh(H_mb)
    mb_gap = float(ev_mb[1] - ev_mb[0])
    h_maj4 = 1j * A4
    assert abs(mb_gap - float(np.min(np.abs(la.eigvalsh(h_maj4))))) < 1e-12
    gs_vec = V_mb[:, 0].reshape(4, 4)
    p_sch = la.svdvals(gs_vec) ** 2
    S_mb = h2_np(p_sch[:1]) if len(p_sch) == 1 else float(-np.sum(p_sch * np.log(np.clip(p_sch, 1e-300, 1.0))))
    res_maj4 = check_chain("TFIM_inhom_4site_maj", h_maj4, 4, maj=True)
    assert abs(S_mb - res_maj4["S"]) < 1e-12
    results.append(res_maj4)

    # Larger gapped inhomogeneous TFIM (b_Maj = 1) and Kitaev chain (b_Maj = 2)
    L_t = 120
    off_t = np.empty(2 * L_t - 1)
    off_t[0::2] = 2.0 * rng.uniform(1.08, 1.25, L_t)
    off_t[1::2] = -2.0 * rng.uniform(0.9, 1.0, L_t - 1)
    h_tfim = make_tridiag(np.zeros(2 * L_t), off_t)
    results.append(check_chain("TFIM_inhom_L120_maj", h_tfim, L_t, maj=True))

    # Inhomogeneous Kitaev chain in trivial gapped phase (|mu| > 2t, b_Maj = 2)
    Lk = 60
    Ak = np.zeros((2 * Lk, 2 * Lk))
    for j in range(Lk):
        mu_j = rng.uniform(2.3, 2.7)
        Ak[2 * j, 2 * j + 1] = 2 * mu_j
        Ak[2 * j + 1, 2 * j] = -2 * mu_j
        if j + 1 < Lk:
            tj = rng.uniform(0.8, 1.0)
            delj = rng.uniform(0.3, 0.7)
            # -(t+Delta) i gamma_{2j+1} gamma_{2j+2} + (t-Delta) i gamma_{2j} gamma_{2j+3}
            Ak[2 * j + 1, 2 * j + 2] = 2 * (tj + delj)
            Ak[2 * j + 2, 2 * j + 1] = -2 * (tj + delj)
            Ak[2 * j, 2 * j + 3] = -2 * (tj - delj)
            Ak[2 * j + 3, 2 * j] = 2 * (tj - delj)
    results.append(check_chain("Kitaev_inhom_L60_maj", 1j * Ak, Lk, maj=True))

    # Also test a gapped inhomogeneous Kitaev chain with smaller gap (mu ~ 2.08..2.20, t=1.0)
    Ak2 = np.zeros((2 * Lk, 2 * Lk))
    for j in range(Lk):
        mu_j = rng.uniform(2.08, 2.20)
        Ak2[2 * j, 2 * j + 1] = 2 * mu_j
        Ak2[2 * j + 1, 2 * j] = -2 * mu_j
        if j + 1 < Lk:
            tj = 1.0
            delj = rng.uniform(0.4, 0.6)
            Ak2[2 * j + 1, 2 * j + 2] = 2 * (tj + delj)
            Ak2[2 * j + 2, 2 * j + 1] = -2 * (tj + delj)
            Ak2[2 * j, 2 * j + 3] = -2 * (tj - delj)
            Ak2[2 * j + 3, 2 * j] = 2 * (tj - delj)
    results.append(check_chain("Kitaev_near_crit_L60_maj", 1j * Ak2, Lk, maj=True))

    # I. Finite-L symmetric chiral chains beating dimerized XX at same Delta/M
    # L=4 optimal t=0.1979 (delta ~ 0.03635) and L=6, L=8 examples
    chiral_ex = [
        ("chiral_L4_t0.1979", np.array([0.1979, 1.0, 0.1979])),
        ("chiral_L6_ex", np.array([0.0025, 0.136, 1.0, 0.136, 0.0025])),
        ("chiral_L4_t0.10", np.array([0.10, 1.0, 0.10])),
    ]
    for nm, off in chiral_ex:
        L_c = len(off) + 1
        results.append(check_chain(nm, make_tridiag(np.zeros(L_c), off), L_c // 2))

    # Also check one decoupled b=3 open dimerized XX chain (k=3, R=1)
    L3 = 120
    d3 = 0.03
    off3 = -(1.0 + d3 * (-1.0) ** np.arange(L3 - 1))
    h3 = np.kron(make_tridiag(np.zeros(L3), off3), np.eye(3))
    res3 = check_chain("dimer_XX_3copy_L120", h3, 3 * (L3 // 2))
    assert res3["b"] == 3
    results.append(res3)

    max_ratio = max(r["S_over_ub_sum"] for r in results)
    return {
        "models_checked": len(results),
        "all_sv_and_entropy_bounds_passed": True,
        "dirichlet_max_err": dirichlet_max_err,
        "max_S_over_ub_sum": max_ratio,
        "sample_results": {r["name"]: {k: round(v, 6) if isinstance(v, float) else v for k, v in r.items() if k != "name"} for r in results},
        "folded_checks": folded_checks,
        "tfim_4site_mb_entropy_match": True,
    }


def main() -> None:
    nullity_res = check_nullity_rank_lemma()
    arb_res = check_arb_certificates()
    k1_res = check_k1_sharpness_exact()
    mod_res = check_models()

    print("=== 1. Nullity-Rank Lemma (exact Q) ===")
    print(json.dumps(nullity_res, indent=2))
    print("=== 2. Certified flint.arb Constants & Zolotarev Identities ===")
    print(json.dumps(arb_res, indent=2))
    print("=== 3. Exact Rational k=1 Sharpness Family (L=4) ===")
    print(json.dumps(k1_res, indent=2))
    print("=== 4. Model Suite Verification ===")
    print(f"Models checked: {mod_res['models_checked']}, all bounds passed: {mod_res['all_sv_and_entropy_bounds_passed']}")
    print(f"Open uniform XX Dirichlet formula max error: {mod_res['dirichlet_max_err']:.3e}")
    print(f"Max S / ub_sum across suite: {mod_res['max_S_over_ub_sum']:.6f}")
    for nm, info in mod_res["sample_results"].items():
        print(
            f"  {nm:26s} n={info['n']:3d} b={info['b']} maj={str(info['maj']):5s} "
            f"D/M={info['delta_over_M']:.6f} S={info['S']:.6f} "
            f"ub_sum={info['ub_sum']:.6f} ub_log4={info['ub_log4']:.6f} S/ub={info['S_over_ub_sum']:.4f}"
        )
    print("Folded periodic dimerized XX checks:", json.dumps(mod_res["folded_checks"]))

    summary = {
        "pc": "PC-1454",
        "status": "PASS",
        "nullity_cases": nullity_res["cases_checked"],
        "C_Zol": arb_res["C_Zol"],
        "c_low": arb_res["c_low"],
        "ratio_C_Zol_to_1_6": arb_res["ratio_C_Zol_to_1_6"],
        "ratio_C_Zol_to_c_low": arb_res["ratio_C_Zol_to_c_low"],
        "zolo_pairs_checked": arb_res["zolo_pairs_checked"],
        "k1_exact_cases": len(k1_res["exact_rational_cases"]),
        "models_checked": mod_res["models_checked"],
        "max_S_over_ub_sum": round(mod_res["max_S_over_ub_sum"], 6),
        "dirichlet_max_err": mod_res["dirichlet_max_err"],
        "tfim_4site_mb_match": mod_res["tfim_4site_mb_entropy_match"],
    }
    print("SUMMARY_JSON:", json.dumps(summary))


if __name__ == "__main__":
    main()
