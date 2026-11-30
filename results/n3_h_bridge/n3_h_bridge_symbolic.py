#!/usr/bin/env python3
"""N3 -- symbolic audit of the c4 bridge Lambda_disp = (xi^2/4)(1 + Q).

Implements N3_H_BRIDGE_SYMBOLIC_SPEC_v0.4.md exactly:
  S0-S4 (single-band claim and definitions), S5a (GP stationarity),
  S5b (Goldstone + BdG spectral symmetry), S5c (alpha_2), S5 (two-band
  comparison, outcomes PASS-EXACT / DIFFERENCE / EXTRACTION FAILURE),
  and the verdict of spec section 4.

Equality rule: two expressions are equal only if the numerator of their
difference, as one fraction, expands to the zero polynomial. simplify() is
never used as a criterion. Rational spot points are a cross-check only.

Run once:  python -I n3_h_bridge_symbolic.py --out n3_out.json
"""
import argparse
import json
import random
import sys
import time
from fractions import Fraction

import sympy as sp

SPEC = "N3_H_BRIDGE_SYMBOLIC_SPEC_v0.4.md"
SEED = 20261130
N_SPOT = 5

# ---------------------------------------------------------------- symbols
hbar, m, kR, Om, g, n, k = sp.symbols("hbar m k_R Omega g n k", positive=True)
omega = sp.Symbol("omega")
x, gam, s, ER = sp.symbols("x gamma s E_R", positive=True)
Ms, c4s = sp.symbols("M c_4", positive=True)          # generic symbols (S0, S3, S4)
a = sp.Symbol("alpha1", positive=True)
b, d = sp.symbols("alpha2 alpha3")
p = sp.Symbol("p", real=True)

E_R = hbar**2 * kR**2 / (2 * m)
X = Om / (4 * E_R)                                     # x
M_expr = m * X / (X - 1)                               # m/M = 1 - 1/x
c4_expr = 4 * E_R**2 / (m**2 * Om**3)
GAM = g * n / E_R                                       # gamma

sx = sp.Matrix([[0, 1], [1, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])
I2 = sp.eye(2)

LOG = []


def out(line=""):
    print(line)
    LOG.append(line)
    sys.stdout.flush()


def num_of(expr):
    """Numerator of expr brought to one fraction, fully expanded."""
    nu, _ = sp.fraction(sp.together(expr))
    return sp.expand(nu)


def is_zero(expr):
    return num_of(expr) == 0


def lam_1band(M, c4):
    c2 = g * n / M
    return hbar**2 / (4 * M**2 * c2) + 2 * c4 * hbar**2 * M


def lam_1band_xi(M, c4):
    c2 = g * n / M
    xi = hbar / (M * sp.sqrt(c2))
    Q = 8 * g * n * M**2 * c4
    return xi**2 / 4 * (1 + Q)


# ---------------------------------------------------------------- spot points
def spot_points():
    rng = random.Random(SEED)
    pts = []
    for _ in range(N_SPOT):
        hv = Fraction(rng.randint(1, 9), rng.randint(1, 9))
        mv = Fraction(rng.randint(1, 9), rng.randint(1, 9))
        kv = Fraction(rng.randint(1, 9), rng.randint(1, 9))
        xv = 1 + Fraction(rng.randint(1, 9), rng.randint(1, 9))
        gv = Fraction(rng.randint(1, 9), rng.randint(1, 9))
        nv = Fraction(rng.randint(1, 9), rng.randint(1, 9))
        erv = hv**2 * kv**2 / (2 * mv)
        ov = 4 * erv * xv
        pts.append({hbar: sp.Rational(hv.numerator, hv.denominator),
                    m: sp.Rational(mv.numerator, mv.denominator),
                    kR: sp.Rational(kv.numerator, kv.denominator),
                    Om: sp.Rational(ov.numerator, ov.denominator),
                    g: sp.Rational(gv.numerator, gv.denominator),
                    n: sp.Rational(nv.numerator, nv.denominator)})
    return pts


PTS = spot_points()


def spot(expr, extra=None):
    vals = []
    for pt in PTS:
        sub = dict(pt)
        if extra:
            sub.update({kk: vv.subs(pt) for kk, vv in extra.items()})
        vals.append(sp.radsimp(sp.together(sp.sympify(expr).subs(sub))))
    return vals


# ---------------------------------------------------------------- sign rule
def to_dimless(expr, unit):
    """Write expr/unit in x, gamma. Returns (expr_xg, ok)."""
    sub = {kR: sp.sqrt(2 * m * ER) / hbar}
    e = sp.sympify(expr).subs(sub)
    e = e.subs({Om: 4 * x * ER, g: gam * ER / n})
    u = sp.sympify(unit).subs(sub).subs({Om: 4 * x * ER, g: gam * ER / n})
    r = sp.cancel(sp.together(e / u))
    ok = r.free_symbols <= {x, gam}
    return r, ok


def poly_sign(f):
    """+1/-1 if all coefficients of f(x=1+s, gamma) share one sign, else None."""
    f = sp.expand(sp.sympify(f).subs(x, 1 + s))
    if f == 0:
        return 0
    P = sp.Poly(f, s, gam)
    cs = [c for c in P.coeffs() if c != 0]
    if all(c > 0 for c in cs):
        return 1
    if all(c < 0 for c in cs):
        return -1
    return None


def sign_report(expr_xg):
    """Spec 3d sign rule over x > 1, gamma > 0."""
    nu, de = sp.fraction(sp.together(expr_xg))
    if sp.expand(nu) == 0:
        return {"sign": "0", "boundary": None, "factors": []}
    total = 1
    undetermined = []
    facs = []
    for part, power in [(nu, 1), (de, -1)]:
        c, fl = sp.factor_list(sp.expand(part), x, gam)
        total *= int(sp.sign(c)) if c != 0 else 0
        for f, e in fl:
            sg = poly_sign(f)
            facs.append({"factor": str(f), "exp": int(e) * power,
                         "sign_on_domain": sg})
            if sg is None:
                undetermined.append(f)
            elif e % 2 == 1:
                total *= sg
    if not undetermined:
        return {"sign": "+" if total > 0 else "-", "boundary": None,
                "factors": facs}
    bnd = []
    for f in undetermined:
        try:
            sol = sp.solve(sp.Eq(f, 0), gam)
            bnd.append({"factor": str(f), "gamma_on_boundary":
                        [str(sp.factor(z)) for z in sol]})
        except Exception as exc:  # noqa: BLE001
            bnd.append({"factor": str(f), "gamma_on_boundary": None,
                        "error": repr(exc)})
    return {"sign": "not stated globally (undetermined by the exact test)",
            "boundary": bnd, "factors": facs}


# ---------------------------------------------------------------- reduction mod a^2 = A0
def reduce_a(expr, A0):
    """Write a rational function of a as P + Q*a using a^2 = A0. Returns (P, Q)."""
    nu, de = sp.fraction(sp.together(sp.expand(expr)))

    def lin(poly_expr):
        Pp = sp.Poly(sp.expand(poly_expr), a)
        c0, c1 = sp.Integer(0), sp.Integer(0)
        for (deg,), coef in Pp.terms():
            if deg % 2 == 0:
                c0 += coef * A0**(deg // 2)
            else:
                c1 += coef * A0**(deg // 2)
        return sp.together(c0), sp.together(c1)

    n0, n1 = lin(nu)
    d0, d1 = lin(de)
    den = sp.together(d0**2 - d1**2 * A0)
    P = sp.cancel(sp.together((n0 * d0 - n1 * d1 * A0) / den))
    Q = sp.cancel(sp.together((n1 * d0 - n0 * d1) / den))
    return P, Q


# ================================================================= main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="n3_out.json")
    args = ap.parse_args()
    t0 = time.time()
    R = {"spec": SPEC, "seed": SEED, "sympy": sp.__version__, "checks": {}}
    C = R["checks"]
    out(f"N3 symbolic audit -- spec {SPEC} -- sympy {sp.__version__} -- seed {SEED}")
    out("=" * 72)

    # ---------------- S0
    lam_gen = lam_1band(Ms, c4s)
    s0 = is_zero(lam_gen.subs({c4s: 0, Ms: m}) - hbar**2 / (4 * m**2 * (g * n / m)))
    s0b = is_zero(lam_gen - lam_1band_xi(Ms, c4s))
    C["S0"] = {"pass": bool(s0 and s0b),
               "plain_limit": bool(s0), "xi_form_equals_explicit_form": bool(s0b)}
    out(f"S0 plain-BEC limit c4->0, M->m gives hbar^2/(4 m^2 c^2): {s0}; "
        f"(xi^2/4)(1+Q) == hbar^2/(4M^2c^2)+2c4 hbar^2 M: {s0b}  -> "
        f"{'PASS' if C['S0']['pass'] else 'FAIL'}")

    # ---------------- S1
    Em = p**2 / (2 * m) + E_R - sp.sqrt((hbar * kR * p / m)**2 + Om**2 / 4)
    Em0 = E_R - Om / 2
    ser = sp.series(Em - Em0, p, 0, 6).removeO()
    co = [sp.expand(ser).coeff(p, j) for j in range(6)]
    s1_c2 = is_zero(co[2] - 1 / (2 * M_expr))
    s1_mM = is_zero(m / M_expr - (1 - 1 / X))
    s1_c4 = is_zero(co[4] - c4_expr)
    s1_odd = all(is_zero(co[j]) for j in (0, 1, 3, 5))
    C["S1"] = {"pass": bool(s1_c2 and s1_mM and s1_c4 and s1_odd),
               "p2_coeff_is_1_over_2M": bool(s1_c2), "m_over_M_is_1_minus_1_over_x": bool(s1_mM),
               "p4_coeff_is_c4": bool(s1_c4), "odd_and_constant_terms_zero": bool(s1_odd),
               "p2_coeff": str(sp.factor(co[2])), "p4_coeff": str(sp.factor(co[4]))}
    out(f"S1 band expansion: p^2 coeff = {sp.factor(co[2])}; == 1/(2M): {s1_c2}; "
        f"m/M = 1-1/x: {s1_mM}")
    out(f"   p^4 coeff = {sp.factor(co[4])}; == 4E_R^2/(m^2 Omega^3): {s1_c4}; "
        f"constant/odd terms zero: {s1_odd}  -> {'PASS' if C['S1']['pass'] else 'FAIL'}")

    # ---------------- S2
    Q_expr = 8 * g * n * M_expr**2 * c4_expr
    Q_alt = (GAM / 2) / (X * (X - 1)**2)
    s2 = is_zero(Q_expr - Q_alt)
    s2_spot = spot(Q_expr - Q_alt)
    C["S2"] = {"pass": bool(s2), "spot_values": [str(v) for v in s2_spot]}
    out(f"S2 8gnM^2c4 == (gamma/2)/(x(x-1)^2): {s2}; spot {[str(v) for v in s2_spot]}  "
        f"-> {'PASS' if s2 else 'FAIL'}")

    # ---------------- S3
    q = hbar * k
    Et = q**2 / (2 * Ms) + c4s * q**4
    E2 = sp.expand(Et * (Et + 2 * g * n))
    c2_1 = g * n / Ms
    k2 = E2.coeff(k, 2) / hbar**2
    k4 = E2.coeff(k, 4) / (hbar**2 * c2_1)
    s3_c = is_zero(k2 - c2_1)
    s3 = is_zero(k4 - lam_1band_xi(Ms, c4s))
    C["S3"] = {"pass": bool(s3 and s3_c), "k2_coeff_is_gn_over_M": bool(s3_c),
               "Lambda_1band": str(sp.factor(k4))}
    out(f"S3 single-band: k^2 coeff of E^2/hbar^2 == gn/M: {s3_c}; "
        f"k^4/(hbar^2 c^2) == (xi^2/4)(1+Q): {s3}  -> {'PASS' if C['S3']['pass'] else 'FAIL'}")
    out(f"   Lambda_1band = {sp.factor(k4)}")

    # ---------------- S4
    kg, mt, sec = sp.symbols("kg meter second", positive=True)
    energy = kg * mt**2 / sec**2
    units = {hbar: kg * mt**2 / sec, Ms: kg, m: kg, g: energy * mt, n: 1 / mt,
             c4s: energy / (kg * mt / sec)**4}
    terms = sp.Add.make_args(sp.expand(lam_1band(Ms, c4s)))
    dims = [sp.simplify(t.subs(units) / t.subs({kk: 1 for kk in units}) / mt**2) for t in terms]
    s4_terms = all(dd.free_symbols.isdisjoint({kg, mt, sec}) for dd in dims)
    unitsB = {hbar: kg * mt**2 / sec, m: kg, kR: 1 / mt, Om: energy}
    c4u = sp.simplify(c4_expr.subs(unitsB) / c4_expr.subs({kk: 1 for kk in unitsB})
                      / (energy / (kg * mt / sec)**4))
    s4_c4 = c4u.free_symbols.isdisjoint({kg, mt, sec})
    C["S4"] = {"pass": bool(s4_terms and s4_c4), "terms_in_m2": bool(s4_terms),
               "c4_units_energy_per_momentum4": bool(s4_c4)}
    out(f"S4 dimensions: every term of Lambda_disp in m^2: {s4_terms}; "
        f"c4 in energy/momentum^4: {s4_c4}  -> {'PASS' if C['S4']['pass'] else 'FAIL'}")

    # ---------------- S5a
    h0 = lambda P: (P * I2 - hbar * kR * sz)**2 / (2 * m) + (Om / 2) * sx  # noqa: E731
    chi0 = sp.Matrix([1, -1]) / sp.sqrt(2)
    Psi0 = sp.sqrt(n) * chi0
    mu = E_R - Om / 2 + g * n
    gp = (h0(0) + g * (Psi0.T * Psi0)[0] * I2) * Psi0 - mu * Psi0
    s5a = all(is_zero(e) for e in gp)
    C["S5a"] = {"pass": bool(s5a)}
    out(f"S5a Psi0 = sqrt(n)(1,-1)/sqrt2 solves stationary GP with mu = E_R - Omega/2 + gn: {s5a}"
        f"  -> {'PASS' if s5a else 'FAIL'}")

    # ---------------- BdG
    PP = Psi0 * Psi0.T
    Ak = h0(hbar * k) - mu * I2 + g * (n * I2 + PP)
    Abk = h0(-hbar * k) - mu * I2 + g * (n * I2 + PP)
    B = g * PP
    L = sp.zeros(4, 4)
    L[0:2, 0:2] = Ak
    L[0:2, 2:4] = B
    L[2:4, 0:2] = -B
    L[2:4, 2:4] = -Abk
    L = L.applyfunc(sp.expand)
    out("BdG L(k) built (Nambu order u_up, u_dn, v_up, v_dn).")
    Pchar = sp.expand((L - hbar * omega * sp.eye(4)).det(method="berkowitz"))
    out(f"   characteristic polynomial P(omega,k): {len(sp.Add.make_args(Pchar))} terms "
        f"[{time.time() - t0:.1f}s]")

    # ---------------- S5b
    det0 = sp.expand(L.subs(k, 0).det(method="berkowitz"))
    gold = det0 == 0
    symm = sp.expand(Pchar - Pchar.subs({omega: -omega, k: -k}, simultaneous=True)) == 0
    s5b = bool(gold and symm)
    C["S5b"] = {"pass": s5b, "goldstone_det_L0_zero": bool(gold),
                "P(w,k)=P(-w,-k)": bool(symm)}
    out(f"S5b Goldstone det L(0) = 0: {gold}; P(w,k) = P(-w,-k): {symm}  "
        f"-> {'PASS' if s5b else 'FAIL'}")

    # ---------------- S5 extraction (3c)
    s5 = {"outcome": None}
    C["S5"] = s5
    fail_step = None
    if not (C["S5a"]["pass"] and s5b):
        fail_step = "S5a/S5b did not pass"
    if fail_step is None:
        w = a * k + b * k**2 + d * k**3
        Pw = sp.expand(Pchar.subs(omega, w))
        Pk = sp.Poly(Pw, k)
        coeffs = {deg: sp.expand(cf) for (deg,), cf in Pk.terms()}
        N = min(deg for deg, cf in coeffs.items() if cf != 0)
        cN = coeffs[N]
        out(f"S5 lowest order of P(omega(k),k) in k: k^{N} [{time.time() - t0:.1f}s]")
        if cN.free_symbols & {b, d}:
            fail_step = f"lowest-order coefficient k^{N} depends on alpha2/alpha3"
    if fail_step is None:
        Pa = sp.Poly(cN, a)
        odd = [cf for (deg,), cf in Pa.terms() if deg % 2 == 1]
        A = sp.Symbol("A")
        if odd:
            roots_a = sp.solve(cN, a)
            rootsA = [sp.expand(r**2) for r in roots_a]
            out("   lowest-order equation is not even in alpha1; solved for alpha1 directly")
        else:
            cA = sp.expand(cN.subs(a, sp.sqrt(A)))
            rootsA = sp.solve(cA, A)
        cls = []
        for r in rootsA:
            r = sp.factor(r)
            rxg, ok = to_dimless(r, E_R / m)
            if is_zero(r):
                cl = "zero"
            elif ok and rxg.is_rational_function(x, gam):
                sr = sign_report(rxg)
                cl = {"+": "positive", "-": "negative", "0": "zero"}.get(sr["sign"], "undetermined")
            else:
                cl = "undetermined"
            cls.append((r, cl, rxg if ok else None))
            out(f"   alpha1^2 root: {r}   [in E_R/m: {rxg if ok else 'n/a'}]  -> {cl}")
        s5["alpha1_sq_roots"] = [{"root": str(r), "dimless_E_R_over_m": str(z), "class": cl}
                                 for r, cl, z in cls]
        pos = [r for r, cl, _ in cls if cl == "positive"]
        und = [r for r, cl, _ in cls if cl == "undetermined"]
        if len(pos) != 1 or und:
            fail_step = (f"alpha1^2 root not unique/positive: {len(pos)} positive, "
                         f"{len(und)} undetermined")
    if fail_step is None:
        A0 = sp.cancel(pos[0])
        # order N+1 -> alpha2
        c1 = coeffs.get(N + 1, sp.Integer(0))
        Pb = sp.Poly(c1, b)
        if Pb.degree() > 1 or c1.has(d):
            fail_step = f"order k^{N + 1} not linear in alpha2 (or contains alpha3)"
    if fail_step is None:
        cb1 = Pb.coeff_monomial(b) if Pb.degree() == 1 else sp.Integer(0)
        cb0 = Pb.coeff_monomial(1)
        P1, Q1 = reduce_a(cb1, A0)
        if is_zero(P1) and is_zero(Q1):
            fail_step = f"order k^{N + 1}: coefficient of alpha2 vanishes on the branch (no closure)"
    if fail_step is None:
        b_sol = -cb0 / cb1
        bP, bQ = reduce_a(b_sol, A0)
        b_expr = bP + bQ * a
        alpha2_zero = is_zero(bP) and is_zero(bQ)
        out(f"S5c alpha2 = {sp.factor(bP)} + ({sp.factor(bQ)})*alpha1 ; alpha2 == 0: {alpha2_zero}"
            f" [{time.time() - t0:.1f}s]")
        c2o = sp.expand(coeffs.get(N + 2, sp.Integer(0)).subs(b, b_expr))
        Pd = sp.Poly(c2o, d)
        if Pd.degree() != 1:
            fail_step = f"order k^{N + 2} not linear in alpha3 (degree {Pd.degree()})"
    if fail_step is None:
        cd1 = Pd.coeff_monomial(d)
        cd0 = Pd.coeff_monomial(1)
        D1, D2 = reduce_a(cd1, A0)
        if is_zero(D1) and is_zero(D2):
            fail_step = f"order k^{N + 2}: coefficient of alpha3 vanishes on the branch"
    if fail_step is not None:
        s5["outcome"] = "EXTRACTION FAILURE"
        s5["failed_step"] = fail_step
        out(f"S5 -> EXTRACTION FAILURE: {fail_step}")
    else:
        d_sol = -cd0 / cd1
        c2_2 = A0
        dc2 = sp.cancel(c2_2 - g * n / M_expr)
        lam1 = lam_1band(M_expr, c4_expr)
        s5["c2_2band"] = str(sp.factor(c2_2))
        s5["alpha2_zero"] = bool(alpha2_zero)
        s5["alpha2"] = {"P": str(sp.factor(bP)), "Q_times_alpha1": str(sp.factor(bQ))}
        dc2_zero = is_zero(dc2)
        dc2_xg, ok1 = to_dimless(dc2, E_R / m)
        s5["Delta_c2"] = {"expr": str(sp.factor(dc2)), "zero": bool(dc2_zero),
                          "in_E_R_over_m": str(sp.factor(dc2_xg)) if ok1 else None,
                          "sign": sign_report(dc2_xg) if ok1 else "conversion failed",
                          "spot": [str(v) for v in spot(dc2)]}
        out(f"   c^2_2band = alpha1^2 = {sp.factor(c2_2)}")
        out(f"   Delta c^2 = c^2_2band - gn/M = {sp.factor(dc2)}  (zero: {dc2_zero})")
        out(f"   Delta c^2 / (E_R/m) = {sp.factor(dc2_xg) if ok1 else 'n/a'}")
        lam_unit = hbar**2 / (m * E_R)
        if alpha2_zero:
            lP, lQ = reduce_a(2 * d_sol / a, A0)
            lam2_rational = is_zero(lQ)
            lam2 = lP + lQ * a
            dl = sp.cancel(lP - lam1)
            dl_zero = is_zero(dl) and lam2_rational
            dl_xg, ok2 = to_dimless(dl, lam_unit) if lam2_rational else (None, False)
            s5["Lambda_2band"] = {"P": str(sp.factor(lP)), "Q_times_alpha1": str(sp.factor(lQ))}
            s5["Delta_Lambda"] = {"expr_P": str(sp.factor(dl)), "Q_times_alpha1": str(sp.factor(lQ)),
                                  "zero": bool(dl_zero),
                                  "in_hbar2_over_mER": str(sp.factor(dl_xg)) if ok2 else None,
                                  "sign": sign_report(dl_xg) if ok2 else "not rational / n/a",
                                  "spot": [str(v) for v in spot(lam2 - lam1, {a: sp.sqrt(A0)})]}
            out(f"   Lambda_2band = 2 alpha3/alpha1 = {sp.factor(lP)} + ({sp.factor(lQ)})*alpha1")
            out(f"   Delta Lambda = Lambda_2band - Lambda_1band = {sp.factor(dl)}"
                f"{'' if lam2_rational else ' + (irrational part above)'}  (zero: {dl_zero})")
            out(f"   Delta Lambda / (hbar^2/(m E_R)) = {sp.factor(dl_xg) if ok2 else 'n/a'}")
        else:
            dl_zero = False
            c4P, c4Q = reduce_a((b_expr**2 + 2 * a * d_sol) / a**2, A0)
            s5["k3_coeff_2alpha1alpha2"] = {"P": str(sp.factor(reduce_a(2 * a * b_expr, A0)[0])),
                                            "Q_times_alpha1": str(sp.factor(reduce_a(2 * a * b_expr, A0)[1]))}
            c4n_xg, ok3 = (to_dimless(c4P, lam_unit) if is_zero(c4Q) else (None, False))
            s5["C4_norm_DIAGNOSTIC_not_Lambda"] = {"P": str(sp.factor(c4P)),
                                                   "Q_times_alpha1": str(sp.factor(c4Q)),
                                                   "in_hbar2_over_mER": str(sp.factor(c4n_xg)) if ok3 else None,
                                                   "sign": sign_report(c4n_xg) if ok3 else "n/a"}
            out(f"   alpha2 != 0: canonical law does not apply; C4_norm (diagnostic only) = "
                f"{sp.factor(c4P)} + ({sp.factor(c4Q)})*alpha1")
        if dc2_zero and dl_zero and alpha2_zero:
            s5["outcome"] = "PASS-EXACT"
        else:
            s5["outcome"] = "DIFFERENCE"
        out(f"S5 -> {s5['outcome']}")
        for key in ("Delta_c2", "Delta_Lambda", "C4_norm_DIAGNOSTIC_not_Lambda"):
            if key in s5 and isinstance(s5[key], dict) and "sign" in s5[key]:
                out(f"   sign[{key}] over x>1, gamma>0: {json.dumps(s5[key]['sign'], default=str)}")
        for key in ("Delta_c2", "Delta_Lambda"):
            if key in s5 and "spot" in s5[key]:
                out(f"   spot[{key}] (cross-check only): {s5[key]['spot']}")

    # ---------------- verdict (spec section 4)
    base = all(C[c]["pass"] for c in ("S0", "S1", "S2", "S3", "S4"))
    if not base or not C["S5a"]["pass"]:
        verdict = "AUDIT FAILED"
    elif not C["S5b"]["pass"] or s5["outcome"] == "EXTRACTION FAILURE":
        verdict = "EXTRACTION FAILURE"
    elif s5["outcome"] == "PASS-EXACT":
        verdict = "BRIDGE CONFIRMED (model level)"
    else:
        verdict = "BRIDGE CORRECTED (model level)"
    R["verdict"] = verdict
    R["runtime_s"] = round(time.time() - t0, 1)
    out("=" * 72)
    out(f"VERDICT: {verdict}   [{R['runtime_s']} s]")
    out("Statement inside the mean-field Raman-SOC model (delta=0, g_ud=g, x>1, T=0) only; "
        "not physical support for Lambda.")
    R["log"] = LOG
    with open(args.out, "w") as fh:
        json.dump(R, fh, indent=2, default=str)


if __name__ == "__main__":
    main()
