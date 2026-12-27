#!/usr/bin/env python3
"""
Verifier 1 (python-flint Arb/Acb): Independent rigorous verifier for the
Komlos discrepancy constant C_24a upper bound certificate cert_c24a_deg12.json.

Method (orthogonal numerical backend and integration method from verify_c24a_intiv.py):
  1. Strict JSON parsing (rejects floats, duplicate keys, trailing garbage, bad schema,
     boolean schema_version, and mismatched decimal display).
  2. All 6 Zero-Defect All-Dimension Weighted Cosine-Gaussian Dominance gates (Gates 0..5, E == 0)
     in flint.arb ball arithmetic, including coth(pi) < 251/250 and 12-cell POS_LB > NEG_UB.
  3. Direct 2D rigorous integration of h*_Gauss(w_V; C) > 2 using FLINT's native
     Petras/Johansson complex-analytic integrator acb.integral (zero Taylor-in-delta expansion).
  4. 18 planted-error negative controls (all must be rejected), including proving that
     both the prior octic record and a high-precision reference decic witness fail at C_ub.

Zero assert statements (ast.Assert == 0).
"""

import json
import sys
import time
from pathlib import Path
from flint import arb, acb, ctx


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _reject_float(s: str):
    raise ValueError(f"Floating-point literal rejected in strict JSON: {s}")


def _reject_constant(s: str):
    raise ValueError(f"Non-finite constant rejected in strict JSON: {s}")


def _no_duplicate_keys(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key rejected: {k}")
        out[k] = v
    return out


def _reject_surrogates(obj):
    if isinstance(obj, str):
        for ch in obj:
            if 0xD800 <= ord(ch) <= 0xDFFF:
                raise ValueError(f"Unpaired UTF-16 surrogate code point rejected: U+{ord(ch):04X}")
    elif isinstance(obj, list):
        for item in obj:
            _reject_surrogates(item)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _reject_surrogates(k)
            _reject_surrogates(v)


def parse_strict_json(raw: str):
    try:
        obj = json.loads(
            raw,
            parse_float=_reject_float,
            parse_constant=_reject_constant,
            object_pairs_hook=_no_duplicate_keys,
        )
        _reject_surrogates(obj)
    except Exception as exc:
        raise ValueError(f"Strict JSON parse error: {exc}") from exc
    return obj


def validate_rat_pair(pair, name: str) -> tuple[int, int]:
    require(
        isinstance(pair, list) and len(pair) == 2
        and type(pair[0]) is int and type(pair[1]) is int
        and pair[1] > 0,
        f"Invalid exact rational pair for {name}: {pair}",
    )
    return (pair[0], pair[1])


def parse_exact_decimal_to_rat(dec_str: str) -> tuple[int, int]:
    require(isinstance(dec_str, str) and len(dec_str) > 0, "C_ub_decimal must be a nonempty string")
    if dec_str.startswith("-"):
        raise RuntimeError("C_ub_decimal must be positive")
    parts = dec_str.split(".")
    require(len(parts) in (1, 2), f"Invalid decimal string: {dec_str}")
    int_part = parts[0]
    frac_part = parts[1] if len(parts) == 2 else ""
    require(
        len(int_part) > 0
        and all("0" <= c <= "9" for c in int_part)
        and all("0" <= c <= "9" for c in frac_part),
        f"Non-ASCII-digit characters in C_ub_decimal: {dec_str}",
    )
    den = 10 ** len(frac_part)
    num = int(int_part + frac_part)
    return (num, den)


def load_and_check_certificate(raw_text: str) -> dict:
    cert = parse_strict_json(raw_text)
    require(isinstance(cert, dict), "Certificate root must be a JSON object")
    expected_fields = (
        "schema_version",
        "constant_id",
        "constant_name",
        "bound_type",
        "C_ub",
        "C_ub_decimal",
        "degree",
        "coeffs_even_monomials",
        "zero_defect_params",
        "benchmarks",
    )
    require(set(cert.keys()) == set(expected_fields), f"Unexpected schema keys: {set(cert.keys())}")
    require(type(cert["schema_version"]) is int and cert["schema_version"] == 1, "schema_version must be integer 1")
    require(cert["constant_id"] == "24a" and cert["bound_type"] == "upper", "Header mismatch")

    C_ub = validate_rat_pair(cert["C_ub"], "C_ub")
    dec_num, dec_den = parse_exact_decimal_to_rat(cert["C_ub_decimal"])
    require(C_ub[0] * dec_den == dec_num * C_ub[1], "C_ub_decimal does not match exact rational C_ub")

    deg = cert["degree"]
    require(type(deg) is int and deg >= 2 and deg % 2 == 0, "degree must be positive even int")
    coeffs_raw = cert["coeffs_even_monomials"]
    require(isinstance(coeffs_raw, list) and len(coeffs_raw) == deg // 2, "coeffs length mismatch")
    coeffs = [validate_rat_pair(p, f"c_{i+1}") for i, p in enumerate(coeffs_raw)]

    zd = cert["zero_defect_params"]
    require(isinstance(zd, dict), "zero_defect_params must be dict")
    for kname in ("k_intervals", "n_pos", "n_neg"):
        require(type(zd.get(kname)) is int and zd[kname] >= 1, f"{kname} must be positive int")

    bm = cert["benchmarks"]
    require(isinstance(bm, dict), "benchmarks must be dict")
    return {
        "C_ub": C_ub,
        "C_ub_decimal": cert["C_ub_decimal"],
        "coeffs": coeffs,
        "lambda": validate_rat_pair(zd["lambda"], "lambda"),
        "r_top": validate_rat_pair(zd["r_top"], "r_top"),
        "k_intervals": zd["k_intervals"],
        "n_pos": zd["n_pos"],
        "n_neg": zd["n_neg"],
        "prior_C": validate_rat_pair(bm["prior_tir_octic_C"], "prior_tir_octic_C"),
        "prior_octic": [validate_rat_pair(p, f"prior_c_{i+1}") for i, p in enumerate(bm["prior_tir_octic_coeffs"])],
        "ref_decic": [validate_rat_pair(p, f"decic_c_{i+1}") for i, p in enumerate(bm["reference_decic_coeffs"])],
    }


def rat_to_arb(r: tuple[int, int]) -> arb:
    return arb(r[0]) / arb(r[1])


def eval_V(s, coeffs):
    s2 = s * s
    res = 0
    p = s2
    for c in coeffs:
        res = res + c * p
        p = p * s2
    return res


def eval_V_dd(a, b, coeffs):
    """Exact polynomial divided difference (V(a) - V(b)) / (a - b) for even polynomial V."""
    a2 = a * a
    b2 = b * b
    D = len(coeffs)
    ap = [1]
    bp = [1]
    for _ in range(D - 1):
        ap.append(ap[-1] * a2)
        bp.append(bp[-1] * b2)
    res = 0
    for k, c in enumerate(coeffs, 1):
        term = 0
        for j in range(k):
            term = term + ap[j] * bp[k - 1 - j]
        res = res + c * term
    return (a + b) * res


def eval_secant_at_3(t_iv: arb, coeffs_arb: list[arb]) -> arb:
    """Exact evaluation of (V(3) - V(3 - t)) / t on t in [0, 6]."""
    u = arb(3) - t_iv
    u2 = u * u
    D = len(coeffs_arb)
    u2_pows = [arb(1)]
    nine_pows = [arb(1)]
    for _ in range(D - 1):
        u2_pows.append(u2_pows[-1] * u2)
        nine_pows.append(nine_pows[-1] * arb(9))
    acc = arb(0)
    for k, c in enumerate(coeffs_arb, 1):
        term = arb(0)
        for j in range(k):
            term = term + nine_pows[k - 1 - j] * u2_pows[j]
        acc = acc + c * term
    return (arb(6) - t_iv) * acc


def certify_pos_gt_neg_arb(r_iv: arb, beta_iv: arb, lam: arb, n_pos: int, n_neg: int) -> dict:
    """
    Certify POS_LB > NEG_UB for the weighted cosine-Gaussian dominance inequality
    on cell r_iv with upper slope bound beta_iv and coth(pi) < lam.
    """
    pi = arb.pi()
    z0_iv = pi / beta_iv
    if not (z0_iv > arb(3)):
        return {"passed": False, "reason": "z0 <= 3"}

    r_hi = arb(r_iv.upper())
    beta_hi = arb(beta_iv.upper())
    zmin_iv = arb(4) * r_hi * r_hi / (pi * pi)
    zmin_hi = arb(zmin_iv.upper())
    z0_lo = arb(z0_iv.lower())
    if not (zmin_hi < z0_lo):
        return {"passed": False, "reason": "zmin >= z0"}

    # Positive lobe lower bound via Riemann lower sum on [zmin_hi, z0_lo]
    dz_pos = (z0_lo - zmin_hi) / n_pos
    half_beta_hi = beta_hi / 2
    r2_hi = r_hi * r_hi
    pos_lo = arb(0)
    for k in range(n_pos):
        zL = zmin_hi + k * dz_pos
        zR = zmin_hi + (k + 1) * dz_pos
        if not (zR <= z0_lo):
            break
        ang_R = half_beta_hi * zR
        if not (ang_R < pi / 2):
            continue
        cos_lb = ang_R.cos()
        if not (cos_lb > 0):
            continue
        exp_lb = (-(r2_hi + zR * zR) / 2).exp()
        num_lb = zL - zmin_hi
        if not (num_lb > 0):
            continue
        den_ub = arb(3) + (arb(9) / 4) * zR
        pos_lo = pos_lo + cos_lb * exp_lb * (num_lb / den_ub) * dz_pos

    # Negative lobe upper bound on [z0_lo, 3*z0_hi]
    z0_hi = arb(z0_iv.upper())
    dz_neg = (arb(3) * z0_hi - z0_lo) / n_neg
    lam2 = lam * lam
    lam_over_3 = lam / 3
    neg_hi = arb(0)
    for k in range(n_neg):
        zL = z0_lo + k * dz_neg
        zR = z0_lo + (k + 1) * dz_neg
        th_box = half_beta_hi * zL.union(zR)
        cos_ub = abs(th_box.cos()).min(arb(1))
        pref_ub = lam_over_3 * zR
        tL = lam * zL
        g_lo = tL - (arb(1) + tL).log()
        require(bool(g_lo > 0), "g(tL) <= 0 in negative lobe")
        exp_ub = (-g_lo / lam2).exp()
        neg_hi = neg_hi + cos_ub * pref_ub * exp_ub * dz_neg

    # Tail upper bound on [5*z0_lo, +inf)
    z5 = arb(5) * z0_lo
    t5 = lam * z5
    g5 = t5 - (arb(1) + t5).log()
    require(bool(g5 > 0), "g(t5) <= 0 in tail")
    exp5_ub = (-g5 / lam2).exp()
    alpha = t5 / (lam * (arb(1) + t5))
    require(bool(alpha > 0), "alpha <= 0 in tail")
    tail_ub = lam_over_3 * exp5_ub * (z5 / alpha + arb(1) / (alpha * alpha))

    neg_tot = neg_hi + tail_ub
    passed = bool(pos_lo > neg_tot)
    ratio = pos_lo / neg_tot if neg_tot > 0 else arb(0)
    return {
        "passed": passed,
        "pos_lo": pos_lo,
        "neg_tot": neg_tot,
        "ratio": ratio,
    }


def certify_zero_defect_arb(
    coeffs_rat: list[tuple[int, int]],
    C_rat: tuple[int, int],
    lam_rat: tuple[int, int],
    r_top_rat: tuple[int, int],
    k_intervals: int,
    n_pos: int,
    n_neg: int,
) -> dict:
    """Certify all 5 Zero-Defect All-Dimension Weighted Cosine-Gaussian Dominance gates."""
    pi = arb.pi()
    half_pi = pi / 2
    pi_over_3 = pi / 3

    # Gate 0: coth(pi) < lam (via exp(2*pi) > (lam + 1)/(lam - 1))
    lam = rat_to_arb(lam_rat)
    e2pi = (arb(2) * pi).exp()
    coth_pi = (e2pi + 1) / (e2pi - 1)
    if not (coth_pi < lam):
        return {"certified": False, "reason": "coth(pi) >= lambda"}

    # Gate 1: C > 6
    if not (C_rat[0] > 6 * C_rat[1]):
        return {"certified": False, "reason": "C <= 6"}

    coeffs_arb = [rat_to_arb(r) for r in coeffs_rat]
    C_arb = rat_to_arb(C_rat)

    # Gate 2: Strict convexity V''(s) = sum_{k=1}^D 2k(2k-1) c_k s^{2k-2} > 0 on [-3, 3]
    # Certify via 2*c_1 + sum_{k>=2} 2k(2k-1) * min(0, c_k) * 9^{k-1} > 0
    vpp_min = arb(2) * coeffs_arb[0]
    nine_pow = arb(1)
    for k in range(2, len(coeffs_arb) + 1):
        nine_pow = nine_pow * arb(9)
        ck = coeffs_arb[k - 1]
        ck_lo = arb(ck.lower())
        if ck_lo < 0:
            vpp_min = vpp_min + arb(2 * k * (2 * k - 1)) * ck_lo * nine_pow
    if not (vpp_min > 0):
        return {"certified": False, "reason": "V''(s) not certified > 0 on [-3, 3]"}

    # Gate 3: Log-ratio cap V(3) <= pi/2
    V3 = eval_V(arb(3), coeffs_arb)
    if not (V3 <= half_pi):
        return {"certified": False, "reason": "V(3) > pi/2"}

    # Gate 4: r_max = 3*pi/C < pi/2 and beta_V(0) = (2C/pi)*V'(3) < pi/3
    r_max = arb(3) * pi / C_arb
    if not (r_max < half_pi):
        return {"certified": False, "reason": "r_max >= pi/2"}
    two_C_over_pi = arb(2) * C_arb / pi
    Vp3 = arb(0)
    for k, ck in enumerate(coeffs_arb, 1):
        Vp3 = Vp3 + arb(2 * k) * ck * (arb(3) ** (2 * k - 1))
    beta0 = two_C_over_pi * Vp3
    if not (beta0 < pi_over_3):
        return {"certified": False, "reason": "beta_V(0) >= pi/3"}

    # Gate 5: k_intervals covering of [0, 3*pi/C]
    r_top = rat_to_arb(r_top_rat)
    require(bool(r_top > r_max), "Need r_top > 3*pi/C")
    min_ratio = None
    cells_checked = 0
    for k in range(k_intervals):
        rL = r_top * k / k_intervals
        rR = r_top * (k + 1) / k_intervals
        if bool(rL >= r_max):
            continue
        tL = two_C_over_pi * rL
        if bool(tL >= arb(6)):
            continue
        tL_clamped = arb(tL.lower()).union(arb(tL.upper()).min(arb(6)))
        slope_iv = eval_secant_at_3(tL_clamped, coeffs_arb)
        if not (slope_iv > 0):
            return {"certified": False, "reason": f"Cell {k} unresolved/nonpositive secant slope"}
        beta_hi = two_C_over_pi * arb(slope_iv.upper())
        r_eff = arb(rL.lower()).union(arb(rR.upper()).min(arb(r_max.upper())))
        res = certify_pos_gt_neg_arb(r_eff, beta_hi, lam, n_pos=n_pos, n_neg=n_neg)
        if not res["passed"]:
            return {"certified": False, "reason": f"Cell {k} failed POS > NEG: {res.get('reason', '')}"}
        cells_checked += 1
        r_lo = arb(res["ratio"].lower())
        if min_ratio is None or bool(r_lo < min_ratio):
            min_ratio = r_lo

    require(cells_checked > 0, "No cells checked in Gate 5")
    return {
        "certified": True,
        "vpp_min": vpp_min,
        "V3": V3,
        "beta0": beta0,
        "cells_checked": cells_checked,
        "min_ratio": min_ratio,
    }


def certify_h_gauss_arb(
    coeffs_rat: list[tuple[int, int]],
    C_rat: tuple[int, int],
    rel_tol_outer: float = 1e-34,
    rel_tol_inner: float = 1e-36,
) -> dict:
    """
    Certify h*_Gauss(w_V; C) > 2 directly via FLINT's native complex-analytic
    2D Petras/Johansson integrator acb.integral (zero Taylor-in-delta expansion).
    """
    coeffs_acb = [acb(p) / acb(q) for p, q in coeffs_rat]
    C_acb = acb(C_rat[0]) / acb(C_rat[1])
    pi_acb = acb.pi()
    pi_2C = pi_acb / (2 * C_acb)
    C_pi = C_acb / pi_acb
    inv_sqrt2 = acb(1) / acb(2).sqrt()

    def Phi_acb(u):
        return acb("0.5") * (-u * inv_sqrt2).erfc()

    Z_half = acb.integral(lambda s, an: (-eval_V(s, coeffs_acb)).exp(), 0, 3, rel_tol=1e-40).real

    def inner_L(s1, t):
        s2 = -3 + (s1 + 3) * t
        diff = (s1 + 3) * (1 - t)
        u = -pi_2C * diff + C_pi * eval_V_dd(s1, s2, coeffs_acb)
        return (s1 + 3) * Phi_acb(u)

    def inner_R(s1, t):
        s2 = s1 + (3 - s1) * t
        diff = (3 - s1) * t
        u = -pi_2C * diff - C_pi * eval_V_dd(s1, s2, coeffs_acb)
        return (3 - s1) * Phi_acb(u)

    def outer_integrand(s1, an):
        intL = acb.integral(lambda t, a2: inner_L(s1, t), 0, 1, rel_tol=rel_tol_inner)
        intR = acb.integral(lambda t, a2: inner_R(s1, t), 0, 1, rel_tol=rel_tol_inner)
        return (-eval_V(s1, coeffs_acb)).exp() * (intL + intR)

    I_half = acb.integral(outer_integrand, 0, 3, rel_tol=rel_tol_outer)
    h_iv = (I_half / Z_half).real
    margin = h_iv - arb(2)
    return {
        "certified": bool(margin > 0),
        "strictly_below": bool(margin < 0),
        "Z_iv": arb(2) * Z_half,
        "h_iv": h_iv,
        "margin": margin,
    }


def execute_negative_controls_arb(data: dict, raw_json: str) -> tuple[int, int]:
    """Table-driven execution of 17 planted-error negative controls."""
    coeffs = data["coeffs"]
    C_ub = data["C_ub"]
    lam = data["lambda"]
    r_top = data["r_top"]
    k_int, n_pos, n_neg = data["k_intervals"], data["n_pos"], data["n_neg"]

    def must_fail_h(c_list, C_val, tol_o, tol_i):
        r = certify_h_gauss_arb(c_list, C_val, rel_tol_outer=tol_o, rel_tol_inner=tol_i)
        return (not r["certified"]) and r["strictly_below"], f"margin={r['margin']}"

    def must_fail_zd(c_list, C_val, lam_v=lam):
        r = certify_zero_defect_arb(c_list, C_val, lam_v, r_top, k_int, n_pos, n_neg)
        return (not r["certified"]), r.get("reason", "rejected")

    def must_fail_parse(fn):
        try:
            fn()
        except (ValueError, RuntimeError) as exc:
            return True, f"{type(exc).__name__}: {exc}"
        return False, "unexpectedly accepted"

    c_flip3 = list(coeffs)
    c_flip3[2] = (-c_flip3[2][0], c_flip3[2][1])
    c_trunc6 = list(coeffs[:-1]) + [(0, 1)]

    cases = [
        ("NC01_sub_record_C", lambda: must_fail_h(coeffs, (C_ub[0] - 1, C_ub[1]), 1e-30, 1e-32)),
        ("NC02_tir_octic_fails_at_C_ub", lambda: must_fail_h(data["prior_octic"], C_ub, 1e-25, 1e-27)),
        ("NC03_ref_decic_fails_at_C_ub", lambda: must_fail_h(data["ref_decic"], C_ub, 1e-30, 1e-32)),
        ("NC04_C_le_6", lambda: must_fail_zd(coeffs, (6, 1))),
        ("NC05_nonconvex_V", lambda: must_fail_zd([(-1, 100)] + coeffs[1:], C_ub)),
        ("NC06_V3_gt_half_pi", lambda: must_fail_zd([(1, 5)] + coeffs[1:], C_ub)),
        ("NC07_beta0_ge_pi_over_3", lambda: must_fail_zd([(1, 12)] + coeffs[1:], C_ub)),
        ("NC08_zero_defect_cell_fail", lambda: must_fail_zd([(39, 1000), (0, 1), (0, 1), (0, 1), (0, 1), (0, 1)], C_ub)),
        ("NC09_sign_flip_c3", lambda: must_fail_h(c_flip3, C_ub, 1e-18, 1e-20)),
        ("NC10_truncated_c6_zero", lambda: must_fail_h(c_trunc6, C_ub, 1e-30, 1e-32)),
        ("NC11_float_in_json", lambda: must_fail_parse(lambda: parse_strict_json('{"C_ub": 6.838}'))),
        ("NC12_duplicate_key_json", lambda: must_fail_parse(lambda: parse_strict_json('{"a": 1, "a": 2}'))),
        ("NC13_zero_denominator", lambda: must_fail_parse(lambda: validate_rat_pair([1, 0], "bad"))),
        ("NC14_trailing_garbage_json", lambda: must_fail_parse(lambda: parse_strict_json('{"a": 1} garbage'))),
        ("NC15_malformed_unicode_escape", lambda: must_fail_parse(lambda: parse_strict_json('{"a": "\\u+041"}'))),
        ("NC16_bool_schema_version", lambda: must_fail_parse(lambda: load_and_check_certificate(raw_json.replace('"schema_version": 1', '"schema_version": true')))),
        ("NC17_mismatched_decimal_str", lambda: must_fail_parse(lambda: load_and_check_certificate(raw_json.replace(data["C_ub_decimal"], "6.838")))),
        ("NC18_unpaired_surrogate_json", lambda: must_fail_parse(lambda: parse_strict_json('{"a": "\\uD800"}'))),
    ]

    rejected_count = 0
    for idx, (label, runner) in enumerate(cases, 1):
        ok, detail = runner()
        require(ok, f"NEGATIVE CONTROL FAILED (not rejected): {label}: {detail}")
        rejected_count += 1
        print(f"  [NC {idx:02d} REJECTED] {label}: {detail}")
    return rejected_count, len(cases)


def main() -> None:
    t0 = time.time()
    ctx.dps = 50
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "cert_c24a_deg12.json"
    raw = cert_path.read_text(encoding="utf-8")
    data = load_and_check_certificate(raw)

    print("=== Verifier 1 (python-flint Arb/Acb): Komlos Discrepancy C_24a ===")
    print(f"Certificate: {cert_path.name}")
    print(f"C_ub       : {data['C_ub'][0]} / {data['C_ub'][1]} = {data['C_ub_decimal']}")

    zd = certify_zero_defect_arb(
        data["coeffs"],
        data["C_ub"],
        data["lambda"],
        data["r_top"],
        data["k_intervals"],
        data["n_pos"],
        data["n_neg"],
    )
    require(zd["certified"], f"Zero-defect certification failed: {zd}")
    print(f"[PASS] Zero-Defect All-Dimension Dominance (E == 0): {zd['cells_checked']} cells, min POS/NEG ratio >= {zd['min_ratio']}")
    print(f"       V''_min >= {zd['vpp_min']}, V(3) = {zd['V3']}, beta_V(0) = {zd['beta0']}")

    hg = certify_h_gauss_arb(data["coeffs"], data["C_ub"], rel_tol_outer=1e-34, rel_tol_inner=1e-36)
    require(hg["certified"], f"h*_Gauss > 2 failed: {hg}")
    print(f"[PASS] h*_Gauss(w_V; C_ub) > 2 via direct 2D acb.integral:")
    print(f"       Z_V      = {hg['Z_iv']}")
    print(f"       h*_Gauss = {hg['h_iv']}")
    print(f"       margin   = {hg['margin']} > 0")

    print("--- Running 18 Negative Controls ---")
    nc_ok, nc_tot = execute_negative_controls_arb(data, raw)
    require(nc_ok == nc_tot and nc_tot >= 18, "Negative controls incomplete")
    print(f"[PASS] Negative controls rejected: {nc_ok}/{nc_tot}")
    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
