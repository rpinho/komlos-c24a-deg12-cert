#!/usr/bin/env python3
"""
Verifier 2 (Clean-Room Zero-Dep Pure-Python Stdlib Outward-Rounded Integer Intervals):
Independent verifier for the Komlos discrepancy constant C_24a upper bound certificate
cert_c24a_deg12.json.

Strict invariants:
  - Imports ONLY `sys` from the Python standard library (runs under `python3 -B -O -I -S`).
  - ZERO floats, ZERO float/math/decimal/fractions/json imports, ZERO `/` divisions.
  - ZERO `assert` statements (`ast.Assert == 0`); all checks use `require(...)`.
  - Built-in strict recursive-descent JSON parser rejecting floats, duplicate keys,
    non-finite constants, control chars, and trailing garbage.
  - Fixed-point outward-rounded integer interval arithmetic at scale S = 10^55.
  - Completely orthogonal integration method from Verifier 1 (Arb 2D acb.integral):
    Order-10 Taylor-in-delta analytical Gaussian moment reduction + high-order
    Taylor-corrected midpoint quadrature with exact Taylor-coefficient jets.
  - 18 planted-error negative controls (all must be rejected), including proving that
    both the prior octic record [Tir2026-24a-v2] and a high-precision reference decic
    (deg-10) witness fail at C_ub.
"""

import sys

PREC = 55
S = 10 ** PREC


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


# ---------------------------------------------------------------------------
# Strict Zero-Float Recursive-Descent JSON Parser (Pure Python, No Imports)
# ---------------------------------------------------------------------------

class StrictJSONParser:
    def __init__(self, text):
        self.s = text
        self.n = len(text)
        self.i = 0

    def skip_ws(self):
        while self.i < self.n and self.s[self.i] in " \t\r\n":
            self.i += 1

    def parse(self):
        self.skip_ws()
        val = self.parse_value()
        self.skip_ws()
        if self.i != self.n:
            raise ValueError(f"Trailing garbage at offset {self.i}")
        return val

    def parse_value(self):
        self.skip_ws()
        if self.i >= self.n:
            raise ValueError("Unexpected end of JSON")
        ch = self.s[self.i]
        if ch == "{":
            return self.parse_object()
        if ch == "[":
            return self.parse_array()
        if ch == '"':
            return self.parse_string()
        if ch == "-" or ("0" <= ch <= "9"):
            return self.parse_int()
        if self.s.startswith("true", self.i):
            self.i += 4
            return True
        if self.s.startswith("false", self.i):
            self.i += 5
            return False
        if self.s.startswith("null", self.i):
            self.i += 4
            return None
        raise ValueError(f"Unexpected token at offset {self.i}: {ch!r}")

    def parse_object(self):
        self.i += 1
        obj = {}
        self.skip_ws()
        if self.i < self.n and self.s[self.i] == "}":
            self.i += 1
            return obj
        while True:
            self.skip_ws()
            if self.i >= self.n or self.s[self.i] != '"':
                raise ValueError(f"Expected string key at offset {self.i}")
            key = self.parse_string()
            if key in obj:
                raise ValueError(f"Duplicate JSON key rejected: {key!r}")
            self.skip_ws()
            if self.i >= self.n or self.s[self.i] != ":":
                raise ValueError(f"Expected ':' at offset {self.i}")
            self.i += 1
            val = self.parse_value()
            obj[key] = val
            self.skip_ws()
            if self.i >= self.n:
                raise ValueError("Unterminated JSON object")
            if self.s[self.i] == "}":
                self.i += 1
                return obj
            if self.s[self.i] != ",":
                raise ValueError(f"Expected ',' or '}}' at offset {self.i}")
            self.i += 1

    def parse_array(self):
        self.i += 1
        arr = []
        self.skip_ws()
        if self.i < self.n and self.s[self.i] == "]":
            self.i += 1
            return arr
        while True:
            arr.append(self.parse_value())
            self.skip_ws()
            if self.i >= self.n:
                raise ValueError("Unterminated JSON array")
            if self.s[self.i] == "]":
                self.i += 1
                return arr
            if self.s[self.i] != ",":
                raise ValueError(f"Expected ',' or ']' at offset {self.i}")
            self.i += 1

    def parse_string(self):
        self.i += 1
        out = []
        while self.i < self.n:
            ch = self.s[self.i]
            if ch == '"':
                self.i += 1
                return "".join(out)
            if ord(ch) < 32:
                raise ValueError(f"Unescaped control char in string at offset {self.i}")
            if ch == "\\":
                self.i += 1
                if self.i >= self.n:
                    raise ValueError("Unterminated escape sequence")
                esc = self.s[self.i]
                if esc in '"\\/':
                    out.append(esc)
                elif esc == "b":
                    out.append("\b")
                elif esc == "f":
                    out.append("\f")
                elif esc == "n":
                    out.append("\n")
                elif esc == "r":
                    out.append("\r")
                elif esc == "t":
                    out.append("\t")
                elif esc == "u":
                    hx = self.s[self.i + 1 : self.i + 5]
                    if len(hx) != 4 or not all(c in "0123456789abcdefABCDEF" for c in hx):
                        raise ValueError("Invalid \\uXXXX hex escape")
                    cp = int(hx, 16)
                    self.i += 4
                    if 0xD800 <= cp <= 0xDBFF:
                        # High surrogate: must be followed by \uXXXX low surrogate
                        if self.s[self.i + 1 : self.i + 3] != "\\u":
                            raise ValueError("Unpaired high surrogate in JSON string")
                        hx2 = self.s[self.i + 3 : self.i + 7]
                        if len(hx2) != 4 or not all(c in "0123456789abcdefABCDEF" for c in hx2):
                            raise ValueError("Invalid low surrogate \\uXXXX hex escape")
                        cp2 = int(hx2, 16)
                        if not (0xDC00 <= cp2 <= 0xDFFF):
                            raise ValueError("Invalid low surrogate code unit")
                        full_cp = 0x10000 + ((cp - 0xD800) << 10) + (cp2 - 0xDC00)
                        out.append(chr(full_cp))
                        self.i += 6
                    elif 0xDC00 <= cp <= 0xDFFF:
                        raise ValueError("Unpaired low surrogate in JSON string")
                    else:
                        out.append(chr(cp))
                else:
                    raise ValueError(f"Invalid escape \\{esc}")
                self.i += 1
            else:
                out.append(ch)
                self.i += 1
        raise ValueError("Unterminated string")

    def parse_int(self):
        start = self.i
        if self.s[self.i] == "-":
            self.i += 1
        if self.i >= self.n or not ("0" <= self.s[self.i] <= "9"):
            raise ValueError(f"Invalid number at offset {start}")
        if self.s[self.i] == "0":
            self.i += 1
            if self.i < self.n and ("0" <= self.s[self.i] <= "9"):
                raise ValueError(f"Leading zero rejected at offset {start}")
        else:
            while self.i < self.n and ("0" <= self.s[self.i] <= "9"):
                self.i += 1
        if self.i < self.n and self.s[self.i] in ".eE":
            raise ValueError(f"Floating-point literal rejected at offset {start}")
        return int(self.s[start : self.i])


def parse_strict_json(raw):
    return StrictJSONParser(raw).parse()


def validate_rat_pair(pair, name):
    require(
        isinstance(pair, list)
        and len(pair) == 2
        and type(pair[0]) is int
        and type(pair[1]) is int
        and pair[1] > 0,
        f"Invalid exact rational pair for {name}: {pair}",
    )
    return (pair[0], pair[1])


def validate_cert(cert):
    require(isinstance(cert, dict), "Certificate root must be a JSON object")
    required_keys = {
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
    }
    require(set(cert.keys()) == required_keys, f"Unexpected schema keys: {set(cert.keys())}")
    require(type(cert["schema_version"]) is int and cert["schema_version"] == 1, "Unsupported schema_version")
    require(cert["constant_id"] == "24a", "Wrong constant_id")
    require(cert["bound_type"] == "upper", "Wrong bound_type")
    C_ub = validate_rat_pair(cert["C_ub"], "C_ub")
    dec_s = cert["C_ub_decimal"]
    require(isinstance(dec_s, str) and len(dec_s) > 0, "C_ub_decimal must be nonempty string")
    dot_parts = dec_s.split(".")
    require(len(dot_parts) in (1, 2), "Invalid C_ub_decimal format")
    ip = dot_parts[0]
    fp = dot_parts[1] if len(dot_parts) == 2 else ""
    require(len(ip) > 0 and all("0" <= c <= "9" for c in ip) and all("0" <= c <= "9" for c in fp), "Non-digit C_ub_decimal")
    dec_num = int(ip + fp)
    dec_den = 10 ** len(fp)
    require(C_ub[0] * dec_den == dec_num * C_ub[1], "C_ub_decimal does not match C_ub rational")
    deg = cert["degree"]
    require(type(deg) is int and deg >= 2 and deg % 2 == 0, "degree must be positive even int")
    coeffs_raw = cert["coeffs_even_monomials"]
    require(isinstance(coeffs_raw, list) and len(coeffs_raw) == deg // 2, "coeffs length mismatch")
    coeffs = [validate_rat_pair(p, f"c_{i + 1}") for i, p in enumerate(coeffs_raw)]

    zd = cert["zero_defect_params"]
    require(isinstance(zd, dict), "zero_defect_params must be dict")
    lam = validate_rat_pair(zd["lambda"], "lambda")
    r_top = validate_rat_pair(zd["r_top"], "r_top")
    k_intervals = zd["k_intervals"]
    n_pos = zd["n_pos"]
    n_neg = zd["n_neg"]
    require(type(k_intervals) is int and k_intervals >= 1, "k_intervals invalid")
    require(type(n_pos) is int and n_pos >= 1, "n_pos invalid")
    require(type(n_neg) is int and n_neg >= 1, "n_neg invalid")

    bm = cert["benchmarks"]
    require(isinstance(bm, dict), "benchmarks must be dict")
    prior_C = validate_rat_pair(bm["prior_tir_octic_C"], "prior_tir_octic_C")
    prior_octic = [validate_rat_pair(p, f"prior_c_{i + 1}") for i, p in enumerate(bm["prior_tir_octic_coeffs"])]
    ref_decic = [validate_rat_pair(p, f"decic_c_{i + 1}") for i, p in enumerate(bm["reference_decic_coeffs"])]

    return {
        "C_ub": C_ub,
        "C_ub_decimal": cert["C_ub_decimal"],
        "coeffs": coeffs,
        "lambda": lam,
        "r_top": r_top,
        "k_intervals": k_intervals,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "prior_C": prior_C,
        "prior_octic": prior_octic,
        "ref_decic": ref_decic,
    }


# ---------------------------------------------------------------------------
# Pure-Integer Outward-Rounded Interval Arithmetic at Scale S = 10^55
# ---------------------------------------------------------------------------

def div_floor(a, b):
    require(b > 0, "div_floor requires b > 0")
    return a // b


def div_ceil(a, b):
    require(b > 0, "div_ceil requires b > 0")
    return -((-a) // b)


def isqrt_floor(n):
    require(n >= 0, "isqrt_floor requires n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    while (x + 1) * (x + 1) <= n:
        x += 1
    while x * x > n:
        x -= 1
    require(x * x <= n < (x + 1) * (x + 1), "isqrt_floor postcondition failed")
    return x


def iv_rat(p, q=1):
    if q < 0:
        p, q = -p, -q
    require(q > 0, "iv_rat requires q != 0")
    return (div_floor(p * S, q), div_ceil(p * S, q))


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_scale_int(a, k):
    if k >= 0:
        return (a[0] * k, a[1] * k)
    return (a[1] * k, a[0] * k)


def iv_div_int(a, k):
    require(k != 0, "iv_div_int division by zero")
    if k > 0:
        return (div_floor(a[0], k), div_ceil(a[1], k))
    return (div_floor(-a[1], -k), div_ceil(-a[0], -k))


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = min(p1, p2, p3, p4)
    hi = max(p1, p2, p3, p4)
    return (div_floor(lo, S), div_ceil(hi, S))


def iv_sqr(a):
    if a[0] >= 0:
        return (div_floor(a[0] * a[0], S), div_ceil(a[1] * a[1], S))
    if a[1] <= 0:
        return (div_floor(a[1] * a[1], S), div_ceil(a[0] * a[0], S))
    m = max(-a[0], a[1])
    return (0, div_ceil(m * m, S))


def iv_div(a, b):
    require(b[0] > 0 or b[1] < 0, "iv_div denominator straddles zero")
    if b[0] > 0:
        q1 = div_floor(a[0] * S, b[0])
        q2 = div_floor(a[0] * S, b[1])
        q3 = div_floor(a[1] * S, b[0])
        q4 = div_floor(a[1] * S, b[1])
        r1 = div_ceil(a[0] * S, b[0])
        r2 = div_ceil(a[0] * S, b[1])
        r3 = div_ceil(a[1] * S, b[0])
        r4 = div_ceil(a[1] * S, b[1])
        return (min(q1, q2, q3, q4), max(r1, r2, r3, r4))
    return iv_div(iv_neg(a), iv_neg(b))


def iv_sqrt(a):
    require(a[0] >= 0, "iv_sqrt requires nonnegative interval")
    lo = isqrt_floor(a[0] * S)
    hi_sq = a[1] * S
    hi = isqrt_floor(hi_sq)
    if hi * hi < hi_sq:
        hi += 1
    return (lo, hi)


def iv_abs_max(a):
    return max(abs(a[0]), abs(a[1]))


def format_iv_val(v_int, digits=30, mode="floor"):
    sign = "-" if v_int < 0 else ""
    av = abs(v_int)
    shift = PREC - digits
    if shift > 0:
        div = 10 ** shift
        if (mode == "floor" and v_int >= 0) or (mode == "ceil" and v_int < 0):
            q = av // div
        else:
            q = (av + div - 1) // div
    else:
        q = av * (10 ** (-shift))
    p = 10 ** digits
    return f"{sign}{q // p}.{q % p:0{digits}d}"


def format_iv(a, digits=30):
    return f"[{format_iv_val(a[0], digits, 'floor')}, {format_iv_val(a[1], digits, 'ceil')}]"


ZERO_IV = (0, 0)
ONE_IV = (S, S)


# ---------------------------------------------------------------------------
# Transcendental Constants and Elementary Functions (Outward-Rounded)
# ---------------------------------------------------------------------------

def iv_atan_inv_int(m, terms):
    """Outward-rounded arctan(1/m) via alternating Taylor series."""
    m2 = m * m
    pow_m = m
    lo = 0
    hi = 0
    for k in range(terms):
        d = (2 * k + 1) * pow_m
        t_lo = div_floor(S, d)
        t_hi = div_ceil(S, d)
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        pow_m *= m2
    rem_hi = div_ceil(S, (2 * terms + 1) * pow_m)
    if terms % 2 == 0:
        hi += rem_hi
    else:
        lo -= rem_hi
    return (lo, hi)


def compute_pi():
    # Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)
    a5 = iv_atan_inv_int(5, 50)
    a239 = iv_atan_inv_int(239, 18)
    return iv_sub(iv_scale_int(a5, 16), iv_scale_int(a239, 4))


PI_IV = compute_pi()
TWO_PI_IV = iv_scale_int(PI_IV, 2)
HALF_PI_IV = iv_div_int(PI_IV, 2)
PI2_IV = iv_sqr(PI_IV)
SQRT_2PI_IV = iv_sqrt(TWO_PI_IV)
INV_SQRT_2PI_IV = iv_div(ONE_IV, SQRT_2PI_IV)


def iv_exp_point(x_int):
    """Outward-rounded exp(x_int / S) via range reduction x = 2^m * y, |y| <= 1/8."""
    if x_int == 0:
        return ONE_IV
    m = 0
    y_lo = x_int
    y_hi = x_int
    lim = S // 8
    while max(abs(y_lo), abs(y_hi)) > lim:
        y_lo = div_floor(y_lo, 2)
        y_hi = div_ceil(y_hi, 2)
        m += 1
    y_iv = (y_lo, y_hi)
    # Series sum_{k=0}^{N-1} y^k / k! with N = 40: (1/8)^40 / 40! < 10^-84 << 10^-55
    N = 40
    term = ONE_IV
    acc = ONE_IV
    for k in range(1, N):
        term = iv_div_int(iv_mul(term, y_iv), k)
        acc = iv_add(acc, term)
    # Remainder bound: |R_N| <= 2 * |y|^N / N! (since |y| <= 1/8 < 1/2)
    y_abs = max(abs(y_lo), abs(y_hi))
    num = S
    fact = 1
    for k in range(1, N + 1):
        num = div_ceil(num * y_abs, S)
        fact *= k
    rem = div_ceil(2 * num, fact)
    res = (max(0, acc[0] - rem), acc[1] + rem)
    for _ in range(m):
        res = iv_sqr(res)
    return res


def iv_exp(x):
    # exp is strictly increasing
    lo = iv_exp_point(x[0])[0]
    hi = iv_exp_point(x[1])[1]
    return (lo, hi)


def compute_log2():
    # log(2) = 2 * sum_{k=0}^{N-1} 1 / ((2k+1) * 3^(2k+1))
    N = 70
    pow3 = 3
    lo = 0
    hi = 0
    for k in range(N):
        d = (2 * k + 1) * pow3
        lo += div_floor(2 * S, d)
        hi += div_ceil(2 * S, d)
        pow3 *= 9
    # Tail: sum_{k>=N} 2 / ((2k+1) * 3^(2k+1)) <= (2 / ((2N+1) * 3^(2N+1))) * (9/8)
    rem = div_ceil(9 * S, 4 * (2 * N + 1) * pow3)
    return (lo, hi + rem)


LOG2_IV = compute_log2()


def iv_log_point(x_int):
    """Outward-rounded log(x_int / S) for x_int > 0."""
    require(x_int > 0, "iv_log_point requires x > 0")
    k2 = 0
    y_lo = x_int
    y_hi = x_int
    # Reduce y into [3/4, 3/2]
    lo_lim = (3 * S) // 4
    hi_lim = (3 * S) // 2
    while y_lo > hi_lim:
        y_lo = div_floor(y_lo, 2)
        y_hi = div_ceil(y_hi, 2)
        k2 += 1
    while y_hi < lo_lim:
        y_lo *= 2
        y_hi *= 2
        k2 -= 1
    # z = (y - 1) / (y + 1), |z| <= 1/5
    y_iv = (y_lo, y_hi)
    z_iv = iv_div(iv_sub(y_iv, ONE_IV), iv_add(y_iv, ONE_IV))
    z2_iv = iv_sqr(z_iv)
    N = 55
    p_iv = z_iv
    acc = ZERO_IV
    for j in range(N):
        acc = iv_add(acc, iv_div_int(p_iv, 2 * j + 1))
        p_iv = iv_mul(p_iv, z2_iv)
    # Remainder: |sum_{j>=N} z^(2j+1)/(2j+1)| <= |z|^(2N+1) / ((2N+1)*(1 - |z|^2))
    z_abs = iv_abs_max(z_iv)
    p_abs = S
    for _ in range(2 * N + 1):
        p_abs = div_ceil(p_abs * z_abs, S)
    z2_abs = div_ceil(z_abs * z_abs, S)
    denom_lo = S - z2_abs
    require(denom_lo > 0, "log reduction failed")
    rem = div_ceil(p_abs * S, (2 * N + 1) * denom_lo)
    log_y = iv_scale_int((acc[0] - rem, acc[1] + rem), 2)
    return iv_add(log_y, iv_scale_int(LOG2_IV, k2))


def iv_log(x):
    require(x[0] > 0, "iv_log requires positive interval")
    return (iv_log_point(x[0])[0], iv_log_point(x[1])[1])


def iv_cos_point(x_int):
    """Outward-rounded cos(x_int / S) for |x| <= 5*pi."""
    x_iv = (x_int, x_int)
    x2_iv = iv_sqr(x_iv)
    # Series sum_{k=0}^{N-1} (-1)^k x^(2k) / (2k)! with N = 45: (16)^90 / 90! < 10^-30?
    # Use range reduction x -> x / 2^m until |x| <= 1/4, then double-angle cos(2t) = 2*cos^2(t) - 1!
    m = 0
    y_lo = x_int
    y_hi = x_int
    lim = S // 4
    while max(abs(y_lo), abs(y_hi)) > lim:
        y_lo = div_floor(y_lo, 2)
        y_hi = div_ceil(y_hi, 2)
        m += 1
    y2_iv = iv_sqr((y_lo, y_hi))
    N = 32
    term = ONE_IV
    acc = ONE_IV
    for k in range(1, N):
        term = iv_div_int(iv_mul(term, y2_iv), (2 * k - 1) * (2 * k))
        if k % 2 == 1:
            acc = iv_sub(acc, term)
        else:
            acc = iv_add(acc, term)
    # Alternating series with decreasing terms since |y| <= 1/4: |R_N| <= |next term|
    y2_abs = y2_iv[1]
    rem = S
    for k in range(1, N + 1):
        rem = div_ceil(rem * y2_abs, S * (2 * k - 1) * (2 * k))
    c_iv = (max(-S, acc[0] - rem), min(S, acc[1] + rem))
    for _ in range(m):
        c2 = iv_sqr(c_iv)
        c_iv = iv_sub(iv_scale_int(c2, 2), ONE_IV)
        c_iv = (max(-S, c_iv[0]), min(S, c_iv[1]))
    return c_iv


def iv_cos_monotone_0_pi(x_iv):
    require(x_iv[0] >= 0 and x_iv[1] <= PI_IV[0], "iv_cos_monotone_0_pi domain violation")
    return (iv_cos_point(x_iv[1])[0], iv_cos_point(x_iv[0])[1])


def iv_neg_cos_lobe_ub(thL_iv, thR_iv):
    """Upper bound on |cos(theta)| = -cos(theta) for [thL, thR] subset [pi/2, 3*pi/2]."""
    cL = iv_neg(iv_cos_point(thL_iv[0]))[1]
    cR = iv_neg(iv_cos_point(thR_iv[1]))[1]
    if thL_iv[0] <= PI_IV[1] and thR_iv[1] >= PI_IV[0]:
        return S
    return min(S, max(0, cL, cR))


def iv_int_gauss_point(u_int):
    """
    Outward-rounded I(u) = int_0^u exp(-t^2 / 2) dt for |u| <= 4.
    Uses alternating Taylor series: I(u) = sum_{k=0}^{N-1} (-1)^k u^(2k+1) / (2^k * k! * (2k+1)).
    """
    if u_int == 0:
        return ZERO_IV
    sgn = 1 if u_int > 0 else -1
    a_int = abs(u_int)
    a_iv = (a_int, a_int)
    a2_iv = iv_sqr(a_iv)
    # Need (a^2/2)^N / N! << 10^-55. For a <= 4, a^2/2 <= 8; N = 105 gives 8^105 / 105! < 10^-73!
    N = 105
    p_iv = a_iv  # holds a^(2k+1) / (2^k * k!)
    acc = ZERO_IV
    for k in range(N):
        t_iv = iv_div_int(p_iv, 2 * k + 1)
        if k % 2 == 0:
            acc = iv_add(acc, t_iv)
        else:
            acc = iv_sub(acc, t_iv)
        p_iv = iv_div_int(iv_mul(p_iv, a2_iv), 2 * (k + 1))
    # For alternating series, once a^2 / (2*(N+1)) < 1 (here 8/106 < 1), remainder <= |next term|
    require(a2_iv[1] < 2 * (N + 1) * S, "Gaussian integral series tail not decreasing")
    rem = iv_div_int(p_iv, 2 * N + 1)[1]
    res = (acc[0] - rem, acc[1] + rem)
    return res if sgn == 1 else iv_neg(res)


def iv_phi_pdf(u):
    u2_half = iv_div_int(iv_sqr(u), 2)
    return iv_mul(INV_SQRT_2PI_IV, iv_exp(iv_neg(u2_half)))


def iv_Phi_point(u_int):
    ig = iv_int_gauss_point(u_int)
    return iv_add(iv_rat(1, 2), iv_mul(INV_SQRT_2PI_IV, ig))


def iv_Phi(u):
    # Phi is strictly increasing
    return (iv_Phi_point(u[0])[0], iv_Phi_point(u[1])[1])


def iv_G(u):
    # Antiderivative of Phi: G(u) = u * Phi(u) + phi(u). Strictly increasing since G'(u) = Phi(u) > 0!
    lo = iv_add(iv_mul((u[0], u[0]), iv_Phi_point(u[0])), iv_phi_pdf((u[0], u[0])))[0]
    hi = iv_add(iv_mul((u[1], u[1]), iv_Phi_point(u[1])), iv_phi_pdf((u[1], u[1])))[1]
    return (lo, hi)


# ---------------------------------------------------------------------------
# Exact Taylor-Coefficient Jets (Length jlen: f[d] = f^(d)(s) / d!)
# ---------------------------------------------------------------------------

def jet_const(c_iv, jlen):
    return [c_iv] + [ZERO_IV] * (jlen - 1)


def jet_linear(a_iv, b_iv, jlen):
    res = [ZERO_IV] * jlen
    res[0] = a_iv
    if jlen > 1:
        res[1] = b_iv
    return res


def jet_add(A, B):
    return [iv_add(a, b) for a, b in zip(A, B)]


def jet_sub(A, B):
    return [iv_sub(a, b) for a, b in zip(A, B)]


def jet_scale_iv(A, c_iv):
    return [iv_mul(a, c_iv) for a in A]


def jet_scale_int(A, m):
    return [iv_scale_int(a, m) for a in A]


def jet_mul(A, B):
    n = len(A)
    out = [ZERO_IV] * n
    for i in range(n):
        acc = ZERO_IV
        for j in range(i + 1):
            acc = iv_add(acc, iv_mul(A[j], B[i - j]))
        out[i] = acc
    return out


def jet_exp(V_jet):
    n = len(V_jet)
    E = [ZERO_IV] * n
    E[0] = iv_exp(V_jet[0])
    for k in range(1, n):
        acc = ZERO_IV
        for j in range(1, k + 1):
            acc = iv_add(acc, iv_mul(iv_scale_int(V_jet[j], j), E[k - j]))
        E[k] = iv_div_int(acc, k)
    return E


def jet_gauss_affine(u0_iv, alpha_iv, jlen):
    """
    Exact Taylor jets of phi(u(s)), Phi(u(s)), G(u(s)) where u(s) = u0 + alpha*(s - s0).
    Uses phi'(u) = -u*phi(u), Phi'(u) = phi(u), G'(u) = Phi(u).
    """
    phi_j = [ZERO_IV] * jlen
    Phi_j = [ZERO_IV] * jlen
    G_j = [ZERO_IV] * jlen

    phi_j[0] = iv_phi_pdf(u0_iv)
    Phi_j[0] = iv_Phi(u0_iv)
    G_j[0] = iv_G(u0_iv)

    if jlen > 1:
        a_u0 = iv_mul(alpha_iv, u0_iv)
        a2 = iv_sqr(alpha_iv)
        phi_j[1] = iv_neg(iv_mul(a_u0, phi_j[0]))
        Phi_j[1] = iv_mul(alpha_iv, phi_j[0])
        G_j[1] = iv_mul(alpha_iv, Phi_j[0])
        for k in range(1, jlen - 1):
            # (k+1)*phi[k+1] = -alpha*u0*phi[k] - alpha^2*phi[k-1]
            t1 = iv_mul(a_u0, phi_j[k])
            t2 = iv_mul(a2, phi_j[k - 1])
            phi_j[k + 1] = iv_div_int(iv_neg(iv_add(t1, t2)), k + 1)
            Phi_j[k + 1] = iv_div_int(iv_mul(alpha_iv, phi_j[k]), k + 1)
            G_j[k + 1] = iv_div_int(iv_mul(alpha_iv, Phi_j[k]), k + 1)
    return phi_j, Phi_j, G_j


def jet_neg_V(s_iv, coeffs_iv, jlen):
    """Exact Taylor jet of -V(s) = -sum_{k=1}^D c_k s^{2k}."""
    s_j = jet_linear(s_iv, ONE_IV, jlen)
    s2_j = jet_mul(s_j, s_j)
    p_j = s2_j
    acc = [ZERO_IV] * jlen
    for ck in coeffs_iv:
        if ck != ZERO_IV:
            acc = jet_add(acc, jet_scale_iv(p_j, ck))
        p_j = jet_mul(p_j, s2_j)
    return [iv_neg(x) for x in acc]


def midpoint_weights(h_iv, jlen):
    """
    For even-degree Taylor-corrected midpoint rule on [m - h/2, m + h/2]:
      int_{m-h/2}^{m+h/2} f(s) ds = sum_{k=0, even}^{2p-2} f[k] * 2*(h/2)^(k+1)/(k+1)
                                   + f_box[2p] * 2*(h/2)^(2p+1)/(2p+1),
    where jlen = 2p + 1 (odd).
    """
    require(jlen >= 3 and jlen % 2 == 1, "jlen must be odd >= 3")
    half_h = iv_div_int(h_iv, 2)
    h2 = iv_sqr(half_h)
    w = []
    pow_odd = half_h
    for k in range(0, jlen, 2):
        w.append(iv_div_int(iv_scale_int(pow_odd, 2), k + 1))
        pow_odd = iv_mul(pow_odd, h2)
    return w


def midpoint_panel_enclosure(fM, fB, weights):
    acc = ZERO_IV
    n_even = len(weights)
    for idx in range(n_even - 1):
        acc = iv_add(acc, iv_mul(fM[2 * idx], weights[idx]))
    acc = iv_add(acc, iv_mul(fB[2 * (n_even - 1)], weights[n_even - 1]))
    return acc


# ---------------------------------------------------------------------------
# PART I: Zero-Defect All-Dimension Weighted Cosine-Gaussian Dominance (E == 0)
# ---------------------------------------------------------------------------

def eval_secant_slope_at_3(t_iv, coeffs_iv):
    """Exact polynomial evaluation of (V(3) - V(3 - t)) / t on t in [0, 6]."""
    six_m_t = iv_sub(iv_rat(6, 1), t_iv)
    u_iv = iv_sub(iv_rat(3, 1), t_iv)
    u2_iv = iv_sqr(u_iv)
    D = len(coeffs_iv)
    u2_pows = [ONE_IV]
    nine_pows = [1]
    for _ in range(D - 1):
        u2_pows.append(iv_mul(u2_pows[-1], u2_iv))
        nine_pows.append(nine_pows[-1] * 9)
    acc = ZERO_IV
    for k, ck in enumerate(coeffs_iv, 1):
        if ck == ZERO_IV:
            continue
        term = ZERO_IV
        for j in range(k):
            term = iv_add(term, iv_scale_int(u2_pows[j], nine_pows[k - 1 - j]))
        acc = iv_add(acc, iv_mul(ck, term))
    return iv_mul(six_m_t, acc)


def certify_pos_gt_neg_point(r_iv, beta_iv, lam_iv, n_pos=96, n_neg=96):
    z0_iv = iv_div(PI_IV, beta_iv)
    if z0_iv[0] <= 3 * S:
        return {"passed": False, "reason": "z0 <= 3"}

    r_hi_iv = (r_iv[1], r_iv[1])
    beta_hi_iv = (beta_iv[1], beta_iv[1])
    r2_hi_iv = iv_sqr(r_hi_iv)
    zmin_iv = iv_div(iv_scale_int(r2_hi_iv, 4), PI2_IV)
    zmin_hi = zmin_iv[1]
    z0_lo = z0_iv[0]
    if zmin_hi >= z0_lo:
        return {"passed": False, "reason": "zmin >= z0"}

    span_lo = z0_lo - zmin_hi
    dz_lo = div_floor(span_lo, n_pos)
    pos_lo = 0
    half_beta_hi = iv_div_int(beta_hi_iv, 2)
    nine_quarters = iv_rat(9, 4)
    three_iv = iv_rat(3, 1)

    for k in range(n_pos):
        zL_int = zmin_hi + k * dz_lo
        zR_int = zmin_hi + (k + 1) * dz_lo
        if zR_int > z0_lo:
            break
        ang_R = iv_mul(half_beta_hi, (zR_int, zR_int))
        if ang_R[1] >= HALF_PI_IV[0]:
            continue
        cos_lo = iv_cos_monotone_0_pi((ang_R[1], ang_R[1]))[0]
        if cos_lo <= 0:
            continue
        arg_exp = iv_neg(iv_div_int(iv_add(r2_hi_iv, iv_sqr((zR_int, zR_int))), 2))
        exp_lo = iv_exp(arg_exp)[0]
        num_lo = zL_int - zmin_hi
        if num_lo <= 0:
            continue
        den_hi = iv_add(three_iv, iv_mul(nine_quarters, (zR_int, zR_int)))[1]
        frac_lo = div_floor(num_lo * S, den_hi)
        val_lo = div_floor(div_floor(cos_lo * exp_lo, S) * frac_lo, S)
        pos_lo += div_floor(val_lo * dz_lo, S)

    lam2_iv = iv_sqr(lam_iv)
    lam_over_3 = iv_div_int(lam_iv, 3)
    z0_hi = z0_iv[1]
    three_z0_hi = 3 * z0_hi
    dz_neg_hi = div_ceil(three_z0_hi - z0_lo, n_neg)
    neg_hi = 0

    for k in range(n_neg):
        zL_int = z0_lo + k * dz_neg_hi
        zR_int = z0_lo + (k + 1) * dz_neg_hi
        thL_iv = iv_mul(half_beta_hi, (zL_int, zL_int))
        thR_iv = iv_mul(half_beta_hi, (zR_int, zR_int))
        if thL_iv[0] >= HALF_PI_IV[1] and thR_iv[1] <= iv_scale_int(HALF_PI_IV, 3)[0]:
            cos_ub = iv_neg_cos_lobe_ub(thL_iv, thR_iv)
        else:
            cos_ub = S
        pref_ub = iv_mul(lam_over_3, (zR_int, zR_int))[1]
        tL_iv = iv_mul(lam_iv, (zL_int, zL_int))
        g_lo = iv_sub(tL_iv, iv_log(iv_add(ONE_IV, tL_iv)))[0]
        require(g_lo > 0, "g(tL) <= 0 in negative lobe")
        exp_ub = iv_exp(iv_neg(iv_div((g_lo, g_lo), lam2_iv)))[1]
        val_ub = div_ceil(div_ceil(cos_ub * pref_ub, S) * exp_ub, S)
        neg_hi += div_ceil(val_ub * dz_neg_hi, S)

    z5_iv = (5 * z0_lo, 5 * z0_lo)
    t5_iv = iv_mul(lam_iv, z5_iv)
    g5_lo = iv_sub(t5_iv, iv_log(iv_add(ONE_IV, t5_iv)))[0]
    require(g5_lo > 0, "g(t5) <= 0 in tail")
    exp5_ub = iv_exp(iv_neg(iv_div((g5_lo, g5_lo), lam2_iv)))[1]
    alpha_iv = iv_div(t5_iv, iv_mul(lam_iv, iv_add(ONE_IV, t5_iv)))
    require(alpha_iv[0] > 0, "alpha <= 0 in tail")
    alpha_lo_iv = (alpha_iv[0], alpha_iv[0])
    z5_over_a = iv_div(z5_iv, alpha_lo_iv)[1]
    inv_a2 = iv_div(ONE_IV, iv_sqr(alpha_lo_iv))[1]
    tail_ub = div_ceil(div_ceil(lam_over_3[1] * exp5_ub, S) * (z5_over_a + inv_a2), S)

    neg_total_hi = neg_hi + tail_ub
    return {
        "pos_lo": pos_lo,
        "neg_hi": neg_total_hi,
        "passed": pos_lo > neg_total_hi,
    }


def certify_zero_defect(coeffs_rat, C_rat, lam_rat, r_top_rat, k_intervals=12, n_pos=96, n_neg=96):
    # Gate 0: coth(pi) < lambda
    lam_iv = iv_rat(lam_rat[0], lam_rat[1])
    e2pi_iv = iv_exp(TWO_PI_IV)
    coth_pi_iv = iv_div(iv_add(e2pi_iv, ONE_IV), iv_sub(e2pi_iv, ONE_IV))
    if not (coth_pi_iv[1] < lam_iv[0]):
        return {"certified": False, "reason": "coth(pi) >= lambda"}

    # Gate 1: C > 6
    if not (C_rat[0] > 6 * C_rat[1]):
        return {"certified": False, "reason": "C <= 6"}

    coeffs_iv = [iv_rat(p, q) for p, q in coeffs_rat]
    C_iv = iv_rat(C_rat[0], C_rat[1])

    # Gate 2: Strict convexity V''(s) > 0 on [-3, 3]
    vpp_min_lo = 2 * coeffs_iv[0][0]
    nine_pow = 1
    for k in range(2, len(coeffs_iv) + 1):
        nine_pow *= 9
        ck_neg = min(0, coeffs_iv[k - 1][0])
        vpp_min_lo += 2 * k * (2 * k - 1) * ck_neg * nine_pow
    if vpp_min_lo <= 0:
        return {"certified": False, "reason": "V''(s) not certified > 0 on [-3, 3]"}

    # Gate 3: V(3) <= pi/2
    V3_iv = ZERO_IV
    nine_pow = 1
    for ck in coeffs_iv:
        nine_pow *= 9
        V3_iv = iv_add(V3_iv, iv_scale_int(ck, nine_pow))
    if not (V3_iv[1] <= HALF_PI_IV[0]):
        return {"certified": False, "reason": "V(3) > pi/2"}

    # Gate 4: r_max < pi/2 and beta_V(0) < pi/3
    r_max_iv = iv_div(iv_scale_int(PI_IV, 3), C_iv)
    if not (r_max_iv[1] < HALF_PI_IV[0]):
        return {"certified": False, "reason": "r_max >= pi/2"}
    two_C_over_pi = iv_div(iv_scale_int(C_iv, 2), PI_IV)
    Vp3_iv = ZERO_IV
    pow3 = 3
    for k, ck in enumerate(coeffs_iv, 1):
        Vp3_iv = iv_add(Vp3_iv, iv_scale_int(ck, 2 * k * pow3))
        pow3 *= 9
    beta0_iv = iv_mul(two_C_over_pi, Vp3_iv)
    pi_over_3 = iv_div_int(PI_IV, 3)
    if not (beta0_iv[1] < pi_over_3[0]):
        return {"certified": False, "reason": "beta_V(0) >= pi/3"}

    # Gate 5: k_intervals covering of [0, 3*pi/C]
    r_top_num, r_top_den = r_top_rat
    r_top_iv = iv_rat(r_top_num, r_top_den)
    require(r_top_iv[0] > r_max_iv[1], "Need r_top > 3*pi/C")

    min_ratio_x10000 = None
    cells_checked = 0
    for k in range(k_intervals):
        rL_iv = iv_rat(k * r_top_num, k_intervals * r_top_den)
        rR_iv = iv_rat((k + 1) * r_top_num, k_intervals * r_top_den)
        if rL_iv[0] >= r_max_iv[1]:
            continue
        tL_iv = iv_mul(two_C_over_pi, rL_iv)
        if tL_iv[0] >= 6 * S:
            continue
        tL_clamped = (tL_iv[0], min(tL_iv[1], 6 * S))
        slope_iv = eval_secant_slope_at_3(tL_clamped, coeffs_iv)
        if slope_iv[0] <= 0:
            return {"certified": False, "reason": f"Cell {k} unresolved/nonpositive secant slope", "cell": k}
        beta_hi_iv = iv_mul(two_C_over_pi, (max(0, slope_iv[0]), slope_iv[1]))
        r_eff = (rL_iv[0], min(rR_iv[1], r_max_iv[1]))
        res = certify_pos_gt_neg_point(r_eff, beta_hi_iv, lam_iv, n_pos=n_pos, n_neg=n_neg)
        if not res["passed"]:
            return {"certified": False, "reason": f"Cell {k} failed POS > NEG", "cell": k}
        cells_checked += 1
        ratio_x10000 = (res["pos_lo"] * 10000) // max(1, res["neg_hi"])
        if min_ratio_x10000 is None or ratio_x10000 < min_ratio_x10000:
            min_ratio_x10000 = ratio_x10000

    require(cells_checked > 0, "No cells checked in Gate 5")
    return {
        "certified": True,
        "vpp_min_lo": vpp_min_lo,
        "V3_iv": V3_iv,
        "beta0_iv": beta0_iv,
        "cells_checked": cells_checked,
        "min_ratio_x10000": min_ratio_x10000,
    }


# ---------------------------------------------------------------------------
# PART II: Order-10 Taylor-in-Delta Gaussian Moment Expansion for h*_Gauss
# ---------------------------------------------------------------------------

def build_deriv_polys(max_k):
    """
    Compute exact interval coefficients of ((-1)^(k-1) / k!) * H_{k-1}(u) for k = 1..max_k,
    where H_0 = 1, H_1 = u, H_{n+1} = u*H_n - n*H_{n-1}.
    """
    H = [[1], [0, 1]]
    for n in range(1, max_k):
        prev = H[n]
        prev2 = H[n - 1]
        cur = [0] * (n + 2)
        for i, c in enumerate(prev):
            cur[i + 1] += c
        for i, c in enumerate(prev2):
            cur[i] -= n * c
        H.append(cur)
    out = {}
    fact = 1
    for k in range(1, max_k + 1):
        fact *= k
        sgn = 1 if (k - 1) % 2 == 0 else -1
        out[k] = [iv_rat(sgn * c, fact) if c != 0 else ZERO_IV for c in H[k - 1]]
    return out


DERIV_POLYS_IV = build_deriv_polys(10)


def poly_jet_mul(P, Q, jlen):
    nP, nQ = len(P), len(Q)
    out = [[ZERO_IV] * jlen for _ in range(nP + nQ - 1)]
    for i in range(nP):
        Pi = P[i]
        # Skip identically zero polynomial coefficients for speed
        if all(x == ZERO_IV for x in Pi):
            continue
        for j in range(nQ):
            Qj = Q[j]
            if all(x == ZERO_IV for x in Qj):
                continue
            prod = jet_mul(Pi, Qj)
            dst = out[i + j]
            for d in range(jlen):
                dst[d] = iv_add(dst[d], prod[d])
    return out


def gauss_moment_jets(a_jet, b_jet, phi_a, Phi_a, phi_b, Phi_b, M, jlen):
    """
    Exact jets of I_m(s) = int_{a(s)}^{b(s)} u^m * phi(u) du for m = 0..M.
    Avoids upward-recurrence m!! blowup completely:
      - Value entry I_m[0] via stable BACKWARD recurrence from M_top = M + 80:
          I_{m-2}[0] = (I_m[0] + b_0^(m-1)*phi(b_0) - a_0^(m-1)*phi(a_0)) / (m - 1),
        seeded with the rigorous trivial enclosure |I_m| <= |b_0 - a_0| * max(|a_0|, |b_0|)^m * phi(0).
      - Derivative entries I_m[d] (d >= 1) via Fundamental Theorem of Calculus:
          I_m'(s) = b'(s) * b(s)^m * phi(b(s)) - a'(s) * a(s)^m * phi(a(s)),
        so I_m[d] = (b'[0] * (b^m * phi_b)[d-1] - a'[0] * (a^m * phi_a)[d-1]) / d
        (since a(s), b(s) are affine in s: a'(s) = a_jet[1], b'(s) = b_jet[1] are constants).
    """
    I = [[ZERO_IV] * jlen for _ in range(M + 1)]
    # Exact I_0 and I_1 values
    I0_val = iv_sub(Phi_b[0], Phi_a[0])
    I[0][0] = I0_val
    if M >= 1:
        I[1][0] = iv_sub(phi_a[0], phi_b[0])

    # Backward recurrence for scalar I_m[0] (m = 2..M)
    if M >= 2:
        a0 = a_jet[0]
        b0 = b_jet[0]
        phi_a0 = phi_a[0]
        phi_b0 = phi_b[0]
        M_top = M + 80
        # Precompute scalar powers a0^k and b0^k for k = 0..M_top
        a0_pows = [ONE_IV]
        b0_pows = [ONE_IV]
        for _ in range(M_top):
            a0_pows.append(iv_mul(a0_pows[-1], a0))
            b0_pows.append(iv_mul(b0_pows[-1], b0))
        width_ub = iv_abs_max(iv_sub(b0, a0))
        u_max = max(iv_abs_max(a0), iv_abs_max(b0))
        # Seed I_{M_top} and I_{M_top - 1}
        I_val = [ZERO_IV] * (M_top + 1)
        for m_seed in (M_top - 1, M_top):
            # |I_m| <= width_ub * u_max^m * phi(0)
            um_ub = S
            for _ in range(m_seed):
                um_ub = div_ceil(um_ub * u_max, S)
            bnd = div_ceil(div_ceil(width_ub * um_ub, S) * INV_SQRT_2PI_IV[1], S)
            I_val[m_seed] = (-bnd, bnd)
        for m in range(M_top, 1, -1):
            # I_{m-2} = (I_m + b0^(m-1)*phi_b0 - a0^(m-1)*phi_a0) / (m - 1)
            tb = iv_mul(b0_pows[m - 1], phi_b0)
            ta = iv_mul(a0_pows[m - 1], phi_a0)
            I_val[m - 2] = iv_div_int(iv_sub(iv_add(I_val[m], tb), ta), m - 1)
        for m in range(2, M + 1):
            I[m][0] = I_val[m]

    # Derivative entries I_m[d] (d = 1..jlen-1) via FTC
    if jlen > 1:
        a_prime = a_jet[1]
        b_prime = b_jet[1]
        # Maintain a^m and b^m jets (only need length jlen - 1!)
        jm = jlen - 1
        a_sub = a_jet[:jm]
        b_sub = b_jet[:jm]
        phi_a_sub = phi_a[:jm]
        phi_b_sub = phi_b[:jm]
        a_pow = jet_const(ONE_IV, jm)
        b_pow = jet_const(ONE_IV, jm)
        for m in range(M + 1):
            if m > 0:
                a_pow = jet_mul(a_pow, a_sub)
                b_pow = jet_mul(b_pow, b_sub)
            tb = jet_scale_iv(jet_mul(b_pow, phi_b_sub), b_prime)
            ta = jet_scale_iv(jet_mul(a_pow, phi_a_sub), a_prime)
            diff = jet_sub(tb, ta)
            for d in range(1, jlen):
                I[m][d] = iv_div_int(diff[d - 1], d)
    return I


def eval_H0_jet(s_iv, c_iv, three_ap_iv, am_iv, inv_ap_iv, jlen):
    """Exact jet of H_0(s) = (G(cs) + G(-cs) - G(-3ap + am*s) - G(-3ap - am*s)) / ap."""
    cs = iv_mul(c_iv, s_iv)
    ams = iv_mul(am_iv, s_iv)
    neg_3ap = iv_neg(three_ap_iv)
    u_plus = iv_add(neg_3ap, ams)
    u_minus = iv_sub(neg_3ap, ams)

    _, _, G_cs = jet_gauss_affine(cs, c_iv, jlen)
    _, _, G_ncs = jet_gauss_affine(iv_neg(cs), iv_neg(c_iv), jlen)
    _, _, G_up = jet_gauss_affine(u_plus, am_iv, jlen)
    _, _, G_um = jet_gauss_affine(u_minus, iv_neg(am_iv), jlen)

    H0 = jet_sub(jet_add(G_cs, G_ncs), jet_add(G_up, G_um))
    return jet_scale_iv(H0, inv_ap_iv)


def eval_Hcorr_orders_jet(s_iv, coeffs_iv, C_over_pi_iv, c_iv, three_ap_iv, am_iv, inv_ap_iv, orders, jlen):
    """Exact jet of the sum of Taylor-in-delta correction terms for k in `orders`."""
    max_order = max(orders)
    order_set = set(orders)
    cs = iv_mul(c_iv, s_iv)
    ams = iv_mul(am_iv, s_iv)
    neg_3ap = iv_neg(three_ap_iv)
    u_plus = iv_add(neg_3ap, ams)
    u_minus = iv_sub(neg_3ap, ams)

    phi_cs, Phi_cs, _ = jet_gauss_affine(cs, c_iv, jlen)
    phi_ncs, Phi_ncs, _ = jet_gauss_affine(iv_neg(cs), iv_neg(c_iv), jlen)
    phi_up, Phi_up, _ = jet_gauss_affine(u_plus, am_iv, jlen)
    phi_um, Phi_um, _ = jet_gauss_affine(u_minus, iv_neg(am_iv), jlen)

    # Determine highest nonzero perturbation degree (k >= 2)
    max_k = 1
    for idx in range(1, len(coeffs_iv)):
        if coeffs_iv[idx] != ZERO_IV:
            max_k = idx + 1
    q_deg = 2 * max_k - 1

    s1_j = jet_linear(s_iv, ONE_IV, jlen)
    s1_pows = [jet_const(ONE_IV, jlen)]
    for _ in range(q_deg):
        s1_pows.append(jet_mul(s1_pows[-1], s1_j))

    am_inv_ap = iv_mul(am_iv, inv_ap_iv)
    s1_am_inv_ap = jet_scale_iv(s1_j, am_inv_ap)
    max_M = q_deg * max_order + max_order - 1

    def side_corr(s2_poly_u, sign_int, a_jet, b_jet, phi_a, Phi_a, phi_b, Phi_b):
        pows = [[jet_const(ONE_IV, jlen)]]
        for _ in range(q_deg):
            pows.append(poly_jet_mul(pows[-1], s2_poly_u, jlen))

        Q = [[ZERO_IV] * jlen for _ in range(q_deg + 1)]
        for k_idx in range(1, max_k):
            ck = coeffs_iv[k_idx]
            if ck == ZERO_IV:
                continue
            deg_k = 2 * (k_idx + 1)
            for j in range(deg_k):
                coef_j = jet_scale_iv(s1_pows[deg_k - 1 - j], ck)
                for i, pj in enumerate(pows[j]):
                    prod = jet_mul(coef_j, pj)
                    dst = Q[i]
                    for d in range(jlen):
                        dst[d] = iv_add(dst[d], prod[d])

        scale_delta = C_over_pi_iv if sign_int == 1 else iv_neg(C_over_pi_iv)
        delta_poly = [jet_scale_iv(qj, scale_delta) for qj in Q]
        I_m = gauss_moment_jets(a_jet, b_jet, phi_a, Phi_a, phi_b, Phi_b, max_M, jlen)

        tot = [ZERO_IV] * jlen
        dpow = [jet_const(ONE_IV, jlen)]
        for k in range(1, max_order + 1):
            dpow = poly_jet_mul(dpow, delta_poly, jlen)
            if k not in order_set:
                continue
            dpoly_k = [jet_const(c_k, jlen) for c_k in DERIV_POLYS_IV[k]]
            term_poly = poly_jet_mul(dpoly_k, dpow, jlen)
            for m, cj in enumerate(term_poly):
                prod = jet_mul(cj, I_m[m])
                for d in range(jlen):
                    tot[d] = iv_add(tot[d], prod[d])
        return jet_scale_iv(tot, inv_ap_iv)

    aL_j = jet_linear(u_minus, iv_neg(am_iv), jlen)
    bL_j = jet_linear(cs, c_iv, jlen)
    s2_L = [s1_am_inv_ap, jet_const(inv_ap_iv, jlen)]
    corrL = side_corr(s2_L, +1, aL_j, bL_j, phi_um, Phi_um, phi_cs, Phi_cs)

    aR_j = jet_linear(u_plus, am_iv, jlen)
    bR_j = jet_linear(iv_neg(cs), iv_neg(c_iv), jlen)
    s2_R = [s1_am_inv_ap, jet_const(iv_neg(inv_ap_iv), jlen)]
    corrR = side_corr(s2_R, -1, aR_j, bR_j, phi_up, Phi_up, phi_ncs, Phi_ncs)

    return jet_add(corrL, corrR)


def certify_h_gauss(coeffs_rat, C_rat, n_quad_0=48, jlen_0=15, corr_schedule=None):
    """
    Certify h*_Gauss(w_V; C) > 2 via Order-10 Taylor-in-delta Gaussian moment expansion
    + high-order Taylor-corrected midpoint jets in outward-rounded integer intervals.
    """
    if corr_schedule is None:
        corr_schedule = [
            ((1, 2), 40, 15),
            ((3, 4), 40, 13),
            ((5, 6), 28, 11),
            ((7, 8), 20, 9),
            ((9, 10), 14, 7),
        ]

    coeffs_iv = [iv_rat(p, q) for p, q in coeffs_rat]
    c1_iv = coeffs_iv[0]
    C_iv = iv_rat(C_rat[0], C_rat[1])

    pi_over_2C = iv_div(PI_IV, iv_scale_int(C_iv, 2))
    C_over_pi = iv_div(C_iv, PI_IV)
    c1C_over_pi = iv_mul(c1_iv, C_over_pi)
    ap_iv = iv_add(pi_over_2C, c1C_over_pi)
    am_iv = iv_sub(pi_over_2C, c1C_over_pi)
    if am_iv[0] <= 0:
        return {"certified": False, "strictly_below": False, "reason": "alpha_- <= 0"}
    c_iv = iv_scale_int(c1C_over_pi, 2)
    three_ap_iv = iv_scale_int(ap_iv, 3)
    inv_ap_iv = iv_div(ONE_IV, ap_iv)

    h0_iv = iv_rat(3, n_quad_0)
    w0 = midpoint_weights(h0_iv, jlen_0)
    Z_half = ZERO_IV
    I_0 = ZERO_IV
    for k in range(n_quad_0):
        sL = iv_rat(3 * k, n_quad_0)
        sR = iv_rat(3 * (k + 1), n_quad_0)
        sM = iv_rat(6 * k + 3, 2 * n_quad_0)
        s_box = (sL[0], sR[1])

        wM = jet_exp(jet_neg_V(sM, coeffs_iv, jlen_0))
        wB = jet_exp(jet_neg_V(s_box, coeffs_iv, jlen_0))
        Z_half = iv_add(Z_half, midpoint_panel_enclosure(wM, wB, w0))

        H0M = eval_H0_jet(sM, c_iv, three_ap_iv, am_iv, inv_ap_iv, jlen_0)
        H0B = eval_H0_jet(s_box, c_iv, three_ap_iv, am_iv, inv_ap_iv, jlen_0)
        I_0 = iv_add(I_0, midpoint_panel_enclosure(jet_mul(wM, H0M), jet_mul(wB, H0B), w0))

    has_pert = any(r[0] != 0 for r in coeffs_rat[1:])
    I_corr = ZERO_IV
    taylor_rem_ub = 0
    if has_pert:
        covered = []
        for orders, n_q, jlen_c in corr_schedule:
            covered.extend(orders)
            hc_iv = iv_rat(3, n_q)
            wc = midpoint_weights(hc_iv, jlen_c)
            for k in range(n_q):
                sL = iv_rat(3 * k, n_q)
                sR = iv_rat(3 * (k + 1), n_q)
                sM = iv_rat(6 * k + 3, 2 * n_q)
                s_box = (sL[0], sR[1])

                wM = jet_exp(jet_neg_V(sM, coeffs_iv, jlen_c))
                wB = jet_exp(jet_neg_V(s_box, coeffs_iv, jlen_c))
                HcM = eval_Hcorr_orders_jet(
                    sM, coeffs_iv, C_over_pi, c_iv, three_ap_iv, am_iv, inv_ap_iv, orders, jlen_c
                )
                HcB = eval_Hcorr_orders_jet(
                    s_box, coeffs_iv, C_over_pi, c_iv, three_ap_iv, am_iv, inv_ap_iv, orders, jlen_c
                )
                I_corr = iv_add(I_corr, midpoint_panel_enclosure(jet_mul(wM, HcM), jet_mul(wB, HcB), wc))

        order_K = max(covered)
        require(sorted(covered) == list(range(1, order_K + 1)), "corr_schedule must partition 1..order_K")

        # Elementary triangle-inequality bound on M_Delta' = sup_{s in [-3, 3]} |Delta'(s)|
        M_dp_ub = 0
        pow3 = 27  # 3^3 for k=2 (s^4 -> 4*s^3)
        for k in range(2, len(coeffs_iv) + 1):
            M_dp_ub += (2 * k) * pow3 * iv_abs_max(coeffs_iv[k - 1])
            pow3 *= 9

        delta_max_iv = iv_mul(C_over_pi, (0, M_dp_ub))
        require(SQRT_2PI_IV[0] > iv_rat(12, 5)[1], "sqrt(2*pi) > 12/5 failed")
        if order_K == 10:
            # |H_10(u)| <= 30240 * exp(u^2/2) => |Phi^(11)(u)| <= 12600
            # Integrated over length 6: 6 * 12600 / 11! = 1 / 528
            d2 = iv_sqr(delta_max_iv)
            d4 = iv_sqr(d2)
            d8 = iv_sqr(d4)
            d11 = iv_mul(iv_mul(d8, d2), delta_max_iv)
            taylor_rem_ub = iv_div_int(d11, 528)[1]
        elif order_K == 6:
            d2 = iv_sqr(delta_max_iv)
            d4 = iv_sqr(d2)
            d7 = iv_mul(iv_mul(d4, d2), delta_max_iv)
            taylor_rem_ub = iv_div_int(iv_scale_int(d7, 5), 84)[1]
        else:
            raise RuntimeError(f"Unsupported order_K={order_K}")

    Z_iv = iv_scale_int(Z_half, 2)
    I_tot = iv_add(I_0, I_corr)
    h_taylor_iv = iv_div(iv_scale_int(I_tot, 2), Z_iv)
    h_gauss_iv = (h_taylor_iv[0] - taylor_rem_ub, h_taylor_iv[1] + taylor_rem_ub)
    margin_lo = h_gauss_iv[0] - 2 * S
    margin_hi = h_gauss_iv[1] - 2 * S
    return {
        "certified": margin_lo > 0,
        "strictly_below": margin_hi < 0,
        "Z_iv": Z_iv,
        "h_gauss_iv": h_gauss_iv,
        "taylor_rem_ub": taylor_rem_ub,
        "margin_lo": margin_lo,
        "margin_hi": margin_hi,
    }


def run_interval_self_tests():
    pos_q = iv_div(ONE_IV, (S, 2 * S))
    require(pos_q[0] <= div_floor(S, 2) and pos_q[1] >= S, "pos_q self-test failed")
    neg_q = iv_div(ONE_IV, (-2 * S, -S))
    require(neg_q[0] <= -S and neg_q[1] >= -div_floor(S, 2), "neg_q self-test failed")
    for p, q in [(1, 3), (1, 1), (7, 5), (501, 1)]:
        x = iv_rat(p, q)
        rt = iv_exp(iv_log(x))
        require(rt[0] <= x[1] and rt[1] >= x[0], "exp(log(x)) self-test failed")
    c_pi = iv_cos_point(PI_IV[0])
    require(c_pi[0] <= -S + 10**10 and c_pi[1] >= -S, "cos(pi) self-test failed")


def run_negative_controls(data, raw_json):
    coeffs = data["coeffs"]
    C_ub = data["C_ub"]
    lam = data["lambda"]
    r_top = data["r_top"]
    k_int = data["k_intervals"]
    n_pos = data["n_pos"]
    n_neg = data["n_neg"]

    fast_sched_6 = [((1, 2), 16, 9), ((3, 4), 8, 7), ((5, 6), 4, 5)]
    fast_sched_10 = [
        ((1, 2), 28, 13),
        ((3, 4), 20, 11),
        ((5, 6), 14, 9),
        ((7, 8), 8, 7),
        ((9, 10), 4, 5),
    ]
    tight_sched_10 = [
        ((1, 2), 36, 15),
        ((3, 4), 32, 13),
        ((5, 6), 22, 11),
        ((7, 8), 16, 9),
        ((9, 10), 10, 7),
    ]

    passed_rejects = 0
    total = 0

    def check_reject(name, rejected, detail):
        nonlocal passed_rejects, total
        total += 1
        require(rejected, f"NEGATIVE CONTROL FAILED (not rejected): {name}: {detail}")
        passed_rejects += 1
        print(f"  [NC {total:02d} REJECTED] {name}: {detail}")

    # NC01: C_ub nudged down by 1e-26 (strictly below degree-12 limit)
    C_sub = (C_ub[0] - 1, C_ub[1])
    res = certify_h_gauss(coeffs, C_sub, n_quad_0=44, jlen_0=15, corr_schedule=tight_sched_10)
    check_reject("NC01_sub_record_C", (not res["certified"]) and res["strictly_below"], f"margin_hi={format_iv_val(res['margin_hi'], 32, 'ceil')}")

    # NC02: Prior record [Tir2026-24a-v2] octic fails at C_ub
    res = certify_h_gauss(data["prior_octic"], C_ub, n_quad_0=36, jlen_0=13, corr_schedule=fast_sched_10)
    check_reject("NC02_tir_octic_fails_at_C_ub", (not res["certified"]) and res["strictly_below"], f"margin_hi={format_iv_val(res['margin_hi'], 24, 'ceil')}")

    # NC03: High-precision reference decic (degree-10) witness fails at C_ub
    res = certify_h_gauss(data["ref_decic"], C_ub, n_quad_0=44, jlen_0=15, corr_schedule=tight_sched_10)
    check_reject("NC03_ref_decic_fails_at_C_ub", (not res["certified"]) and res["strictly_below"], f"margin_hi={format_iv_val(res['margin_hi'], 32, 'ceil')}")

    # NC04: C <= 6 fails Gate 1
    zd = certify_zero_defect(coeffs, (6, 1), lam, r_top, k_int, n_pos, n_neg)
    check_reject("NC04_C_le_6", not zd["certified"], zd.get("reason", ""))

    # NC05: Non-convex V (c_1 < 0) fails Gate 2
    zd = certify_zero_defect([(-1, 100)] + coeffs[1:], C_ub, lam, r_top, k_int, n_pos, n_neg)
    check_reject("NC05_nonconvex_V", not zd["certified"], zd.get("reason", ""))

    # NC06: V(3) > pi/2 fails Gate 3
    zd = certify_zero_defect([(1, 5)] + coeffs[1:], C_ub, lam, r_top, k_int, n_pos, n_neg)
    check_reject("NC06_V3_gt_half_pi", not zd["certified"], zd.get("reason", ""))

    # NC07: beta_V(0) >= pi/3 fails Gate 4
    zd = certify_zero_defect([(1, 12)] + coeffs[1:], C_ub, lam, r_top, k_int, n_pos, n_neg)
    check_reject("NC07_beta0_ge_pi_over_3", not zd["certified"], zd.get("reason", ""))

    # NC08: Zero-defect cell fails when slope is pushed too high
    bad_c = [(39, 1000), (0, 1), (0, 1), (0, 1), (0, 1), (0, 1)]
    zd = certify_zero_defect(bad_c, C_ub, lam, r_top, k_int, n_pos, n_neg)
    check_reject("NC08_zero_defect_cell_fail", not zd["certified"], zd.get("reason", ""))

    # NC09: Sign flip on c_3 fails h > 2
    bad_c = list(coeffs)
    bad_c[2] = (-bad_c[2][0], bad_c[2][1])
    res = certify_h_gauss(bad_c, C_ub, n_quad_0=24, jlen_0=9, corr_schedule=fast_sched_6)
    check_reject("NC09_sign_flip_c3", (not res["certified"]) and res["strictly_below"], f"margin_hi={format_iv_val(res['margin_hi'], 16, 'ceil')}")

    # NC10: Truncating c_6 = 0 fails h > 2 at C_ub
    bad_c = list(coeffs[:-1]) + [(0, 1)]
    res = certify_h_gauss(bad_c, C_ub, n_quad_0=40, jlen_0=13, corr_schedule=fast_sched_10)
    check_reject("NC10_truncated_c6_zero", (not res["certified"]) and res["strictly_below"], f"margin_hi={format_iv_val(res['margin_hi'], 30, 'ceil')}")

    # NC11: Strict JSON rejects floating-point literal
    rej = False
    try:
        parse_strict_json('{"C_ub": 6.838}')
    except ValueError:
        rej = True
    check_reject("NC11_float_in_json", rej, "ValueError raised on float")

    # NC12: Strict JSON rejects duplicate key
    rej = False
    try:
        parse_strict_json('{"a": 1, "a": 2}')
    except ValueError:
        rej = True
    check_reject("NC12_duplicate_key_json", rej, "ValueError raised on duplicate key")

    # NC13: Schema validator rejects zero denominator
    rej = False
    try:
        validate_rat_pair([1, 0], "bad")
    except RuntimeError:
        rej = True
    check_reject("NC13_zero_denominator", rej, "RuntimeError raised on den=0")

    # NC14: Strict JSON rejects trailing garbage
    rej = False
    try:
        parse_strict_json('{"a": 1} garbage')
    except ValueError:
        rej = True
    check_reject("NC14_trailing_garbage_json", rej, "ValueError raised on trailing tokens")

    # NC15: Strict JSON rejects malformed \u+041 hex escape
    rej = False
    try:
        parse_strict_json('{"a": "\\u+041"}')
    except ValueError:
        rej = True
    check_reject("NC15_malformed_unicode_escape", rej, "ValueError raised on non-hex \\u escape")

    # NC16: Schema validator rejects boolean true for schema_version
    rej = False
    try:
        validate_cert(parse_strict_json(raw_json.replace('"schema_version": 1', '"schema_version": true')))
    except RuntimeError:
        rej = True
    check_reject("NC16_bool_schema_version", rej, "RuntimeError raised on bool schema_version")

    # NC17: Schema validator rejects mismatched C_ub_decimal
    rej = False
    try:
        validate_cert(parse_strict_json(raw_json.replace(data["C_ub_decimal"], "6.838")))
    except RuntimeError:
        rej = True
    check_reject("NC17_mismatched_decimal_str", rej, "RuntimeError raised on mismatched C_ub_decimal")

    # NC18: Strict JSON rejects unpaired UTF-16 surrogate escape
    rej = False
    try:
        parse_strict_json('{"a": "\\uD800"}')
    except ValueError:
        rej = True
    check_reject("NC18_unpaired_surrogate_json", rej, "ValueError raised on unpaired surrogate")

    return passed_rejects, total


def main():
    run_interval_self_tests()
    if len(sys.argv) > 1:
        cert_path = sys.argv[1]
    else:
        base = sys.argv[0]
        slash = base.rfind("/")
        cert_path = (base[: slash + 1] if slash >= 0 else "") + "cert_c24a_deg12.json"

    with open(cert_path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    cert = parse_strict_json(raw)
    data = validate_cert(cert)

    print("=== Verifier 2 (Clean-Room Pure-Python Stdlib Integer Intervals): C_24a ===")
    print(f"Scale      : S = 10^{PREC} (zero floats, zero external imports)")
    print(f"C_ub       : {data['C_ub'][0]} / {data['C_ub'][1]} = {data['C_ub_decimal']}")

    zd = certify_zero_defect(
        data["coeffs"],
        data["C_ub"],
        data["lambda"],
        data["r_top"],
        k_intervals=data["k_intervals"],
        n_pos=data["n_pos"],
        n_neg=data["n_neg"],
    )
    require(zd["certified"], f"Zero-defect certification failed: {zd}")
    print(f"[PASS] Zero-Defect All-Dimension Dominance (E == 0): {zd['cells_checked']} cells, min POS/NEG >= {zd['min_ratio_x10000'] // 10000}.{zd['min_ratio_x10000'] % 10000:04d}")
    print(f"       V''_min >= {format_iv_val(zd['vpp_min_lo'], 12, 'floor')}, V(3) in {format_iv(zd['V3_iv'], 12)}, beta_V(0) in {format_iv(zd['beta0_iv'], 12)}")

    hg = certify_h_gauss(data["coeffs"], data["C_ub"])
    require(hg["certified"], f"h*_Gauss > 2 failed: {hg}")
    print("[PASS] h*_Gauss(w_V; C_ub) > 2 via Order-10 Taylor-Moment Expansion + Midpoint Jets:")
    print(f"       Z_V       in {format_iv(hg['Z_iv'], 34)}")
    print(f"       h*_Gauss  in {format_iv(hg['h_gauss_iv'], 34)}")
    print(f"       rem_ub    <= {format_iv_val(hg['taylor_rem_ub'], 36, 'ceil')}")
    print(f"       margin_lo >= {format_iv_val(hg['margin_lo'], 34, 'floor')} > 0")

    print("--- Running 18 Negative Controls ---")
    nc_ok, nc_tot = run_negative_controls(data, raw)
    require(nc_ok == nc_tot and nc_tot >= 18, "Negative controls incomplete")
    print(f"[PASS] Negative controls rejected: {nc_ok}/{nc_tot}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
