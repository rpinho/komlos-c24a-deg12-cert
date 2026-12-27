#!/usr/bin/env python3
"""
Generate exact rational certificate JSON for Komlos discrepancy constant C_24a:
  C_24a <= 683832318514839444340893749 / 100000000000000000000000000
         = 6.83832318514839444340893749
via a degree-12 (dodecic) even strictly convex potential V(s) = sum_{k=1}^6 c_k s^{2k}
in the weighted z-shifted Steiner-epigraph lift on (-3, 3).

Outputs cert_c24a_deg12.json containing only exact integer pairs [num, den] (zero floats).
"""

import json
from math import gcd
from pathlib import Path


def reduced(num: int, den: int) -> list[int]:
    g = gcd(abs(num), abs(den))
    if den < 0:
        num, den = -num, -den
    return [num // g, den // g]


def main() -> None:
    out_path = Path(__file__).resolve().parent / "cert_c24a_deg12.json"

    # Certified 26-decimal-digit upper bound:
    # 6.83832318514839444340893749 = 683832318514839444340893749 / 10^26
    C_ub = reduced(683832318514839444340893749, 10**26)

    # Degree-12 (dodecic) even strictly convex potential V(s) = sum_{k=1}^6 c_k s^{2k}
    # Coefficients rounded to 10^-23 from 50-digit Newton variational optimum.
    coeffs_deg12 = [
        reduced(3072247733032691966156, 10**23),
        reduced(732796514280590701, 10**23),
        reduced(-1166135705304051, 10**23),
        reduced(2107002527365, 10**23),
        reduced(-6071431745, 10**23),
        reduced(16381097, 10**23),
    ]

    # Reference prior-record octic witness [Tir2026-24a-v2] (for negative-control testing)
    coeffs_tir_octic = [
        reduced(3072247736, 10**11),
        reduced(7327939, 10**12),
        reduced(-116524, 10**13),
        reduced(19835, 10**15),
    ]

    # Reference high-precision decic (degree-10) witness (for negative-control testing;
    # not claimed to be a globally proven optimum, fails at C_ub with margin ~ -1.60e-27)
    coeffs_ref_decic = [
        reduced(3072247733057101100862, 10**23),
        reduced(732796479807291927, 10**23),
        reduced(-1166118116951621, 10**23),
        reduced(2102983698405, 10**23),
        reduced(-5651230437, 10**23),
    ]

    cert = {
        "schema_version": 1,
        "constant_id": "24a",
        "constant_name": "Komlos discrepancy constant",
        "bound_type": "upper",
        "C_ub": C_ub,
        "C_ub_decimal": "6.83832318514839444340893749",
        "degree": 12,
        "coeffs_even_monomials": coeffs_deg12,
        "zero_defect_params": {
            "lambda": reduced(1004, 1000),
            "r_top": reduced(138, 100),
            "k_intervals": 12,
            "n_pos": 96,
            "n_neg": 96,
        },
        "benchmarks": {
            "prior_tir_octic_C": reduced(1709580796287098611, 250000000000000000),
            "prior_tir_octic_coeffs": coeffs_tir_octic,
            "reference_decic_coeffs": coeffs_ref_decic,
        },
    }

    text = json.dumps(cert, indent=2, sort_keys=False) + "\n"
    out_path.write_text(text, encoding="utf-8")
    print(f"Wrote {out_path} ({len(text)} bytes)")


if __name__ == "__main__":
    main()
