# -*- coding: utf-8 -*-
"""
moments.py

Nuclear moments from hyperfine constants, relative to a reference isotope.
No GUI code here, so the calculation can be tested on its own.
"""


def compute_moments(I, I_ref, mu_ref, Q_ref, ref, scan):
    """
    Nuclear moments of a target isotope from a reference isotope.

    mu = A * I * mu_ref / (A_ref * I_ref) and Q = B * Q_ref / B_ref, for the lower
    (l) and upper (u) states. ``ref`` holds A_l_ref, A_u_ref, B_l_ref, B_u_ref and
    ``scan`` holds A_l, A_u, B_l, B_u (ufloats or floats).

    Each moment is worked out on its own. A moment whose reference constant is zero
    (for example B_u_ref = 0 for a state with J = 1/2) or whose spin is missing is
    returned as None, and the others are still calculated.
    """
    out = {}
    for state in ("l", "u"):
        A_ref = ref[f"A_{state}_ref"]
        B_ref = ref[f"B_{state}_ref"]
        A = scan[f"A_{state}"]
        B = scan[f"B_{state}"]
        if I is None or I_ref is None or not I_ref or _nominal(A_ref) == 0 or _nominal(mu_ref) == 0:
            out[f"mu_{state}"] = None
        else:
            out[f"mu_{state}"] = (A * I * mu_ref) / (A_ref * I_ref)
        if _nominal(B_ref) == 0 or _nominal(Q_ref) == 0:
            out[f"Q_{state}"] = None
        else:
            out[f"Q_{state}"] = (B * Q_ref) / B_ref
    return out


def _nominal(x):
    return getattr(x, "n", x)
