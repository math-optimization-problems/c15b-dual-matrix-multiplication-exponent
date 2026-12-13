#!/usr/bin/env python3
"""
C_15b (Dual Matrix Multiplication Exponent alpha > 46652562338232/10^14 = 0.46652562338232)
Pure Python standard-library exact integer dyadic interval verifier (Q = 2^512).
Uses only the Python 3 standard library (no third-party dependencies or floating-point arithmetic).
Verifies the 34-step completion script under [OAI2026] Lemma 12.1 and Eqs. (12.6)-(12.9):
  1. Reduced (rho, delta, D) recurrence (12.9) and unreduced 3-entropy (h_A, h_B, h_C) recurrence (Lemma 12.1),
     confirming interval overlap width < 2^{-350} at every step.
  2. Certified sign of z and inactive entropy ordering at every positive step.
  3. Baseline reproduction of [OAI2026] 7-step (0.466101554898...) and [Var2026] 15-step (0.466525061423...).
  4. Exhaustive coarse-word combinatorial check for m in {2, 3, 4, 5, 6} and all 3 centers.
"""
import argparse, json, sys, time
sys.set_int_max_str_digits(500000)
from dataclasses import dataclass
from fractions import Fraction
from itertools import product

PRECISION = 512
Q = 1 << PRECISION
TERMS = 180



def _require(cond: bool, msg: str = 'Verification check failed') -> None:
    if not cond:
        raise ValueError(msg)

def ceildiv(a: int, b: int) -> int:
    _require(bool(b > 0), 'b > 0')
    return -((-a) // b)


@dataclass(frozen=True)
class DyadicIV:
    lo: int
    hi: int
    def __post_init__(self):
        _require(bool(type(self.lo) is int and type(self.hi) is int and self.lo <= self.hi), 'type(self.lo) is int and type(self.hi) is int and self.lo <= self.hi')
    @staticmethod
    def rat(n: int, d: int = 1) -> "DyadicIV":
        _require(bool(type(n) is int and type(d) is int and d > 0), 'type(n) is int and type(d) is int and d > 0')
        return DyadicIV(n * Q // d, ceildiv(n * Q, d))
    def __add__(self, o):
        if type(o) is int: o = DyadicIV.rat(o)
        return DyadicIV(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__
    def __neg__(self):
        return DyadicIV(-self.hi, -self.lo)
    def __sub__(self, o):
        return self + (-o if isinstance(o, DyadicIV) else -DyadicIV.rat(o))
    def __rsub__(self, o):
        return (-self) + o
    def __mul__(self, o):
        if type(o) is int: o = DyadicIV.rat(o)
        cs = [a * b for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        return DyadicIV(min(cs) // Q, ceildiv(max(cs), Q))
    __rmul__ = __mul__
    def __truediv__(self, o):
        if type(o) is int: o = DyadicIV.rat(o)
        _require(bool(o.lo > 0), "Division denominator must be strictly positive")
        ls = [a * Q // b for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        hs = [ceildiv(a * Q, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        return DyadicIV(min(ls), max(hs))
    def __pow__(self, n: int):
        _require(bool(type(n) is int and n >= 0), 'type(n) is int and n >= 0')
        out = ONE
        for _ in range(n):
            out = out * self
        return out
    def absolute(self):
        if self.lo >= 0: return self
        if self.hi <= 0: return -self
        return DyadicIV(0, max(-self.lo, self.hi))
    def positive_part(self):
        return DyadicIV(max(0, self.lo), max(0, self.hi))
    def strict_gt(self, n: int, d: int = 1) -> bool:
        return self.lo * d > n * Q
    def strict_lt(self, n: int, d: int = 1) -> bool:
        return self.hi * d < n * Q
    def intersect(self, o):
        return DyadicIV(max(self.lo, o.lo), min(self.hi, o.hi))
    def decimal(self, digits: int = 24):
        sc = 10 ** digits
        a = self.lo * sc // Q
        b = ceildiv(self.hi * sc, Q)
        def fmt(v):
            sg = "-" if v < 0 else ""
            v = abs(v)
            return f"{sg}{v // sc}.{v % sc:0{digits}d}"
        return [fmt(a), fmt(b)]


ZERO = DyadicIV.rat(0)
ONE = DyadicIV.rat(1)


def log_unit(x: DyadicIV) -> DyadicIV:
    _require(bool(x.lo >= Q and x.hi <= 2 * Q), 'x.lo >= Q and x.hi <= 2 * Q')
    s = (x - 1) / (x + 1)
    s2 = s * s
    pw = s
    tot = ZERO
    for j in range(TERMS):
        tot = tot + pw / (2 * j + 1)
        pw = pw * s2
    lo_iv = 2 * tot
    tail = 2 * pw / ((1 - s2) * (2 * TERMS + 1))
    return DyadicIV(lo_iv.lo, (lo_iv + tail).hi)


LN2 = log_unit(DyadicIV.rat(2))


def log_point(n: int) -> DyadicIV:
    _require(bool(n > 0), 'n > 0')
    k = n.bit_length() - 1 - PRECISION
    y = DyadicIV.rat(n, Q << k) if k >= 0 else DyadicIV.rat(n << (-k), Q)
    return log_unit(y) + k * LN2


def dlog(x: DyadicIV) -> DyadicIV:
    _require(bool(x.lo > 0), f"dlog nonpositive input: {x}")
    return DyadicIV(log_point(x.lo).lo, log_point(x.hi).hi)


def exp_neg(x: DyadicIV) -> DyadicIV:
    """Rigorous outward-rounded exp(-x) for ANY x >= 0 via halving x / 2^s <= 1."""
    _require(bool(x.lo >= 0), f"exp_neg negative input: {x}")
    # Range reduction: find smallest s >= 0 with x.hi <= (1 << s) * Q
    s = 0
    while x.hi > (Q << s):
        s += 1
    xr = DyadicIV(x.lo >> s, ceildiv(x.hi, 1 << s)) if s > 0 else x
    _require(bool(xr.hi <= Q), 'xr.hi <= Q')
    term = ONE
    tot = ONE
    for k in range(1, TERMS + 1):
        term = term * xr / k
        tot = tot + term
    first_om = term * xr / (TERMS + 1)
    tail = first_om / (1 - xr / (TERMS + 2))
    ex = DyadicIV(tot.lo, (tot + tail).hi)
    # Square s times to recover exp(x)
    for _ in range(s):
        ex = ex * ex
    return ONE / ex


def z_val(delta: DyadicIV, m: int) -> DyadicIV:
    return dlog((ONE + exp_neg(delta)) ** m - ONE)


def certify_script(script):
    _require(bool(isinstance(script, list) and len(script) >= 1), "Empty script")
    rho = DyadicIV.rat(1, 2)
    delta = ZERO
    D = ZERO
    b = 1
    h = {"A": ZERO, "B": ZERO, "C": ZERO}
    centers = []
    trace = []
    for step_idx, k in enumerate(script):
        _require(bool(type(k) is int and 2 <= abs(k) <= 6), f"Invalid step {k} at index {step_idx} (must satisfy 2 <= |k| <= 6)")
        m = abs(k)
        oldrho = rho
        if k < 0:
            center = "B"
            rho = oldrho ** m
            delta = (m * (ONE - oldrho) / (ONE - rho)) * delta
            h = {c: (m * h[c] if c == "B" else m * ((oldrho - rho) * h["B"] + (ONE - oldrho) * h[c]) / (ONE - rho)) for c in h}
            z = None
        else:
            if h["A"].lo >= h["C"].hi: center = "A"
            elif h["C"].lo >= h["A"].hi: center = "C"
            else: raise ValueError(f"Uncertified inactive entropy order at step {step_idx}")
            other = "C" if center == "A" else "A"
            rho = ONE - (ONE - oldrho) ** m
            z = z_val(delta, m)
            _require(bool(z.lo > 0 or z.hi < 0), f"Uncertified z sign at step {step_idx}")
            D = D + (ONE - rho) * z.positive_part() / (m * b)
            delta = z.absolute()
            gap = h[center] - h[other]
            _require(bool(gap.lo >= 0), 'gap.lo >= 0')
            fullz = z_val(gap, m)
            hB = m * (oldrho * h["B"] + (rho - oldrho) * h[center]) / rho
            h = {center: m * h[center], other: m * h[center] + fullz, "B": hB}
        b *= m
        _require(bool(0 < rho.lo <= rho.hi < Q), f"rho out of (0,1) at step {step_idx}")
        maximum = DyadicIV(max(h["A"].lo, h["C"].lo), max(h["A"].hi, h["C"].hi))
        Dfull = (rho * h["B"] + (ONE - rho) * maximum) / b
        ov = D.intersect(Dfull)
        _require(bool(ov.hi - ov.lo < (Q >> 350)), f"Reduced vs unreduced mismatch at step {step_idx}")
        delta.intersect((h["A"] - h["C"]).absolute())
        centers.append(center)
        trace.append({
            "step_idx": step_idx, "k": k, "center": center, "b": b,
            "rho": [str(rho.lo), str(rho.hi)], "delta": [str(delta.lo), str(delta.hi)],
            "D": [str(D.lo), str(D.hi)], "z": [str(z.lo), str(z.hi)] if z is not None else None,
        })
    alpha = (2 * D) / LN2
    return alpha, b, centers, trace, D


def check_coarse_word_algebra(script):
    # Base border-rank-2 tensor identity
    coeffs = {}
    for bits in product(range(2), repeat=3):
        coeffs[(sum(bits), bits)] = 1
    coeffs[(0, (0, 0, 0))] -= 1
    leading = {bits: c for (deg, bits), c in coeffs.items() if deg == 1 and c}
    _require(bool(coeffs[(0, (0, 0, 0))] == 0 and leading == {(0, 0, 1): 1, (0, 1, 0): 1, (1, 0, 0): 1}), 'coeffs[(0, (0, 0, 0))] == 0 and leading == {(0, 0, 1): 1, (0, 1, 0): 1, (1, 0, 0): 1}')
    checked = []
    for m in sorted({abs(k) for k in script}):
        for center in range(3):
            retained = 0
            for word in product(range(3), repeat=m):
                others = {i for i in word if i != center}
                weight = int(all(i == center for i in word)) + len(others)
                keep = (len(others) <= 1)
                _require(bool((weight == 1) == keep), '(weight == 1) == keep')
                if not keep:
                    _require(bool(weight == 2), 'weight == 2')
                    continue
                retained += 1
                outer = center if not others else next(iter(others))
                flags = [(all(i == center for i in word) if j == center else j in word) for j in range(3)]
                _require(bool(sum(flags) == 1 and flags[outer]), 'sum(flags) == 1 and flags[outer]')
                if outer != center:
                    mc = tuple(i == center for i in word)
                    mo = tuple(i == outer for i in word)
                    _require(bool(all(a != b for a, b in zip(mc, mo))), 'all(a != b for a, b in zip(mc, mo))')
            _require(bool(retained == 2 * (2 ** m) - 1), 'retained == 2 * (2 ** m) - 1')
            checked.append({"m": m, "center": center, "checked": 3 ** m, "retained": retained})
    return checked


def _no_dup_keys(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        obj[k] = v
    return obj


def _reject_float(token: str):
    raise ValueError(f"Native JSON float not permitted in exact certificate: {token!r}")


def _reject_const(token: str):
    raise ValueError(f"Non-finite JSON constant not permitted: {token!r}")


def _parse_exact_fraction(value, field_name: str) -> Fraction:
    _require(isinstance(value, str), f"{field_name} must be a rational string")
    return Fraction(value)


def verify_cert(cert_path: str):
    t0 = time.time()
    with open(cert_path, "r", encoding="utf-8") as fp:
        cert = json.load(
            fp,
            object_pairs_hook=_no_dup_keys,
            parse_float=_reject_float,
            parse_constant=_reject_const,
        )
    _require(isinstance(cert, dict), "Certificate root must be a JSON object")
    script = cert["script"]
    _require(isinstance(script, list) and len(script) > 0, "script must be a non-empty list")
    _require(
        type(cert["script_length"]) is int and cert["script_length"] == len(script),
        f"script_length mismatch: {cert['script_length']!r} != {len(script)}",
    )
    bound = _parse_exact_fraction(cert["bound"], "bound")
    bound_reduced = _parse_exact_fraction(cert["bound_reduced"], "bound_reduced")
    _require(
        bound_reduced == bound and cert["bound_reduced"] == f"{bound.numerator}/{bound.denominator}",
        f"bound_reduced mismatch: {cert['bound_reduced']!r} vs {bound.numerator}/{bound.denominator}",
    )
    var2026_bound = _parse_exact_fraction(cert["baseline_var2026"], "baseline_var2026")
    oai2026_bound = _parse_exact_fraction(cert["baseline_oai2026_published"], "baseline_oai2026_published")
    _require(bool(bound > var2026_bound), f"Bound {bound} <= Var2026 {var2026_bound}")
    _require(bool(bound < Fraction(1)), f"Bound {bound} >= 1")

    a_oai, b_oai, _, _, _ = certify_script([-2, 2, 2, -3, 2, -2, 3])
    a_var, b_var, _, _, _ = certify_script([-2, 2, 2, -3, 2, 2, -4, 2, -2, 2, -3, 2, 2, -2, 2])
    _require(bool(b_oai == 288 and b_var == 147456), 'b_oai == 288 and b_var == 147456')
    _require(bool(a_oai.strict_gt(oai2026_bound.numerator, oai2026_bound.denominator)), "OAI2026 baseline check failed")
    _require(bool(a_var.strict_gt(var2026_bound.numerator, var2026_bound.denominator)), "Var2026 baseline check failed")

    alpha, b, centers, trace, D = certify_script(script)
    _require(
        type(cert["base_factors"]) is int and b == cert["base_factors"],
        f"base_factors mismatch: {b} != {cert['base_factors']!r}",
    )
    script_value_interval = alpha.decimal(24)
    declared_enc = cert["certified_enclosure_24d"]
    _require(
        isinstance(declared_enc, list)
        and len(declared_enc) == 2
        and all(isinstance(x, str) for x in declared_enc)
        and declared_enc == script_value_interval,
        f"certified_enclosure_24d mismatch: {declared_enc!r} != {script_value_interval!r}",
    )
    passed = bool(alpha.strict_gt(bound.numerator, bound.denominator) and alpha.strict_lt(1, 1))
    gain_var = alpha - a_var
    gain_oai = alpha - a_oai
    alg = check_coarse_word_algebra(script)

    res = {
        "passed": passed,
        "verifier": "PurePythonStdlib_512bit_Dyadic",
        "precision_bits": PRECISION,
        "elapsed_s": round(time.time() - t0, 3),
        "script_len": len(script),
        "base_factors": b,
        "bound": str(bound),
        "bound_decimal": f"{bound.numerator // bound.denominator}.{(bound.numerator % bound.denominator) * 10**14 // bound.denominator:014d}",
        "script_value_interval": script_value_interval,
        "oai2026_7step": a_oai.decimal(18),
        "var2026_15step": a_var.decimal(18),
        "gain_over_var2026": gain_var.decimal(18),
        "gain_over_oai2026": gain_oai.decimal(18),
        "algebra_checks_count": len(alg),
        "centers": centers,
    }
    return res


def main():
    ap = argparse.ArgumentParser()
    import os
    default_cert = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "certificate", "cert_exact.json")
    ap.add_argument("--cert", default=default_cert)
    ap.add_argument("--out_report", default=None)
    args = ap.parse_args()
    res = verify_cert(args.cert)
    print(json.dumps(res, indent=2), flush=True)
    if args.out_report:
        with open(args.out_report, "w", encoding="utf-8") as fp:
            json.dump(res, fp, indent=2)
    _require(bool(res["passed"]), "C_15b verification failed")


if __name__ == "__main__":
    main()
