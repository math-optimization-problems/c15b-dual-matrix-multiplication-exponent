# Dual Matrix Multiplication Exponent Lower Bound (`C_15b`)

This repository provides a static exact certificate and pure Python standard-library verifier establishing the lower bound

$$
C_{15b} = \alpha > \frac{46652562338232}{10^{14}} = \frac{5831570292279}{12500000000000} = 0.46652562338232
$$

over any field of characteristic zero (`teorth/optimizationproblems`, `constants/15b.md`), where the 34-step completion script value $\alpha_{\mathrm{script}} = 2 D_{34} / \log 2$ satisfies the 512-bit outward-rounded enclosure

$$
\alpha \ge \alpha_{\mathrm{script}} \in [0.466525623382326634951817,\; 0.466525623382326634951818]
$$

(the upper endpoint encloses the script value $\alpha_{\mathrm{script}}$ only and is not an upper bound on the unknown dual matrix multiplication exponent $\alpha$).

## Mathematical Basis & Verification Boundary

- **External analytic reduction (`[OAI2026]`)**: The entropy-to-$\alpha$ reduction from a valid completion script to a lower bound on the dual matrix multiplication exponent $\alpha = \sup\{k \ge 0 : \omega(k) = 2\}$ over fields of characteristic zero is taken directly from `[OAI2026]`, Section 12.1, Lemma 12.1 and Equations (12.6)–(12.9). Because `[OAI2026]` is an unrefereed 2026 preprint, the resulting bound carries the catalog `*` marker pending peer review and independent verification of that reduction.
- **Prior benchmarks**: Builds directly on the border-rank-2 completion framework of `[OAI2026]` (`0.465*`, 7-step witness `0.466101554898...`) and improves the 15-step completion witness of `[Var2026]` (`23326253/50000000 = 0.46652506*`, `0.466525061423...`) using a 34-step completion script on $b = 15{,}655{,}155{,}793{,}920$ base factors.
- **What the local verifier checks**: `verify/verify_stdlib.py` uses only the Python 3 standard library (`512`-bit exact integer dyadic intervals, $Q = 2^{512}$, 180-term monotone Taylor bounds with explicit remainders for $\log$ and $\exp$, no floating-point arithmetic) to verify:
  1. Integrity of the 34-step integer script `[-2, 2, 2, -3, 2, 2, -4, 2, -2, 2, -3, 2, 2, -3, 2, 2, -4, 2, 2, -4, 2, 2, -5, 2, 2, -3, 2, 2, -6, 2, 2, -4, 2, 3]` and exact base-factor product $b = \prod |k_i| = 15{,}655{,}155{,}793{,}920$;
  2. Exhaustive coarse-word combinatorial counts $2 \cdot 2^m - 1$ over all $3^m$ ternary words for every $m \in \{2, 3, 4, 5, 6\}$ and all 3 centers;
  3. Simultaneous execution of the reduced $(\rho, \delta, D)$ recurrence Eq. (12.9) and the unreduced 3-entropy $(h_A, h_B, h_C)$ recurrence of Lemma 12.1, checking strict sign determination and interval overlap $< 2^{-350}$ at all 34 steps;
  4. Reproduction of the `[OAI2026]` (7-step) and `[Var2026]` (15-step) baselines and strict dominance $\alpha_{\mathrm{script}} = 2 D_{34} / \log 2 > 5831570292279 / 12500000000000$ (which implies $\alpha \ge \alpha_{\mathrm{script}}$ via the cited `[OAI2026]` Lemma 12.1 analytic reduction above).

## Repository Contents

- `certificate/cert_exact.json` — Exact 34-step completion script and rational target bound (`SHA-256`: `3cbe966f57efe26e9a82a154313f8c664fb41b4067830cb2693a3ef20236c98f`).
- `verify/verify_stdlib.py` — Minimal pure Python 3 standard-library exact integer dyadic interval verifier.
- `SHA256SUMS.txt` — SHA-256 manifest for all files in this package.
- `LICENSE` — CC-BY-NC-SA-4.0 license.

## Verification

```bash
sha256sum -c SHA256SUMS.txt
python3 verify/verify_stdlib.py
```

## References

- **[OAI2026]** OpenAI (2026), *Complex Matrix Multiplication Below 2.258 and Rectangular Bounds*, September 24, 2026 ([PDF](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Complex-Matrix-Multiplication-Below-2.258-and-Rectangular-Bounds-September-24-2026/Complex-Matrix-Multiplication-Below-2.258-and-Rectangular-Bounds-September-24-2026.pdf)), Theorem 9.3, Section 12.1, Lemma 12.1, Equations (12.6)–(12.9), and Corollary 14.2 (cataloged as `[OAI2026]` in `teorth/optimizationproblems` `constants/15b.md`).
- **[Var2026]** A. Varlamov (2026), 15-step border-rank-2 completion witness for $C_{15b} > 23326253/50000000 = 0.46652506^*$ (`0.466525061423...`), cataloged as `[Var2026]` in `teorth/optimizationproblems` ([`constants/15b.md`](https://github.com/teorth/optimizationproblems/blob/main/constants/15b.md)).
- **[WXXZ2024]** V. Vassilevska Williams, Y. Xu, Z. Xu, and R. Zhou, *New Bounds for Matrix Multiplication: from Alpha to Omega*, SODA 2024 ([doi:10.1137/1.9781611977912.134](https://doi.org/10.1137/1.9781611977912.134)).

## Scope & Workflow

Offline optimization and automated search constructed the 34-step completion script (`certificate/cert_exact.json`), with automated assistance in drafting the standalone stdlib verifier (`verify/verify_stdlib.py`) and exposition (`README.md`). Every admissibility, JSON schema/duplicate-key, metadata-consistency, and interval-enclosure check in `verify/verify_stdlib.py` uses explicit runtime `ValueError` checks (active under `python3 -O`).

## AI Assistance

Prepared with AI assistance.

## License

This work is licensed under [CC-BY-NC-SA-4.0](LICENSE).
