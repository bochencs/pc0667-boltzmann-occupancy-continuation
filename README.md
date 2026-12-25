# Velocity occupancy and smooth continuation for periodic hard spheres

**Bo Chen · University of Hong Kong · 2026 · PC-000667**

For the three-dimensional periodic hard-sphere Boltzmann equation, a smooth rapidly decreasing solution extends past a finite endpoint if the spatial supremum of its velocity-ball occupancy is integrable in time. Theorem 2.1 gives an explicit weighted supremum bound. The weak velocity quasi-norm of exponent $3/4$ suffices, and §5 proves sharpness for the instantaneous weighted-maximum estimate.

Read [the theorem and proof](THEOREM_AND_PROOF.md) for the normalization, comparison with prior work, strict profile separations and restart argument. [Research log](AI_TRAJECTORY.md) · [Citation](CITATION.cff) · [MIT license](LICENSE).

## Reproduce the certificate

From this directory, using Python 3.13 (tested with 3.13.13) and a shell with `shasum`:

```sh
python3 -m venv ../venv
. ../venv/bin/activate
python3 -m pip install -r requirements.txt
python3 certify_boltzmann.py
shasum -a 256 -c SHA256SUMS
```

The script regenerates [results/certificate.json](results/certificate.json) with sorted keys and a final newline, without external data or network access. The manifest covers every distributed file except itself. A successful run prints `All checks passed` and each manifest entry verifies as `OK`.

## What is checked

- Fourteen baseline checks: rational absorption constants, symbolic plane and ball integrals, the scaling exponent, and adaptive Legendre integrals through degree eight.
- Seed 667: 30,000 low-input trials, equally divided among weights 64, 65, 128, 1024 and 10000, including both speed cutoff regimes.
- At 70 decimal digits, 80 midpoint angles on $[0,\pi]$ integrate the Funk-square area kernel against each Legendre polynomial through degree 64. The absolute error against $P_\ell(0)^2$ must be below $10^{-60}$. The midpoint rule integrates these cosine polynomials exactly in exact arithmetic.
- For the sharp-edged weighted core of unit height, radial quadrature computes $(8I_1^2-4I_3)/r^4$, where $I_j=\int_0^r t^j(1+t^2)^{-32}\,dt$. This is net gain divided by $\pi r^4$ by §3.2. The ratios increase toward one at the three recorded radii.
- Rational profile checks cube the weak and occupancy scales to avoid fractional powers. On each dyadic shell the endpoint weights bound the radial moment after division by $4\pi$. The disjoint-support test uses $4\pi/3<88/21$ and checks the spacing, single-support cap and level-volume scaling.
