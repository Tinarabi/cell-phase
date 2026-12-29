# A change of basis at fixed sites

Put Aₙ at na and Bₙ at (n + 0.4)a, with a the lattice constant and A₀ the origin. Let t₁ > 0 connect Aₙ to Bₙ and t₂ ≥ 0 connect Aₙ to Bₙ₋₁. Use energy unit t₁, basis order A, B and Fourier factors exp(+ikna) in a periodic Bloch basis. The off-diagonal matrix element in the first row is h = 1 + (t₂/t₁) exp(−ika). Its conjugate occupies the second row. Onsite terms vanish.

Call Bₙ₋ₛ the B orbital in cell n. Changing summation index in its Fourier sum gives exp(+iksa) times the old ket. The basis row multiplies on the right by U = diag(1, exp(+iksa)). Therefore c′ = U†c and H′ = U†HU. The new off-diagonal entry is h exp(+iksa). Since H² = |h|²I, both energies remain ±√(1 + r² + 2r cos ka) for r = t₂/t₁.

For the lower band choose c = (1, −h*/|h|)/√2. In the numerical check, align the independently computed shifted eigenvector to U†c by removing their overlap phase. At the crossing compare the full projector I, since a single vector has no unique limit there. The first version used |h| ≤ 10⁻¹² for this. [Near the closure](#near-the-closure) gives the rule that replaced it.

At physical site Bⱼ the shifted wave amplitude is exp(ik(j+s)a)c′B/√5 = exp(ikja)cB/√5. Normalize five displayed cells without imposing a periodic five-cell box. The maximum difference of real or imaginary components across the two JS reconstructions was 3.20 × 10⁻¹⁶ or less. Dispersion error versus the cosine expression was below 4.45 × 10⁻¹⁶. The regression tolerance 10⁻¹² allows accumulated phase and eigensolver roundoff. Sample ka/π uniformly on [−1,1] and r on [0,2] using NumPy seed 312, alternating shifts. Report numerical discrepancies, with no sampling inference about materials.

## Exercise

Which quantities survive relabeling? Try the expectation of the bond operator with zero diagonal and both off-diagonal elements equal to one. Holding its numeric entries fixed after shifting assigns it to a different bond. Transform O′ = U†OU to recover the original expectation. The operator regression catches this mistake.

Now choose a gapped chain, traverse increasing ka from 0 to 2π on 400 equal intervals, and close the loop in the periodic basis. Fix point-like orthonormal orbitals with fractional positions τ = (0, 0.4 − s) relative to each cell. The Berry phase is minus the argument of the product of normalized links ⟨cⱼ|diag(exp(−i Δka τ))|cⱼ₊₁⟩ modulo 2π. Arbitrary eigenvector phases cancel around the loop. The embedding factor cancels the extra B phase on each link.

Both components carry weight 1/2, so the position contribution at s = 0 is 2π × 0.4/2 = 0.4π. The coefficient winding contributes π modulo 2π when r > 1. At r = 0.6 and 1.6 the full phases are respectively 0.4π and 1.4π in either labeling. Omitting the embedding shifts the answer by π on relabeling. The specified origin matters. No single-band Berry phase is assigned at the gap closure.

A grid of equal steps that includes ka = π gives the right phase whenever the gap is open. One that skips it can fail: an odd grid of 399 samples misses the winding for r = 1.000001, returning 0.4π. [LOOP.md](LOOP.md) gives the exact condition. The reference check in `oracle.py` accepts even grids only. At 400 samples both labels recover 1.4π.

## Comparing physical and coefficient phases

Run `python independent.py` with NumPy and Node. For 71 equally spaced ka/π values from −1 to 1, eight hopping ratios including 1 ± 10⁻⁶ and both shifts, construct the physical Hermitian matrix and diagonalize it once per case. Its off-diagonal entry is rounded from 60 digits, since double precision alone is off by 6.1 × 10⁻¹¹ in the projector at r = 1 ± 10⁻⁶. Transform the lower-band vector, project out its arbitrary phase using the overlap with the analytic JavaScript state and compare the rank-one projector. Four of 1,136 cases have rank two and require the identity. Maximum differences were 5.56 × 10⁻¹⁶ for projectors, 4.75 × 10⁻¹⁶ for aligned vectors and 2.74 × 10⁻¹⁶ for sites. These satisfy the original 10⁻¹² arithmetic tolerance. The exported Berry phases are rounded to 14 decimal places in units of π to suppress differences between numerical libraries. Tests use the unrounded calculation.

If B₀ loses the compensating real-space phase, its amplitude error is |exp(−iksa)−1|/√10. The grid maximum is 0.632456. This test would fail even with correct eigenvalues if the reconstructed basis were wrong. Translating the coordinate origin by δa subtracts δ from each fractional coordinate and changes the embedded phase by −2πδ modulo 2π in this convention. Physically cutting a different bond changes a finite chain’s Hamiltonian. This exhibit computes the periodic relabeling alone.

## Near the closure

Write q = ka/π. The double nearest π is not π, so sin(π) evaluates to 1.2 × 10⁻¹⁶. Divided by a gap of the same order, that turns the band. Past |q| = 1/2 use d = 1 − |q|, which is exact in floating point, and

h = (1 − r) + 2r sin²(πd/2) − i r sgn(q) sin(πd).

At q = ±1 the sine terms vanish exactly and h = 1 − r is real. Momenta outside one zone are first reduced by the exact remainder modulo 2.

The gap is 2|h|. For |q| ≤ 2, when q and r each move by one floating-point step, it changes by at most 2(1 + π)ε max(1, r). Here ε = 2⁻⁵². This is the tolerance, 1.84 × 10⁻¹⁵ t₁ for r ≤ 1. Steps in q grow with |q|, so farther out a resolved label still holds for the exact input but no longer covers one step in it. The exhibit stays within |q| ≤ 1. Zero gap is labeled degenerate, a gap up to the tolerance unresolved, anything larger resolved. The first two return the rank-two projector and no band vector. The energy is never replaced by zero. Among the slider settings tested, all 201 ratios at ka/π = ±1 and ±0.99 and all 201 momenta at r = 0.99, 1 and 1.01, only the exact closure loses its phase.

Resolved means that the arithmetic can be trusted for the numbers supplied. It does not say that those numbers are known well enough. `one_input_step` in [near.json](near.json) lists how far the projector entry moves when one input changes by a single step.

These rules were fixed before the seeded cases were run:

| Quantity | Limit | Largest value |
|---|---|---|
| Projector Hermiticity, idempotence | 10⁻¹² | 0, 2.2 × 10⁻¹⁶ |
| Projector entry | 10⁻⁸ | 2.2 × 10⁻¹⁶ |
| Site amplitudes | 10⁻¹⁰ | 5.6 × 10⁻¹⁶ |
| Embedded phase, radians modulo 2π | 10⁻⁷ | 4.5 × 10⁻¹⁵ |

The first three rows cover 624 fixed cases (offsets 10⁻² to 10⁻¹⁴, both hopping sides, both shifts, both zone ends, six distances from each end) and 400 cases from seed 41300. The reference obtains the projector by Newton iteration for the matrix sign in 60 digit decimals. The loops use r = 0.6, 1.6 and 1 ± 10⁻², 10⁻⁶, 10⁻¹⁰, 10⁻¹⁴, both shifts, seven even grids from 8 to 800 points and 20 sets of random eigenvector phases from seed 41301. Moving the coordinate origin by a/4 changes every loop phase by −0.5π. Relabeling changes none of them.

A first run with seeds 41200 and 41201 met the same limits. Its site reference used double precision phases, so it was corrected and the study repeated with fresh seeds.

An odd grid steps over ka = π. At r = 1.000001 and 399 points it still returns 0.4π instead of 1.4π, however accurate each projector is. At r = 1.1 the same odd grid is correct.
