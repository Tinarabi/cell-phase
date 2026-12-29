# Notes: renaming the cell, sampling the loop, and the closing gap

The earlier front page of this study, kept in full.

Why does a Bloch eigenvector rotate when every physical site stays put?

And when does a computer get the phase of a whole loop wrong, although every vector on it is right?

![Map of loops with nine points. Wrong answers fill exactly the wedge between the closed gap and a formula. The wedge vanishes when B sits halfway along the cell](figures/region.svg)

**For this chain, a loop of equally spaced points can be wrong only if it skips ka = π, and then only for hopping ratios between 1 and a threshold known in advance.** The formula was right for all 2700 loops of a test fixed beforehand, 539 of which gave a phase wrong by π. With B halfway along the cell no such grid fails. For the chain below, with B at 0.4, a loop of 9 points is wrong between ratios 1 and 1.0124, one of 399 points between 1 and 1.0000062.

[Read the article](article.md) · [walk around the loop](loop.html) · [derivation, design and result](LOOP.md) · [every loop](loop/loops.csv)

## Move one cell label

![The relabeled B orbital rotates by a quarter turn while both band energies stay fixed](chain.svg)

[Open the exhibit](index.html) locally. Set **Cell shift** to zero, then back to one. At half the zone edge the B coefficient rotates by −π/2 modulo 2π. Both energies stay at ±1.886796 in units of t₁. The ten physical amplitudes below the plot agree to floating-point precision.

| Experiment | B phase, reference → relabeled | Physical comparison |
|---|---|---|
| ka = π/2, t₂/t₁ = 1.6 | −0.678π → 0.822π | Same site amplitudes |
| ka = 0 | Same modulo 2π | Same matrix |
| ka = π, t₂/t₁ = 1 | Undefined | Same rank-two projector |

## How close to a closing gap can a band be trusted?

The lower-band projector stays correct to 2.2 × 10⁻¹⁶ in 1,024 cases with hopping ratios and momenta between 10⁻² and 10⁻¹⁴ from the closure, against 60 digit arithmetic. The first version of this solver was wrong by 3.1 × 10⁻⁵ at t₂/t₁ = 1 + 2 × 10⁻¹² and called 1 + 5 × 10⁻¹³ a closed gap.

A gap is now reported beside its tolerance, 1.8 × 10⁻¹⁵ t₁ near equal hopping. Above it the band is **resolved**, which means the arithmetic can be trusted for the exact numbers supplied. At or below it the band is **unresolved**. Exactly zero is **degenerate**. Neither gets a phase arrow, and the energy is reported as computed. In the exhibit, use the list under the sliders to compare the three cases.

The limit is on the inputs. The numbers above take ka/π and t₂/t₁ as exact. If either is off by one floating-point step, the off-diagonal projector entry can move by 3.5 × 10⁻⁴ at an offset of 10⁻¹² and by 0.035 at 10⁻¹⁴. See [the results](near.json) and [the method](METHODS.md#near-the-closure).

The chain is infinite and periodic. The shaded region groups sites for bookkeeping. Changing the termination of a finite chain would be a different experiment.

[Predict the change](index.html) with the two reveals. Compare the site overlap with the deliberately incomplete reconstruction of B₀. At half the zone edge omitting its compensating phase gives an absolute error of 0.4472. At the closed gap the exhibit reports the dimension of the eigenspace instead of a single phase. Save current state exports the active matrix and site data.

## Reproduce

A browser suffices for the sliders. Use Node 24 and Python 3.13 for the independent numerical checks. The analytic JavaScript renderer rebuilt [the scene](chain.svg) and [its numerical state](state.json) in 0.096 s on ARM64 Linux.

```sh
node cell.js --build
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest
python oracle.py
python independent.py
python near.py
python loop.py
python loop_page.py
```

The Python oracle diagonalizes both Hamiltonians independently and aligns the eigenvectors. Across 24 fixed cases and 256 seeded samples the largest component discrepancy from JavaScript was 5.56 × 10⁻¹⁶ or less. Tests include a deliberately inconsistent bond operator, a closed gap and decoupled dimers. `near.py` takes about 15 s and rewrites `near.json`. Its last digits may differ with another math library.

See [the derivation](METHODS.md) and [Berry phase exercise results](berry.json). All observations are analytic or numerical. No material parameters or measurements are inferred.
