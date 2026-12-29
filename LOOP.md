# When a sampled loop loses the winding

## Design, fixed before the study cases were drawn

24 December 2026 UTC. Everything here is arithmetic on an ideal two-site chain. The solver in `cell.js` is unchanged.

**Question.** An earlier check found one loop, 399 points at t₂/t₁ = 1.000001, whose phase is off by π although every projector in it is accurate. When does that happen?

**Prediction.** Only the step that jumps over ka = π can go wrong. A grid that samples ka = π is always right. Any other grid of n steps is right for ratios outside a gap between 1 and a threshold r, and wrong inside it. Let b be the position of orbital B in units of the lattice constant, u the angle from ka = π to the middle of the step that crosses it, d = π/n and w = (1 − 2b)d. The threshold solves

r² sin(d + w) − 2r sin(w) cos(u) − sin(d − w) = 0.

For a step centred on π it is cos(bd)/cos((1 − b)d). At b = 1/2 it equals 1, and no grid should fail.

**How the formula got here.** A first version ignored b. It was right for 40 of 60 pilot loops and was replaced. The version above was right for 180 of 180 loops from pilot seed 51000. The pilot output of the first version is not part of the evidence below.

**Loops.** 2700 loops from seed 52000. Between 5 and 400 steps, log-uniform. A third start at ka = 0, a third half a step later and a third at a random point. A third have b = 0.4, a third 0.5 and the rest between 0.02 and 0.98. Ratios lie within a relative 10⁻⁹ to 10⁻¹ of the threshold, or between it and 1, or anywhere from 0.02 to 50. Both cell labels occur. Every eigenvector gets a random phase.

**States.** 600 single states from seed 52001. Half have ratios from 0.02 to 50, beyond the earlier limit of 2, and momenta over two zones. Half lie within 10⁻¹⁴ to 10⁻² of a closure at ka = ±π. The reference is mpmath at 50 digits.

**Decisions.**

1. Every loop phase agrees with the prediction within 10⁻⁶ radians modulo 2π. One disagreement is enough to reject the formula.
2. No loop that samples ka = π and none with b = 1/2 is wrong.
3. Projector entries within 10⁻⁸, site amplitudes within 10⁻¹⁰, relative energy within 10⁻¹² for resolved states. States labelled unresolved are counted.

## Derivation

This section was added after the test. It holds for equal steps, n ≥ 3, r > 0, A at position 0 and 0 ≤ b < 1.

The lower-band vector is (1, −h*/|h|)/√2 with h* = 1 + r exp(ika). Between two samples the link is (1 + e^{ix})/2, where x is the turn of arg h* minus 2πb/n. Its argument is half of x, taken the short way round. The loop phase is minus the sum of these arguments, and one step taken the wrong way round changes it by π.

Take the step over ka = π. Call its ends π − α and π + β, so that α + β = 2d and u = (β − α)/2. The two ways round are equal when the product (1 − r e^{−iα})(1 − r e^{−iβ}) has the argument π − 2bd. Multiplying by e^{id} gives

(1 + r²) cos d − 2r cos u + i(1 − r²) sin d with argument π + (1 − 2b)d,

and the ratio of its imaginary and real part is the equation above. It has one positive root, since sin(d + w) > 0 and sin(d − w) ≥ 0. For a centred step and small d the threshold is close to 1 + (1 − 2b)d²/2, so for centred steps the wrong range shrinks like 1/n².

At b = 1/2 write exp(−ika/2)h* = (1 + r) cos(ka/2) + i(r − 1) sin(ka/2). This is half an ellipse around zero. It turns by π over the whole loop and always in one sense, so no single step can reach π.

### Why no other step can fail

* **r > 1.** Every step turns forward. A failure needs a turn of more than π + 2bd, so at least π. Seen from zero, an arc of the circle of length 2d < π covers more than half a turn only if zero lies between the arc and its chord. Zero lies in the direction ka = π from the centre, so that arc contains ka = π.
* **r < 1.** Zero lies outside the circle, so every turn is smaller than π in size. A failure needs a backward turn of more than π − 2bd. A step that does not contain ka = π turns backward by at most π/2 − d. A failure would then need d(2b − 1) > π/2, which is impossible for d ≤ π/3 and b < 1.

With unequal steps this fails. The points ka = π, π + 0.1 and π + 0.2 contain ka = π and still give a phase wrong by π at r = 1.5 and b = 0.4. Outside 0 ≤ b < 1 other steps can fail too.

`threshold` in loop.py loses digits when b is within about 10⁻⁸ of 1. The test used b up to 0.98.

## Result

| Loops | Number | As predicted | Wrong phase |
|---|---:|---:|---:|
| grid samples ka = π | 945 | 945 | 0 |
| grid skips it, b = 0.4 | 606 | 606 | 261 |
| grid skips it, b = 0.5 | 562 | 562 | 0 |
| grid skips it, b elsewhere | 587 | 587 | 278 |

All three decisions were met. The largest difference from the predicted phase was 7.9 × 10⁻⁸ radians. All 600 states were resolved. The largest errors were 1.9 × 10⁻¹⁶ in the projector, 8.6 × 10⁻¹⁶ in a site amplitude and 3.4 × 10⁻¹⁶ relative in the energy.

The map in `figures/region.svg` was drawn after this result, from 475 further loops of nine points ([scan.csv](loop/scan.csv)). At t₂/t₁ = 1 the gap is closed and there is no phase to compare with. Of the other loops, 102 are wrong, and they are the 102 inside the predicted region.

Whether this condition has been published before was not checked.

Commands: `python loop.py`, about 1.5 minutes on one slow core, then `python loop_page.py`.
