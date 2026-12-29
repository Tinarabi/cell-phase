# The point you must not skip

A computer is given nine equally spaced points on a loop. At each of them it calculates the state of an electron in a simple chain, correct to fifteen digits. It then combines the nine states into a single number, the phase that the state collects on its way round. That number is wrong by π.

No rounding was careless and no program failed. Ten points would have given the right answer. So would 8, or 400. With 399 points the answer can still be wrong.

![Two circles around a common centre, each with nine points. The larger one encloses the point zero, the smaller one leaves it outside](report/figures/a04-path.svg)

*The state of the chain, followed once round the loop at nine points, for two chains. What matters is whether the path encloses zero.*

This article describes when that error occurs in one simple chain, and how a formula for it was tested. Everything is simulated, and no material was measured.

## A chain and its cells

The chain is a long row of cells, each with two sites, A and B. An electron passes from A to the B on one side with strength $t_1$ and to the B on the other side with strength $t_2$. Only the ratio $r=t_2/t_1$ matters.

![A row of sites A and B drawn twice. A frame marks one cell, once with the B after A and once with the B before it](report/figures/a03-chain.svg)

*One chain, and two ways to name its cells. The sites and the bonds are the same.*

Which A and which B form a cell is a matter of naming. Another choice changes the number that stands for B and leaves everything physical as it was. [An interactive page](index.html) shows this.

A state that travels along the chain has a wave number $k$. With the cell length $a$, it is described by one complex number,

$$
h=1+r\,e^{-ika}.
$$

The two energies of the chain are $\pm|h|$ in units of $t_1$. The phase of B relative to A is the direction of $-h^*$, where the star denotes the complex conjugate. As $ka$ runs from 0 to $2\pi$, $h^*$ follows a circle of radius $r$ around the point 1. For $r>1$ the circle encloses zero, and for $r<1$ it does not.

## A phase from a loop

The phase collected on this way round is a Berry phase. With A at position 0 and B at $b$, in units of $a$ and with $0\le b<1$, it is

$$
\gamma = \pi b + \begin{cases}\pi & r>1\\ 0 & r<1\end{cases}\pmod{2\pi}.
$$

At $r=1$ the two energies meet at $ka=\pi$, and no phase is defined.

A computer replaces the circle by $n$ equal steps. It multiplies the overlaps of neighbouring states and reads the phase from the angle of the product [1]. For each step it needs the turn of $h^*$, less a small term $2\pi b/n$ for the distance to B. A turn is known only up to whole circles. The calculation therefore takes the shorter way round, which is safe as long as the true turn is less than half a circle.

## The step over π

When $r$ is close to 1, the path passes close to zero at $ka=\pi$, and there its direction changes almost at once. If one sample falls on this point, two steps share the change. If the samples fall on either side, a single step must carry nearly half a circle.

![The two samples on either side of ka = pi, seen from zero. For a ratio of 1.005 the true turn is 198 degrees and the calculation takes 162 degrees the other way. For 1.05 the true turn of 184 degrees is kept](report/figures/a07-crossing.svg)

*The critical step on a grid of nine points, with B at 0.4. Thin curve: the true path, which passes zero on the left. Arc: the way taken by the calculation.*

On the left the calculation takes the wrong way. That step is off by a full circle, the phase takes half of it, and the result is wrong by π. The right panel shows 184° done correctly, although it is more than half a circle. The reason is the position of B. The calculation first subtracts $2\pi b/n$, here 16°, and for ratios above 1 this moves the limit to 196°.

The ratio at which the answer changes follows from setting the turn equal to that limit. For a step centred on π,

$$
r_c=\frac{\cos(\pi b/n)}{\cos(\pi(1-b)/n)}\approx 1+\frac{(1-2b)\,\pi^2}{2n^2}.
$$

[The general case](LOOP.md#derivation) allows any starting point and leads to one quadratic equation. The phase is wrong strictly between 1 and $r_c$. At $r=1$ the two energies meet. At $r=r_c\ne 1$ the overlap is zero and the sampled phase is undefined. Beyond these endpoints the phase is right because [no other step can fail](LOOP.md#why-no-other-step-can-fail).

![Width of the wrong range against the number of points, on a falling straight line from 5 to 399 points](report/figures/a11-width.svg)

*The width of the wrong range, for odd numbers of points from ka = 0 and B at 0.4. Points: found by halving an interval, without the formula.*

For nine points and B at 0.4 the wrong range ends at 1.0124. For 399 points it ends at 1.0000062. More points make the range smaller, in proportion to $1/n^2$, but they need not remove it.

## A prediction that can fail

The formula was tested on 2700 loops drawn at random by a [design fixed in advance](LOOP.md). They had 5 to 400 points, various starting points and various positions of B. Many ratios lay within a millionth of the predicted edge. One disagreement would have been enough to reject the formula.

| Loops | Number | Wrong by π | As predicted |
|---|---:|---:|---:|
| contain ka = π | 945 | 0 | 945 |
| skip it, B at 0.4 | 606 | 261 | 606 |
| skip it, B at 0.5 | 562 | 0 | 562 |
| skip it, B elsewhere | 587 | 278 | 587 |

**The prediction was right for all 2700, including the 539 that gave a wrong phase.**

![The test loops by hopping ratio. All wrong answers lie in a narrow band between equal hopping and the predicted threshold](report/figures/a09-all-loops.svg)

*The 1193 loops for which the formula predicts a wrong range. The others have none, and none of them was wrong.*

The repository saved the design together with the results, so their order rests on the study's own statement. The share of wrong loops has no wider meaning, because many ratios were placed near the edge on purpose.

An earlier formula failed. It left out the position of B and was right for only 40 of 60 trial loops. That failure is how the position entered the present one.

![Outcomes for loops of nine points, by position of B and hopping ratio. The wrong answers fill a wedge that closes where B lies halfway along the cell](report/figures/a10-map.svg)

*Loops of nine points from ka = 0, computed after the test. Orange: wrong by π. The sloping line comes from the formula and was not fitted.*

The wedge closes where B lies halfway between its neighbours. There the direction, corrected for position, always turns in one sense, and by half a circle over the entire loop. No single step can turn by more.

## Small is not closed

The argument requires states that are right even when the two energies almost meet. There $h$ is the difference of two nearly equal numbers, and a careless formula loses its digits. The program used here first measures the distance from $ka=\pi$, which a computer can do exactly. On 600 new states, half of them very close to that point, it agreed with a calculation in 50 digits to within 9 × 10⁻¹⁶.

## What this does not show

The chain is ideal and infinite, and it holds one electron. A real chain has ends, disorder and other bands.

The formula requires equal steps. With unequal steps a loop can contain $ka=\pi$ and still be wrong. Samples at $\pi$, $\pi+0.1$ and $\pi+0.2$ show this for $r=1.5$ and B at 0.4.

Nothing is claimed for two or three dimensions, where a related limit is known. A lattice version of the Chern number is right on a mesh that is fine enough, and its authors estimate the critical size [2]. Whether the present condition has been published before was not checked.

## A simple remedy

For unequal hopping strengths in this chain, take equal steps and include $ka=\pi$. Of two grids with $n$ equal steps, one from $ka=0$ and one half a step later, exactly one contains $ka=\pi$. It is the first if $n$ is even and the second if $n$ is odd.

The [technical report](report/report.md) gives every step of the argument. The [live experiment](report/experiment.html) lets the reader move the samples by hand, and [a smaller page](loop.html) shows a single loop. After the [setup](NOTES.md#reproduce), one command repeats the test:

```sh
python loop.py
```

## References

1. J. K. Asbóth, L. Oroszlány and A. Pályi, *A Short Course on Topological Insulators* (Springer, 2016). [arXiv:1509.02295](https://arxiv.org/abs/1509.02295). Equation 2.5 defines the phase of a closed list of states, and chapter 1 treats this chain.
2. T. Fukui, Y. Hatsugai and H. Suzuki, Chern numbers in discretized Brillouin zone: efficient method of computing (spin) Hall conductances, *Journal of the Physical Society of Japan* **74**, 1674 (2005). [arXiv:cond-mat/0503172](https://arxiv.org/abs/cond-mat/0503172). Equation 15 estimates the critical mesh.
