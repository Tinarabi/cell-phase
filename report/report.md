# Right at every point, wrong round the loop

When a sampled loop of accurate electron states gives the wrong phase, for an ideal chain with two sites per cell

## Summary

![Drawing of the whole story. Nine right states on a loop are joined into a wrong phase. Below, what goes wrong, what can be known and what stays open](figures/01-story.svg)

*Figure 1. The whole story. Right states, a wrong sum, and a rule that says when.*

An electron in a periodic chain has one state for each value of its wave number. When the wave number runs once through its whole range, the state comes back to itself with an extra phase. A computer finds this phase from a list of points on the loop. This report shows when that calculation fails although every state on the list is right.

For the chain studied here the answer is complete, given equal steps. The calculation can fail only if it steps over the point $ka=\pi$. It then fails for hopping ratios strictly between 1 and a threshold, and the threshold follows from the number of points, the starting point and the position of one site in the cell. The failure is always the same size, π.

The formula was tested on 2700 loops drawn from a fixed design. One disagreement would have rejected it. There was none. 539 loops gave a wrong phase, and all of them were predicted.

Three conditions belong to this result. It is simulated on an ideal chain, and no material was measured. The formula needs equal steps. Whether the condition has been published before was not checked.

## A scene and a trap

A computer is given nine equally spaced points on a loop. At each it computes the state of an electron, correct to fifteen digits. It combines the nine states into one number, the phase collected on the way round. The number is wrong by half a turn.

Eight points would have been right. Ten points would have been right as well. With 399 points the answer can still be wrong.

The sensible response is to check the states. They are fine. The next response is to take more points, and that can turn a wrong answer into a right one or a right one into a wrong one. A tempting lesson is that odd numbers are bad. That lesson is false too, as Section 9 shows.

## The idea

![Drawing of a path that bends round a post, with a photo before and after the bend, and an arrow that joins them on the wrong side](figures/02-idea.svg)

*Figure 2. The idea. A path whips round a post. Two sharp photos show where it was before and after. The short way from one to the other passes on the wrong side.*

The post stands for the number zero. The path is a complex number that describes the state, followed from one wave number to the next. The phase depends on whether the path goes round zero. The calculation sees only the photos, and it joins each pair by the shorter turn.

This is safe while each true turn is shorter than half a circle. Near a closing gap the path passes close to zero, and almost half a circle can fall into one step.

## The chain

![Drawing of one chain of A and B sites with two ways of drawing the box that names a cell](figures/03-chain.svg)

*Figure 3. The chain, and two ways of naming its cells. Thick bonds have hopping strength t₁ and dashed bonds t₂.*

Every cell of the chain holds two sites, A and B. An electron hops from A to the B of its own cell with strength $t_1$ and to the B of the cell before with strength $t_2$. Only the ratio $r=t_2/t_1$ matters. For a state with wave number $k$ in a chain with cell length $a$, define

$$
h=1+r\,e^{-ika}.
$$

This number adds the two ways from A to B, each with its phase. The two energies of the chain are $\pm|h|$ in units of $t_1$. In the lower state both sites carry equal weight, and the phase of B relative to A is the direction of $-h^*$, where the star reverses the sign of the imaginary part. The distance between the two energies, the gap, is $2|h|$. It closes only at $r=1$ and $ka=\pi$.

### A cell is only a name

Which A and which B belong to one cell is a choice. Choosing the other neighbour multiplies the number that stands for B by $e^{-ika}$. At $ka=\pi/2$ and $r=1.6$ the phase of B goes from −0.678π to 0.822π, while the energies stay at ±1.886796 and the amplitude on every real site stays as it was. The loop phase used here includes the position of B, so it does not depend on the naming. It does depend on where the origin is put.

### The path round zero

![The path of h* for a ratio below one, with zero outside, and above one, with zero inside](figures/04-path.svg)

*Figure 4. The path of $h^*$ over one loop, sampled at nine points. Left: ratio 0.6, and zero lies outside. Right: ratio 1.6, and zero is circled once. Drawn for this report. Data: [04-path.csv](data/04-path.csv).*

As $ka$ runs from 0 to $2\pi$, $h^*$ goes once round a circle of radius $r$ centred at 1. For $r>1$ the circle contains zero and the direction makes a full turn. For $r<1$ the direction swings out and back. With A at position 0 and B at $b$, in units of $a$ and with $0\le b<1$, the phase of the loop is

$$
\gamma=\pi b+\begin{cases}\pi & r>1\\ 0 & r<1\end{cases}\pmod{2\pi}.
$$

The first part comes from the position of B. The second counts whether zero is circled. With B at 0.4 the phase is 0.4π below $r=1$ and 1.4π above. At $r=1$ the gap is closed and no phase is defined.

## What the computer does

![Drawing of four steps: cut the loop, compare neighbours, multiply, read the angle. The second is the weak spot](figures/05-recipe.svg)

*Figure 5. The method. The turn in step 2 is known only up to whole turns. The two angles are an example.*

The loop is cut into $n$ equal steps. The overlap of the states at the two ends of a step is

$$
\ell=\tfrac12\left(1+e^{ix}\right),\qquad x=\Delta\arg h^*-\frac{2\pi b}{n}.
$$

Here $\Delta\arg h^*$ is the turn of the direction over the step, and the second term allows for the distance to B. The phase of the loop is minus the angle of the product of all overlaps [1]. Any arbitrary phase of a single state appears twice with opposite sign and cancels.

The angle of $\ell$ is half of $x$, with $x$ taken the short way round. If the true $x$ is larger than half a circle, the calculation uses $x$ minus a full circle. Half of a full circle is π, so one such step moves the result by π.

![The turn of each of nine steps, for a ratio of 1.005 with one wrong step and of 1.05 with none](figures/06-nine-steps.svg)

*Figure 6. One case step by step. Nine points from ka = 0, with B at 0.4. Bars: the turn that the calculation uses. Diamonds: the turn along the true path. Drawn for this report. Data: [06-nine-steps.csv](data/06-nine-steps.csv).*

At a ratio of 1.005 the fifth step truly turns by 182°, after allowing for B, and the calculation takes it as −178°. The computed phase is 0.40π and the true one 1.40π. At 1.05 the same step turns by 168° and is taken correctly.

![The two samples on either side of ka = pi, seen from zero, for a ratio of 1.005 and of 1.05](figures/07-crossing.svg)

*Figure 7. The same fifth step seen from zero, the black point. Dashed: the true path. Open circle: where it is at ka = π. Arc: the way the calculation goes round. Here the turn is that of $h^*$ itself, before allowing for B. Drawn for this report. Data: [07-crossing.csv](data/07-crossing.csv).*

In Figure 7 the right panel shows a turn of 184° done correctly, although it is more than half a circle. The calculation subtracts $2\pi b/n$ first, here 16°. For ratios above 1 this moves the limit from 180° to 196°. The left panel has a true turn of 198°, just over that limit, and the calculation goes 162° the other way.

## The formula

Let $d=\pi/n$ be half a step, $u$ the angle from $ka=\pi$ to the middle of the step that crosses it, and $w=(1-2b)d$. Setting the turn of the crossing step equal to its limit gives one quadratic equation for the ratio at which the answer flips,

$$
r^2\sin(d+w)-2r\,\sin w\,\cos u-\sin(d-w)=0 .
$$

It has one positive root $r_c$. In words: the two ends of the step, seen from zero, lie at exactly the limiting angle. If the step is centred on $ka=\pi$, then $u=0$ and

$$
r_c=\frac{\cos(\pi b/n)}{\cos(\pi(1-b)/n)}\approx 1+\frac{(1-2b)\,\pi^2}{2n^2}.
$$

**The phase is wrong by π strictly between 1 and $r_c$.** Outside that interval it is right except at the endpoints. At $r=1$ the gap closes. At $r=r_c\ne 1$ the corrected turn is half a circle, so the overlap vanishes and the sampled phase is undefined. For $b<1/2$ the wrong range lies above 1, and for $b>1/2$ below.

### Why no other step can fail

For $r>1$ every step turns forward. A failure needs a turn of more than half a circle. Seen from zero, an arc shorter than half the circle covers more than half a turn only if zero lies between the arc and its chord. Zero lies in the direction $ka=\pi$ from the centre, so the arc must contain that point.

For $r<1$ zero lies outside the circle and no turn reaches half a circle. A failure would need a backward turn of more than $\pi-2bd$. A step that does not contain $ka=\pi$ turns backward by at most $\pi/2-d$, which is too little for any $b<1$ and $n\ge3$. The full argument is in [LOOP.md](../LOOP.md).

### The limiting case

At $b=1/2$ the threshold is exactly 1 and the wrong range is empty. The reason can be seen without the formula. The number $e^{-ika/2}h^*$ equals $(1+r)\cos(ka/2)+i(r-1)\sin(ka/2)$. This runs along half an ellipse around zero, always in one sense. It turns by half a circle over the whole loop, so no single step can turn by more.

## The test

![Flow drawing. A fixed design gives loops to the formula and to the chain solver, and the two phases must agree](figures/08-test.svg)

*Figure 8. How the formula could have failed. The formula and the solver receive the same loops. One disagreement is enough to reject the formula.*

The design states these points.

- **Loops.** 2700 loops from one random seed, with 5 to 400 steps. A third start at $ka=0$, a third half a step later and a third anywhere. A third have B at 0.4, a third at 0.5 and the rest between 0.02 and 0.98.
- **Hard cases.** Many ratios are placed close to the predicted threshold, from a relative distance of 10⁻⁹ up to 10⁻¹. In the drawn set 549 loops lie within a millionth of it.
- **Arbitrary phases.** Every state is multiplied by a random phase, which the product must cancel.
- **Decision.** Every computed phase must agree with the prediction within 10⁻⁶ radians. No loop that contains $ka=\pi$ and none with B at 0.5 may be wrong.

The states come from the study's solver, which knows nothing of the formula. The repository saved the design, the code and the results in one commit. The statement that the design came first therefore rests on the study's own record. The proof that no other step can fail was written after the test.

## Results

![Test loops placed by their hopping ratio. All wrong answers lie between equal hopping and the predicted threshold](figures/09-all-loops.svg)

*Figure 9. The main result. The 1193 test loops with a predicted wrong range. Across: the ratio, rescaled so that 0 is equal hopping and 1 is the threshold. Up: the number of points. Crosses: phase wrong by π. The scale is linear in the middle and logarithmic outside. Data: [09-all-loops.csv](data/09-all-loops.csv), from [loops.csv](../loop/loops.csv).*

| Loops | Number | Wrong by π | As predicted |
|---|---:|---:|---:|
| contain ka = π | 945 | 0 | 945 |
| skip it, B at 0.4 | 606 | 261 | 606 |
| skip it, B at 0.5 | 562 | 0 | 562 |
| skip it, B elsewhere | 587 | 278 | 587 |

All 2700 loops came out as predicted, 539 wrong and 2161 right. The first and third rows have no wrong range. They hold 1507 loops, which Figure 9 leaves out, and every one was right. The largest difference from the predicted phase was 7.9 × 10⁻⁸ radians.

The share of wrong loops says nothing about how often a real calculation fails. The design placed ratios near the threshold on purpose. The wrong loop farthest from equal hopping had a ratio 0.16 away from 1. The longest wrong loop had 392 points.

### A map for nine points

![Map of loops with nine points. The wrong answers fill the wedge between equal hopping and a line from the formula, and the wedge vanishes when B sits halfway along the cell](figures/10-map.svg)

*Figure 10. Outcomes for nine points from ka = 0. The line comes from the formula and was not fitted. Open circles: closed gap, where no phase exists. Data: [10-map.csv](data/10-map.csv), from [scan.csv](../loop/scan.csv).*

This map was drawn after the test, from 475 further loops. Of these, 102 are wrong, and they are the 102 inside the predicted wedge.

## Why more points are not enough

![Width of the wrong range against the number of points, falling on a straight line](figures/11-width.svg)

*Figure 11. How far the wrong range reaches above 1, for an odd number of points from ka = 0 and B at 0.4. Points: found by halving an interval on the computed phase, without the formula. Drawn for this report. Data: [11-width.csv](data/11-width.csv).*

The range shrinks like $1/n^2$. It ends at 1.0417 for 5 points, at 1.0124 for 9 and at 1.0000062 for 399. It never vanishes for this kind of grid. Formula and bisection agree in the width to a relative 3.6 × 10⁻¹¹.

![Four loops with 9 and 10 points, from 0 and shifted by half a step. Two of them have a sample at ka = pi](figures/12-odd-even.svg)

*Figure 12. The cause is the missing sample.*

An even number of points from $ka=0$ contains $ka=\pi$ and has no wrong range. This is why 8 and 10 points are right where 9 fail. The cause is the missing point and not the odd number. An even grid that starts half a step later skips $ka=\pi$ and fails in the same way as an odd one does.

### The position of B matters

![Ratio at which the answer flips against the position of B, for 5, 9 and 31 points](figures/13-position-of-b.svg)

*Figure 13. The ratio at which the answer flips, for grids from ka = 0. All lines cross 1 where B is halfway. Drawn for this report. Data: [13-position-of-b.csv](data/13-position-of-b.csv).*

The sites carry the same energies wherever B is drawn. The phase of the loop includes the position, and so does each step. Moving B from 0 towards 1 takes the wrong range from above 1 to below 1.

## Where it breaks

![Drawing of three things that did not work: the first formula, unequal steps, and a small overlap as a warning](figures/14-traps.svg)

*Figure 14. Three failures. Each has a part below.*

### A first formula that was wrong

The first version of the formula left out the position of B. It was right for only 40 of 60 trial loops and was replaced. The present version was then right for 180 of 180 trial loops with a new seed, before the design was fixed. These two counts come from the design note. The trial loops themselves were not saved.

### Unequal steps

![Three samples that sit together on the circle, and the turn of each step, with the long step taken the wrong way](figures/15-unequal-steps.svg)

*Figure 15. Three unequal steps at ratio 1.5, with B at 0.4. The samples are at ka = π, π + 0.1 and π + 0.2. Left: all three sit near zero. Right: the long step truly turns by 188° and is taken as −172°. Drawn for this report. Data: [15-unequal-steps.csv](data/15-unequal-steps.csv).*

This loop contains $ka=\pi$ and is still wrong, 0.40π in place of 1.40π. The formula holds for equal steps only. Methods that place points freely need another check.

### A small overlap is a hint and no proof

The size of an overlap is $|\cos(x/2)|$, so it is small when a step turns by nearly half a circle. On every wrong test loop at least one overlap is smaller than 0.14. The hint is weak in the other direction, because 516 of the 2161 right loops also have one as small as the largest of these. For the nine-point example the smallest overlap is 0.02 at the wrong ratio 1.005 and 0.10 at the right ratio 1.05. This count was made for this report.

## Are the states right?

![Difference between computed and predicted phase against the distance from the threshold, for all test loops](figures/16-margin.svg)

*Figure 16. Every test loop. Across: relative distance of the ratio from the threshold. Up: difference between computed and predicted phase. Data: [16-margin.csv](data/16-margin.csv).*

Close to the threshold the critical overlap is nearly zero, and rounding has more effect on its angle. The difference grows as the distance shrinks. It stays below the limit of 10⁻⁶ radians for every loop.

The states were also checked alone. On 600 new states, half of them very close to the closing gap, the solver agreed with a calculation in 50 digits. The largest errors were 1.9 × 10⁻¹⁶ in the projector, 8.6 × 10⁻¹⁶ in a site amplitude and 3.4 × 10⁻¹⁶ relative in the energy. The projector is a small matrix that describes the state without its arbitrary phase. A separate diagonalization of 1,136 cases agreed to better than 10⁻¹⁵.

### Near the closing gap

![Largest error of the first and the present solver, and the effect of rounding an input, against the distance from equal hopping](figures/17-near-closure.svg)

*Figure 17. Left: largest error in the projector over the fixed cases. Open squares: some cases were called closed and are left out, so the error looks smaller than it is. Right: how far the projector moves when an input changes by one rounding step. Drawn for this report. Data: [17-near-closure.csv](data/17-near-closure.csv).*

Near $r=1$ and $ka=\pi$, $h$ is a difference of two nearly equal numbers. The first version of the solver lost digits there. At a ratio of 1 + 2 × 10⁻¹² its projector was wrong by 3.1 × 10⁻⁵, and at 1 + 5 × 10⁻¹³ it called the gap closed. Over the fixed cases its largest error was 1.3 × 10⁻⁴.

The present solver first measures the distance from $ka=\pi$, which a computer can do exactly. In 1,024 cases near the closure, 624 fixed and 400 drawn at random, its largest error was 2.2 × 10⁻¹⁶. It calls a gap below 1.8 × 10⁻¹⁵ $t_1$ unresolved and then gives no phase.

This accuracy belongs to the numbers as supplied. If the ratio or the wave number is off by one rounding step, the projector can move by 3.5 × 10⁻⁴ at a distance of 10⁻¹² and by 0.035 at 10⁻¹⁴.

## What to do with it

![Width of the wrong range against the starting point of a nine-point grid, falling to zero where ka = pi is sampled](figures/18-shifted-grid.svg)

*Figure 18. Nine points with a shifted start, for B at 0.1 and at 0.4. The wrong range narrows as a sample approaches ka = π and vanishes when one lies there. Drawn for this report. Data: [18-shifted-grid.csv](data/18-shifted-grid.csv).*

For unequal hopping strengths in this chain, use equally spaced samples with one exactly at $ka=\pi$, where the two bands come closest. Of two grids with $n$ equal steps, one from $ka=0$ and one half a step later, exactly one contains that point. It is the first if $n$ is even and the second if $n$ is odd.

For another model the closest approach may lie elsewhere, and this formula does not apply. The idea behind it suggests looking at the step with the smallest overlap and cutting that step first. That advice was not tested here.

![Closing map. The question in the middle: when does a sampled loop go wrong. Around it the condition, the cure, the test and what is open](figures/19-closing.svg)

*Figure 19. The study on one page.*

## What this does not show

- It is arithmetic on an ideal, infinite chain with one electron. A real chain has ends, disorder and other bands. No material was measured.
- The formula needs equal steps, at least three of them, and a position of B from 0 up to but not including 1.
- Calculations in two or three dimensions also take angles the short way round. A related limit is known there. A lattice version of the Chern number is right on a mesh that is fine enough, and its authors estimate the critical mesh size [2]. The present formula says nothing about it.
- The condition was derived and tested here. Whether it has been published before was not checked.
- The code that evaluates the formula loses digits when B is within about 10⁻⁸ of position 1. The test went up to 0.98.

A single test loop on the wrong side of the threshold would have refuted the formula. A useful next test is the same question for unequal steps.

## Record of changes

The first formula was replaced before the design was fixed. The first version of the solver was replaced before the loops were run. The proof and the map of Figure 10 came after the test. For the states near the closing gap a first run met the same limits. Its reference used phases in ordinary precision, so it was corrected and the study repeated with new seeds. No limit was changed.

\newpage

## Reproduce it

Python 3.13 with `requirements.txt`, and Node 24. From the repository root:

```sh
python -m unittest           # 37 tests
python loop.py               # the test of 2700 loops
python near.py               # states close to the closing gap
python report/figures.py     # also needs matplotlib
python report/quoted.py      # every quoted number
```

## References

1. J. K. Asbóth, L. Oroszlány and A. Pályi, *A Short Course on Topological Insulators* (Springer, 2016). arXiv:1509.02295. Equation 2.5 defines the phase of a closed list of states.
2. T. Fukui, Y. Hatsugai and H. Suzuki, Chern numbers in discretized Brillouin zone: efficient method of computing (spin) Hall conductances, *Journal of the Physical Society of Japan* **74**, 1674 (2005). arXiv:cond-mat/0503172. Equation 15 estimates the critical mesh.
