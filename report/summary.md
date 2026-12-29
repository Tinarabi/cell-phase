# Right at every point, wrong round the loop

Numerical study of an ideal chain. When does a sampled loop give the wrong phase?

**The setting.** A chain has two sites per cell, A and B, joined by two hopping strengths with ratio $r$. An electron state picks up a phase when its wave number goes once round, from $ka=0$ to $2\pi$. A computer takes $n$ equal steps and multiplies the overlaps of neighbouring states.

**The trap.** Every state can be right to fifteen digits and the phase still be wrong by π. More points do not remove the danger. With 399 points it remains.

**The finding.** Only the step across $ka=\pi$ can fail, where the two bands come closest. It fails for ratios strictly between 1 and a threshold that depends on the number of points, the start and the position of B. For B at 0.4 and a start at 0, that is 1.0124 with 9 points and 1.0000062 with 399. A formula gives it in advance.

![](figures/a09-all-loops.svg)

*The 1193 test loops with a predicted wrong range. Position 0 is equal hopping and 1 is the predicted threshold.*

**The test.** 2700 loops were drawn from a fixed design. One disagreement would have rejected the formula. There was none, and 539 loops were wrong as predicted. The 945 loops that contain $ka=\pi$ were all right. So were the 562 that skip it with B halfway along the cell.

**What failed.** A first formula left out the position of B and was right for only 40 of 60 trial loops. With unequal steps the rule does not hold.

**What to do.** For unequal hopping strengths, use equally spaced samples with one exactly at $ka=\pi$.

**What it does not show.** Everything is simulated on an ideal chain with one electron. No material was measured, and nothing is claimed for two or three dimensions.
