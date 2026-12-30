**Condensed matter** · [Article](article.md) · [PDF](report/article.pdf) · [Figure data](report/data/) · [Download ZIP](https://github.com/Tinarabi/cell-phase/archive/refs/heads/main.zip)

# A half-turn error in geometric phase

A chain with two sites per cell gives a clean test of an awkward numerical failure. Each sampled state can be accurate while the phase around the loop is off by π.

![Map of loops with nine points. The wrong answers fill the wedge between equal hopping and a line from a formula. The wedge vanishes when B sits halfway along the cell](report/figures/a10-map.svg)

> **Try it yourself** · Extract the [ZIP](https://github.com/Tinarabi/cell-phase/archive/refs/heads/main.zip) and open `report/experiment.html` in a browser. Look for the unsampled point at the gap and compare loops with different numbers of samples.

[Check the results](#check-the-results) · [Full report](report/report.pdf)

## What the experiment shows

An electron state is computed at a few equally spaced points on a loop, each correct to fifteen digits. Combined, they give the phase that the state collects on the way round. The answer can be wrong by π, half a turn, with no warning.

- For this chain it can happen only if the loop skips one point, *ka* = π, and then only for hopping ratios strictly between 1 and **a threshold known in advance**.
- The formula was right for all 2700 loops of a test with a fixed design. 539 of them gave a wrong phase, each one predicted.
- With site B at 0.4 of the cell, the threshold for 9 points from *ka* = 0 is about 1.0124. For 399 points it is about 1.0000062.
- Everything is simulated on an ideal chain. No material was measured.

[![The live experiment: the states as beads on a path round zero, with sliders for the grid and the chain](report/figures/experiment.jpg)](report/experiment.html)

**[Play with it](report/experiment.html)** · [read the article](article.md) · [technical report (PDF)](report/report.pdf) · [one-page summary (PDF)](report/summary.pdf) · [slides (PDF)](report/slides.pdf) · [all figures and data](report/README.md)

*Download `experiment.html` and open it. It needs no server and no network.*

## The idea

![Two samples on either side of the critical point, seen from zero. For one ratio the calculation goes round the wrong way, for the other the right way](report/figures/a07-crossing.svg)

Two neighbouring states are like two sharp photos of a path, here the thin curve. The calculation joins them round zero by the shorter way. If the path passes on the other side, the answer is off by π.

## Every wrong answer was predicted

![Test loops placed by hopping ratio. All wrong answers lie between equal hopping and the predicted threshold](report/figures/a09-all-loops.svg)

The figure shows the 1193 loops that have a wrong range. The other 1507 have none, and all of them came out right. An earlier formula left out the position of B and was right for only 40 of 60 trial loops.

## What to do with it

For unequal hopping strengths, use equally spaced samples with one exactly at *ka* = π. Of two equal-step grids, one from *ka* = 0 and one shifted by half a step, exactly one has it.

## Check the results

Use Python 3.13 from the repository root. Install Node.js 24 for the browser calculation tests. Create a separate environment for the [pinned packages](requirements.txt). The interactive experiment runs without Python.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python report/quoted.py --check
python -m unittest -q
```

<details>
<summary>Windows Command Prompt</summary>

```bat
python -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
set OPENBLAS_NUM_THREADS=1
set PYTHONUTF8=1
python report/quoted.py --check
python -m unittest -q
```

</details>

On Windows with Python 3.13, the reported values matched the saved results. **36 of 37 tests passed.** The last digits of the regenerated parameter `t` differ from the saved seed table. Failed checks were `test_cases_from_the_seed`.

## Reproduce the analysis

Run these commands in a fresh copy to keep the saved outputs intact. Python 3.13 and Node 24.

```sh
python loop.py               # the test of 2700 loops, 1 to 2 minutes
python near.py               # states close to the closing gap
```

## Repository guide

| Path | Content |
|---|---|
| `cell.js`, `loop.py` | the chain solver, the formula and its test |
| `near.py`, `oracle.py`, `independent.py` | checks against other routes |
| `loop/`, `near.json`, `berry.json` | saved results, every loop included |
| [`LOOP.md`](LOOP.md), [`METHODS.md`](METHODS.md) | design, derivation, methods |
| `report/` | documents, figures, tables, live experiment |
| [`NOTES.md`](NOTES.md) | detailed notes and the earlier front page |
| [`index.html`](index.html), [`loop.html`](loop.html) | two smaller pages |

## Limits

The formula needs equal steps and holds for this chain. It says nothing about two or three dimensions. Whether it has been published before was not checked. The design and the results were saved in one commit, so their order rests on the study's own statement.
