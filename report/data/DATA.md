# Data behind the figures

Each file holds the values drawn in the figure with the same number, and in the article figure whose name starts with an a and the same number. Everything is computed on an ideal chain. Ratios are t₂/t₁, positions of B are in units of the cell length, and angles are in degrees unless a column says otherwise.

| File | One row is | Columns |
|---|---|---|
| `04-path.csv` | one point of a nine-point loop | ratio, ka over π, real and imaginary part of h*, its direction. **Made for this report** |
| `06-nine-steps.csv` | one step of a nine-point loop | ends of the step, true turn, turn used by the calculation. **Made for this report** |
| `07-crossing.csv` | one ratio | the two samples beside ka = π, true turn, used turn. **Made for this report** |
| `09-all-loops.csv` | one test loop with a wrong range | row in the saved table counted from 0, points, ratio, threshold, position in the range, wrong or not |
| `10-map.csv` | one loop of the map | position of B, ratio, wrong or not. Empty where the gap is closed |
| `11-width.csv` | one number of points | width of the wrong range by the formula, by bisection and for small steps. **Made for this report** |
| `13-position-of-b.csv` | one position of B | ratio at which the answer flips, by bisection and by the formula. **Made for this report** |
| `15-unequal-steps.csv` | one of three unequal steps | ends of the step, true turn, used turn. **Made for this report** |
| `16-margin.csv` | one test loop | relative distance from the threshold, error of the phase in radians |
| `17-near-closure.csv` | one distance from equal hopping | number of cases, largest error of both solvers, cases the first one called closed, effect of one rounding step. **Made for this report** |
| `18-shifted-grid.csv` | one starting point | width of the wrong range by the formula and by bisection. **Made for this report** |

The figures without a table here are drawings, and the numbers in them stand in the report. Their `.excalidraw` files open at excalidraw.com.

The tables made for this report take seconds and use the study's own solver and formula. The first formula in table 17 is kept in `report/figures_first.py`. The saved results are in [`loop/`](../../loop/) and [`near.json`](../../near.json).
