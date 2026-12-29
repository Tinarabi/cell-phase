"""Collect every number quoted in the documents, from the saved results. Run from the repository root: python report/quoted.py [--check]

Values called "made for this report" are cheap, deterministic calculations with the study's own formulas. Needs Node.
"""
import cmath
import csv
import json
import math
import re
import sys
from pathlib import Path
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]
import independent
import loop
import near
from figures_first import first_formula
from oracle import tolerance
from test_loop import plain


def rows(name):
    with Path(name).open() as stream:
        return list(csv.DictReader(stream))


def whole(name):
    return json.loads(Path(name).read_text())


N = {}


def add(key, text, what, file):
    N[key] = dict(text=text, what=what, file=file)


def sci(x):
    m, e = f'{x:.1e}'.split('e')
    return f"{m} × 10{str(int(e)).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))}"


def link_size(n, offset, b, t):
    """Smallest absolute value of a link round the loop, from h alone."""
    out = []
    for j in range(n):
        a, c = [1+t*cmath.exp(2j*math.pi*(j+k+offset)/n) for k in (0, 1)]
        out.append(abs(1+c/abs(c)*(a/abs(a)).conjugate()*cmath.exp(-2j*math.pi*b/n))/2)
    return min(out)


saved, summary, L = whole('loop/summary.json'), 'loop/summary.json', rows('loop/loops.csv')
G = saved['groups']
assert saved['loops'] == saved['predicted'] == len(L) == 2700
wrong = sum(g['wrong_phase'] for g in G.values())
add('loops', '2700 or 2,700', 'test loops', summary)
add('wrong', f'{wrong}', 'test loops with a phase wrong by pi', summary)
add('right answers', f'{len(L)-wrong}', 'test loops with the right phase', summary)
add('groups', '; '.join(f"{g['loops']} loops, {g['wrong_phase']} wrong, {g['predicted']} as predicted" for g in G.values()), 'the four groups of test loops', summary)
add('largest error', sci(saved['largest_error_rad']), 'largest difference from the predicted phase, radians', summary)
s = saved['states']
assert max(s[k] for k in ('projector', 'sites', 'energy_relative')) < 9e-16
add('states', f"{s['cases']}", 'single states against a 50 digit reference', summary)
add('state errors', f"{sci(s['projector'])}, {sci(s['sites'])}, {sci(s['energy_relative'])}, 9 × 10⁻¹⁶", 'largest errors in projector, site amplitude and relative energy, and a bound on them', summary)
sizes = [int(r['samples']) for r in L]
add('sizes', f'{min(sizes)} to {max(sizes)}', 'fewest and most points among the drawn loops', 'loop/loops.csv')
away = [abs(float(r['t'])/float(r['threshold'])-1) for r in L]
add('millionth', f'{sum(x <= 1.000001e-6 for x in away)}', 'test loops whose ratio lies within a millionth of the threshold, relative', 'loop/loops.csv')
with_range = sum(float(r['threshold']) != 1 for r in L)
add('with range', f'{with_range} and {len(L)-with_range}', 'test loops with and without a wrong range', 'loop/loops.csv')
bad = [r for r in L if r['loop_wrong'] == '1']
add('widest wrong', f"{max(abs(float(r['t'])-1) for r in bad):.2f}", 'largest distance from equal hopping of a wrong test loop', 'loop/loops.csv')
add('largest wrong n', f"{max(int(r['samples']) for r in bad)}", 'most points on a wrong test loop', 'loop/loops.csv')
links = {w: [link_size(int(r['samples']), float(r['offset']), float(r['place']), float(r['t'])) for r in L if r['loop_wrong'] == w] for w in '01'}
add('links wrong', f"{max(links['1']):.2f}", 'every wrong test loop has a link smaller than this, made for this report', 'loop/loops.csv')
add('links right', f"{sum(x <= max(links['1']) for x in links['0'])}", 'right test loops with a link as small as that, made for this report', 'loop/loops.csv')

for n, name in ((9, 'rc9'), (399, 'rc399'), (5, 'rc5')):
    add(name, f"{loop.threshold(n):.{7 if n == 399 else 4}f}", f'threshold ratio, {n} points from ka = 0, B at 0.4', 'loop.py')

steps = rows('report/data/06-nine-steps.csv')
step = {float(r['ratio']): r for r in steps if r['step'] == '5'}
add('step wrong', f"{float(step[1.005]['true_turn_deg']):.0f}, {float(step[1.005]['counted_turn_deg']):.0f}".replace('-', '−'), 'step 5 at ratio 1.005: true and used turn after allowing for B, degrees', 'report/data/06-nine-steps.csv')
add('step right', f"{float(step[1.05]['true_turn_deg']):.0f}", 'step 5 at ratio 1.05, degrees', 'report/data/06-nine-steps.csv')
cross = {float(r['ratio']): r for r in rows('report/data/07-crossing.csv')}
add('turns', f"{float(cross[1.005]['true_turn_deg']):.0f}, {-float(cross[1.005]['used_turn_deg']):.0f}, {float(cross[1.05]['true_turn_deg']):.0f}", 'turn of h* over the step across pi: true and used at 1.005, true at 1.05, degrees', 'report/data/07-crossing.csv')
add('limit', f'{180+360*.4/9:.0f}, {360*.4/9:.0f}', 'largest turn of h* that one of nine steps keeps, and the part owed to B, degrees', 'loop.py')
for r in (1.005, 1.05):
    add(f'link {r}', f'{link_size(9, 0, .4, r):.2f}', f'smallest link of the nine point loop at ratio {r}, made for this report', 'loop.py')
assert [round(plain(n, 0, .4, 1.005), 9) for n in (8, 9, 10)] == [1.4, .4, 1.4]
add('example', f'{plain(9, 0, .4, 1.005):.2f} and {plain(8, 0, .4, 1.005):.2f}', 'computed phase over pi at ratio 1.005 with nine points and with eight, B at 0.4', 'loop.py')

U = rows('report/data/15-unequal-steps.csv')
total = -sum(float(r['counted_turn_deg']) for r in U)/2/180 % 2
add('unequal', f"{total:.2f}, {(.4+1)%2:.2f}, {float(U[2]['true_turn_deg']):.0f}, {float(U[2]['counted_turn_deg']):.0f}".replace('-', '−'), 'unequal steps: computed and true phase over pi, then the long step true and used, degrees', 'report/data/15-unequal-steps.csv')

W = rows('report/data/11-width.csv')
add('width agreement', sci(max(abs(float(r['formula'])/float(r['bisection'])-1) for r in W)), 'largest relative difference in the width between formula and bisection', 'report/data/11-width.csv')

scan = rows('loop/scan.csv')
add('scan', f"{len(scan)}, {sum(r['wrong'] == '1' for r in scan)}", 'loops of the map, and how many are wrong', 'loop/scan.csv')

design = Path('LOOP.md').read_text()
a, b = re.search(r'right for (\d+) of (\d+) pilot loops and was replaced', design).groups()
c, d = re.search(r'right for (\d+) of (\d+) loops from pilot seed', design).groups()
add('pilot', f'{a} of {b}', 'first formula on the pilot loops, as the design note records it', 'LOOP.md')
add('pilot second', f'{c} of {d}', 'second formula on the pilot loops, as the design note records it', 'LOOP.md')

close = whole('near.json')
add('near cases', f"{close['grid']['cases']+close['unseen']['cases']:,}, {close['grid']['cases']}, {close['unseen']['cases']}", 'states close to the closure: all, fixed, seeded', 'near.json')
add('near error', sci(max(close[k]['entry_error'] for k in ('grid', 'unseen'))), 'largest error of the projector entry there', 'near.json')
add('tolerance', sci(tolerance(1)), 'gap tolerance near equal hopping, in t1', 'near.py')
add('input step', f"{sci(close['one_input_step']['1+1e-12'])} and {close['one_input_step']['1+1e-14']:.3f}", 'change of the projector entry for one rounding step of an input, at offsets 10^-12 and 10^-14', 'near.json')
exact = complex(*map(float, independent.precise(1., 1+2e-12, 1)[3]))
assert first_formula(1., 1+5e-13, 1) is None
add('first solver', sci(abs(first_formula(1., 1+2e-12, 1)-exact)), 'error of the first version at ratio 1 + 2e-12, made for this report', 'report/figures_first.py')
C = rows('report/data/17-near-closure.csv')
add('first worst', sci(max(float(r['first_formula_worst']) for r in C)), 'largest error of the first formula over the fixed cases, made for this report', 'report/data/17-near-closure.csv')

check = independent.verify()
assert max(check[k] for k in ('projector', 'aligned', 'sites')) < 1e-15
add('cross check', f"{check['cases']:,}", 'cases compared with diagonalization, all within 10^-15', 'independent.py')
state = whole('state.json')
phase = lambda z: f'{math.atan2(z[1], z[0])/math.pi:.3f}π'.replace('-', '−')
add('relabel', f"{phase(state['original'])} to {phase(state['changed'])}, {state['energy']:.6f}", 'B phase before and after renaming at ka = pi/2, ratio 1.6, and the band energy in t1', 'state.json')
berry = whole('berry.json')['results']
add('berry', ', '.join(f"{r['embedded_pi']}π" for r in berry[::2]), 'loop phases with the position of B at ratios 0.6 and 1.6', 'berry.json')
add('tests', f"{sum(len(re.findall(r'^    def test_', Path(f).read_text(), re.M)) for f in ('test_cell.py', 'test_loop.py', 'test_near.py', 'test_report.py'))}", 'automated tests', 'test_report.py')

# Fixed inputs and counts set by the design, then plain constants of the text.
settings = ['16', '17', '18', '19', '170', '190', '2700', '5', '400', '52000', '51000', '52001', '41300', '312', '600', '180', '50', '60', '3', '4', '8', '9', '10', '11', '12', '24', '31', '399', '0', '1', '2', '0.4', '0.5', '0.02', '0.98',
            '0.6', '1.6', '1.5', '0.1', '0.2', '0.99', '1.005', '1.05', '1.000001', '1.000000000002', '10⁻⁹', '10⁻¹', '10⁻²', '10⁻⁶', '10⁻¹²', '10⁻¹⁴', '10⁻¹⁵', '2 × 10⁻¹²', '5 × 10⁻¹³', '1 × 10⁻⁶',
            '1.000000', '14', '13', '7', '6', '100', '90', '360', '180', '3.13', '3.14', '24', '15', '1.5', '2005', '2016', '74', '1674', '1509.02295', '0503172', '2.5', '15', '1.2']
text = json.dumps(dict(note='Every number quoted in README.md, article.md and report/*.md. Settings are fixed inputs and counts by design.', settings=settings, numbers=N), indent=1, ensure_ascii=False)+'\n'
if '--check' in sys.argv:
    assert Path('report/numbers.json').read_text() == text, 'report/numbers.json is out of date'
else:
    Path('report/numbers.json').write_text(text)
print(len(N), 'numbers')
