"""Checks of the loop formula by routes that do not use it, of the saved tables, the page and the quoted numbers."""
import cmath
import csv
import json
import math
import re
import subprocess
import unittest
from pathlib import Path
import numpy as np
import loop
import loop_page

HERE = Path(__file__).parent


def table(name):
    with (HERE/'loop'/f'{name}.csv').open() as stream:
        return list(csv.DictReader(stream))


def plain(n, offset, b, r):
    """Loop phase over pi from h alone, with cmath and no solver, gauge or matrix."""
    total = 1
    for j in range(n):
        here, there = [1+r*cmath.exp(2j*math.pi*(j+k+offset)/n) for k in (0, 1)]
        step = 1+there/abs(there)*(here/abs(here)).conjugate()*cmath.exp(-2j*math.pi*b/n)
        total *= step/abs(step)
    return -cmath.phase(total)/math.pi % 2


def flip(n, offset, b):
    """Ratio at which the plain phase jumps, by bisection. The formula is not used."""
    low, high = .5, 2.2
    for _ in range(60):
        r = (low+high)/2
        jumped = abs((plain(n, offset, b, r)-b+1) % 2-1) > .5
        low, high = (low, r) if jumped else (r, high)
    return low


class Formula(unittest.TestCase):
    def test_against_bisection(self):
        for n, offset, b in ((9, 0, .4), (9, 0, .1), (9, 0, .8), (5, 0, .02), (12, .5, .4), (12, .3, .4), (31, .7, .9), (399, 0, .4), (8, .1, .5)):
            self.assertAlmostEqual(loop.threshold(n, offset, b)/flip(n, offset, b), 1, delta=1e-9)

    def test_closed_forms(self):
        for n in (5, 9, 40, 399):
            offset = 0 if n % 2 else .5
            for b in (0, .1, .4, .77):
                self.assertAlmostEqual(loop.threshold(n, offset, b), math.cos(math.pi*b/n)/math.cos(math.pi*(1-b)/n), delta=1e-14)
            for start in (0, .2, .5, .9):
                self.assertAlmostEqual(loop.threshold(n, start, .5), 1, delta=1e-14)
        self.assertEqual((loop.threshold(10), loop.threshold(9, .5)), (1, 1))
        for bad in ((2, 0, .4), (9, 1, .4), (9, 0, 1), (9, -.1, .4)):
            with self.assertRaises(ValueError):
                loop.threshold(*bad)


class Saved(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows, cls.text = table('loops'), json.loads((HERE/'loop/summary.json').read_text())

    def test_cases_from_the_seed(self):
        self.assertEqual((loop.SEED, loop.CASES, loop.STATES), (52000, 2700, 600))
        for new, old in zip(loop.cases(52000, 2700), self.rows, strict=True):
            self.assertEqual({k: str(v) for k, v in new.items()}, {k: old[k] for k in new})

    def test_every_loop_again(self):
        for r in self.rows:
            n, offset, b, t = int(r['samples']), float(r['offset']), float(r['place']), float(r['t'])
            phase = plain(n, offset, b, t)
            self.assertLess(abs((phase-float(r['phase_pi'])+1) % 2-1), 1e-6)
            wrong = abs((phase-b-(t > 1)+1) % 2-1) > .5
            self.assertEqual(int(wrong), int(r['loop_wrong']))
            edge = loop.threshold(n, offset, b)
            self.assertEqual(wrong, min(1, edge) < t < max(1, edge))
            self.assertEqual(r['predicted_right'], '1')
            self.assertAlmostEqual(float(r['threshold']), edge, delta=1e-14)
            self.assertEqual(float(r['true_pi']), b+(t > 1))

    def test_page_solver_again(self):
        part = list(loop.cases(52000, 60))
        for phase, r in zip(loop.phases(part), self.rows):
            self.assertAlmostEqual(phase, float(r['phase_pi']), delta=1e-12)

    def test_summary(self):
        rows = [r | dict(samples=int(r['samples']), offset=float(r['offset']), place=float(r['place']),
                         predicted_right=int(r['predicted_right']), loop_wrong=int(r['loop_wrong'])) for r in self.rows]
        self.assertEqual(loop.summary(rows), self.text['groups'])
        s = self.text['states']
        self.assertEqual((s['cases'], s['resolved']), (600, 600))
        self.assertLess(max(s['projector'], s['sites'], s['energy_relative']), 1e-15)

    def test_states_reach_the_closure(self):
        near = [abs(t-1) < 1e-10 and abs(abs(q)-1) < 1e-10 for q, t, _ in loop.states(52001, 600)]
        self.assertGreater(sum(near), 20)
        self.assertIn('apart(found, wanted) < 1e-6', (HERE/'loop.py').read_text())

    def test_states_again(self):
        got = loop.check_states(52001, 600)
        self.assertEqual({k: got[k] for k in ('cases', 'resolved', 'unresolved', 'degenerate')}, {k: self.text['states'][k] for k in ('cases', 'resolved', 'unresolved', 'degenerate')})
        for k in ('projector', 'sites', 'energy_relative'):
            self.assertLess(got[k], 1e-14)
            self.assertAlmostEqual(got[k]/self.text['states'][k], 1, delta=.5)

    def test_figures(self):
        rows = loop_page.scan()
        self.assertEqual([{k: '' if v is None else str(v) for k, v in r.items() if k != 'phase_pi'} for r in rows], [{k: v for k, v in r.items() if k != 'phase_pi'} for r in table('scan')])
        self.assertEqual((HERE/'figures/region.svg').read_text(), loop_page.region(rows))
        self.assertEqual((HERE/'figures/crossing.svg').read_text(), loop_page.crossing())
        for r in rows:
            edge = flip(9, 0, r['place'])
            self.assertEqual(r['wrong'], None if r['t'] == 1 else int(min(1, edge) < r['t'] < max(1, edge)))

    def test_browser_page(self):
        script = re.search(r'(function skips.*?)function run', (HERE/'loop.html').read_text(), re.S)[1]
        cases = [[int(r['samples']), float(r['offset']), float(r['place']), float(r['t'])] for r in self.rows[::9]]
        code = 'const P=Math.PI;'+script+f'\nconsole.log(JSON.stringify({json.dumps(cases)}.map(([n,o,b,t])=>[phase(n,o,b,t),edge(n,o,b)])))'
        out = json.loads(subprocess.run(['node', '-e', code], capture_output=True, text=True, check=True).stdout)
        for (phase, edge), r in zip(out, self.rows[::9], strict=True):
            self.assertLess(abs((phase-float(r['phase_pi'])+1) % 2-1), 1e-6)
            self.assertAlmostEqual(edge/float(r['threshold']), 1, delta=1e-12)

    def test_page_states(self):
        script = re.search(r'<script>\n(.*?)</script>', (HERE/'loop.html').read_text(), re.S)[1]
        states = [(9, 1.005, 0, .4), (9, 1.013, 0, .4), (10, 1.005, 0, .4), (10, 1.005, .5, .4), (9, .99, 0, .8), (9, 1, 0, .4), (9, .95, 0, 0), (37, .999, .25, .9)]
        stub = '''const ids={},el=()=>({value:'',textContent:'',innerHTML:'',className:'',clientWidth:400}),document={getElementById:i=>ids[i]??=el(),createElement:()=>last={click(){}}};let last,saved;
const addEventListener=()=>{},Blob=class{constructor(x){saved=x[0]}},URL={createObjectURL:()=>''};Object.assign(document.getElementById('n'),{value:'9'});ids.t={...el(),value:'1.005'};ids.o={...el(),value:'0'};ids.b={...el(),value:'0.4'};
'''
        code = stub+script+f"""
const out={json.dumps(states)}.map(([n,t,o,b])=>{{ids.n.value=n;ids.t.value=t;ids.o.value=o;ids.b.value=b;ids.n.oninput();ids.save.onclick();return [ids.head.textContent,ids.verdict.className,ids.why.textContent,ids.map.innerHTML,JSON.parse(saved)]}});
ids.reset.onclick();out.push([ids.head.textContent,ids.n.value,ids.t.value,ids.o.value,ids.b.value]);console.log(JSON.stringify(out));"""
        out = json.loads(subprocess.run(['node', '-e', code], capture_output=True, text=True, check=True).stdout)
        show = lambda x: f'{float(f"{x % 2:.2f}") % 2:.2f}π'
        for (n, t, o, b), (head, kind, why, drawing, file) in zip(states, out):
            truth, got = (b+(t > 1)) % 2, plain(n, o, b, t)
            if t == 1:
                self.assertTrue(head.startswith('Undefined') and kind == 'none' and file['wrong'] is None and file['true_phase_pi'] is None)
                continue
            wrong = abs((got-truth+1) % 2-1) > .5
            self.assertEqual(head, f'Wrong by π: computed {show(got)}, true {show(truth)}' if wrong else f'Right: {show(got)}')
            self.assertEqual(kind, 'bad' if wrong else '')
            self.assertEqual((file['wrong'], file['points'], file['hopping_ratio']), (wrong, n, t))
            self.assertAlmostEqual(file['true_phase_pi'], truth, delta=1e-12)
            self.assertAlmostEqual(abs((file['computed_phase_pi']-got+1) % 2-1), 0, delta=1e-9)
            self.assertIn('contains ka = π' if loop.threshold(n, o, .3) == 1 else 'It is wrong for ratios between', why)
            self.assertIn('var(--warm)" stroke="var(--bg)"' if wrong else 'var(--cool)" stroke="var(--bg)"', drawing)
            dot = re.search(r'<circle cx="([\d.]+)" cy="([\d.]+)"', drawing)
            self.assertAlmostEqual(float(dot[1]), 50+b*340, delta=1e-6)
            self.assertAlmostEqual(float(dot[2]), 12+(1.1-t)/.2*246, delta=1e-6)
        self.assertEqual(out[-1], ['Wrong by π: computed 0.40π, true 1.40π', 9, 1.005, 0, .4])

    def test_equal_steps_are_needed(self):
        k = [math.pi, math.pi+.1, math.pi+.2, 3*math.pi]
        total = 1
        for p, q in zip(k, k[1:]):
            a, b = [1+1.5*cmath.exp(1j*x) for x in (p, q)]
            total *= 1+b/abs(b)*(a/abs(a)).conjugate()*cmath.exp(-1j*.4*(q-p))
        self.assertAlmostEqual(-cmath.phase(total)/math.pi % 2, .4, delta=1e-9)

    def test_no_other_step_fails(self):
        rng = np.random.default_rng(5)
        for _ in range(3000):
            n, b, r, start = int(rng.integers(3, 9)), rng.choice([rng.random(), 10**rng.uniform(-6, -1), 1-10**rng.uniform(-6, -1)]), 10**rng.uniform(-3, 3), rng.random()
            for j in range(n):
                p, q = [2*math.pi*(j+i+start)/n for i in (0, 1)]
                if any(p <= x <= q for x in (math.pi, 3*math.pi)):
                    continue
                fine = np.unwrap(np.angle(1+r*np.exp(1j*np.linspace(p, q, 400))))
                self.assertLess(abs(fine[-1]-fine[0]-2*math.pi*b/n), math.pi)

    def test_formulas_in_the_text(self):
        article, design = (HERE/'article.md').read_text(), (HERE/'LOOP.md').read_text()
        for words in (r'r_c=\frac{\cos(\pi b/n)}{\cos(\pi(1-b)/n)}\approx 1+\frac{(1-2b)\,\pi^2}{2n^2}', r'\pi & r>1\\ 0 & r<1', 'right for only 40 of 60', 'within 9 × 10⁻¹⁶', 'no other step can fail'):
            self.assertIn(words, article)
        self.assertIn('r² sin(d + w) − 2r sin(w) cos(u) − sin(d − w) = 0.', design)
        self.assertIn('equally spaced points', (HERE/'NOTES.md').read_text())

    def test_quoted_numbers(self):
        article, readme, design = [(HERE/n).read_text() for n in ('article.md', 'NOTES.md', 'LOOP.md')]
        for (name, g), a, d in zip(self.text['groups'].items(), ('contain ka = π', 'skip it, B at 0.4', 'skip it, B at 0.5', 'skip it, B elsewhere'),
                                   ('grid samples ka = π', 'grid skips it, b = 0.4', 'grid skips it, b = 0.5', 'grid skips it, b elsewhere')):
            self.assertIn(f"| {a} | {g['loops']} | {g['wrong_phase']} | {g['predicted']} |", article)
            self.assertIn(f"| {d} | {g['loops']} | {g['predicted']} | {g['wrong_phase']} |", design)
        wrong = sum(g['wrong_phase'] for g in self.text['groups'].values())
        self.assertIn(f'right for all 2700, including the {wrong} that', article)
        self.assertIn(f'all 2700 loops of a test fixed beforehand, {wrong} of which', readme)
        for text, words in ((article, 'ends at {}. For 399 points it ends at {}'), (readme, 'between ratios 1 and {}, one of 399 points between 1 and {}')):
            self.assertIn(words.format(f'{loop.threshold(9):.4f}', f'{loop.threshold(399):.7f}'), text)
        self.assertIn(f"{self.text['largest_error_rad']*1e8:.1f} × 10⁻⁸", design)
        inside = sum(r['wrong'] == '1' for r in table('scan'))
        self.assertIn(f'{inside} are wrong, and they are the {inside} inside', design)
        turns = [math.degrees(cmath.phase((1+t*cmath.exp(1j*math.pi*10/9))/(1+t*cmath.exp(1j*math.pi*8/9))) % (2*math.pi)) for t in (1.005, 1.05)]
        self.assertIn(f'true turn is {turns[0]:.0f} degrees and the calculation takes {360-turns[0]:.0f} degrees the other way', article)
        self.assertIn(f'The right panel shows {turns[1]:.0f}° done correctly', article)
        self.assertIn(f'moves the limit to {180+360*.4/9:.0f}°', article)

    def test_two_loops_are_enough(self):
        for n in range(5, 60):
            self.assertTrue(loop.threshold(n, 0, .3) == 1 or loop.threshold(n, .5, .3) == 1)

    def test_local_links(self):
        for name in ('README.md', 'NOTES.md', 'article.md', 'LOOP.md'):
            for link in re.findall(r'\]\(([^)#]+)', (HERE/name).read_text()):
                if not link.startswith('http'):
                    self.assertTrue((HERE/link).exists(), f'{name}: {link}')


if __name__ == '__main__':
    unittest.main()
