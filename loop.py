"""When does a sampled loop lose the winding? And does the solver hold on hopping ratios it was not tested on? See LOOP.md."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np
from near import apart, browser
from independent import unpack

SEED = 52000
CASES = 2700
STATES = 600


def threshold(n, offset=0., place=.4):
    """Hopping ratio above which n equal steps, starting at offset steps from ka = 0, report the winding.

    Only the step that jumps over ka = pi can go wrong. Its link has the phase of 1 + exp(i(turn - 2 pi place/n)),
    where turn is the change of the B phase and place the position of B in the cell. The computed phase takes the
    short way round. The two ways are equal when the turn beyond the embedding factor is pi. With d = pi/n, u the
    angle from ka = pi to the middle of that step and w = (1 - 2 place) d, this gives

        r^2 sin(d + w) - 2 r sin(w) cos(u) - sin(d - w) = 0.
    """
    if n < 3 or not 0 <= offset < 1 or not 0 <= place < 1:
        raise ValueError('need at least three steps, an offset within one step and B inside the cell')
    inside = (n/2-offset) % 1                     # where ka = pi falls inside its step
    if not inside:
        return 1.
    d = math.pi/n
    u, w = (2*inside-1)*d, (1-2*place)*d
    a, b, c = math.sin(d+w), math.sin(w)*math.cos(u), math.sin(d-w)
    return (b+math.sqrt(b*b+a*c))/a


def phases(todo):
    """Lower-band loop phase over pi for each case, from the vectors that the page computes. None if one is missing."""
    out = []
    for first in range(0, len(todo), 40):
        part = todo[first:first+40]
        rows = iter(browser([[2*(j+c['offset'])/c['samples'], c['t'], c['s']] for c in part for j in range(c['samples'])]))
        for c in part:
            n = c['samples']
            got = [next(rows)['changed'] for _ in range(n)]
            if any(z is None for z in got):
                out.append(None)
                continue
            v = np.array([[1, unpack(z)*np.sqrt(2)] for z in got])/np.sqrt(2)
            v = v*np.exp(2j*np.pi*np.random.default_rng(c['gauge']).random((n, 1)))
            tau = np.array([0, c['place']-c['s']])
            links = (v.conj()*np.roll(v, -1, axis=0)*np.exp(-2j*np.pi*tau/n)).sum(axis=1)
            out.append(float(-np.angle(np.prod(links/abs(links)))/np.pi % 2))
    return out


def cases(seed, count):
    """Grids of 5 to 400 steps. Ratios fall on both sides of the predicted threshold, between it and 1, and anywhere."""
    rng = np.random.default_rng(seed)
    for i in range(count):
        n = int(round(math.exp(rng.uniform(math.log(5), math.log(400)))))
        offset = [0., .5, float(rng.random())][i % 3]
        place = [.4, .5, float(rng.uniform(.02, .98))][i//3 % 3]
        edge = threshold(n, offset, place)
        kind = ['threshold', 'between', 'anywhere'][int(rng.integers(3))]
        if kind == 'between' and abs(edge-1) > 1e-9:
            t = 1+(edge-1)*rng.uniform(.01, .99)
        elif kind == 'anywhere':
            t = math.exp(rng.uniform(math.log(.02), math.log(50)))
        else:
            kind, t = 'threshold', edge*(1+rng.choice([-1, 1])*10**rng.uniform(-9, -1))
        yield dict(samples=n, offset=offset, place=place, t=float(t), s=int(rng.integers(2)), kind=kind, gauge=int(rng.integers(2**31)))


def loops(seed, count):
    todo, out = list(cases(seed, count)), []
    for c, found in zip(todo, phases(todo), strict=True):
        edge = threshold(c['samples'], c['offset'], c['place'])
        wanted, true = c['place']+(c['t'] > edge), c['place']+(c['t'] > 1)
        missing = found is None
        out.append(c | dict(threshold=edge, phase_pi=found, predicted_pi=wanted, true_pi=true,
                            error_rad=None if missing else apart(found, wanted),
                            predicted_right=int(not missing and apart(found, wanted) < 1e-6),
                            loop_wrong=int(not missing and apart(found, true) > 1)))
    return out


def states(seed, count):
    """Single states with ratios from 0.02 to 50 and momenta over two zones, half of them close to a closure."""
    rng = np.random.default_rng(seed)
    for i in range(count):
        if i % 2:
            yield [float(rng.choice([-1, 1])*(1+rng.choice([-1, 1])*10**rng.uniform(-14, -2))),
                   float(1+rng.choice([-1, 1])*10**rng.uniform(-14, -2)), int(rng.integers(2))]
        else:
            yield [float(rng.uniform(-2, 2)), float(math.exp(rng.uniform(math.log(.02), math.log(50)))), int(rng.integers(2))]


def check_states(seed, count):
    """Errors against mpmath at 50 digits, from h/|h| directly. No Newton iteration and no shared series."""
    import mpmath as mp
    mp.mp.dps = 50
    todo = list(states(seed, count))
    worst = dict(projector=0., energy_relative=0., sites=0.)
    seen = dict(resolved=0, unresolved=0, degenerate=0)
    for (q, t, s), r in zip(todo, browser(todo), strict=True):
        seen[r['numerical']['status']] += 1
        phase = mp.expjpi(mp.mpf(q))
        h = 1+mp.mpf(t)/phase
        moved = h*phase**s
        if r['changed'] is None:
            continue
        exact = -moved/abs(moved)/2
        worst['projector'] = max(worst['projector'], float(abs(mp.mpc(*r['projector'][0][1])-exact)))
        worst['energy_relative'] = max(worst['energy_relative'], float(abs(r['energy']-abs(h))/abs(h)))
        for j in range(5):
            site = phase**(j-2)
            pair = site/mp.sqrt(10), -mp.conj(h)/abs(h)*site/mp.sqrt(10)
            for key in ('before', 'after'):
                worst['sites'] = max(worst['sites'], *(float(abs(mp.mpc(*z)-w)) for z, w in zip(r[key][j], pair)))
    return dict(cases=count, **seen, **worst)


def save(path, rows):
    with path.open('w', newline='') as stream:
        w = csv.DictWriter(stream, rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def summary(rows):
    out = {}
    for name, test in (('samples ka = pi', lambda r: (r['samples']/2-r['offset']) % 1 == 0),
                       ('skips ka = pi, B at 0.4', lambda r: r['place'] == .4),
                       ('skips ka = pi, B at 0.5', lambda r: r['place'] == .5),
                       ('skips ka = pi, B elsewhere', lambda r: True)):
        x = [r for r in rows if test(r)]
        rows = [r for r in rows if not test(r)]
        out[name] = dict(loops=len(x), predicted=sum(r['predicted_right'] for r in x), wrong_phase=sum(r['loop_wrong'] for r in x))
    return out


if __name__ == '__main__':
    pilot = '--pilot' in sys.argv
    rows = loops(51000 if pilot else SEED, 180 if pilot else CASES)
    text = dict(seed=51000 if pilot else SEED, loops=len(rows), predicted=sum(r['predicted_right'] for r in rows),
                largest_error_rad=max(r['error_rad'] for r in rows if r['error_rad'] is not None), groups=summary(rows),
                states=check_states((51000 if pilot else SEED)+1, 40 if pilot else STATES))
    print(json.dumps(text, indent=2))
    if not pilot:
        Path('loop').mkdir(exist_ok=True)
        save(Path('loop/loops.csv'), rows)
        Path('loop/summary.json').write_text(json.dumps(text, indent=2)+'\n')
