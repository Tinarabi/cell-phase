"""How close to the gap closure can the lower band be trusted? Hopping in t1, q = ka/pi."""
import itertools
import json
import math
import subprocess
import sys
from decimal import Decimal
from pathlib import Path
import numpy as np
from independent import precise, turn, unpack
from oracle import berry, solve, tolerance

DECADES = range(2,15)
ENDS = (0.,1e-2,1e-5,1e-8,1e-11,1e-14)
GRIDS = (8,16,50,100,200,400,800)
GAUGES = 20
SEED = 41300
# Compact set for later regressions: exact, below the tolerance, near, and sampled badly.
FROZEN = ((1.,1.,1),(-1.,1.,0),(1.,1+2**-52,1),(1.,1-2**-53,0),(1.,1+5e-13,1),(1.,1+2e-12,1),
          (-1.,1-1e-14,0),(1-1e-8,1.,1),(1.,1.01,1))


def browser(cases):
    """The JavaScript that the page runs, called through Node."""
    p = subprocess.run(['node','cell.js'],input=json.dumps(cases),capture_output=True,text=True,check=True)
    return json.loads(p.stdout)


def grid():
    for n,side,s,end,d in itertools.product(DECADES,(-1,1),(0,1),(-1,1),ENDS):
        yield end*(1-d),1+side*10.**-n,s


def unseen(seed,count=400):
    """Random distances from both the hopping and the zone closure, log-uniform over 1e-14 to 1e-2."""
    rng = np.random.default_rng(seed)
    for a,b,i,j,s in zip(*rng.uniform(-14,-2,(2,count)),*rng.choice([-1,1],(2,count)),rng.integers(0,2,count)):
        yield float(j*(1-10**b)),float(1+i*10**a),int(s)


def compare(case,row):
    """Errors of one solver row against the 60 digit reference."""
    q,t,s = case
    h,moved,energy,entry = precise(q,t,s)
    out = dict(q=q,t=t,s=s,**row['numerical'],true_gap=float(2*energy))
    out['energy_relative'] = float(abs(row['energy']-float(energy))/float(energy)) if energy else float(row['energy'])
    P = unpack(row['projector'])
    out['hermitian'] = float(abs(P-P.conj().T).max())
    out['idempotent'] = float(abs(P@P-P).max())
    out['trace'] = float(np.trace(P).real)
    out['singular_rank'] = int(np.linalg.matrix_rank(P))
    out.update(entry=None,sites=None,omitted=None)
    if row['changed'] is not None:
        exact = complex(*map(float,entry))
        out['entry'] = max(abs(P[0,1]-exact),abs(P[1,0]-exact.conjugate()))
        # Site amplitudes from the reference, with A0 real and positive.
        cells = [complex(*map(float,turn(Decimal(q)*j))) for j in range(-2,4)]
        b = np.sqrt(2)*exact.conjugate()
        target = np.array([[cells[j]/np.sqrt(10),cells[j+s]*b/np.sqrt(5)] for j in range(5)])
        out['sites'] = max(float(abs(unpack(row[key])-target).max()) for key in ('before','after'))
        # Leave out the orbital phase exp(+iksa) on purpose.
        out['omitted'] = float(abs(target[2,1]-b/np.sqrt(5)))
    return out


def study(cases):
    cases = [list(c) for c in cases]
    return [compare(c,r) for c,r in zip(cases,browser(cases),strict=True)]


def summary(rows):
    kept = [r for r in rows if r['status']=='resolved']
    peak = lambda key,data: max((r[key] for r in data),default=None)
    return dict(cases=len(rows),resolved=len(kept),
                unresolved=sum(r['status']=='unresolved' for r in rows),
                degenerate=sum(r['status']=='degenerate' for r in rows),
                smallest_resolved_gap=min(r['gap'] for r in kept),
                energy_relative_error=peak('energy_relative',rows),
                **{key+'_error':peak(key,kept) for key in ('hermitian','idempotent','entry','sites')})


def apart(a,b):
    """Distance in radians between two phases given over pi, modulo a full turn."""
    return abs(math.remainder(a-b,2))*math.pi


def loops(seed):
    """Embedded phases on even grids, with a random phase on every eigenvector."""
    rng = np.random.default_rng(seed)
    out = []
    for t in (.6,1.6,*(1+i*10.**-n for n in (2,6,10,14) for i in (-1,1))):
        for s,n in itertools.product((0,1),GRIDS):
            values = [berry(t,s,n=n)]+[berry(t,s,n=n,rng=rng) for _ in range(GAUGES)]
            wanted = 1.4 if t>1 else .4
            out.append(dict(t=t,s=s,samples=n,origin=0.,embedded_pi=values[0],
                            error_rad=max(apart(v,wanted) for v in values),
                            coefficients_only_pi=berry(t,s,False,n),
                            moved_origin_pi=berry(t,s,n=n,origin=.25,rng=rng)))
    return out


def odd(t,s,n):
    """The same loop without the grid check: n odd steps over ka = pi without sampling it."""
    if n%2==0:
        raise ValueError('odd grid expected')
    q = 2*np.arange(n)/n
    v = np.array([[1,unpack(r['changed'])*np.sqrt(2)] for r in browser([[x,t,s] for x in q])])/np.sqrt(2)
    links = (v.conj()*np.roll(v,-1,axis=0)*np.exp(-2j*np.pi*np.array([0,.4-s])/n)).sum(axis=1)
    return float(-np.angle(np.prod(links/abs(links)))/np.pi%2)


def ulp(t):
    """Largest projector entry change when q = 1 or t moves by one representable step."""
    base = complex(*map(float,precise(1.,t,1)[3]))
    moves = [(np.nextafter(1.,0),t),(np.nextafter(1.,2),t),(1.,np.nextafter(t,2)),(1.,np.nextafter(t,0))]
    return max(abs(complex(*map(float,precise(float(q),float(x),1)[3]))-base) for q,x in moves)


def report(seed=SEED):
    a,b,c = study(grid()),study(unseen(seed)),loops(seed+1)
    frozen = [{k:r[k] for k in ('q','t','s','status','rank','gap','tolerance','entry')} for r in study(FROZEN)]
    text = dict(seed=seed,grid=summary(a),unseen=summary(b),
                loops=dict(cases=len(c),gauges=GAUGES,samples=list(GRIDS),origin='A0',
                           largest_error_rad=max(r['error_rad'] for r in c),
                           origin_shift=.25,
                           moved_origin_change_pi=sorted({round((r['moved_origin_pi']-r['embedded_pi'])%2,9) for r in c})),
                one_input_step={f'1+1e-{n}':ulp(1+10.**-n) for n in (6,10,12,14)},
                frozen=frozen,
                poorly_sampled=[dict(t=1.000001,s=s,samples=n,embedded_pi=round(odd(1.000001,s,n),9) if n%2 else round(berry(1.000001,s,n=n),9),wanted=1.4)
                                for s in (0,1) for n in (399,400)])
    return text,a,b,c


if __name__=='__main__':
    text = report()[0]
    Path('near.json').write_text(json.dumps(text,indent=2)+'\n')
    json.dump(text,sys.stdout,indent=2)
