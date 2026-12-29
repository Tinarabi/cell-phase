"""Figures for LOOP.md and article.md. The interactive page loop.html computes everything itself."""
import csv
import json
import math
from pathlib import Path
import numpy as np
from loop import phases, threshold
from near import apart

INK, WARM, COOL, MUTED = '#172e44', '#b44019', '#166863', '#576b7e'
STEPS = 9
PLACES = np.linspace(.05, .95, 19)
RATIOS = [round(.94+.005*i, 3) for i in range(25)]


def scan():
    """Which loops of nine steps from ka = 0 report the wrong phase, on a regular map of B position and ratio."""
    todo = [dict(samples=STEPS, offset=0., place=float(b), t=float(t), s=0, gauge=7) for t in RATIOS for b in PLACES]
    # At equal hopping the gap is closed and there is no true phase to compare with.
    return [c | dict(phase_pi=p, wrong=None if p is None or c['t'] == 1 else int(apart(p, c['place']+(c['t'] > 1)) > 1))
            for c, p in zip(todo, phases(todo), strict=True)]


def svg(w, h, label, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="{label}" font-family="sans-serif" '
            f'font-size="15" fill="{INK}"><rect width="{w}" height="{h}" fill="#fff"/>{body}</svg>\n')


def region(rows):
    X, Y = (lambda b: 80+560*b), (lambda t: 235-2300*(t-1))
    edge = [(b, threshold(STEPS, 0., b)) for b in np.linspace(.0, .999, 200)]
    out = f'<text x="80" y="26" font-weight="bold">A loop of nine points: which answers are wrong?</text>'
    out += f'<path d="M{" L".join(f"{X(b):.1f} {Y(t):.1f}" for b, t in edge)} L{X(1)} {Y(1)} L{X(0)} {Y(1)}Z" fill="{WARM}" opacity=".16"/>'
    out += f'<path d="M{" L".join(f"{X(b):.1f} {Y(t):.1f}" for b, t in edge)}" fill="none" stroke="{WARM}" stroke-width="2.5"/>'
    out += f'<path d="M{X(0)} {Y(1)}H{X(1)}" stroke="{INK}" stroke-width="1.5"/>'
    for r in rows:
        x, y = X(r['place']), Y(r['t'])
        if r['wrong'] is None:
            out += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="none" stroke="{MUTED}"/>'
        elif r['wrong']:
            out += f'<path d="M{x-4:.1f} {y-4:.1f}l8 8m0 -8l-8 8" stroke="{WARM}" stroke-width="2.4"/>'
        else:
            out += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.2" fill="{COOL}"/>'
    for t in (.94, .97, 1, 1.03, 1.06):
        out += f'<text x="70" y="{Y(t)+5:.1f}" text-anchor="end">{t:g}</text>'
    for b in (0, .25, .5, .75, 1):
        out += f'<text x="{X(b)}" y="397" text-anchor="middle">{b:g}</text>'
    out += f'<text x="360" y="421" text-anchor="middle">Position of B in the cell (units of a)</text><text x="655" y="{Y(1)+5}" >gap</text><text x="655" y="{Y(1)+22}">closed</text>'
    out += '<text x="18" y="235" transform="rotate(-90 18 235)" text-anchor="middle">Hopping ratio t₂/t₁</text>'
    out += f'<path d="M84 46l9 9m0 -9l-9 9" stroke="{WARM}" stroke-width="2.4"/><text x="100" y="56">wrong by π</text><circle cx="205" cy="51" r="3" fill="{COOL}"/><text x="215" y="56">right</text><circle cx="275" cy="51" r="3" fill="none" stroke="{MUTED}"/><text x="285" y="56">gap closed, no answer</text>'
    out += f'<path d="M462 51h26" stroke="{WARM}" stroke-width="2.5"/><text x="496" y="56">formula</text>'
    return svg(720, 435, 'Map of hopping ratio against the position of orbital B for loops of nine points. Wrong answers fill exactly the wedge between the line of closed gap and the predicted curve. The wedge shrinks to nothing when B sits halfway along the cell.', out)


def crossing():
    """The step over ka = pi seen from the origin, for a ratio inside the wrong gap and one outside it."""
    out, d = '', math.pi/STEPS
    for p, t in enumerate((1.005, 1.05)):
        cx, cy, k = 190+p*360, 190, 330.
        here = lambda z: (cx+k*z.real, cy-k*z.imag)
        a, b = [1+t*complex(math.cos(q), math.sin(q)) for q in (math.pi-d, math.pi+d)]
        close = 1-t
        turn = math.degrees((np.angle(b)-np.angle(a)) % (2*math.pi))
        true = turn if t > 1 else turn-360
        kept = math.degrees(math.remainder(math.radians(true)-2*math.pi*.4/STEPS, 2*math.pi))+360*.4/STEPS
        out += f'<text x="{cx}" y="26" text-anchor="middle" font-weight="bold">t₂/t₁ = {t:g}: {"wrong" if abs(kept-true) > 1 else "right"}</text>'
        out += f'<path d="M{cx-150} {cy}H{cx+150}M{cx} {cy-140}V{cy+140}" stroke="#c7d1da"/>'
        arc = [1+t*complex(math.cos(q), math.sin(q)) for q in np.linspace(math.pi-d, math.pi+d, 40)]
        out += f'<path d="M{" L".join("%.1f %.1f" % here(z) for z in arc)}" fill="none" stroke="{MUTED}" stroke-width="2" stroke-dasharray="5 4"/>'
        for z in (a, b):
            x, y = here(z)
            out += f'<path d="M{cx} {cy}L{x:.1f} {y:.1f}" stroke="{COOL}" stroke-width="3"/><circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="{COOL}"/>'
        # Small arc around zero: the side on which the calculation goes round.
        left = abs(kept-true) < 1
        ends = [(cx+30*z.real/abs(z), cy-30*z.imag/abs(z)) for z in (a, b)]
        out += f'<path d="M{ends[0][0]:.1f} {ends[0][1]:.1f}A30 30 0 {int(left)} {int(not left)} {ends[1][0]:.1f} {ends[1][1]:.1f}" fill="none" stroke="{WARM}" stroke-width="3"/>'
        x, y = here(complex(close, 0))
        out += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#fff" stroke="{MUTED}" stroke-width="2"/><circle cx="{cx}" cy="{cy}" r="4" fill="{INK}"/>'
        out += f'<text x="{cx}" y="352" text-anchor="middle">true turn {true:.0f}°, computed {f'{kept:.0f}'.replace('-', '−')}°</text>'
    out += f'<text x="370" y="380" text-anchor="middle" fill="{MUTED}">Dashed: true path. Rust: the way the calculation goes round zero (black dot). Open circle: ka = π.</text>'
    return svg(740, 396, 'Two samples before and after ka = pi in the complex plane. The true path passes to the left of zero in both panels. For the ratio 1.005 the calculation takes the short way round on the other side. For 1.05 it takes the true way.', out)


if __name__ == '__main__':
    rows = scan()
    Path('figures').mkdir(exist_ok=True)
    with Path('loop/scan.csv').open('w', newline='') as stream:
        w = csv.DictWriter(stream, rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    Path('figures/region.svg').write_text(region(rows))
    Path('figures/crossing.svg').write_text(crossing())
    inside = [r for r in rows if r['t'] != 1 and min(1, threshold(STEPS, 0., r['place'])) < r['t'] < max(1, threshold(STEPS, 0., r['place']))]
    print(json.dumps(dict(loops=len(rows), closed=sum(r['wrong'] is None for r in rows), wrong=sum(r['wrong'] or 0 for r in rows), inside=len(inside), inside_wrong=sum(r['wrong'] or 0 for r in inside))))
