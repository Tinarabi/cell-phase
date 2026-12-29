"""Draw the figures of the report from the saved results and the study's own code. Run from the repository root: python report/figures.py

Calculations made for this report are marked so in data/DATA.md. All of them are cheap and deterministic. None rewrites a saved result.
"""
import cmath
import csv
import json
import math
import sys
from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]
import plotstyle
from hand import GREY, PALE, calm, note, ring, save, sheet, words
from plotstyle import FAINT, INK, MARK, MODEL, RUN, SOFT, figure, table
import loop
import near
from independent import precise, unpack
from figures_first import first_formula
from test_loop import flip

PLACE, FEW = .4, 9                     # position of B and number of points of the worked example
RIGHT, WRONG = 1.05, 1.005             # hopping ratios on either side of the threshold


def rows(name):
    with Path(name).open() as stream:
        return list(csv.DictReader(stream))


def degrees(x):
    return f'{x:.0f}°'.replace('-', '−')


def h_star(k, r):
    return 1+r*cmath.exp(1j*k)


def steps(points, r, b=PLACE):
    """For each step of a closed list of ka: the true turn of the link and the turn that the states give, in degrees.

    The states come from the study's cell.js. The true turn follows the direction of h* along a fine path."""
    states = near.browser([[k/math.pi, r, 0] for k in points[:-1]])
    u = [unpack(row['changed'])*math.sqrt(2)*-1 for row in states]      # h*/|h|
    out = []
    for j, (a, c) in enumerate(zip(points, points[1:])):
        fine = np.unwrap(np.angle(1+r*np.exp(1j*np.linspace(a, c, 4001))))
        true = fine[-1]-fine[0]-b*(c-a)
        link = (1+u[(j+1) % len(u)]*u[j].conjugate()*cmath.exp(-1j*b*(c-a)))/2
        out.append(dict(step=j+1, from_ka_over_pi=a/math.pi, to_ka_over_pi=c/math.pi, true_turn_deg=math.degrees(true),
                        counted_turn_deg=math.degrees(2*cmath.phase(link))))
    return out


def arrow(ax, a, b, colour, width=1.8, style='-'):
    ax.annotate('', (b.real, b.imag), (a.real, a.imag), arrowprops=dict(arrowstyle='-|>', color=colour, lw=width, ls=style, shrinkA=0, shrinkB=3, mutation_scale=13))


def plane(ax, lim_x, lim_y):
    ax.set(aspect='equal', xlim=lim_x, ylim=lim_y, xlabel='Real part of h* (in units of t₁)')
    ax.axhline(0, color=SOFT, lw=.8)
    ax.axvline(0, color=SOFT, lw=.8)


def path():
    """h* once round, for a ratio below one and one above."""
    fig, axes = figure(9.4, 4.6, cols=2)
    out = []
    for ax, r, title in zip(axes, (.6, 1.6), ('Ratio 0.6: zero is left outside', 'Ratio 1.6: zero is circled once')):
        k = np.linspace(0, 2*math.pi, 300)
        z = 1+r*np.exp(1j*k)
        ax.plot(z.real, z.imag, color=SOFT, lw=1.2, ls='--')
        pts = [h_star(2*math.pi*j/FEW, r) for j in range(FEW)]
        for j, (p, q) in enumerate(zip(pts, pts[1:]+pts[:1])):
            ax.plot([0, p.real], [0, p.imag], color=FAINT, lw=1.2)
            arrow(ax, p, q, RUN)
            out.append(dict(ratio=r, point=j, ka_over_pi=2*j/FEW, real=p.real, imag=p.imag, direction_deg=math.degrees(cmath.phase(p))))
        ax.plot([p.real for p in pts], [p.imag for p in pts], 'o', color=RUN)
        ax.plot(0, 0, 'o', color=MARK, ms=10)
        ax.text(-.1, -.22, 'zero', color=MARK, ha='right')
        ax.annotate('ka = 0', (pts[0].real, pts[0].imag), xytext=(9, 7), textcoords='offset points', ha='left')
        plane(ax, (-.9, 3.35), (-1.85, 1.85))
        ax.set_title(title, fontsize=12)
    axes[0].set_ylabel('Imaginary part')
    note(axes[0], 'the direction swings\nout and back', (.66, .88), color=RUN)
    note(axes[1], 'one full turn', (.86, .06), color=RUN)
    save(fig, '04-path')
    table('04-path', out)


def nine_steps():
    """The raw single case: nine steps, two ratios."""
    fig, axes = figure(9.4, 4.2, cols=2, sharey=True)
    out = []
    points = [2*math.pi*j/FEW for j in range(FEW+1)]
    for ax, r, title in zip(axes, (WRONG, RIGHT), ('Ratio 1.005: one step goes wrong', 'Ratio 1.05: all nine are right')):
        data = steps(points, r)
        out += [dict(ratio=r) | row for row in data]
        x = np.arange(1, FEW+1)
        ax.bar(x, [row['counted_turn_deg'] for row in data], color=RUN, width=.62, label='turn used by the computation')
        ax.plot(x, [row['true_turn_deg'] for row in data], 'D', color=MODEL, mfc='white', mew=2, label='turn along the true path')
        ax.axhline(0, color=INK, lw=.8)
        for y in (-180, 180):
            ax.axhline(y, color=SOFT, lw=1, ls=':')
        ax.set(xticks=x, xlabel='Step, counted from ka = 0', ylim=(-205, 215), yticks=[-180, -90, 0, 90, 180], title=title)
    axes[0].set_ylabel('Turn of one link, B allowed for (degrees)')
    bad = [row for row in out if abs(row['true_turn_deg']-row['counted_turn_deg']) > 1]
    assert len(bad) == 1 and bad[0]['step'] == 5
    axes[0].annotate(f"step 5: true {degrees(bad[0]['true_turn_deg'])},\ntaken as {degrees(bad[0]['counted_turn_deg'])}", (5.35, -150), xytext=(5.6, -158), color=MODEL)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='outside lower center', ncol=2, fontsize=10)
    ring(axes[0], (5, 0), .52, 3.0, MODEL)
    note(axes[1], 'the same step.\nThis time it fits', (.78, .84), (5.3, 168), MARK, bend=.15)
    save(fig, '06-nine-steps')
    table('06-nine-steps', out)


def crossing():
    """The step over ka = pi seen from zero."""
    fig, axes = figure(9.4, 4.6, cols=2, sharey=True)
    out = []
    d = math.pi/FEW
    for ax, r in zip(axes, (WRONG, RIGHT)):
        a, c = [h_star(math.pi+s*d, r) for s in (-1, 1)]
        fine = [h_star(k, r) for k in np.linspace(math.pi-d, math.pi+d, 80)]
        ax.plot([z.real for z in fine], [z.imag for z in fine], color=SOFT, lw=1.8, ls='--')
        for z in (a, c):
            ax.plot([0, z.real], [0, z.imag], color=RUN, lw=2.4)
            ax.plot(z.real, z.imag, 'o', color=RUN, ms=9)
        row = steps([math.pi-d, math.pi+d, 3*math.pi-d], r)[0]
        true = math.degrees((cmath.phase(c)-cmath.phase(a)) % (2*math.pi))-(360 if r < 1 else 0)
        used = row['counted_turn_deg']+PLACE*360/FEW
        right = abs(used-true) < 1
        start, stop = cmath.phase(a), cmath.phase(a)+math.radians(used)
        shade = MARK if right else MODEL
        arc = [.11*cmath.exp(1j*t) for t in np.linspace(start, stop, 90)]
        ax.plot([z.real for z in arc[:-4]], [z.imag for z in arc[:-4]], color=shade, lw=2.6)
        arrow(ax, arc[-5], arc[-1], shade, 2.6)
        ax.plot(0, 0, 'o', color=INK, ms=6)
        ax.plot(1-r, 0, 'o', color=SOFT, mfc='white', mew=1.6, ms=7)
        plane(ax, (-.3, .42), (-.43, .43))
        ax.set_title(f"Ratio {r:g}: {'the right way round' if right else 'the wrong way round'}\ntrue turn {degrees(true)}, used {degrees(used)}", fontsize=12)
        for z, name in ((a, 'sample before π'), (c, 'sample after π')):
            ax.annotate(name, (z.real, z.imag), xytext=(8, 0), textcoords='offset points', color=RUN, fontsize=10, va='center')
        out.append(dict(ratio=r, before_real=a.real, before_imag=a.imag, after_real=c.real, after_imag=c.imag, true_turn_deg=true, used_turn_deg=used))
    axes[0].set_ylabel('Imaginary part of h*')
    note(axes[0], 'slips past\nzero here', (.21, .2), (-.006, -.01), SOFT, size=12, bend=.15)
    save(fig, '07-crossing')
    table('07-crossing', out)


def all_loops():
    """The main result: every test loop against the predicted range."""
    saved = rows('loop/loops.csv')
    out = []
    for i, r in enumerate(saved):
        edge, t = float(r['threshold']), float(r['t'])
        if edge != 1:
            out.append(dict(loop=i, points=int(r['samples']), ratio=t, threshold=edge, position_in_range=(t-1)/(edge-1), wrong=int(r['loop_wrong'])))
    fig, ax = figure(9.4, 4.9)
    ax.axvspan(0, 1, color=MODEL, alpha=.14, lw=0)
    for v in (0, 1):
        ax.axvline(v, color=MODEL, lw=1.6)
    for wrong, style, label in ((0, dict(marker='o', color=RUN, ms=3, alpha=.55), 'computed phase right'), (1, dict(marker='x', color=MODEL, ms=5, mew=1.3, alpha=.9), 'computed phase wrong by π')):
        part = [r for r in out if r['wrong'] == wrong]
        ax.plot([r['position_in_range'] for r in part], [r['points'] for r in part], ls='', label=label, **style)
    ax.set_xscale('symlog', linthresh=1.5, linscale=2.2)
    ax.set_yscale('log')
    ax.set_xticks([-1e8, -1e5, -1e2, -1, 0, 1, 1e2, 1e5, 1e8], ['−10⁸', '−10⁵', '−100', '−1', '0', '1', '100', '10⁵', '10⁸'])
    ax.set_xlim(-6e8, 6e8)
    ax.set_yticks([5, 10, 30, 100, 400], ['5', '10', '30', '100', '400'])
    ax.minorticks_off()
    ax.set(xlabel='Position of the hopping ratio: 0 is equal hopping, 1 is the predicted threshold', ylabel='Points on the loop',
           title=f"{sum(r['wrong'] for r in out)} wrong answers, every one inside the predicted range", ylim=(4.5, 450))
    ax.plot([], [], 's', color=MODEL, alpha=.3, ms=10, label='range where the formula says wrong')
    fig.legend(loc='outside lower center', ncol=3, fontsize=10)
    note(ax, 'no cross out here', (.13, .1), color=RUN)
    note(ax, 'none here either', (.87, .1), color=RUN)
    save(fig, '09-all-loops')
    table('09-all-loops', out)


def wrong_map():
    saved = rows('loop/scan.csv')
    out = [dict(place=float(r['place']), ratio=float(r['t']), wrong='' if r['wrong'] == '' else int(r['wrong'])) for r in saved]
    fig, ax = figure(8.4, 4.8)
    b = np.linspace(0, .999, 300)
    edge = [loop.threshold(FEW, 0, x) for x in b]
    ax.fill_between(b, 1, edge, color=MODEL, alpha=.16, lw=0)
    ax.plot(b, edge, color=MODEL, label='formula for the threshold')
    ax.axhline(1, color=INK, lw=1)
    for value, style, label in ((0, dict(marker='o', color=RUN, ms=3.5), 'right'), (1, dict(marker='x', color=MODEL, ms=7, mew=2), 'wrong by π'), ('', dict(marker='o', color=SOFT, mfc='white', ms=4.5), 'gap closed, no phase')):
        part = [r for r in out if r['wrong'] == value]
        ax.plot([r['place'] for r in part], [r['ratio'] for r in part], ls='', label=label, **style)
    ax.set(xlim=(0, 1), ylim=(.915, 1.095), xlabel='Position of B in the cell (units of the cell length a)', ylabel='Hopping ratio t₂/t₁', title='Nine points: the wrong answers fill a wedge that closes at one half')
    fig.legend(loc='outside lower center', ncol=4, fontsize=10)
    note(ax, 'all crosses live in here', (.3, .93), (.1, 1.053), MODEL, bend=-.15)
    note(ax, 'and in here', (.74, .06), (.9, .948), MODEL, bend=.15)
    note(ax, 'halfway: nothing fails', (.72, .93), (.505, 1.003), MARK, bend=.1)
    save(fig, '10-map')
    table('10-map', out)


def width():
    """Size of the wrong range against the number of points: formula, and bisection on the computed phase."""
    out = []
    for n in (5, 7, 9, 13, 19, 27, 39, 57, 83, 121, 177, 259, 399):
        out.append(dict(points=n, formula=loop.threshold(n, 0, PLACE)-1, bisection=flip(n, 0, PLACE)-1, small_step=(1-2*PLACE)*math.pi**2/2/n**2))
    fig, ax = figure(7.8, 4.3)
    n = [r['points'] for r in out]
    ax.plot(n, [r['small_step'] for r in out], color=SOFT, ls='--', label='(1 − 2b)π²/2n², for many points')
    ax.plot(n, [r['formula'] for r in out], color=MODEL, label='formula')
    ax.plot(n, [r['bisection'] for r in out], 'o', color=RUN, label='found by bisection, formula not used')
    ax.set(xscale='log', yscale='log', xlabel='Points on the loop n (odd, first at ka = 0)', ylabel='Width of the wrong range, threshold − 1', title='Twice the points, a quarter of the range. Never zero')
    ax.set_xticks([5, 10, 30, 100, 400], ['5', '10', '30', '100', '400'])
    ax.minorticks_off()
    ax.legend()
    note(ax, 'even with 399 points\nsomething is left', (.32, .2), (385, 6.2e-6), INK, bend=.15)
    save(fig, '11-width')
    table('11-width', out)


def needs_b():
    """The threshold moves with the position of B, so a rule that leaves it out cannot be right."""
    places = [round(.05*i, 2) for i in range(20)]
    fig, ax = figure(8, 4.3)
    out = []
    for n, colour_alpha in ((5, 1.), (9, .65), (31, .4)):
        b = np.linspace(0, .97, 200)
        ax.plot(b, [loop.threshold(n, 0, x) for x in b], color=MODEL, alpha=colour_alpha)
        found = [flip(n, 0, x) for x in places]
        ax.plot(places, found, 'o', color=RUN, alpha=colour_alpha, ms=5)
        ax.text(.015, found[0]+.012, f'{n} points', color=INK)
        out += [dict(points=n, place=x, bisection=f, formula=loop.threshold(n, 0, x)) for x, f in zip(places, found)]
    ax.axhline(1, color=INK, lw=1)
    ax.axvline(.5, color=MARK, lw=1.2, ls=':')
    ax.text(.51, 1.19, 'B halfway: no range', color=MARK)
    ax.plot([], [], color=MODEL, label='formula')
    ax.plot([], [], 'o', color=RUN, label='bisection on the computed phase')
    ax.set(xlim=(0, 1), ylim=(.78, 1.27), xlabel='Position of B in the cell (units of a)', ylabel='Ratio at which the answer flips', title='The threshold depends on where B sits')
    ax.legend(loc='lower left')
    note(ax, 'here the wrong range\nlies above 1', (.36, .92), (.12, 1.12), MODEL, bend=.2)
    note(ax, 'and here below', (.68, .16), (.88, .87), MODEL, bend=-.2)
    save(fig, '13-position-of-b')
    table('13-position-of-b', out)


def unequal():
    """Three unequal points that include ka = pi."""
    r = 1.5
    points = [math.pi, math.pi+.1, math.pi+.2, 3*math.pi]
    data = steps(points, r)
    fig, (a, c) = figure(9.4, 4.2, cols=2)
    z = [h_star(k, r) for k in np.linspace(0, 2*math.pi, 300)]
    a.plot([w.real for w in z], [w.imag for w in z], color=SOFT, ls='--', lw=1.2)
    for k in points[:3]:
        w = h_star(k, r)
        a.plot([0, w.real], [0, w.imag], color=FAINT, lw=1.4)
        a.plot(w.real, w.imag, 'o', color=RUN, ms=7)
    a.plot(0, 0, 'o', color=MARK, ms=9)
    a.text(.12, -.25, 'zero', color=MARK)
    a.annotate('three samples,\none at ka = π', (-.5, 0), xytext=(.3, .7), arrowprops=dict(arrowstyle='-', color=SOFT))
    plane(a, (-.85, 2.75), (-1.75, 1.75))
    a.set(ylabel='Imaginary part', title='All three samples sit together')
    x = np.arange(1, 4)
    c.bar(x, [row['counted_turn_deg'] for row in data], color=RUN, width=.55, label='used by the computation')
    c.plot(x, [row['true_turn_deg'] for row in data], 'D', color=MODEL, mfc='white', mew=2, label='true')
    c.axhline(0, color=INK, lw=.8)
    c.set(xticks=x, xlabel='Step', ylabel='Turn of one link, B allowed for (degrees)', ylim=(-200, 250), title='The long step goes the wrong way')
    c.legend(loc='upper left', fontsize=10)
    ring(c, (3, 8), .85, 2.9, MODEL)
    save(fig, '15-unequal-steps')
    table('15-unequal-steps', [dict(ratio=r, place=PLACE) | row for row in data])


def margin():
    """How far each computed phase lies from the predicted one, against the distance from the threshold."""
    saved = rows('loop/loops.csv')
    out = [dict(loop=i, distance=abs(float(r['t'])/float(r['threshold'])-1), error_rad=float(r['error_rad'])) for i, r in enumerate(saved)]
    floor = 3e-18
    fig, ax = figure(8.4, 4.4)
    ax.plot([r['distance'] for r in out], [max(r['error_rad'], floor) for r in out], 'o', color=RUN, ms=2.6, alpha=.5)
    ax.axhline(1e-6, color=MARK, lw=1.6)
    ax.text(2e-3, 2.2e-6, 'limit fixed in advance', color=MARK)
    ax.text(2e-3, 6e-18, 'exactly zero, drawn here', color=SOFT)
    ax.set(xscale='log', yscale='log', ylim=(1e-18, 3e-5), xlabel='Relative distance of the hopping ratio from the threshold', ylabel='Computed minus predicted phase (radians)',
           title='Rounding grows towards the threshold and stays below the limit')
    note(ax, 'close calls: here rounding shows', (.62, .74), (2e-7, 2e-9), INK, bend=.12)
    save(fig, '16-margin')
    table('16-margin', out)


def solver():
    """Errors near the closure, for the first formula and the present solver, and the effect of one rounding step of an input."""
    cases = [list(c) for c in near.grid()]
    now = near.browser(cases)
    out = []
    for n in near.DECADES:
        worst = dict(first=0., present=0.)
        closed = count = 0
        for (q, t, s), row in zip(cases, now):
            if abs(abs(t-1)*10**n-1) > .05:
                continue
            exact = complex(*map(float, precise(q, t, s)[3]))
            old = first_formula(q, t, s)
            count += 1
            closed += old is None
            if old is not None:
                worst['first'] = max(worst['first'], abs(old-exact))
            worst['present'] = max(worst['present'], abs(unpack(row['projector'])[0, 1]-exact))
        out.append(dict(distance_from_equal_hopping=10.**-n, cases=count, first_formula_worst=worst['first'], first_formula_called_closed=closed,
                        present_solver_worst=worst['present'], one_input_step=near.ulp(1+10.**-n)))
    fig, (a, c) = figure(9.4, 4.3, cols=2, sharey=True)
    x = [r['distance_from_equal_hopping'] for r in out]
    a.plot(x, [r['first_formula_worst'] for r in out], 's-', color=MODEL, label='first formula')
    shut = [r for r in out if r['first_formula_called_closed']]
    a.plot([r['distance_from_equal_hopping'] for r in shut], [r['first_formula_worst'] for r in shut], 's', color=MODEL, mfc='white', mew=2, label='first formula, some cases\ncalled closed and left out')
    a.plot(x, [r['present_solver_worst'] for r in out], 'o-', color=RUN, label='present solver')
    c.plot(x, [r['one_input_step'] for r in out], 'D-', color=MARK)
    for ax in (a, c):
        ax.set(xscale='log', yscale='log', xlabel='Distance of the ratio from one, |r − 1|', ylim=(3e-18, 1))
        ax.invert_xaxis()
    a.set(ylabel='Error or change of the projector entry')
    a.set_title('The first formula loses digits', fontsize=12)
    c.set_title('Rounding an input still matters', fontsize=12)
    a.legend(loc='upper left', fontsize=10)
    note(a, 'flat, down\nto the end', (.62, .2), (1e-9, 2e-16), RUN, bend=.2)
    note(c, 'no solver can\nhelp with this', (.3, .75), (1e-9, 5e-7), MARK, bend=-.2)
    save(fig, '17-near-closure')
    table('17-near-closure', out)


def where_pi_falls():
    """Where ka = pi falls inside its step decides how wide the wrong range is."""
    out = []
    fig, ax = figure(8, 4.2)
    for b, alpha in ((.1, 1.), (PLACE, .55)):
        offsets = np.linspace(0, .999, 400)
        ax.plot(offsets, [loop.threshold(FEW, o, b)-1 for o in offsets], color=MODEL, alpha=alpha)
        for o in [round(.05*i, 2) for i in range(20)]:
            out.append(dict(points=FEW, place=b, offset=o, formula=loop.threshold(FEW, o, b)-1, bisection=flip(FEW, o, b)-1))
        part = [r for r in out if r['place'] == b]
        ax.plot([r['offset'] for r in part], [r['bisection'] for r in part], 'o', color=RUN, alpha=alpha, ms=5)
        ax.text(.02, loop.threshold(FEW, 0, b)-1+.0025, f'B at {b:g}', color=INK)
    ax.axvline(.5, color=MARK, lw=1.2, ls=':')
    ax.text(.515, .0445, 'ka = π is sampled', color=MARK)
    ax.plot([], [], color=MODEL, label='formula')
    ax.plot([], [], 'o', color=RUN, label='bisection')
    ax.set(xlim=(-.02, 1.02), ylim=(-.002, .062), xlabel='First point of the grid, in steps after ka = 0', ylabel='Width of the wrong range, threshold − 1', title='Nine points: a shifted grid has a narrower range, or none')
    ax.legend(loc='upper right')
    note(ax, 'hit the spot, and\nthe danger is gone', (.82, .36), (.505, .0008), MARK, bend=.15)
    save(fig, '18-shifted-grid')
    table('18-shifted-grid', out)


def made(name):
    return rows(Path(__file__).resolve().parent/'data'/name)


def bare(ax):
    ax.set_axis_off()
    ax.set_aspect('equal')


def article_path():
    d = made('04-path.csv')
    fig, ax = calm(6.6, 5.0)
    bare(ax)
    k = np.linspace(0, 2*math.pi, 400)
    for ratio, colour in ((.6, '#9aa3b1'), (1.6, RUN)):
        ax.plot(1+ratio*np.cos(k), ratio*np.sin(k), color=colour, lw=1)
        q = [r for r in d if float(r['ratio']) == ratio]
        for r in q:
            if ratio > 1:
                ax.plot([0, float(r['real'])], [0, float(r['imag'])], color=PALE, lw=.7, zorder=0)
        ax.plot([float(r['real']) for r in q], [float(r['imag']) for r in q], 'o', ms=5.5, color=colour, mew=0)
    ax.plot(0, 0, 'o', ms=6, color=INK, mew=0)
    ax.text(-.06, -.17, 'zero', ha='center', fontsize=10.5)
    ax.text(1, .28, 'ratio 0.6', color='#6b778c', fontsize=10.5, ha='center')
    ax.text(1, .1, 'zero lies outside', color='#6b778c', fontsize=9.5, ha='center')
    ax.text(2.45, 1.32, 'ratio 1.6', color=RUN, fontsize=10.5)
    ax.text(2.45, 1.13, 'zero is encircled', color=RUN, fontsize=9.5)
    ax.set(xlim=(-.8, 3.4), ylim=(-1.7, 1.7))
    plotstyle.save(fig, 'a04-path')


def article_chain():
    fig, ax = sheet(7.2, 2.3)
    for y, first, text in ((16, 0, 'A with the B after it'), (6, 1, 'A with the B before it')):
        for i in range(4):
            x = 10+15*i
            ax.plot([x+1.4, x+4.6], [y, y], color=INK, lw=1.8)
            if i < 3:
                ax.plot([x+7.4, x+13.6], [y, y], color=GREY, lw=.8)
            for place, name, colour in ((x, 'A', INK), (x+6, 'B', INK)):
                ax.plot(place, y, 'o', ms=15, mfc='white', mec=colour, mew=1)
                words(ax, place, y, name, size=9.5, color=colour)
        left = 25-3 if not first else 16-3
        right = left+12 if not first else 25+3
        ax.plot([left, right, right, left, left], [y-2.7, y-2.7, y+2.7, y+2.7, y-2.7], color=RUN, lw=1)
        words(ax, (left+right)/2, y-4.4, text, color=RUN, size=9)
    plotstyle.save(fig, 'a03-chain')


def article_crossing():
    d = made('07-crossing.csv')
    fig, axes = calm(7.2, 3.7, cols=2)
    for ax, r in zip(axes, d):
        bare(ax)
        ratio, used = float(r['ratio']), float(r['used_turn_deg'])
        a, c = complex(float(r['before_real']), float(r['before_imag'])), complex(float(r['after_real']), float(r['after_imag']))
        k = np.linspace(math.pi*(1-1.35/FEW), math.pi*(1+1.35/FEW), 200)
        ax.plot(1+ratio*np.cos(k), ratio*np.sin(k), color=GREY, lw=.9)
        colour = RUN if used > 0 else MODEL
        for z in (a, c):
            ax.plot([0, z.real], [0, z.imag], color=INK, lw=.8)
            ax.plot(z.real, z.imag, 'o', color=INK, ms=5.5, mew=0)
        t = np.radians(np.linspace(0, used, 120))+cmath.phase(a)
        ax.plot(.1*np.cos(t[:-6]), .1*np.sin(t[:-6]), color=colour, lw=1.3)
        ax.annotate('', (.1*math.cos(t[-1]), .1*math.sin(t[-1])), (.1*math.cos(t[-9]), .1*math.sin(t[-9])), arrowprops=dict(arrowstyle='-|>', color=colour, lw=1.3, shrinkA=0, shrinkB=0, mutation_scale=9))
        ax.plot(0, 0, 'o', color=INK, ms=3.5, mew=0)
        ax.text(.075, .33, 'before', fontsize=9.5, color=GREY, va='center')
        ax.text(.075, -.34, 'after', fontsize=9.5, color=GREY, va='center')
        ax.text(.125 if used < 0 else -.125, 0, degrees(abs(used)), color=colour, fontsize=10.5, va='center', ha='left' if used < 0 else 'right')
        ax.text(.04, .53, f'ratio {ratio:g}', ha='center', fontsize=10.5)
        ax.text(.04, -.53, 'wrong way round' if used < 0 else 'right way round', ha='center', fontsize=10.5, color=colour)
        ax.set(xlim=(-.32, .4), ylim=(-.58, .6))
    plotstyle.save(fig, 'a07-crossing')


def article_loops():
    d = made('09-all-loops.csv')
    fig, ax = calm(7.2, 3.3)
    ax.axvspan(0, 1, color='#fbe9df', lw=0)
    for wrong, colour in (('0', '#a9c4ec'), ('1', MODEL)):
        q = [r for r in d if r['wrong'] == wrong]
        ax.plot([float(r['position_in_range']) for r in q], [int(r['points']) for r in q], 'o', ms=2.6, color=colour, mew=0)
    ax.set_xscale('symlog', linthresh=1.5, linscale=2.2)
    ax.set_yscale('log')
    ax.set(xlim=(-6e8, 6e8), ylim=(4.5, 450), ylabel='Points on the loop', xlabel='Hopping ratio, rescaled: 0 is equal hopping, 1 is the threshold')
    ax.set_xticks([-1e8, -1e2, 0, 1, 1e2, 1e8], ['−10⁸', '−100', '0', '1', '100', '10⁸'])
    ax.set_yticks([5, 20, 100, 400], ['5', '20', '100', '400'])
    ax.minorticks_off()
    ax.set_title(f"{sum(r['wrong'] == '1' for r in d)} wrong, all between the lines", fontsize=10.5, color=MODEL, loc='center', fontweight='normal')
    for v in (0, 1):
        ax.axvline(v, color=MODEL, lw=.8)
    plotstyle.save(fig, 'a09-all-loops')


def article_map():
    d = made('10-map.csv')
    fig, ax = calm(6.8, 3.9)
    b = np.linspace(0, .999, 300)
    ax.fill_between(b, 1, [loop.threshold(FEW, 0, x) for x in b], color='#fbe9df', lw=0)
    ax.plot(b, [loop.threshold(FEW, 0, x) for x in b], color=MODEL, lw=1.1)
    ax.axhline(1, color=INK, lw=.8)
    for value, colour, size in (('0', '#a9c4ec', 3.2), ('1', MODEL, 4)):
        q = [r for r in d if r['wrong'] == value]
        ax.plot([float(r['place']) for r in q], [float(r['ratio']) for r in q], 'o', ms=size, color=colour, mew=0)
    ax.set(xlim=(0, 1), ylim=(.933, 1.067), xlabel='Position of B in the cell', ylabel='Hopping ratio')
    ax.set_xticks([0, .25, .5, .75, 1], ['0', '¼', '½', '¾', '1'])
    ax.set_yticks([.95, 1, 1.05], ['0.95', '1', '1.05'])
    plotstyle.save(fig, 'a10-map')


def article_width():
    d = made('11-width.csv')
    fig, ax = calm(6.2, 2.6)
    n = [int(r['points']) for r in d]
    ax.plot(n, [float(r['formula']) for r in d], color=GREY, lw=1)
    ax.plot(n, [float(r['bisection']) for r in d], 'o', ms=4.6, color=RUN, mew=0)
    ax.set(xscale='log', yscale='log', xlabel='Points on the loop', ylabel='Width of the wrong range')
    ax.set_xticks([5, 9, 30, 100, 399], ['5', '9', '30', '100', '399'])
    ax.set_yticks([1e-5, 1e-4, 1e-3, 1e-2], ['0.00001', '0.0001', '0.001', '0.01'])
    ax.minorticks_off()
    ax.text(48, 1.6e-3, 'formula, and values found without it', fontsize=9.5, color=INK)
    plotstyle.save(fig, 'a11-width')


ARTICLE = (article_path, article_chain, article_crossing, article_loops, article_map, article_width)

if __name__ == '__main__':
    for draw in (path, nine_steps, crossing, all_loops, wrong_map, width, needs_b, unequal, margin, solver, where_pi_falls, *ARTICLE):
        draw()
