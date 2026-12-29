"""Bands close to the gap closure, and what the page says about them."""
import json
import math
import re
import subprocess
import unittest
from pathlib import Path
import numpy as np
import near
from independent import precise, unpack
from oracle import berry, solve, tolerance

EPS = 2.**-52
DEVELOPMENT = 9100
# Enough of a document for refresh() to run without a browser.
STUB = r'''
const fs=require('node:fs'),vm=require('node:vm'),ids={};
const make=()=>({value:'',setAttribute(){},replaceChildren(){},prepend(){}});
const el=id=>ids[id]??=Object.assign(make(),{firstElementChild:{cloneNode:make}});
const context={document:{getElementById:el,createElement:make,querySelectorAll:()=>[]},
  location:{protocol:'http:'},DOMParser:class{parseFromString(){return {documentElement:make()}}}};
Object.assign(el('q'),{value:'.5'});Object.assign(el('t'),{value:'1.6'});Object.assign(el('s'),{value:'1'});
vm.runInNewContext(fs.readFileSync('cell.js','utf8'),context);
const show=()=>({readout:el('readout').textContent,gap:el('gap').textContent,svg:el('plot').innerHTML,table:!el('table').hidden,
  t:el('tval').textContent,state:JSON.parse(decodeURIComponent(el('export').href.split(',').slice(1).join(',')))});
const out={start:show()};
for(const key of ['small','step','closed']){el('close').value=key;el('close').onchange();out[key]=show();}
el('t').value='1.01';el('t').oninput();out.slider={...show(),close:el('close').value};
el('close').value='step';el('reset').onclick();out.reset={...show(),close:el('close').value};
console.log(JSON.stringify(out));
'''


class Near(unittest.TestCase):
    def test_boundary_projector_is_real(self):
        for t in (1+5e-13,1+2e-12,1+1e-14,1-1e-14):
            for q in (1.,-1.,3.,-5.):
                for s in (0,1):
                    row, = near.browser([[q,t,s]])
                    sign = -1 if (t>1)==(s==1) else 1
                    self.assertEqual(row['projector'][0][1],[sign*.5,0])
                    self.assertEqual(row['energy'],abs(t-1))
                    self.assertEqual(row['numerical']['status'],'resolved')

    def test_labels(self):
        for steps in range(-12,13):
            t = 1+steps*EPS
            row, = near.browser([[1.,t,1]])
            n = row['numerical']
            wanted = 'degenerate' if steps==0 else 'unresolved' if abs(steps)<=4 else 'resolved'
            self.assertEqual((n['status'],n['rank']),(wanted,1 if wanted=='resolved' else 2),steps)
            self.assertEqual(n['gap'],2*abs(steps)*EPS)
            self.assertEqual(row['energy'],abs(steps)*EPS)
            self.assertAlmostEqual(n['tolerance']/((2+2*math.pi)*EPS*max(1,t)),1,delta=1e-12)
            for key in ('original','changed','before','after'):
                self.assertEqual(row[key] is None,wanted!='resolved')
            if wanted!='resolved':
                self.assertEqual(unpack(row['projector']).tolist(),[[1,0],[0,1]])
            self.assertEqual(solve(1.,t,1)['original'] is None,wanted!='resolved')
        # The other way to a small gap, along ka at equal hopping.
        self.assertEqual(near.browser([[1-2**-53,1.,1]])[0]['numerical']['status'],'unresolved')

    def test_slider_settings_are_not_masked(self):
        steps = [round(i*.01,2) for i in range(201)]
        cases = [[q,t,s] for s in (0,1) for t in steps for q in (-1,-.99,.99,1)]
        cases += [[round(q-1,2),t,1] for q in steps for t in (.99,1,1.01)]
        for (q,t,s),row in zip(cases,near.browser(cases),strict=True):
            self.assertEqual(row['numerical']['status'],'degenerate' if abs(q)==1 and t==1 else 'resolved',(q,t,s))

    def test_acceptance_bounds(self):
        rows = near.study([*near.grid(),*near.unseen(DEVELOPMENT,100)])
        self.assertEqual(len(rows),724)
        for r in rows:
            self.assertEqual((r['status'],r['singular_rank']),('resolved',1))
            self.assertAlmostEqual(r['trace'],1,delta=1e-12)
            self.assertLess(max(r['hermitian'],r['idempotent']),1e-12)
            self.assertLess(r['entry'],1e-14)
            self.assertLess(r['sites'],1e-14)
            self.assertLess(r['energy_relative'],1e-14)
            if r['s']:
                self.assertGreater(r['omitted'],.6)

    def test_reference(self):
        for q,t,s in ((.3,.7,0),(-.8,1.6,1),(2.4,.5,1),(1.,1.2,1),(1.3,1.1,1),(-1.7,.9,0),(1.95,1.,1)):
            h,moved,energy,entry = precise(q,t,s)
            z = (1+t*np.exp(-1j*np.pi*q))*np.exp(1j*np.pi*q*s)
            e,V = np.linalg.eigh(np.array([[0,z],[z.conjugate(),0]]))
            self.assertAlmostEqual(complex(*map(float,moved)),z,delta=1e-14)
            self.assertAlmostEqual(float(energy),e[1],delta=1e-14)
            self.assertAlmostEqual(complex(*map(float,entry)),V[0,0]*V[1,0].conjugate(),delta=1e-14)
            row, = near.browser([[q,t,s]])
            self.assertAlmostEqual(unpack(row['projector'])[0,1],complex(*map(float,entry)),delta=1e-14)
        self.assertIsNone(precise(1.,1.,1)[3])
        # Just past the zone end and whole turns away.
        for r in near.study([(1+1e-9,1.,1),(-1-1e-12,1+1e-12,0),(41.,1+1e-12,1),(-7.,1-1e-13,1)]):
            self.assertLess(max(r['entry'],r['sites']),1e-14)

    def test_loops(self):
        rng = np.random.default_rng(DEVELOPMENT)
        for t,wanted in ((.6,.4),(1-1e-14,.4),(1+1e-14,1.4),(1.6,1.4)):
            for s in (0,1):
                for n in (8,50,400):
                    self.assertLess(near.apart(berry(t,s,n=n,rng=rng),wanted),1e-12)
                # A new origin moves the phase by -2 pi delta. Relabeling does not.
                self.assertLess(near.apart(berry(t,s,origin=.1,rng=rng),wanted-.2),1e-12)
            self.assertGreater(near.apart(berry(t,0,False),berry(t,1,False)),3)
        for t in (1.,1+EPS,1-EPS):
            with self.assertRaises(ValueError):
                berry(t,0)
        for s in (0,1):
            self.assertLess(near.apart(near.odd(1.000001,s,399),.4),1e-9)
            self.assertLess(near.apart(near.odd(1.1,s,399),1.4),1e-9)

    def test_saved_file(self):
        saved = json.loads(Path('near.json').read_text())
        self.assertEqual((saved['seed'],near.SEED,saved['grid']['cases'],saved['unseen']['cases']),(41300,41300,624,400))
        for key,rows in (('grid',near.study(near.grid())),('unseen',near.study(near.unseen(near.SEED)))):
            fresh = near.summary(rows)
            for name,value in fresh.items():
                self.assertAlmostEqual(saved[key][name],value,delta=1e-15 if 'error' in name else 0)
        for old,r in zip(saved['frozen'],near.study(near.FROZEN),strict=True):
            self.assertEqual([old[k] for k in ('q','t','s','status','rank','gap','tolerance')],
                             [r[k] for k in ('q','t','s','status','rank','gap','tolerance')])
        self.assertLess(saved['loops']['largest_error_rad'],1e-12)
        self.assertEqual(saved['loops']['moved_origin_change_pi'],[1.5])
        self.assertEqual([r['embedded_pi'] for r in saved['poorly_sampled']],[.4,1.4,.4,1.4])
        for key,value in saved['one_input_step'].items():
            self.assertAlmostEqual(value,near.ulp(float(key.split('+',1)[0])+float(key.split('+',1)[1])),delta=1e-12)

    def test_quoted_numbers(self):
        saved = json.loads(Path('near.json').read_text())
        text = Path('NOTES.md').read_text()
        def sci(x):
            m,e = f'{x:.1e}'.split('e')
            return m+' × 10'+str(int(e)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
        for x in (max(saved[k]['entry_error'] for k in ('grid','unseen')),tolerance(1),saved['one_input_step']['1+1e-12']):
            self.assertIn(sci(x),text)
        self.assertIn('0.035',text)
        self.assertEqual(round(saved['one_input_step']['1+1e-14'],3),.035)
        self.assertIn('1,024',text)

    def test_page(self):
        p = subprocess.run(['node','-e',STUB],capture_output=True,text=True,check=True)
        out = json.loads(p.stdout)
        page = Path('index.html').read_text()
        self.assertEqual(set(re.findall(r'<option value="(\w+)"',page)),{'small','step','closed'})
        self.assertRegex(page,r'<div aria-live="polite"><p id="readout"></p><p id="gap"></p></div>')
        self.assertIn('<label for="close">',page)
        self.assertEqual(out['small']['state']['t'],1+1e-12)
        self.assertEqual(out['step']['state']['t'],1+EPS)
        self.assertEqual(out['closed']['state']['t'],1)
        words = dict(start='1.887',small='2.0×10⁻¹²',step='4.4×10⁻¹⁶',closed='0.000',slider='0.020',reset='')
        for key,row in out.items():
            n = row['state']['numerical']
            resolved = key not in ('step','closed')
            self.assertEqual(n['rank'],1 if resolved else 2)
            self.assertIs(row['table'],resolved)
            # Arrow shafts are the only lines of width 4.
            self.assertEqual(row['svg'].count('stroke-width="4"'),2 if resolved else 0)
            self.assertEqual(row['svg'].count('arg cB'),2 if resolved else 0)
            self.assertEqual(row['svg'].count('rank 2'),0 if resolved else 2)
            self.assertIn(words[key] if key!='start' else '3.774',row['gap'])
            self.assertIn('tolerance '+('2.9' if n['tolerance']>2e-15 else '1.8' if key!='slider' else '1.9')+'×10⁻¹⁵',row['gap'])
            self.assertIn('rank %d subspace'%n['rank'],row['gap'])
            self.assertIn(n['status'].capitalize(),row['gap'])
        self.assertIn('Unresolved gap',out['step']['readout'])
        self.assertIn('Closed gap',out['closed']['readout'])
        self.assertIn('Unresolved · rank 2',out['step']['svg'])
        self.assertIn('Degenerate · rank 2',out['closed']['svg'])
        self.assertEqual(out['step']['t'],'1 + 2.2×10⁻¹⁶')
        self.assertIn('t₂ = 1 + 2.2×10⁻¹⁶',out['step']['svg'])
        self.assertIn('no single-band phase',out['step']['svg'])
        self.assertEqual((out['slider']['close'],out['reset']['close']),('',''))
        self.assertEqual(out['reset']['state'],out['start']['state'])

    def test_opening_files(self):
        """The published opening state and figure still come out of the current code."""
        code = Path('cell.js').read_text()+"\nconsole.log(JSON.stringify([draw(initial)+'\\n',JSON.stringify(opening,null,2)+'\\n']))"
        run = "require('node:vm').runInNewContext(require('node:fs').readFileSync(0,'utf8'),{console})"
        p = subprocess.run(['node','-e',run],input=code,capture_output=True,text=True,check=True)
        self.assertEqual(json.loads(p.stdout),[Path(n).read_text() for n in ('chain.svg','state.json')])
