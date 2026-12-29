"""Cross-check the actual browser formulas against Hermitian diagonalization."""
import json
import subprocess
import unittest
import numpy as np
from oracle import solve, berry


class Chain(unittest.TestCase):
    def setUp(self):
        rng=np.random.default_rng(312)
        self.cases=[[q,t,s] for q in (-1,0,.5,1) for t in (0.,1.,1.6) for s in (0,1)]
        self.cases += [[q,t,i%2] for i,(q,t) in enumerate(rng.uniform([-1,0],[1,2],(256,2)))]

    def test_browser_oracle(self):
        p=subprocess.run(['node','cell.js'],input=json.dumps(self.cases),capture_output=True,text=True,check=True)
        for args,js in zip(self.cases,json.loads(p.stdout),strict=True):
            result=solve(*args)
            for key,expected in result.items():
                if expected is None:
                    self.assertIsNone(js[key])
                else:
                    np.testing.assert_allclose(js[key],expected,atol=1e-12,rtol=0)

    def test_limits(self):
        for q,t,s in self.cases:
            r=solve(q,t,s)
            expected=np.sqrt(1+t*t+2*t*np.cos(np.pi*q))
            self.assertAlmostEqual(r['energy'],expected,delta=1e-12)
            if r['before'] is not None:
                np.testing.assert_allclose(r['before'],r['after'],atol=1e-12,rtol=0)
                self.assertAlmostEqual(np.linalg.norm(r['before']),1)
        self.assertIsNone(solve(1,1,1)['before'])
        self.assertGreater(np.linalg.norm(solve(.5,0,1)['h']-solve(.5,0,1)['moved']),1)
        for t in (0.,.9,1.,1.1,2.):
            for key in ('h','moved','energy','projector'):
                np.testing.assert_allclose(solve(1,t,1)[key],solve(-1,t,1)[key],atol=1e-12)

    def test_near_gap_sampling(self):
        with self.assertRaises(ValueError):
            berry(1.000001,0,n=399)
        for s in (0,1):
            self.assertAlmostEqual(berry(1.000001,s),1.4,delta=1e-10)

    def test_embedding(self):
        for t,answer in ((.6,.4),(1.6,1.4)):
            for s in (0,1):
                self.assertAlmostEqual(berry(t,s),answer,delta=1e-10)
            self.assertAlmostEqual(abs(berry(t,1,False)-berry(t,0,False)),1)
        with self.assertRaises(ValueError):
            berry(1,1)

    def test_operator(self):
        from oracle import matrices
        H,U,G=matrices(np.pi/2,1.6,1)
        v=np.linalg.eigh(H)[1][:,0]
        w=U.conj().T@v
        # Bond coherence on the original intracell pair.
        O=np.array([[0,1],[1,0]])
        expected=np.vdot(v,O@v)
        self.assertAlmostEqual(expected,np.vdot(w,U.conj().T@O@U@w),delta=1e-12)
        self.assertGreater(abs(expected-np.vdot(w,O@w)),.1)
        for args in [(float('nan'),1,0),(.1,-1,0),(.2,1,2)]:
            with self.assertRaises(ValueError):
                matrices(*args)

    def test_projectors_and_missing_site_phase(self):
        from independent import verify
        result = verify()
        self.assertEqual(result['closed'],4)
        for key in ('projector','aligned','sites'):
            self.assertLess(result[key],1e-12)
        self.assertAlmostEqual(result['omitted'],2/np.sqrt(10),delta=1e-12)
