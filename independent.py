"""Reconstruct the browser state on a separate grid using spectral projectors."""
import json
import subprocess
from decimal import Decimal, localcontext
import numpy as np

DIGITS = 60
PI = Decimal('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899')


def turn(q):
    """exp(i pi q) by Taylor series. The double q is taken as an exact number."""
    x = PI*(Decimal(q)-2*(Decimal(q)/2).to_integral_value())
    terms = [Decimal(1)]
    while abs(terms[-1]) > Decimal(10)**-DIGITS or len(terms) < 9:
        terms.append(terms[-1]*x/len(terms))
    return tuple(sum((-1)**(i//2)*v for i,v in enumerate(terms) if i%2==part) for part in (0,1))


def precise(q,t,s):
    """h, h', energy and lower projector entry (0,1) with 60 digits.

    The projector is (1 - sign H')/2, with the matrix sign from Newton's iteration
    X -> (X + 1/X)/2. For zero diagonal and entry z the inverse has entry z/|z|^2.
    At exact closure there is no isolated band and the entry is None."""
    with localcontext() as context:
        context.prec = DIGITS
        c,d = turn(q)
        t = Decimal(t)
        h = (1+t*c,-t*d)
        moved = (h[0]*c-h[1]*d,h[0]*d+h[1]*c) if s else h
        if q%2 == 1 and t == 1:
            return (Decimal(0),)*2,(Decimal(0),)*2,Decimal(0),None
        z = moved
        for _ in range(400):
            size = z[0]**2+z[1]**2
            new = tuple((v+v/size)/2 for v in z)
            done = max(abs(a-b) for a,b in zip(new,z)) < Decimal(10)**(10-DIGITS)
            z = new
            if done:
                break
        else:
            raise ArithmeticError('sign iteration did not converge')
        return h,moved,(h[0]**2+h[1]**2).sqrt(),(-z[0]/2,-z[1]/2)


def unpack(pair):
    z = np.asarray(pair)
    return z[...,0]+1j*z[...,1]


def verify():
    cases = [[q,t,s] for q in np.linspace(-1,1,71)
             for t in (0,.25,.99,.999999,1.,1.000001,1.01,2.1) for s in (0,1)]
    js = subprocess.check_output(['node','cell.js'],input=json.dumps(cases),text=True)
    stats = dict(projector=0., aligned=0., sites=0., omitted=0., closed=0)
    for (q,t,s),row in zip(cases,json.loads(js),strict=True):
        k = q*np.pi
        # Double precision loses 1 + t exp(-ik) near closure, so round the precise value.
        z = complex(*map(float,precise(q,t,0)[0]))
        H = np.array([[0,z],[z.conjugate(),0]])
        e,V = np.linalg.eigh(H)
        U = np.diag([1,np.exp(1j*s*k)])
        if e[1] < 1e-12:
            assert row['original'] is None and row['changed'] is None
            np.testing.assert_array_equal(unpack(row['projector']),np.eye(2))
            stats['closed'] += 1
            continue
        target = U.conj().T @ V[:,0]
        projector = np.outer(target,target.conj())
        vector = np.array([1/np.sqrt(2),unpack(row['changed'])])
        aligned = vector*np.exp(-1j*np.angle(np.vdot(target,vector)))
        stats['projector'] = max(stats['projector'],float(abs(unpack(row['projector'])-projector).max()))
        stats['aligned'] = max(stats['aligned'],float(abs(aligned-target).max()))
        left,right = map(unpack,(row['before'],row['after']))
        stats['sites'] = max(stats['sites'],float(abs(left-right).max()))
        # Deliberately omit exp(+iksa) at B0.
        if (q,t,s)==(.0,1.,1):
            np.testing.assert_allclose(left,right,atol=1e-12)
        stats['omitted'] = max(stats['omitted'],float(abs(left[2,1]-vector[1]/np.sqrt(5))))
    return dict(cases=len(cases),**stats)


if __name__=='__main__':
    print(verify())
