"""Periodic Bloch gauge. Lengths in a, energies in t1."""
import json
import math
from pathlib import Path
import numpy as np


def components(z):
    return np.stack((z.real,z.imag),axis=-1)


def check(k,t,s):
    if s not in (0,1) or not np.isfinite([k,t]).all() or t<0:
        raise ValueError('invalid phase, hopping or shift')


def assemble(h,u):
    H=np.array([[0,h],[np.conj(h),0]])
    U=np.diag([1,u])
    return H,U,U.conj().T@H@U


def matrices(k,t,s):
    check(k,t,s)
    return assemble(1+t*np.exp(-1j*k),np.exp(1j*k*s))


def chain(q,t,s):
    """The same matrices from q = ka/pi, accurate where the gap nearly closes."""
    check(q,t,s)
    q=math.remainder(q,2)
    d=1-abs(q)                      # exact distance from the zone end
    if d>=.5:
        turn=np.exp(1j*np.pi*q)
        h=1+t*turn.conjugate()
    else:
        turn=complex(-np.cos(np.pi*d),np.copysign(np.sin(np.pi*d),q))
        h=complex((1-t)+2*t*np.sin(np.pi*d/2)**2,-t*turn.imag)
    return assemble(h,turn if s else 1)


def tolerance(t):
    """Upper bound on the gap change when both inputs move by one rounding step, for |q| <= 2."""
    return 2*(1+np.pi)*np.finfo(float).eps*max(1,t)


def solve(q,t,s):
    k=np.pi*q
    H,U,G=chain(q,t,s)
    I=np.eye(2)
    if max(np.linalg.norm(x) for x in
           (H-H.conj().T,G-G.conj().T,U.conj().T@U-I,U@G@U.conj().T-H))>1e-12:
        raise ArithmeticError('matrix identity failed')
    e,V=np.linalg.eigh(H)
    d,W=np.linalg.eigh(G)
    rank=2 if 2*e[-1]<=tolerance(t) else 1
    P=V[:,:rank]@V[:,:rank].conj().T
    Q=W[:,:rank]@W[:,:rank].conj().T
    if np.max(abs(e-d))>1e-12 or np.linalg.norm(Q-U.conj().T@P@U)>1e-12:
        raise ArithmeticError('spectrum or eigenspace mismatch')
    r=dict(h=components(H[0,1]),moved=components(G[0,1]),energy=e[1],
           projector=components(Q),before=None,after=None,original=None,changed=None)
    if rank==1:
        v=V[:,0]*np.exp(-1j*np.angle(V[0,0]))
        w=W[:,0]*np.exp(-1j*np.angle(np.vdot(U.conj().T@v,W[:,0])))
        def reconstruct(c,shift):
            cells=np.arange(-2,3)[:,None]+np.array([0,shift])
            return components(c*np.exp(1j*k*cells)/np.sqrt(5))
        r.update(before=reconstruct(v,0),after=reconstruct(w,s),
                 original=components(v[1]),changed=components(w[1]))
    return r


def berry(t,s,embed=True,n=400,origin=0.,rng=None):
    """Loop phase over pi. A generator gives every eigenvector its own random phase."""
    if 2*abs(t-1)<=tolerance(t) or not isinstance(n,int) or n<8 or n%2:
        raise ValueError('need isolated lower band and an even grid of at least eight points')
    v=np.array([np.linalg.eigh(chain(2*j/n,t,s)[2])[1][:,0] for j in range(n)])
    if rng is not None:
        v=v*np.exp(2j*np.pi*rng.random((n,1)))
    tau=np.array([0,.4-s])-origin if embed else np.zeros(2)
    links=(v.conj()*np.roll(v,-1,axis=0)*np.exp(-2j*np.pi*tau/n)).sum(axis=1)
    if min(abs(links))<1e-10:
        raise ValueError('ill-defined overlap')
    angle=-np.angle(np.prod(links/abs(links)))/np.pi
    return float(0 if abs(angle)<1e-12 else angle%2)


if __name__=='__main__':
    rows=[]
    for t in (.6,1.6):
        for s in (0,1):
            rows.append(dict(t2_over_t1=t,shift=s,embedded_pi=round(berry(t,s),14),
                             coefficients_only_pi=round(berry(t,s,False),14)))
    Path('berry.json').write_text(json.dumps(dict(samples=400,origin='A0',results=rows),indent=2)+'\n')
    print(rows)
