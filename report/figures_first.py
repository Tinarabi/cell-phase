"""The lower-band projector of the first version of cell.js, kept to draw what it got wrong. Made for this report."""
import cmath
import math


def first_formula(q, t, s):
    """The lower projector entry as the first version of cell.js computed it: h from cos and sin of ka, and closed if |h| <= 1e-12."""
    k = q*math.pi
    h = complex(1+t*math.cos(k), -t*math.sin(k))
    if abs(h) <= 1e-12:
        return None
    return -.5*(h*cmath.exp(1j*k*s))/abs(h)
