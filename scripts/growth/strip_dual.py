"""The 36 dual vectors of the strip certificate (../verify_certificate.py), exact in Q(rho) and as floats.
Phi(x) = max_f f.x satisfies Phi(rho^-1 L x) <= Phi(x), Phi(rho^-1 R x) <= Phi(x) for x >= 0."""
from fractions import Fraction as Fr
from qrho import *
from core import REFL
Lmat = [[0,0,0,1,0,0,1,0,0],[0,0,0,0,1,0,0,1,0],[0,0,0,0,0,1,0,0,1],[1,0,0,0,1,1,0,1,1],
        [0,1,0,0,0,0,0,0,0],[0,0,1,0,0,0,0,0,0],[0,0,0,1,0,0,0,0,0],[0,0,0,0,0,0,0,0,0],
        [0,0,0,0,1,1,0,0,0]]
Amat = [[Lmat[REFL[i]][j] for j in range(9)] for i in range(9)]
def TA(u):
    return [mul(RINV, [sum((Amat[i][j] * u[i][k] for i in range(9)), Fr(0)) for k in range(8)]) for j in range(9)]
def Jv(u): return [u[REFL[i]] for i in range(9)]
def le(a, b): return sign(sub(b, a)) >= 0
def vmax(x, y): return [xi if le(yi, xi) else yi for xi, yi in zip(x, y)]
CLASSES = [[''], ['JA'], ['JAA'], ['JAAA'], ['JAAJA'], ['JAAAA'], ['JAAAJA'], ['JAAJAA'], ['JAAJAAA'], ['JAAJAAJA'],
           ['JAAJAAAA'], ['JAAJAAAJA'], ['JAAJAAJAA'], ['JAAJAAJAAA'], ['JAAJAAJAAJA'], ['JAAAAA', 'JAAJAAAAA'],
           ['JAAAJAA', 'JAAJAAAJAA'], ['JAJA', 'JAJAJA', 'JAAJAJA', 'JAAJAJAJA', 'JAAJAAJAJA']]
def apply_ops(ops):
    x = WL
    for ch in ops: x = TA(x) if ch == 'A' else Jv(x)
    return x
FEX = []
for ws in CLASSES:
    v = apply_ops(ws[0])
    for o in ws[1:]: v = vmax(v, apply_ops(o))
    FEX += [v, Jv(v)]
def tofloat(a):
    l, h = bounds(a); return float((l + h) / 2)
import numpy as np
FD = np.array([[tofloat(x) for x in f] for f in FEX])
if __name__ == '__main__':
    np.set_printoptions(precision=4, suppress=True, linewidth=150)
    print(FD); print('max f_UU', FD[:, 4].max(), 'argmax', FD[:, 4].argmax())
