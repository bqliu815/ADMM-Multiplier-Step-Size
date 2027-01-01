"""Algebraic checks for the ADMM audit. The frequency checks use integer Laurent coefficients.
A monomial is z^i b^j delta^k X^l Xbar^m Y^n Ybar^p. No sampling.
"""
from collections import Counter

if not __debug__:
    raise RuntimeError('Assertions are required')
zero_exp = (0,)*7

class L(dict):
    def __init__(self, values):
        if isinstance(values, int):
            values = {zero_exp: values}
        super().__init__((k,v) for k,v in values.items() if v)

    def __add__(self, rhs):
        a = Counter(self)
        a.update(L(rhs))
        return L(a)
    __radd__ = __add__

    def __mul__(self, rhs):
        out = Counter()
        for k, v in self.items():
            for r, w in L(rhs).items():
                out[tuple(i+j for i,j in zip(k,r))] += v*w
        return L(out)
    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, rhs):
        return self+(-rhs)

    def __rsub__(self, lhs):
        return (-self)+lhs

    def star(self):
        return L({(-i,j,k,m,l,p,n):v for (i,j,k,l,m,n,p),v in self.items()})

z,b,delta,X,U,Y,V = [L({tuple(int(i==k) for i in range(7)):1}) for k in range(7)]
one = L(1)
d = 1-z.star()
D = d*d.star()
assert z*z.star()==one and D==2-z-z.star() and U==X.star() and V==Y.star()

def direct(g, x=X, y=Y):
    """Build 2D H directly from the ADMM proximal input/output relations."""
    B = 1+(g-1)*z.star()
    normal = [(-d,-B),(L(0),B)]
    point = [(one,d),(one,L(0))]
    def entry(i,j):
        return sum(-normal[k][i].star()*w*point[k][j] for k,w in enumerate([x,y]))
    return [entry(i,j)+entry(j,i).star() for i,j in [(0,0),(0,1),(1,0),(1,1)]]

A = (1-z)*X+(1-z.star())*U   # 2D times H11
for g in (b,b-delta):
    B = 1+(g-1)*z.star()
    C = D*X + B*(U-V)
    assert direct(g)==[A,C,C.star(),D*(X+U)-g*A]
print('PASS two-by-two symbol, both step sizes, all four entries')

# Affine change from b to b-delta with the same weights.
# The four entries are in row-major order, scaled by 2D.
B = direct(b)
T = direct(b-delta)
slope = [L(0), z.star()*(U-V), z*(X-Y), -A]
assert all(t == u-delta*v for t,u,v in zip(T,B,slope))
print('PASS fixed-weight step derivative in the four matrix entries')

T = direct(b,one,one+D)
assert T==[D,(1-b)*z.star()*D,(1-b)*z*D,(2-b)*D]
assert T[0]*T[3]-T[1]*T[2]==D*D*(1+b-b*b)
print('PASS symbolic golden-ratio certificate, X=1, Y=1+D')
# Rank-one updates of M=2H for the golden-ratio weights.
# Reuse two independent indeterminates for the shift and penalty.
eps, penalty = X, delta
m11, m22, m12 = one-eps, 2-b-eps, (one-b)*z.star()
det0 = m11*m22 - m12*m12.star()
# For each row (x,y), q=(-y,x) is in the kernel.
sigma = 1+(b-1)*z.star()
s = b*b-(b-1)*D
assert sigma*sigma.star() == s
for x,y,ell,c in [(one,L(0),one,2-b), (one,d,1+D,2-b),
                  (L(0),sigma,one,s), (-d,-sigma,1+D,s)]:
    cross=(b-1)*z.star()*x*y.star()
    assert (2-b)*x*x.star()+y*y.star()+cross+cross.star()==ell*c
    q1,q2 = -y,x
    assert x*q1+y*q2 == L(0)
    slope = (m11*q1.star()*q1+m22*q2.star()*q2
             +q1.star()*m12*q2+q2.star()*m12.star()*q1)
    assert slope == ell*c-eps*(x*x.star()+y*y.star())
    off = m12+penalty*x.star()*y
    det = (m11+penalty*x.star()*x)*(m22+penalty*y.star()*y)-off*off.star()
    assert det == det0+penalty*slope
    # Check the two coefficients printed in Section 5.2 directly.
    expected = ell*(2-b-eps) if c == 2-b else (ell-eps)*s-(ell-1)*eps
    assert det == det0 + penalty*expected
print('PASS shifted rank-one determinants for all four rows')
# In Theorem 4.1, z here denotes the grid root, and t the circle variable.
# Clear 2D in B = psi - Xbar/2 and in psi - X/2.
assert d*(A-D*U) == D*(X-U)
assert z.star()*(A-D*U) == A-D*X
assert d*(A-D*X) == D*z.star()*(X-U)
assert d*(z-z.star()) == -(1+z.star())*D
# Multiply the decomposition of D(z)-D(t) by t to clear t^{-1}.
t = b
assert t*D+(t-1)*(t-1) == (t-z)*(z-z.star())-z*(t-z)*(1-t*z.star())
print('PASS grid reconstruction, coefficient differences and second moment remainder')

# Reuse the independent indeterminates as real scalar coordinates.
# Each identity in Lemma 3.6 follows by summing over coordinates.
def check_perturbation():
    eps, gamma, u, zeta = z, b, X, U
    v = u + zeta
    # Complete the square for the affine upper bound, then check (3.19).
    assert u*u - eps*(2*zeta*u - eps*zeta*zeta) == (u-eps*zeta)*(u-eps*zeta)
    assert 2*(u*u+zeta*zeta) - v*v == (u-zeta)*(u-zeta)
    assert (v-gamma*u)*(v-gamma*u) == v*v - 2*gamma*zeta*u - gamma*(2-gamma)*u*u

    # Section 5.3: clear 2(1+rho) in the contraction estimate.
    rho = delta
    lhs = 2*(1+rho)*(v-gamma*u)*(v-gamma*u)
    rhs = (2*(1+rho)-gamma*eps)*v*v
    assert rhs-lhs == (gamma*(4*(1+rho)*zeta*u-eps*v*v)
                       + 2*(1+rho)*gamma*(2-gamma)*u*u)

    # The errors in the relaxed update use only the bounded block.
    eta_prev, eta, w_prev, q = X, U, Y, V
    w = w_prev + q - eta
    vx, vy = eta_prev - gamma*w_prev, q + gamma*w_prev
    assert -gamma*w == vx - gamma*q + gamma*eta - eta_prev
    assert gamma*w == vy - gamma*eta + (gamma-1)*q

    # Compare the proximal objective at u and the original sample ui.
    ui, zi = Y, V
    vi = ui + zi
    assert (u-vi)*(u-vi) - (ui-vi)*(ui-vi) == (u-ui)*(u-ui) - 2*zi*(u-ui)
    print('PASS perturbation identities in Lemma 3.6 and Theorem 5.1')


def check_interpolation():
    # Verify the identities of Section 5.3 on both eigenspaces of Xi.
    # Double the function values and gaps to keep integer coefficients.
    rho, ui, zi, uj, zj, ti, tj = z, b, delta, X, U, Y, V
    for proj in (0, 1):
        def transform(u, zeta, t):
            xi = (1-proj)*u + proj*zeta
            v = u + zeta
            uh = (1+rho)*u - rho*proj*v
            zh = v - uh
            th2 = (1+rho)*(2*t - rho*xi*xi)
            assert uh + rho*proj*v == (1+rho)*u
            assert th2 + (1+rho)*rho*xi*xi == 2*(1+rho)*t
            assert zh*uh == (1+rho)*(zeta*u - rho*xi*xi)
            return xi, uh, zh, th2

        xi, uhi, zhi, thi2 = transform(ui, zi, ti)
        xj, uhj, _, thj2 = transform(uj, zj, tj)
        assert zhi*uhj == (1+rho)*(zi*uj - rho*xi*xj)
        gap2 = 2*(tj - ti - zi*(uj-ui))
        hat_gap2 = thj2 - thi2 - 2*zhi*(uhj-uhi)
        assert hat_gap2 == (1+rho)*(gap2 - rho*(xj-xi)*(xj-xi))
    print('PASS projected gaps and inner products on both eigenspaces')


check_perturbation()
check_interpolation()
