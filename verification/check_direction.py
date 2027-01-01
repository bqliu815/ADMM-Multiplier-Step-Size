"""Exact finite tests for a fixed improving direction and the endpoint estimates.
Run python3 -I -S -B check_direction.py in verification/. No solver needed.
"""
from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('Do not disable assertions.')
L, U = F("1.88688260529"), F("1.8868826109139751")
mu, kappa = F("2e-7"), F("0.005")
targets = [('F',-2,19), ('F',2,19), ('F',3,3), ('J',1,93), ('J',-2,49)]
# Direction in Lemma 3.10, in units of 1/64. The table of lower
# bounds in targets uses units of 1/200.
f = {-4: 3, -2: 7, 2: 11, 3: 1, 4: 1}
g = {-2: 18, -1: 29, 1: 68}
omega = 22
assert sum(j*x for j,x in f.items()) == sum(j*x for j,x in g.items()) == 3
assert 2*omega + sum(f.values()) + sum(g.values()) == 182 < 4*64
assert sum(m for _,_,m in targets) == 183
assert 2*19+93+49 == 180


def check_support():
    data = json.loads((Path(__file__).resolve().parents[1] / 'certificates' / 'support28.json').read_text())
    n, scale, sets = data["n"], data["scale"], data["tests"]
    assert n == 28 and scale == 10**8 and list(map(len,sets)) == [1,1,2,2,2]
    # Phase averages for the Gram test reduce to sums after scaling by sqrt(N).
    # The graph samples vanish outside 0,...,n. Shifts of distance n+1
    # or more have disjoint supports and can all use the same last bin.
    period = 2*n+2
    for (lbl,lag,mass),rows in zip(targets,sets):
        slacks = []
        for b in (L,F(2)):
            den,num=b.denominator,b.numerator
            corr = {key:[0]*period for key in "FJ"}
            E=0
            for row in rows:
                assert len(row)==2*n and all(type(x) is int for x in row)
                y,w=row[:n]+[0],row[n:]+[0]
                prev = [0]+w[:-1]
                dy=[a-b for a,b in zip(y,[0]+y[:-1])]
                dw=[a-b for a,b in zip(w,prev)]
                E += sum(x*x for x in dy+dw)
                x=[a+b for a,b in zip(y,dw)]
                nj=[den*a+num*b for a,b in zip(dw,prev)]
                nf=[-den*a-b for a,b in zip(dy,nj)]
                for block,normal,u in [('F',nf,x),('J',nj,y)]:
                    for i,v in enumerate(normal):
                        for j,p in enumerate(u):
                            corr[block][(j-i)%period]+=v*p
            if lbl=="J" and lag==1:
                assert E < 132*scale**2
                if b == L:
                    print('Energy of the (J,1) test', F(E,scale**2), '< 132')
            for label,h in corr.items():
                assert h[n+1]==0
                for j in range(1,period):
                    bonus = int(label==lbl and j==lag%period)
                    s = F(h[0]-h[j],den)
                    slacks.append((s-mu*E)/scale**2+bonus-F(mass,200))
        assert len(slacks)==228 and min(slacks)>F('0.00005')
        print("Support",lbl,lag,"rows",len(rows),"min slack",float(min(slacks)))

def symbol(weights, origin=0):
    return {0: origin+sum(weights.values()), **{j: -w for j,w in weights.items()}}


def check_direction():
    """One matrix comparison for all D in [0,4] and 3/2 <= a <= 1.887."""
    ops = run_path(str(Path(__file__).with_name('bernstein.py')))
    add, mul, bar, D = (ops[k] for k in ('add','mul','bar','D'))
    # b >= L > b0, sqrt(b) > 1.37, 1/5 <= R <= 3/5.
    b0 = F('1.886')
    assert F('1.5')**2-F('1.5')-1 < 0 < b0**2-b0-1
    assert F('1.37')**2 < b0 < L < U < F('1.887') < 2
    assert 2/b0 * (1 + (1+15*mu)/F('1.37')) + 20*mu < F(15,8)
    assert (F('.6')+mu)/b0 < F('.32')
    assert (1+F(15,8)*F('.6'))/4 < F('.54')
    assert F('.32')+F('.54') < 1
    # (15/8)R + 8(1-.915)D^2 <= 3/8 + (3/4)D + D^2/2.
    assert F(15,8)*F('0.2') == F(3,8)
    assert F(15,8)*F('.4') == F(3,4)
    assert -F(15,8)*F('.1') + 8*F('.085') <= F(1,2)

    X, Y = symbol(f,omega), symbol(g,omega)
    X0, Y0 = (symbol({j:m for label,j,m in targets if label==b}) for b in 'FJ')
    # X,Y encode 64 theta. X0,Y0 encode 200 times the five lower
    # bounds. The derivative entries carry a factor of 1/2, giving 8/400.
    # D*dot(H)[alpha0] has no denominators in z.
    D2 = mul(D,D)
    q = add((4,{0:1}),(-1,D),(8,mul(D2,D)))
    r = add((F(3,8),{0:1}),(F(3,4),D),(F(1,2),D2))
    diag = add((kappa,q),(1,r))
    psi0_D = ops['twice_real'](mul({0:1,1:-1},X0))
    off0_D = mul({-1:1},bar(add((1,X0),(-1,Y0))))
    for a in (F(3,2),F('1.887')):
        A,B,C = ops['matrix'](X,Y,a)
        scale = F(1,2*64*a.denominator)
        # q (H_a[theta] - .005 I) - r I - 8 D^3 dot(H)[alpha0].
        A = add((scale,mul(q,A)),(-1,diag))
        B = add((scale,mul(q,B)),(-1,diag),(F(8,400),mul(D2,psi0_D)))
        C = add((scale,mul(q,C)),(-F(8,400),mul(D2,off0_D)))
        det = ops['determinant'](A,B,C)
        assert (max(A),max(det)) == (7,13)
        minima = []
        for poly in (A,det):
            row, den = ops['bernstein'](poly,degree=128)
            assert min(row)>0
            minima.append(F(min(row),den))
        assert minima[0] >= F('.105') and minima[1] > F('.0034')
        print('PASS a =', a, 'Bernstein minima at degree 128:', *minima)
    # The slope 1/250 is used only on [L,U].
    assert U-L < F('6e-9') < mu
    assert kappa/(1+4*(U-L)) > F(1,250)
    assert kappa-4*mu > F(1,250)


def check_endpoint():
    """Check the scalar constants and the four rank-one identities in Section 5."""
    # Each identity is Laurent degree <=2 in z, degree <=3 in gamma.
    # Multiplying by z^2 produces a polynomial of degree at most four.
    # Five distinct rational points of the unit circle and four step factors suffice.
    # Write u+iv as (u,v). The formulas below use real scalar products only.
    eps = F("0.007")
    for gamma in range(4):
        a,t=2-gamma,gamma-1
        for k in range(5):
            x,y=F(1-k*k,1+k*k),F(2*k,1+k*k)
            assert x*x+y*y==1
            D=2-2*x
            s=gamma**2-t*D
            delta=(1-x,y)
            sigma=(1+t*x,-t*y)
            cases=[((1,0),(0,0),1,a), ((1,0),delta,1+D,a),
                   ((0,0),sigma,1,s), (delta,sigma,1+D,s)]
            for pos, ((u,v),(w,r),ell,c) in enumerate(cases):
                # b adj(M) b* = a|b1|^2 + |b2|^2 + 2 t Re(conj(z) b1 conj(b2))
                cross=x*(u*w+v*r)+y*(v*w-u*r)
                energy = a*(u*u+v*v)+w*w+r*r+2*t*cross
                assert energy == ell*c
                # The coefficient changes by minus eps times the squared row norm.
                norm_sq = u*u+v*v+w*w+r*r
                assert norm_sq == (ell if pos < 2 else ell-1+s)
                assert s == a*a+t*(4-D)
                if pos < 2:
                    assert energy-eps*norm_sq == ell*(a-eps)
                else:
                    assert energy-eps*norm_sq == (ell-eps)*s-(ell-1)*eps
    assert F('1.886') < L < U < U+F('2e-6') < F('1.887')
    # Lower bounds on the determinant coefficient divided by d.
    amin, tmax = F('.113'), F('.887')
    lower = (1-eps)*amin**2 - F(4,5)*eps
    assert amin-eps > lower > eps
    assert (1-eps)*(amin-eps)-tmax**2 > -F('.7')
    assert 100*eps == F('.7')
    # 0.19*x + 0.015*(x-1)^2 = 0.015 + 0.16*x + 0.015*x^2, x=4-D.
    assert F('.19')-2*F('.015') == F('.16')
    for D in (0,4):
        assert (1+D)*(F('.015')+F('.16')*(4-D)) >= F('.075')
    assert F('.465') >= F('.075')
    # Lower limit from the determinant and upper limit from the retained margin.
    r_min = 100/F('.075')
    r_max = eps/(2*(F('2e-6')+F(1,3000000)))
    assert r_min == F(4000,3) < r_max == 1500
    assert r_max < eps/(2*F('2e-6')) == 1750
    r = 1500
    assert r*F('.075') == F('112.5') > 100
    margin = eps/(2*r)-F('2e-6')
    assert margin == F(1,3000000)
    assert margin/(1+F(4,r)) > F(1,4000000)
    print('PASS: four determinant coefficients and quadratic penalty constants')
    print('Lower bound on the coefficient divided by d', lower, '> 7/1000, penalty times d >= 225/2')


if __name__=='__main__':
    check_support()
    check_direction()
    check_endpoint()
    print('PASS: 1140 comparisons, five support bounds and a common improving direction of order four')
