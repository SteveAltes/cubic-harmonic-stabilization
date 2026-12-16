"""Reproduce the algebra and exact spot checks for Exact Stabilization Thresholds.
Run with Python 3.10+ and SymPy (tested with 1.14). No network or data files.
These checks accompany, but do not replace, the analytic proof.
"""
from fractions import Fraction as F
from math import factorial
import sympy as sp

q, x = sp.symbols("q x")
Rational = sp.Rational


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def zero(expr, label):
    require(sp.cancel(expr) == 0, label)


def moments(length):
    l2 = length**2
    return ((l2-1)/12, (l2-1)*(3*l2-7)/240,
            (l2-1)*(3*l2**2-18*l2+31)/1344)


def certificates():
    # Derive centered moments independently from the exponential generating function.
    ell = sp.Symbol("ell", positive=True)
    gen = sp.series(sp.sinh(ell*x/2)/(ell*sp.sinh(x/2)), x, 0, 8).removeO()
    for i, moment in zip((2, 4, 6), moments(ell)):
        zero(gen.coeff(x, i)*factorial(i)-moment, "centered moment")
    W = 1536*q**7-1056*q**6-2112*q**5+96*q**4+512*q**3+78*q**2-4*q+1
    zero(2*W.subs(q, (x+3)/2)-sp.Poly.from_list(
        [24,471,3810,16257,38612,48576,25880,1124], x).as_expr(), "W expansion")
    rows = [
        (0, q/15, 0, 1, (7152*q**4-776*q**2-5)/600),
        (0, 0, Rational(1,15), 3, (4*q**2-1)**2*(240*q**3-225*q**2-30*q-1)/150),
        (-2, 11*q/15, 0, 3, (7152*q**4+4016*q**2-95)/600),
        (-2, 0, 1, 3, W/4)]
    for c,b,d,shift,J in rows:
        A = 4*q**3+(3+c)*q+b
        R = 6*q**2+Rational(1+c, 2)
        B = A-3*q-d
        func = 2*R/B-sp.log((A+R)/(A-R))
        zero(-sp.diff(func, q)*B**2*(A**2-R**2)/2-J, "logarithm derivative")
        for expr in (J,A-R,B,R):
            coeff = sp.Poly(expr.subs(q,(x+shift)/2),x).all_coeffs()
            require(min(coeff) >= 0 and coeff[-1] > 0, "strict positivity on ray")
    for c,shift,expected in [
            (0,5,[3150,89640,1079340,6702228,21217262,27934836,3348936]),
            (-2,7,[3150,127440,2156340,19197828,92907950,224712300,199278000])]:
        A = 4*q**3+(3+c)*q+((1-5*c)*q-1)/15
        v,w,z = moments(12*q**2+1+c)
        C = w-v**2
        D = sp.cancel((z-2*v*w+v**3)/C)
        lhs = C+(v-3*q*A)*(A**2-D)
        poly = sp.cancel(16*7875*lhs/(2*q)).subs(q,(x+shift)/2)
        coeff = sp.Poly(poly,x).all_coeffs()
        require(coeff == expected and min(coeff) > 0, "upper-bound certificate")
    print("PASS  centered moments, 4 derivative identities and rays, 2 sextic certificates")


def expansions():
    a,b,c,k,u,r = sp.symbols("a b c k u r", nonzero=True)
    g = lambda y: a*y**3+b*y**2+c*y+k
    t = q-b/(3*a)
    cp = c-b**2/(3*a)
    beta = k+Rational(1,2)-b*c/(3*a)+2*b**3/(27*a**2)
    P = a*q**3+cp*q+beta
    zero(g(t)+Rational(1,2)-P, "depressed polynomial")
    zero((g(t+Rational(1,2))+g(t-Rational(1,2))+1)/2-P-3*a*q/4, "midpoint")
    zero(g(t+Rational(1,2))-g(t-Rational(1,2))-(3*a*q**2+cp+a/4), "length")
    v,w,_ = moments(3*a/x**2+c+a/4)
    for offset,order,target in [
            (u/x,3,(60*u-a+20*c)*x/80),
            (r/x**2,2,3*r/4+((20*c-a)/80-3*r**2/(4*a))*x)]:
        A = a/x**3+(c+3*a/4)/x+offset
        E = 3*a/(4*x)-v/A+(v**2-w)/A**3
        zero(sp.series(E,x,0,order).removeO()-target, "uniform-series coefficients")
    print("PASS  general cubic coordinates and both formal coefficient calculations")


def small_blocks():
    for a,b,offset,p,total in [
            (5,32,F(-7,15),F(203,15),2069676),
            (3,28,F(0),F(11),2427164),
            (30,103,F(0),F(59),1255105)]:
        S = sum(10**6//(j+offset) for j in range(a,b+1))
        require(S==total and S*p>10**6*(b-a+1), "small upper bound")
    S = sum(10**12//j for j in range(1191,2819))
    require(S==861831416660 and (S+1628)*1889<1628*10**12<S*1890,
            "counterexample must have floor 1889")
    print("PASS  3 small blocks and the 44n^3+2 counterexample")


def direct():
    # No moment, differential or logarithmic inequalities here.
    # Lower and upper reciprocal sums use integers only. Larger n are tested separately.
    cases = 0
    for a,c,cut in families():
        for k in range(5):
            N = cut(k)
            for n in range(1,N+6):
                low = a*(n-1)**3+c*(n-1)+k+1
                high = a*n**3+c*n+k
                L = high-low+1
                S = sum(10**22//j for j in range(low,high+1))
                P = a*F(2*n-1,2)**3+c*F(2*n-1,2)+k+F(1,2)
                require(P.denominator==1, "integrality")
                P=int(P)
                target = L*10**22
                if n<N:
                    require(target>P*(S+L), (a,c,k,n,"early"))
                else:
                    require((P-1)*(S+L)<target<P*S, (a,c,k,n,"late"))
                cases += 1
    print("PASS ",cases,"blocks by direct integer reciprocal sums, K=0,...,4")


def families():
    return [(4,0,lambda k:15*k+9), (12,0,lambda k:5*k+4),
            (20,0,lambda k:3*k+3), (60,0,lambda k:k+2),
            (4,-2,lambda k:(15*k+13)//11+1)]


def independent_bounds(a,c,k,n,quadratic=0):
    # Exact enclosure by a different finite geometric-series method.
    # E(X^(2i)) from telescoping (X+1/2)^(2i+1)-(X-1/2)^(2i+1).
    from math import comb
    low = a*(n-1)**3+quadratic*(n-1)**2+c*(n-1)+k+1
    high = a*n**3+quadratic*n**2+c*n+k
    L = high-low+1
    A = F(high+low,2)
    rho2 = F(high-low,high+low)**2
    even = [F(1)]
    s = F(1)
    for i in range(1,9):
        m=2*i+1
        val=F(L**(2*i),2**(2*i))
        val-=sum(F(comb(m,2*j),2**(2*i-2*j))*even[j] for j in range(i))
        even.append(val/m)
        s+=even[-1]/A**(2*i)
    return A/(s+rho2**9/(1-rho2)), A/s


def stress():
    count = 0
    for a,c,cut in families():
        for k in (17,101,10**3,10**6,10**12):
            N = cut(k)
            for n in (N-1,N,N+1,2*N):
                lo,hi = independent_bounds(a,c,k,n)
                P = a*F(2*n-1,2)**3+c*F(2*n-1,2)+k+F(1,2)
                require(lo<=hi and (lo>P if n<N else P-1<lo<=hi<P),
                        (a,c,k,n,"geometric enclosure"))
                count += 1
    print("PASS ",count,"additional rational enclosures through K=10^12")


def local_windows():
    # Local checks, NOT proofs of a permanent cutoff outside the windows.
    for a,b,c in [(1,0,0),(4,0,2),(20,0,1),(4,0,-20),(4,3,1),(6,-2,3)]:
        K = 10**6
        def P(n):
            y = F(2*n-1,2)
            return a*y**3+b*y**2+c*y+K+F(1,2)
        delta = min(1-P(n)%1 for n in range(1,5))
        gap = a-20*(c-F(b*b,3*a))
        beta = K+F(1,2)-F(b*c,3*a)+F(2*b**3,27*a*a)
        linear = gap>0 and any(P(n)%1==0 for n in range(1,5))
        from math import isqrt
        Q = int(60*beta/gap) if linear else isqrt(int(3*beta/(4*delta)))
        bad = []
        for n in range(Q-10,Q+11):
            lo,hi=independent_bounds(a,c,K,n,b)
            require(0<lo<=hi and int(lo)==int(hi), "local floor undecided")
            if int(lo)!=int(P(n))-(linear and P(n)%1==0):
                bad.append(n)
        require(bad and bad[-1]<Q+10, "window did not bracket local transition")
        print("LOCAL  (a,B,C) =", (a,b,c), "K =", K, "floor(Q) =", Q,
              "last mismatch within window =",bad[-1])


if __name__ == "__main__":
    certificates()
    expansions()
    small_blocks()
    direct()
    stress()
    local_windows()
