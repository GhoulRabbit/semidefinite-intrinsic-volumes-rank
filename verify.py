"""Deterministic checks for the semidefinite-cone preprint, Python 3.11+.

The finite integrals are evaluated in two ways. We expand the whole
Vandermonde against the two-piece Gaussian, and separately compute every
rank contribution with Amelunxen--Buergisser's mixed products. Signed
pair integrals for beta=1 use the exact trigonometric moments of an arc.
Only the standard library is required. No random samples are used.
"""
from decimal import Decimal as D, getcontext
from functools import lru_cache
from itertools import combinations
from math import comb, cos, sin, pi, log, sqrt, exp, fsum, prod

getcontext().prec = 75
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
SQRT2 = D(2).sqrt()


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def close(a, b, name, tol=1e-10):
    require(abs(a-b) <= tol * max(1, abs(a), abs(b)), name)


def dclose(a, b, name):
    close(a, b, name, D("1e-44"))


@lru_cache(None)
def half(k):
    """Integral of x^k exp(-x^2 / 2) over x >= 0."""
    if k == 0:
        return (PI/2).sqrt()
    if k == 1:
        return D(1)
    return (k-1) * half(k-2)


def gamma_half(k):
    """Gamma(k/2) for k a positive integer."""
    return half(k-1) / (SQRT2 ** (k-2))


@lru_cache(None)
def arc(a, b):
    """Integral cos(theta)^a sin(theta)^b, 0 <= theta <= pi/4."""
    z = 1 / SQRT2
    if b >= 2:
        return ((b-1) * arc(a, b-2) - z**(a+b)) / (a+b)
    if b == 1:
        return (1 - z**(a+1))/(a+1)
    if a == 0:
        return PI/4
    if a == 1:
        return z
    return (z**a + (a-1) * arc(a-2, 0)) / a


def pair(a, b):
    """Integral with factor sgn(y-x), x,y positive."""
    return half(a+b+1) * (arc(b, a) - arc(a, b))


def single(a, tilt=None):
    if tilt is None:
        return half(a)
    return half(a) * ((-1)**a + tilt**(a+1))


def signed(a, b, t):
    if t is None:
        return pair(a, b)
    return (pair(a, b) * (t**(a+b+2) - (-1)**(a+b))
            + half(a)*half(b)*(((-1)**a)*t**(b+1) - ((-1)**b)*t**(a+1)))


@lru_cache(None)
def moment(powers, beta, tilt=None):
    """Integral on full line with tilt, or positive side if tilt=None.

    For odd beta the polynomial expansion has one remaining factor
    sgn(Delta), evaluated by Pfaffian expansion from its first row.
    """
    n = len(powers)
    if not n or beta % 2 == 0:
        return prod((single(k, tilt) for k in powers), start=D(1))
    a, others = powers[0], powers[1:]
    total = D(0)
    for i, b in enumerate(others):
        total += ((-1)**i * signed(a, b, tilt)
                  * moment(others[:i]+others[i+1:], beta, tilt))
    if n % 2:
        total += single(a, tilt)*moment(others, beta, tilt)
    return total


def expansion(n, beta, split=None):
    """Integer coefficients of products of pair differences or mixed sums."""
    terms = {((0,)*n, 0): 1}
    for i, j in combinations(range(n), 2):
        mixed = split is not None and i < split <= j
        updated = {}
        for (powers, k), coeff in terms.items():
            for z in range(beta+1):
                q = list(powers)
                q[i] += z
                q[j] += beta-z
                key = tuple(q), k + (z if mixed else 0)
                value = coeff * comb(beta,z) * (1 if mixed else (-1)**z)
                updated[key] = updated.get(key,0) + value
        terms = {key: val for key, val in updated.items() if val}
    return terms


def finite(n, beta):
    dim = lambda m: m + beta*m*(m-1)//2
    d = dim(n)
    mehta = (2*PI).sqrt()**n
    for j in range(1,n+1):
        mehta *= gamma_half(2+j*beta)/gamma_half(2+beta)
    phi = [[D(0)]*(d+1) for _ in range(n+1)]
    for r in range(n+1):
        for (powers,k), val in expansion(n,beta,r).items():
            piece = moment(powers[:r],beta)*moment(powers[r:],beta)
            phi[r][dim(r)+k] += val * piece * comb(n,r) / mehta
    for r,row in enumerate(phi):
        for j,v in enumerate(row):
            dclose(v,phi[n-r][d-j],"rank reflection")
            require((v > 0) == (dim(r)<=j<=d-dim(n-r)), "Pataki support")
    v = list(map(sum,zip(*phi)))
    dclose(sum(v),D(1),"Mehta normalization")
    dclose(sum(v[::2]),D("0.5"),"conic Gauss--Bonnet")
    dclose(sum(j*x for j,x in enumerate(v)),D(d)/2,"statistical dimension")
    terms=expansion(n,beta)
    for t in map(D,("0.27","0.7","1","1.63")):
        by_rank = sum(x*t**j for j,x in enumerate(v))
        full = sum(val*moment(p,beta,t) for (p,_),val in terms.items())/mehta
        dclose(by_rank,full,"partition identity")
        dclose(by_rank,sum(x*t**(d-j) for j,x in enumerate(v)),"reciprocity")
    if n == 2 and beta == 1:
        dclose(v[0],(1-1/SQRT2)/2,"three-dimensional Lorentz cone")
    print(f"beta={beta} n={n} d={d}: support, parity, rank reflection, Mehta and partition identities PASS")


def limiting(theta):
    t,u = cos(theta),sin(theta)
    A=u-t*theta
    B=A+pi*t
    s=log(A/B)/2
    F=log(A/u**3)/2
    p=B*((1+2*t*t)*theta-3*t*u)/(pi*u**3)
    return s,F,p


def analytic():
    h=0.00005
    for theta in (0.28,0.51,0.91,1.24,pi/2,1.89,2.5,2.83):
        s,F,p=limiting(theta)
        a,b,c=limiting(pi-theta)
        close(a,-s,"tilt")
        close(b,F-s,"reflection")
        close(c,1-p,"dual proportion")
        def derivative(k):
            return fsum(w*limiting(theta+h*z)[k]
                        for w,z in [(1,-2),(-8,-1),(8,1),(-1,2)])/(12*h)
        close(derivative(1)/derivative(0),p,"first derivative",2e-8)
        variance=derivative(2)/derivative(0)
        require(variance>0,"tilted variance")
        r=theta/pi
        require(r*r<p<2*r-r*r,"rank fraction")
        if theta == pi/2:
            close(variance,8/pi**2-0.5,"variance at zero",1e-8)
        else:
            require(exp(F)>(1+exp(s))/2,"strict orthant comparison")
    print("Angle parametrization, derivatives, duality and rank curve at eight angles PASS")
    print("Unrestricted central variance per dimension = %.10f"%(8/pi**2-0.5))
    print("Small-rank variance divided by twice the rank fraction = %.10f"%(8/(3*sqrt(3))-4/3))
    # At the vanishing positive interval, x=2m*sinh(z)^2.
    # The antiderivative at the upper end reduces to 3m^2 asinh(1/sqrt(2)).
    import math
    close(4*math.asinh(1/sqrt(2)),2*log(2+sqrt(3)),"Euler gap")
    print("Euler gap at the end of the rank curve PASS")


if __name__ == "__main__":
    for beta,n in ((1,2),(1,3),(1,5),(2,4),(4,3),(4,4)):
        finite(n,beta)
    analytic()
    print("First group of checks passed.")


"""Reproducibility checks for Sections 10--12, using only the standard library."""
import math
from functools import lru_cache
from fractions import Fraction


def legendre_nodes(n):
    """Gauss--Legendre rule on [0,1]."""
    for k in range(n):
        z = math.cos(math.pi*(k+0.75)/(n+0.5))
        for _ in range(25):
            a, b = 1.0, z
            for i in range(2,n+1):
                a,b = b,((2*i-1)*z*b-(i-1)*a)/i
            dp = n*(z*b-a)/(z*z-1)
            correction=b/dp
            z-=correction
            if abs(correction)<5e-16: break
        yield (1+z)/2, 1/((1-z*z)*dp*dp)


def coeff(t,eta,gamma):
    """Evaluate the scalar quantities by midpoint integration in the angle."""
    q=1-eta
    u=1-t
    delta=1/gamma-1
    lo,hi=0.0,4.0
    for _ in range(60):
        c=(lo+hi)/2
        A=u+t*c
        w2=c*c-(q/A)**2
        if A*c+t*w2/2>1+eta: hi=c
        else: lo=c
    w2=4*eta/(t+2*A/(c+q/A))
    w=math.sqrt(w2)
    y=t/A
    m=(A+t*c)*w2/(4*eta)
    H=96
    sh,shp,shpp,sr4=[],[],[],[]
    for k in range(H):
        a=(k+0.5)*math.pi/H
        x=c+w*math.cos(a)
        p=w2*math.sin(a)**2*(t*x+A)/(2*eta*H)
        r=1/(1+x*y)
        sh.append(-p*y*(2+x*y)*r**2)
        shp.append(-2*p*r**3)
        shpp.append(6*p*x*r**4)
        sr4.append(p*r**4)
    h=1+math.fsum(sh)
    hp=math.fsum(shp)
    hpp=math.fsum(shpp)
    xr4=math.fsum(sr4)
    kp=2*eta*h+q+t/y**2
    kpp=2*eta*hp-2*t/y**3
    # Independent algebraic form from the Cauchy transform.
    R=math.sqrt((1+c*y)**2-(w*y)**2)
    close(kp,(t/y**2)*R,"Cauchy-transform derivative",1e-10)
    close(xr4,-hp/2-y*hpp/6,"fourth denominator moment",1e-10)
    D0=-eta*delta*(h+y*hp)/kp
    D1=-(eta*delta*(2*hp+y*hpp)+kpp*D0)/(2*kp)
    V0=eta*y*xr4/(gamma*kp)
    B0=(1+u/(2*t))*m-1/(2*t)
    B1=delta*((1+u/(2*t))*h/A-1/(2*t))
    B2=(1+u/(2*t))/A*(D0*D0+V0+delta*(D0+y*D1))
    return B0,B1,B2


def log_wall(n,b,beta,count):
    gamma=beta/2
    L=n+b/gamma
    scale=(n+b*n+gamma*n*(n-1))
    val=-scale*math.log(gamma*L)/2
    val+=math.fsum(math.lgamma(1+(i+1)*gamma)+math.lgamma(1+b+i*gamma)
                   - math.lgamma(1+gamma) for i in range(n))
    terms=[]
    for t,w in legendre_nodes(count):
        B0,B1,B2=coeff(t,n/L,gamma)
        terms.append(w*(n*L*B0+n*B1+B2))
    return val+gamma*math.fsum(terms)


@lru_cache(None)
def finite_wall(n,b,beta):
    terms=expansion(n,beta)
    return sum(z*moment(tuple(x+b for x in powers),beta)
               for (powers,_),z in terms.items())


def direct_shift(n,b,beta,shift):
    """Unnormalized positive integral with one coordinate exponent shifted."""
    total=D(0)
    for (powers,_),z in expansion(n,beta).items():
        p=tuple(x+b for x in powers)
        total+=z*moment((p[0]+shift,)+p[1:],beta)
    return total*n


def direct_pair(n,b,beta,a,c):
    total=D(0)
    for (powers,_),z in expansion(n,beta).items():
        p=tuple(x+b for x in powers)
        total+=z*moment((p[0]-a,p[1]-c)+p[2:],beta)
    return total*n*(n-1)


def flux(n,b,beta):
    left=n*finite_wall(n-1,b+beta,beta)
    right=direct_shift(n,b,beta,1-b)
    for p in range(1,b+1):
        right+=D(beta)/2*direct_pair(n,b,beta,p,b+1-p)
    close(left,right,"boundary flux",D("1e-43"))


def triangular_constants(b,beta):
    """Constants divided by sigma to the total degree."""
    gamma=Fraction(beta,2)
    @lru_cache(None)
    def rec(parts):
        if not parts: return Fraction(1)
        a,*tail=parts
        z=rec(tuple(tail)) if a==1 else Fraction()
        for i,u in enumerate(tail+[0]):
            for j in range(u+1,a):
                nxt=tail[:i]+tail[i+1:]+[j,a+u-j]
                z+=gamma*rec(tuple(sorted(nxt,reverse=True)))
        return z/(b-a+1+gamma*tail.count(a))
    return rec


if __name__=='__main__':
    for beta in (1,2,4):
        for b in (0,beta,2*beta):
            flux(3,b,beta)
        C=triangular_constants(2*beta,beta)
        require(C((1,))==Fraction(1,2*beta),'single inverse moment')
        require(C((1,1))==Fraction(1,2*beta)/(2*beta+Fraction(beta,2)),'two inverse moments')
        require(C((2,))==Fraction(beta,2)*C((1,1))/(2*beta-1),'split recurrence')
        print(f"beta={beta}: three exact flux identities and inverse moment checks PASS")
        for N,b in [(3,0),(3,4),(2,32),(1,120)]:
            true=float(finite_wall(N,b,beta).ln())
            value=log_wall(N,b,beta,40)
            close(value,log_wall(N,b,beta,64),"quadrature consistency",1e-9)
            print(f"beta={beta} N={N} b={b}: log expansion minus finite log integral {value-true:+.6e}")
    print("Flux, inverse moments, transform and quadrature checks passed.")

