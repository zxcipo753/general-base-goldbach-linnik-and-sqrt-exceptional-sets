"""Exact rational and integer certificates for main.tex. Python 3.8+, standard library."""
import ast
import math
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path


class Invalid(ValueError):
    pass


def need(test, reason):
    if not test:
        raise Invalid(reason)


def audit():
    tree = ast.parse(Path(__file__).read_text(encoding='utf8'))
    nodes = list(ast.walk(tree))
    forbidden = {'float', 'complex', 'exec', 'eval'}
    counts = (sum(isinstance(x, ast.Assert) for x in nodes),
              sum(isinstance(x, ast.Constant) and
                  type(x.value).__name__ in {'float', 'complex'} for x in nodes),
              sum(isinstance(x, ast.Div) for x in nodes),
              sum(isinstance(x, ast.Call) and
                  (getattr(x.func, 'id', '') in forbidden or
                   getattr(x.func, 'attr', '') in forbidden) for x in nodes))
    need(counts == (0, 0, 0, 0), 'syntax audit')
    print('AST 0/0/0/0')


def up(a, b):
    return -((-a) // b)


def ceiling(x, scale):
    return up(x.numerator * scale, x.denominator)


def lower(x, scale):
    return (x.numerator * scale) // x.denominator


def log_bounds(n):
    # log n from log 2 and log(n / 2^k), each artanh argument <= 1/3.
    def interval(a, b):
        t = F(a - b, a + b)
        c = sum(2 * t ** i * F(1, i) for i in range(1, 41, 2))
        return c, c + 3 * t ** 41
    k = n.bit_length() - 1
    return tuple(k * a + c for a, c in zip(interval(2, 1), interval(n, 1 << k)))


def exp_hi(x):
    need(0 <= x <= 10, 'exponential range')
    return sum(x**k * F(1, math.factorial(k)) for k in range(50)) + 2*x**50*F(1, math.factorial(50))


def analytic_checks(cut=F(4499, 10000), pair=F(1, 1000), slack=F(1, 100000)):
    # Pintz, Theorem 1, with boxes u+v <= 51/100.
    need(0 < slack <= F(1, 10000) and 0 < pair, 'density scales')
    for u in [F(0), F(51, 100)]:
        v = F(51, 100) - u
        for K, target in [(2*u, 117), (2*pair, 79)]:
            rate = F(751, 1000) * ((u + K*F(1, 1-4*slack))*F(1, 1-2*slack)
                                    + 2*v*F(1, 1-4*slack))
            need(rate < F(target, 100), 'log-free rates')
    need(117+79 < 200 and 79 < 100, 'packet summability')
    need(2*F(117, 100)*slack < pair*F(1, 3), 'far pairs')
    need(117 < 200 and F(501, 1000)+F(1, 200) < F(51, 100), 'marked bins')
    need(9*cut > 4 and 40*cut < 18 and 2*cut > F(4, 5), 'factor range')
    need(F(9, 2)*(F(1, 2)-cut) < F(226,1000) < 1-F(129, 167), 'density overlap')
    need(2*F(4, 5)-1 == F(3, 5) and F(5, 2)-2 == F(1, 2), 'Bessel powers')
    need(4*(F(1, 2)+F(5, 8)-1) == F(1, 2), 'mixed threshold')
    # Multi-affine identities on the Boolean cube, hence for all parameters.
    for beta, r, z, w in product([F(0), F(1)], repeat=4):
        d, c = F(1, 2)-beta, beta-r
        k, D, e = (c+z)*F(1, 2), r+(w-z)*F(1, 2), 3*r-z
        a = (e-r)*F(1, 4)
        Y = 1-2*D
        need(2*D-e+r == w and 4*a == 2*D-w, 'deficits')
        need(3-beta-w == F(5, 2)+d-w, 'fourth objective')
        need(Y-2*c == 2*d-w+z and 2*Y-2*k-3*c == 4*d-2*w+z, 'short partitions')
        need(4*(D-a)-2*r == 2*w-z and 5*a-2*D == (2*D-5*w)*F(1, 4), 'five')
        need(5*Y-5*c-10*k == 5*(2*d-w) and 2*(D-2*a) == w, 'six')
        need(3*(6*Y-14*k)+5*(2*Y-7*c) == 28*(2*d-w)+7*z, 'seven triples')
        need(4*(a-3*D*F(1, 7)) == 2*D*F(1, 7)-w, 'bottom triple')
        need(2*r+4*z-8*w == 2*D-9*w+5*z, 'fifth deficit')
        need(6*(Y-3*k)+2*Y-7*c == 16*d-8*w-z, 'seven partition')
        need(4*Y-8*k-4*c == 8*d-4*w and 16*(D-a)-10*r == 9*w-2*D-5*z, 'eight')
        need(2-2*D+4*beta*D == 2-4*d*D, 'Heath-Brown exponent')
    for n, m in [(5, 2), (6, 2), (7, 3), (8, 3), (5, 4)]:
        subsets = list(combinations(range(n), m))
        for i in range(n):
            need(n*sum(i in s for s in subsets) == m*len(subsets), 'incidence')
    for six in combinations(combinations(range(6), 2), 6):
        need(any(set(a).isdisjoint(b) for a, b in combinations(six, 2)), 'matching')
    # Gauss, moment and mixed-term exponents, linear identities.
    for j in range(7):
        u,v,f,V,r,e = [F(int(j == i)) for i in range(6)]
        mass = f-u+2*V+r
        fourth = 2*f+4*V+e-1-v-3*u
        need(fourth == mass-1-u-v+2*V+e-r+f-u, 'Gauss powers')
        need(2*u+F(6, 5)*v == 2*(u+v)-F(4, 5)*v, 'hybrid height')


# The transfer operator. A Gaussian integer is a pair of signed integers.
SCALE = 10**24
ZERO = (0, 0)


def mul(x, y):
    a,b = x
    c,d = y
    return a*c-b*d, a*d+b*c


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def norm1(x):
    return abs(x[0])+abs(x[1])


def fourier(weights, order=52):
    # Taylor coefficients of exp(p). Denominator at step n is n! 2000^n.
    P = {}
    for j, (a, c) in enumerate(weights, 1):
        if a or c:
            P[j], P[-j] = (a,-c), (a,c)
    need(P and sum(map(norm1,P.values())) <= 9000, 'tilt norm')
    D, A = 1, {0:(1,0)}
    # Horner from the inside, 1+p/n * previous.
    for n in range(order, 0, -1):
        D *= 2000*n
        B = {0:(D,0)}
        for j, t in P.items():
            for k, w in A.items():
                B[k+j] = add(B.get(k+j,ZERO),mul(t,w))
        A = B
    err = 2*F(9,2)**(order+1)*F(1,math.factorial(order+1)) + F(2*len(A),SCALE)
    need(order >= 10 and err < F(1,10**18), 'Taylor tail')
    return {j:(a*SCALE//D,c*SCALE//D) for j,(a,c) in A.items()}


def transfer(b, weights):
    A = fourier(weights)
    def step(H):
        U = {}
        for i, z in H.items():
            for j in range(-max(A)+((max(A)-i)%b), max(A)+1, b):
                if j in A:
                    k = (i+j)//b
                    U[k] = add(U.get(k,ZERO),mul(z,A[j]))
        return U
    H = {0:(SCALE,0)}
    for _ in range(88):
        U = step(H)
        c = U[0][0]
        need(c>0, 'transfer iterate')
        H = {0:(SCALE,0)}
        for j in range(1,17):
            a,d = U.get(j,ZERO)
            t = a*SCALE//c, d*SCALE//c
            H[j],H[-j] = t,(t[0],-t[1])
    size = sum(map(norm1,H.values()))
    need(size < 2*SCALE, 'positive Fourier function')
    U = step(H)
    # lambda has denominator SCALE, excess 10^-9. Bound all omitted coefficients too.
    lam = U[0][0]//SCALE + 10**15
    res = {j:add(mul((lam,0),H.get(j,ZERO)),mul((-1,0),U.get(j,ZERO)))
           for j in set(U)|set(H)}
    margin = res[0][0]-abs(res[0][1])-sum(norm1(x) for j,x in res.items() if j)
    need(margin*10**18 > size*SCALE, 'transfer residual')
    return F(lam,SCALE)


def support(b, lam, bound):
    # exp(bound) > sqrt(b) lambda. The inequality is strict.
    need(bound>0 and lam>0, 'support signs')
    s = sum(bound**k*F(1,math.factorial(k)) for k in range(26))
    need(s*s > b*lam*lam, 'support rate')


TILTS = [(1550,0),(1544,135),(1526,269),(1545,414),(1550,564),
         (1586,740),(1645,950),(1679,1176),(1724,1446),(1768,1768),
         (1768,2107),(1692,2416),(1525,2641),(1310,2810),(1077,2960),
         (802,2994),(538,3053),(270,3088),(0,3050)]


def ternary_planes():
    planes = []
    for a,c in TILTS:
        lam = transfer(3,[(a,c)])
        lo,hi = 0,400000
        while hi-lo > 1:
            m = (hi+lo)//2
            try:
                support(3,lam,F(m,100000))
                hi=m
            except Invalid:
                lo=m
        support(3,lam,F(hi,100000))
        planes.append((a,c,F(hi,100)))
    return planes


def polygon(planes, radius=F(26,100)):
    need(len(planes)==19 and planes[0][1]==planes[-1][0]==0, 'support axes')
    P = planes + [(-a,c,h) for a,c,h in planes[-2:0:-1]]
    P += [(-a,-c,h) for a,c,h in P]
    def meet(u,v):
        a,b,c=u
        x,y,z=v
        det=a*y-b*x
        need(det>0, 'polygon orientation')
        return (c*y-b*z)*F(1,det),(a*z-c*x)*F(1,det)
    V=[meet(P[i-1],t) for i,t in enumerate(P)]
    for i,s in enumerate(V):
        for j in range(5):
            w = [s]*j+[V[(i+1)%len(V)]]*(4-j)
            z = (F(1),F(0))
            for v in w:
                z=mul(z,v)
            for v,t in combinations(w,2):
                z=add(z,mul((-F(173,6000),0),mul(v,t)))
            need(sum(x*x for x in z) < (F(827,1000)*radius)**2, 'quartic polygon')


def radial(b, weights, cap, exponents, h):
    lam = transfer(b,[(x,0) for x in weights])
    support(b,lam,F(cap,10**6))
    if b==6:
        # Scale x upwards and use the upper endpoint for y from the left endpoint.
        N=50000
        for i in range(N):
            x=i+1
            y=min(N, max(0, (cap*N-1000*weights[0]*i)//(1000*weights[1])+1))
            need(7*x**4*y+3*x*x*y*y*N < 10*N**5*h, 'mixture bound')
    else:
        n=sum(exponents)
        need(len(weights)==len(exponents) and
             math.prod(F(cap*k,1000*n*a)**k for k,a in zip(exponents,weights)) < h,
             'AM-GM')
    return lam


RADIAL = {4:([2090],1620000,[6],F(217,1000)),
          5:([1695,542],1676250,[4,1],F(2425,10000)),
          6:([1693,808],1883950,[],F(2706,10000)),
          10:([1703,674,780],2385000,[3,1,1],F(257,1000))}

# Divisor and residue calculations. Scale every rounding towards the adverse side.
NORD = 1 << 14
YPR = 1 << 21
PREC = 10**17
BASES = {3:(6,6),4:(6,8),5:(10,8),6:(30,8),10:(30,10)}
CAPS = [115158,114963,114395,117161,119527,125105,133635,141632,152519,
        166218,179548,189506,193401,194623,196232,192055,191397,190992,187802]


def primes(n):
    v=bytearray([1])*(n+1)
    v[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(n)+1):
        if v[p]:
            v[p*p::p]=bytes((n-p*p)//p+1)
    return v


def mobius(n,flags):
    mu=[1]*(n+1)
    for p in range(2,n+1):
        if flags[p]:
            for j in range(p,n+1,p):
                mu[j]=-mu[j]
            for j in range(p*p,n+1,p*p):
                mu[j]=0
    return mu


def constants(b,W):
    factors=[p for p in [2,3,5] if b*(b-1)%p==0]
    need(math.prod(factors)==W and b*(b-1)%W==0, 'fixed primes')
    for n in (b,b-1):
        for p in factors:
            while n%p==0:
                n//=p
        need(n==1, 'incomplete fixed primes')
    return math.prod(p-1 for p in factors)


def romanov_upper(b,W,flags,mu):
    phi=constants(b,W)
    n,y=NORD,YPR
    S=PREC
    # B_m is a product over prime divisors of b^m-1. Mark primes at their first order.
    a,c=[S]*(n+1),[S]*(n+1)
    todo=bytearray(flags)
    for p in range(2,W+1):
        if W%p==0:
            todo[p]=0
    for m in range(2,n+1):
        step=m if m%2==0 else 2*m
        for p in range(step+1,y+1,step):
            if todo[p] and pow(b,m,p)==1:
                todo[p]=0
                for j in range(m,n+1,m):
                    a[j]+=a[j]//(p-2)
                    c[j]+=up(c[j],p-2)
    logb=ceiling(log_bounds(b)[1],S)
    logy=lower(log_bounds(y)[0],S)
    G=0
    for m in range(1,n+1):
        v=logy*(y-1)
        need(v>m*logb, 'large prime estimate')
        c[m]=up(c[m]*v,v-m*logb)
        # Mobius inversion with signs. The term -G(N)/N is kept in partial summation.
        for j in range(1,n//m+1):
            s=mu[j]
            if s:
                G+=up(s*(c[m] if s>0 else a[m])*(n-j*m),j*m*n)
    C=S
    for p in range(3,50001,2):
        if flags[p] and W%p:
            C-=C//((p-1)*(p-1))
    tail=9*(1+log_bounds(n)[1])*F(phi,W*n)
    return F(G*C,S*S)+tail


def factors(q):
    v=[]
    for i in range(2,math.isqrt(q)+1):
        if q%i==0:
            q//=i
            need(q%i!=0,'square factor')
            v.append(i)
    if q>1:
        v.append(q)
    return v


def residue(b,q,terms):
    need(q>=1 and math.gcd(b*(b-1),q)==1,'moving modulus')
    ps=factors(q)
    phi=math.prod(p-1 for p in ps)
    orbit=[1%q]
    while orbit[-1]*b%q!=orbit[0]:
        orbit.append(orbit[-1]*b%q)
        need(len(orbit)<=phi,'orbit length')
    m=len(orbit)
    # Multiplication of polynomials by integer packing. A slot holds all m^K tuples.
    K=BASES[b][1]
    bits=(m**K).bit_length()+2
    base=1<<bits
    mask=base-1
    mod=(1<<(bits*q))-1
    def poly(j):
        return sum(1<<(bits*((j*t)%q)) for t in orbit)
    def trace(a):
        return [((a>>(bits*j))&mask) for j in range(q)]
    def ram(v):
        for p in ps:
            block=q//p
            sums=[sum(v[j::block]) for j in range(block)]
            v=[p*x-sums[j%block] for j,x in enumerate(v)]
        return v
    u=poly(1)
    diff=trace(u*poly(-1)%mod)
    need(sum(diff)==m*m and diff[0]==m,'difference digits')
    T=F(ram(diff)[0],m*m*phi*phi)
    den=sum(c for c,_ in terms)
    need(den>0, 'weight sign')
    vals=[0]*q
    for c,d in terms:
        need(sum((i+1)*a for i,a in enumerate(d)) == K-(2 if c<0 else 0), 'power cost')
        code=1
        for j,v in enumerate(d,1):
            if v:
                code=code*pow(poly(j),v,mod)%mod
        counts=trace(code)
        need(sum(counts)==m**sum(d),'tuple count')
        weight=c*m**(K-sum(d))
        vals=[x+weight*y for x,y in zip(vals,counts)]
    vals=ram(vals)
    need(sum(vals)==(den if q==1 else 0),'Ramanujan mean')
    return T,vals,den*m**K*phi**2


TERMS={3:((1000,(6,)),(-173,(4,))),4:((1,(8,)),),5:((1,(6,1)),),
       6:((7,(6,1)),(3,(4,2))),10:((1,(5,1,1)),)}


def ledger(b,W,mu,limit=480):
    A=T=0
    for q in range(1,limit+1):
        if mu[q] and math.gcd(q,W)==1:
            trace,vals,den=residue(b,q,TERMS[b])
            A+=min(vals)*PREC//den
            T+=lower(trace,PREC)
    return F(A,PREC),F(T,PREC)


def budget(b,W,B,A,T,H,projection=F(1,2)):
    phi=constants(b,W)
    need(0<=projection<=F(1,2),'diagonal range')
    need(1<=T<=B and A<=1 and H>0, 'trace range')
    tail=(B-T)*(F(1173,827) if b==3 else 1)
    cost=H*(3*B+(1-projection)*F(phi,W)*log_bounds(b)[1])
    gap=A-tail-cost
    need(gap>F(1,10000),'positive margin')
    return tail,cost,gap


def general_checks(t=F(13,20)):
    log2,log2u=log_bounds(2)
    need(F(69,100)<log2<log2u<F(7,10), 'log two')
    # Mertens bound from zeta by an Euler product comparison.
    L=28*log2
    need((1+F(1,L))*exp_hi(1+F(5,L)) < 4, 'harmonic product')
    need(4*log2u + 2*(log2u*F(1,4)+(1+log2u)*F(1,2)) < 5,'prime log moment')
    need(exp_hi(F(1,2)*F(NORD*(NORD+1),NORD**2-2)*log_bounds(10)[1]*F(1,L)) < F(9,8),
         'unseen primes in order tail')
    need(exp_hi(F(1))<3 and exp_hi(F(4,1<<28))<2, 'Rankin product')
    need(1-F(1,4)-F(1,9)-F(1,16)-F(1,4)>F(1,4), 'Euler lower')
    # For b >= 16, sqrt(pi/8) < sqrt(4/8). Use pi < 22/7 via the positive
    # integral x^4 (1-x)^4 / (1+x^2) on [0,1].
    coeff=[0]*4+[1,-4,6,-4,1]
    Q=[0]*7
    for i in range(8,1,-1):
        Q[i-2]=coeff[i]
        coeff[i-2]-=coeff[i]
    need(coeff[:2]==[-4,0] and sum(F(a,i+1) for i,a in enumerate(Q))==F(22,7),'pi bound')
    need(F(22,56)<F(63,100)**2 and exp_hi(F(1,10))*F(88,100)<1, 'large base tilt')
    for b in range(2,16):
        V=1+2*sum(F(2*b,2*b+j*j)**16 for j in range(1,1+b//2))
        need((V*exp_hi(F(1,10)))**2 < b, 'small scalar tilt')
    need(sum(F(121,100)**i*F(1,math.factorial(i)) for i in range(8))>F(10,3),
         'log cutoff')
    den=sum((2*t)**i*F(1,math.factorial(i)) for i in range(1,10))
    need(t>0 and exp_hi(t*F(121,100)+F(1,den)+4*t*F(16,256))<4, 'binary transfer')
    for m in range(1,30):
        need(sum((m-i)*(1<<i) for i in range(m))==2**(m+1)-m-2,'binary cost')
    need(3*F(3,10)<1,'asymptotic count')


def independent_samples():
    # Directly evaluate non-symmetric target phases and check all residues.
    for b,q in [(3,13),(4,7),(5,3),(6,7),(10,11)]:
        _,row,den=residue(b,q,TERMS[b])
        orbit=[1]
        while b*orbit[-1]%q!=1:
            orbit.append(b*orbit[-1]%q)
        m=len(orbit)
        vals=[F(0)]*q
        for c,d in TERMS[b]:
            coeff=[j for j,v in enumerate(d,1) for _ in range(v)]
            pops=[0]*q
            for digits in product(orbit,repeat=len(coeff)):
                pops[sum(x*y for x,y in zip(digits,coeff))%q]+=1
            n=m**len(coeff)
            for i in range(q):
                vals[i]+=F(c*(q*pops[i]-n),n*(q-1)**2)
        scale=sum(c for c,_ in TERMS[b])
        need(all(F(x*scale,den)==y for x,y in zip(row,vals)),'direct residue sums')
        if b==3:
            need(row!=[row[-i] for i in range(q)], 'asymmetric phase')
    # One elementary covering for one prime and a power. Congruence hits
    # force the candidate prime to equal a covering prime.
    classes=((2,0,3),(4,1,5),(8,3,17),(16,7,257),(32,15,65537),
             (64,31,641),(64,63,6700417))
    check_cover(classes)
    return classes


def check_cover(classes):
    for m,r,p in classes:
        need(p>2 and all(p%j for j in range(2,math.isqrt(p)+1)) and pow(2,m,p)==1,
             'cover modulus')
    need(len(set(p for _,_,p in classes))==len(classes),'cover CRT')
    need(all(any(64%m==0 and k%m==r for m,r,p in classes) for k in range(64)),
         'missing exponent class')
    need(math.prod(p for m,r,p in classes)==(1<<64)-1,'complete period factors')
    need(all(pow(2,m//2,p)!=1 for m,r,p in classes),'exact binary orders')
    need(sum(F(1,m) for m,r,p in classes)==1,'diagonal saturation')
    need(all(any(all((pow(2,a,5)+pow(2,b,5))%5!=c for b in (2,4))
                 for a in (1,3)) for c in range(1,5)), 'odd row')
    need(sum(64//m for m,r,p in classes if p>5)==16,'even choices')


def two_power_test(prune=(2,2,5,7,11,13,5,17,23,29,37,41,53)):
    # For any assignment of one residue to each odd prime <= 149,
    # a pair of exponent classes avoids all the assigned residues.
    orders={}
    for p,isprime in enumerate(primes(149)):
        if p>2 and isprime:
            orders[p]=next(m for m in range(1,p) if pow(2,m,p)==1)
    for d in prune:
        M=1
        for m in orders.values():
            M=M*m//math.gcd(M,m)
        need(M%d==0,'period reduction')
        remove=[p for p,m in orders.items() if (M//d)%m]
        need(remove and sum(F(math.gcd(M//d,orders[p]),orders[p]) for p in remove)<1,
             'row extension')
        for p in remove:
            del orders[p]
    need(list(orders.items())==[(3,2),(5,4),(7,3),(13,12),(19,18),(37,36),(73,9),(109,36)],
         'remaining orders')
    masks=[]
    for p in orders:
        hits=[0]*p
        for a,b in product(range(1,37),repeat=2):
            hits[(pow(2,a,p)+pow(2,b,p))%p]|=1<<(36*(a-1)+b-1)
        masks.append(hits)
    cap=[0]*(len(masks)+1)
    for i in reversed(range(len(masks))):
        cap[i]=cap[i+1]+max(bin(h).count('1') for h in masks[i])
    def possible(i,remaining):
        if not remaining:
            return True
        if bin(remaining).count('1')>cap[i]:
            return False
        return any(possible(i+1,remaining & ~h) for h in masks[i])
    need(not possible(0,(1<<1296)-1),'two-power cover')


def reject(fn, reason):
    try:
        fn()
    except Invalid as exc:
        need(str(exc)==reason,'unexpected negative control')
        return 1
    raise Invalid('accepted '+reason)


def main():
    audit()
    analytic_checks()
    general_checks()
    print('Density, fourth moment, mixed term and general-base estimates OK')
    P=ternary_planes()
    need([h*100 for a,c,h in P]==CAPS, 'support table')
    polygon(P)
    lambdas={b:radial(b,*row) for b,row in RADIAL.items()}
    print('19 ternary supports, signed quartic and 4 radial estimates OK')
    classes=independent_samples()
    two_power_test()
    print('One-prime covers checked for one power and two powers (period 64 or primes <= 149)')
    flags=primes(YPR)
    mu=mobius(NORD,flags)
    need(sum(flags)==155611,'prime sieve size')
    print('b K B_up A_low T_low tail_up cost_up gap_low (scaled by 1000000)')
    table={3:(6,1086433,996574,1078777,10859,895025,90691),
           4:(8,1228306,979632,1215851,12455,849765,117413),
           5:(8,1229653,994364,1218713,10939,972630,10795),
           6:(8,1117422,983059,1110112,7310,971770,3980),
           10:(10,1100901,990372,1093136,7765,927697,54912)}
    data={}
    for b,(W,K) in BASES.items():
        need(K%2==0 and all(d[0]>2 and (K-sum((i+1)*k for i,k in enumerate(d)))*b%W==0
                            for c,d in TERMS[b]), 'cost congruence')
        if b in (4,5,10):
            n,*rest=RADIAL[b][2]
            need(TERMS[b]==((1,(n+2,*rest)),), 'polynomial match')
        elif b==3:
            need(TERMS[b]==((1000,(6,)),(-173,(4,))) and 2*b%W==0,'signed match')
        else:
            need(b==6 and TERMS[b]==((7,(6,1)),(3,(4,2))), 'mixture match')
        B=romanov_upper(b,W,flags,mu)
        A,T=ledger(b,W,mu)
        H=F(26,100) if b==3 else RADIAL[b][-1]
        data[b]=(b,W,B,A,T,H)
        tail,cost,gap=budget(*data[b])
        row=(K,ceiling(B,10**6),lower(A,10**6),lower(T,10**6),
             ceiling(tail,10**6),ceiling(cost,10**6),lower(gap,10**6))
        need(row==table[b], 'rounded table')
        print(b,*row)
    b,W,B,A,T,H=data[6]
    bad=[(lambda:analytic_checks(F(9,20)), 'factor range'),
         (lambda:analytic_checks(F(447,1000)), 'density overlap'),
         (lambda:analytic_checks(pair=F(1,10**6)), 'far pairs'),
         (lambda:analytic_checks(pair=F(1,5)), 'log-free rates'),
         (lambda:general_checks(F(2)), 'binary transfer'),
         (lambda:fourier([(1700,0)],12), 'Taylor tail'),
         (lambda:support(5,lambdas[5],F(16,10)), 'support rate'),
         (lambda:polygon(P,F(24,100)), 'quartic polygon'),
         (lambda:polygon(P[::-1]), 'support axes'),
         (lambda:constants(6,6), 'fixed primes'),
         (lambda:residue(5,9,TERMS[5]), 'square factor'),
         (lambda:residue(6,5,TERMS[6]), 'moving modulus'),
         (lambda:residue(6,7,((1,(4,1)),)), 'power cost'),
         (lambda:budget(*data[6],projection=0), 'positive margin'),
         (lambda:budget(b,W,B,A,T,H,F(51,100)), 'diagonal range'),
         (lambda:budget(b,W,B,A-F(1,50),T,H), 'positive margin'),
         (lambda:budget(b,W,B,A,B+1,H), 'trace range'),
         (lambda:check_cover(classes[:-1]), 'missing exponent class'),
         (lambda:two_power_test((3,)), 'row extension'),
         (lambda:two_power_test((2,)), 'remaining orders')]
    count=sum(reject(fn,why) for fn,why in bad)
    need(count==len(bad)>=10,'control count')
    print(count,'semantic negative controls rejected')
    print('PASS')


if __name__=='__main__':
    main()
