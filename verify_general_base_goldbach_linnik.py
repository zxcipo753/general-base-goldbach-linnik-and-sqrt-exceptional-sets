"""Exact finite checks for main.tex (Python 3.8+, standard library).
The density, moment, Fourier residual, logarithm and order-sum routines
adapt Wu and Peng's verifier, DOI 10.5281/zenodo.25116861 (MIT).
See the license notice below."""
import ast
import math
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from functools import lru_cache


# MIT License
#
# Copyright (c) 2026 Peiwei Wu and Qian Peng
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.


class Invalid(ValueError):
    pass


def need(test, reason):
    if not test:
        raise Invalid(reason)


def audit():
    tree = ast.parse(Path(__file__).read_text(encoding='utf8'))
    nodes = list(ast.walk(tree))
    forbidden = {'float', 'complex', 'exec', 'eval', 'compile', '__import__'}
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


@lru_cache(None)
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
    # The accumulated denominator is multiplied by 2000*n at each step.
    P = {}
    for j, (a, c) in enumerate(weights, 1):
        if a or c:
            P[j], P[-j] = (a,-c), (a,c)
    need(P and sum(map(norm1,P.values())) <= 12000, 'tilt norm')
    D, A = 1, {0:(1,0)}
    # Horner from the inside, 1+p/n * previous.
    for n in range(order, 0, -1):
        D *= 2000*n
        B = {0:(D,0)}
        for j, t in P.items():
            for k, w in A.items():
                B[k+j] = add(B.get(k+j,ZERO),mul(t,w))
        A = B
    err = 2*F(6)**(order+1)*F(1,math.factorial(order+1)) + F(2*len(A),SCALE)
    need(order >= 10 and err < F(1,10**18), 'Taylor tail')
    return {j:(a*SCALE//D,c*SCALE//D) for j,(a,c) in A.items()}


@lru_cache(None)
def transfer(b, weights):
    A = fourier(weights)
    def step(H,short=False):
        U = {}
        for i, z in H.items():
            start,end=(-12*b-i,12*b-i) if short else (-max(A)+((max(A)-i)%b),max(A))
            for j in range(start,end+1,b):
                if j in A:
                    k = (i+j)//b
                    U[k] = add(U.get(k,ZERO),mul(z,A[j]))
        return U
    H = {0:(SCALE,0)}
    for _ in range(24):
        U = step(H,True)
        c = U[0][0]
        need(c>0, 'transfer iterate')
        H = {0:(SCALE,0)}
        for j in range(1,13):
            a,d = U.get(j,ZERO)
            t = a*SCALE//c, d*SCALE//c
            H[j],H[-j] = t,(t[0],-t[1])
    size = sum(map(norm1,H.values()))
    need(size < 2*SCALE, 'positive Fourier function')
    U = step(H)
    # lambda has denominator SCALE, excess 10^-7. Bound all omitted coefficients too.
    lam = U[0][0]//SCALE + 10**17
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


NORD = 1 << 13
YPR = 1 << 17
PREC = 10**17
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
    factors=[p for p in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47] if b*(b-1)%p==0]
    need(math.prod(factors)==W and b*(b-1)%W==0, 'fixed primes')
    for n in (b,b-1):
        for p in factors:
            while n%p==0:
                n//=p
        need(n==1, 'incomplete fixed primes')
    return math.prod(p-1 for p in factors)


def romanov_upper(b,W,flags,mu):
    phi=constants(b,W)
    n,y=NORD,(1<<19 if b in (5,6,8,9) else YPR)
    S=PREC
    # B_m is a product over prime divisors of b^m-1. Mark primes at their first order.
    a,c=[S]*(n+1),[S]*(n+1)
    need(len(flags)>y and W<4*n*n,"sieve bounds")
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


def general_checks():
    log2,log2u=log_bounds(2)
    need(F(69,100)<log2<log2u<F(7,10), 'log two')
    # Mertens bound from zeta by an Euler product comparison.
    L=28*log2
    need((1+F(1,L))*exp_hi(1+F(5,L)) < 4, 'harmonic product')
    need(4*log2u + 2*(log2u*F(1,4)+(1+log2u)*F(1,2)) < 5,'prime log moment')
    need(exp_hi(F(1,2)*F(NORD*(NORD+1),4*NORD**2-2)*log_bounds(23)[1]*F(1,L)) < F(26,25),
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


def reject(fn, reason):
    try:
        fn()
    except Invalid as exc:
        need(str(exc)==reason,'unexpected negative control')
        return 1
    raise Invalid('accepted '+reason)



# Non-uniform frequencies for large b. The average is the constant
# Laurent coefficient. The integral of the omitted terms is at most
# the tail of the exponential of the sum of the amplitudes.
TOP=(179,100,56,32,20,14,8,5,3,3,1,1,1,1)
RATIOS=(1514,1255,1155,1099,1063,1050,1033,1022,1013,1013,1004,1004,1004,1004)
WEIGHT_SCALE=1000
H_BIG=F(3333,10000)
T_BIG=F(843,1000)
COST=sum(TOP)+5


def taylor(x,n=60):
    need(x>=0,'Taylor sign')
    p=F(1)
    for k in range(n,0,-1):
        p=1+x*p*F(1,k)
    return p


def big_integral():
    # At each of the two frequencies the coefficient is t*w_i/2.
    need(T_BIG>0 and len(TOP)==len(RATIOS) and
         all(r>=WEIGHT_SCALE for r in RATIOS),'top ratios')
    d=2*T_BIG.denominator*WEIGHT_SCALE
    steps={}
    for j,r in zip(TOP,RATIOS):
        steps[j]=steps.get(j,0)+T_BIG.numerator*r
    a=[1]
    scale=1
    total=F(1)
    n=62
    for k in range(1,n+1):
        v=[0]*(len(a)+max(TOP))
        for j,c in steps.items():
            for i,z in enumerate(a):
                v[i+j]+=z*c
                if i>=j:
                    v[i-j]+=z*c
                if 0<i<=j:
                    v[j-i]+=z*c
        scale*=d*k
        total+=F(v[0],scale)
        a=v
    size=F(2*sum(steps.values()),d)
    need(2*size<n,'top series ratio')
    return total+2*size**(n+1)*F(1,math.factorial(n+1))


def large_base(integral,goal=2444):
    t=T_BIG
    need(0<3*H_BIG<1 and goal<2450,'asymptotic slack')
    L=sum(log_bounds(r)[0]-log_bounds(WEIGHT_SCALE)[1] for r in RATIOS)
    log_inv=log_bounds(H_BIG.denominator)[1]-log_bounds(H_BIG.numerator)[0]
    e=taylor(2*t)
    tails=F(1,e**3*(e-1))
    # The denominator uses a lower bound on its positive exponent.
    D=lower(t*(len(TOP)+L-log_inv)-tails,10**12)
    lhs=COST*integral*F(1,taylor(F(D,10**12)))
    need(lhs<F(goal,1000)<=F(2444,1000),'multiscale integral')
    need(lhs<=F(2443051,1000000),'sharp multiscale ceiling')
    for m in range(1,32):
        need(sum(F(i+3,1<<i) for i in range(1,m+1))==5-F(m+5,1<<m),
             'dyadic tail cost')
    return ceiling(lhs,10**6)


def trig_grid(n):
    # Machin's identity pi/4=4 atan(1/5)-atan(1/239).
    def atan(q):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(15))
    p=16*atan(5)-4*atan(239)
    pi=F(lower(p,10**15),10**15)
    need(F(20,31*5**31)+F(1,10**15)<F(2,10**15),'pi interval')
    grid=[]
    for k in range(n):
        x=2*pi*F(k if 2*k<=n else k-n,n)
        z=(sum((-1)**j*x**(2*j)*F(1,math.factorial(2*j)) for j in range(17)),
           sum((-1)**j*x**(2*j+1)*F(1,math.factorial(2*j+1)) for j in range(17)))
        need(abs(x)<F(22,7) and F(22,7)**34*F(1,math.factorial(34))<F(1,10**15),
             'trig remainder')
        grid.append(tuple(F(lower(u,10**10),10**10) for u in z))
    return grid


def quantize(t,g):
    return tuple(lower(t*x+F(1,2),1) for x in g)


def getcap(b,w):
    l=transfer(b,w)
    lo,hi=0,6000000
    while lo+1<hi:
        m=(lo+hi)//2
        if taylor(F(m,10**6),25)**2>b*l*l:
            hi=m
        else:
            lo=m
    support(b,l,F(hi,10**6))
    return hi


def seven_four(H=F(234,1000)):
    grid=trig_grid(48)
    angles=[(1215,607),(1241,623),(1326,677),(1541,767),(1898,959),
            (2230,1200),(2420,1340),(2400,1380),(2410,1390)]
    # cos(pi/n) >= 1 - (22/(7n))^2 / 2
    c=1-F(22**2,2*(7*48)**2)
    d=1-F(22**2,2*(7*16)**2)
    loss=F(2001,10**6)
    a=F(19,100)
    caps=[]
    for s,(u,v) in enumerate(angles):
        # theta runs over 1/3 of the circle, phi over 1/2. The other
        # half follows by conjugation. Both means rotate compatibly.
        h=max(getcap(4,(quantize(u,grid[i]),quantize(v,grid[3*s-i]))) for i in range(16))
        caps.append(h)
        m=a*(grid[3*s][0]-F(1,10**9))
        # bound r^2 [r(C-Ar)/B - m] on [0,1] by grid intervals
        C=ceiling((F(h,10**6)+loss)*F(1,c),10**7)
        n=8192
        M=lower(m,10**7)
        target=lower(d*H*(1-a)*v*n**4*10**7,1)
        for i in range(n):
            r=i+1
            D=C*n*1000-u*i*10**7
            bound=r*r*((r if D>=0 else i)*D-M*v*n*n)
            need(bound<target,'base four phase envelope')
    return caps


# The binary direction table and interpolation certificate are from
# Wu and Peng, DOI 10.5281/zenodo.25114467 (same MIT license).
M=100000
LOG_LOW = F(69314, 100000)
LOG_HIGH = F(69315, 100000)
PI = F(314159265358979323846, 10**20)
NODES = 256
BSCALE = 10**26

# Integer coefficients of half-planes a*x+b*y <= c, tilt (a,b)/M.
PLANES = (
    (89743, 0, 64298),
    (89655, 2515, 64246),
    (89749, 5040, 64348),
    (89731, 7569, 64393),
    (89867, 10126, 64570),
    (90022, 12709, 64787),
    (90078, 15305, 64956),
    (90319, 17966, 65283),
    (90418, 20637, 65534),
    (90764, 23413, 65992),
    (90952, 26203, 66362),
    (91348, 29115, 66915),
    (91670, 32077, 67445),
    (91968, 35106, 67991),
    (92401, 38274, 68673),
    (92874, 41558, 69423),
    (93351, 44955, 70218),
    (93930, 48526, 71135),
    (94706, 52342, 72251),
    (95471, 56317, 73413),
    (96270, 60490, 74662),
    (97262, 64989, 76127),
    (98276, 69730, 77684),
    (99525, 74901, 79512),
    (100914, 80476, 81546),
    (102631, 86665, 83957),
    (104559, 93439, 86669),
    (106729, 100904, 89732),
    (109154, 109154, 93184),
    (112034, 118503, 97232),
    (115522, 129269, 102058),
    (119385, 141381, 107522),
    (123949, 155427, 113989),
    (129072, 171506, 121431),
    (134682, 189816, 129894),
    (140462, 210216, 139205),
    (145604, 231728, 148684),
    (149683, 253749, 157973),
    (151778, 274621, 166123),
    (151613, 293476, 172755),
    (149333, 310093, 177893),
    (144999, 324041, 181431),
    (139233, 336139, 183950),
    (132099, 346062, 185356),
    (124049, 354512, 186099),
    (115256, 361610, 186287),
    (105851, 367416, 185985),
    (96076, 372457, 185486),
    (85915, 376417, 184646),
    (75513, 379629, 183642),
    (64950, 382267, 182566),
    (54237, 384176, 181346),
    (43441, 385546, 180076),
    (32581, 386268, 178705),
    (21703, 386458, 177289),
    (10839, 386318, 175919),
    (0, 385459, 174414),
    (-10778, 384125, 172885),
    (-21473, 382367, 171352),
    (-32084, 380371, 169893),
    (-42567, 377789, 168351),
    (-52927, 374902, 166846),
    (-63167, 371774, 165402),
    (-73248, 368241, 163942),
    (-83207, 364552, 162573),
    (-93035, 360668, 161272),
    (-102723, 356561, 160024),
    (-112315, 352383, 158893),
    (-121821, 348145, 157881),
    (-131173, 343636, 156890),
    (-140530, 339269, 156107),
    (-149787, 334741, 155392),
    (-158954, 330072, 154753),
    (-168100, 325390, 154250),
    (-177212, 320640, 153858),
    (-186216, 315682, 153510),
    (-195268, 310767, 153331),
    (-204166, 305556, 153154),
    (-212971, 300154, 153032),
    (-221568, 294412, 152887),
    (-230095, 288530, 152821),
    (-238268, 282166, 152653),
    (-246088, 275373, 152401),
    (-253385, 268014, 151977),
    (-260230, 260230, 151447),
    (-266330, 251793, 150658),
    (-271781, 242878, 149689),
    (-276216, 233243, 148360),
    (-279855, 223177, 146813),
    (-282324, 212471, 144873),
    (-284040, 201537, 142772),
    (-284935, 190388, 140481),
    (-285006, 179081, 138006),
    (-284376, 167749, 135409),
    (-283463, 156665, 132885),
    (-282180, 145778, 130383),
    (-280621, 135140, 127937),
    (-278800, 124755, 125545),
    (-277113, 114784, 123375),
    (-275517, 105170, 121392),
    (-273881, 95835, 119528),
    (-272202, 86759, 117774),
    (-270840, 78028, 116275),
    (-269409, 69495, 114857),
    (-268239, 61224, 113655),
    (-267139, 53137, 112579),
    (-266233, 45235, 111677),
    (-265555, 37490, 110959),
    (-264851, 29842, 110314),
    (-264375, 22300, 109845),
    (-263886, 14820, 109450),
    (-263799, 7401, 109299),
    (-263796, 0, 109260),
)


def ceildiv(x, y):
    return -((-x) // y)


def elementary():
    lo = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(10))
    hi = lo + F(18, 8 * 21 * 3**21)
    need(LOG_LOW < lo < hi < LOG_HIGH, "logarithm")

    def atan_bounds(n):
        s = sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(20))
        return s, s + F(1, 41 * n**41)

    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    need(PI < 16 * a - 4 * d < 16 * b - 4 * c < PI + F(1, 10**20), "Machin")
    need(PI + F(1, 10**20) < F(22, 7), "pi upper bound")
    need(F(22, 7) ** 2 < 10, "interpolation curvature")
    need(BSCALE % 10**18 == 0 and NODES % 2 == 0, "fixed point grid")
    need(F(1, 10**20) + F(1, 10**21) + F(1, BSCALE) < F(1, 10**18), "coordinate error")
    need(F(6, 2**32) + F(1, BSCALE) < F(1, 2), "small exponential argument")


def trig_table():
    # Arguments pi*j/n. Absolute error < 1e-18 in each coordinate.
    n = NODES
    need(F(4**39, math.factorial(39)) < F(1, 10**21), "Taylor tail")
    grid = []
    for i in range(n):
        x = PI * F(i, n)

        def series(k):
            t = x**k
            s = t
            for j in range(k + 2, 39, 2):
                t *= -x * x * F(1, j * (j - 1))
                s += t
            return s.numerator * BSCALE // s.denominator

        grid.append((series(0), series(1)))
    return grid


def exp_up(v):
    # Upper bound on BSCALE*exp(v/BSCALE) by small steps and squaring.
    k = 32
    need(abs(v) <= 6 * BSCALE, "exponential range")
    u = ceildiv(v, 2**k)
    y = BSCALE + u + ceildiv(u * u, BSCALE)
    for _ in range(k):
        y = ceildiv(y * y, BSCALE)
    return y


def exp_down(x):
    return BSCALE**2 // exp_up(ceildiv(-x.numerator * BSCALE, x.denominator))


def certify_plane(plane, trig, gamma):
    a, b, c = plane
    n = NODES
    need(len(trig) == n and gamma > 0, "full transfer grid")
    need(0 < a * a + b * b <= (4 * M) ** 2 and c > 0, "normal")
    allowance = F(10 * (abs(a) + abs(b)), 8 * M * n * n)
    rho = exp_down(F(c, M) - gamma * LOG_HIGH - allowance)
    weights = []
    for j, (x, y) in enumerate(trig):
        v = a * x + b * y
        err = (abs(a) + abs(b)) * (BSCALE // 10**18)
        weights.append(
            (exp_up(ceildiv(v + err, M)), exp_up(ceildiv(-v + err, M)), j // 2, (j + 1) // 2)
        )
    h = [10**35] * n

    def apply(h):
        ext = h + [h[0]]
        side = ext[n // 2 :]
        return [aa * (ext[i] + ext[j]) + bb * (side[i] + side[j]) for aa, bb, i, j in weights]

    for k in range(161):
        v = apply(h)
        if k % 8 == 0 and min(h) > 0 and all(x <= 4 * rho * y for x, y in zip(v, h)):
            return k
        h = [(x + 2 * rho * y) // (6 * rho) for x, y in zip(v, h)]
    raise RuntimeError("transfer inequality " + str(plane))


TILTS = [(1550,0),(1544,135),(1526,269),(1545,414),(1550,564),
         (1586,740),(1645,950),(1679,1176),(1724,1446),(1768,1768),
         (1768,2107),(1692,2416),(1525,2641),(1310,2810),(1077,2960),
         (802,2994),(538,3053),(270,3088),(0,3050)]



# Input coefficients are in increasing order. Polarize the polynomial
# using one elementary symmetric polynomial per degree.
def polar_bound(lines,coeff,cap):
    def meet(p,q):
        a,b,h=p
        c,d,g=q
        det=a*d-b*c
        need(det>0,'normal order')
        return (h*d-b*g)*F(1,det),(a*g-c*h)*F(1,det)
    m=len(coeff)-1
    need(sum(coeff)>0 and m>0 and cap>0,'polar data')
    vertices=[meet(lines[i-1],v) for i,v in enumerate(lines)]
    for i,z in enumerate(vertices):
        w=vertices[i-1]
        for j in range(m+1):
            poly=[(1,0)]+[ZERO]*m
            for v in [z]*j+[w]*(m-j):
                for k in range(m,0,-1):
                    poly[k]=add(poly[k],mul(poly[k-1],v))
            x=ZERO
            for k,c in enumerate(coeff):
                x=add(x,mul(poly[k],(F(c,math.comb(m,k)),0)))
            need(x[0]**2+x[1]**2<(sum(coeff)*cap)**2,'polar image')


BINARY3=(0,-52,-764,1816)
BINARY4=(0,0,0,-11,21)
TERNARY4=(0,0,-173,0,1000)


def signed_planes():
    elementary()
    trig=trig_table()
    need(len(PLANES)==113 and max(certify_plane(p,trig,F(50001,M)) for p in PLANES)<=32,
         'binary interpolation')
    need(PLANES[0][1]==PLANES[-1][1]==0 and PLANES[0][0]>0>PLANES[-1][0]
         and all(b>0 and h>0 for a,b,h in PLANES[1:-1]),'binary half turn')
    L=list(PLANES)+[(a,-b,h) for a,b,h in PLANES[-2:0:-1]]
    polar_bound(L,BINARY3,F(241,1000))
    polar_bound(L,BINARY4,F(158,1000))
    L=[(a,c,F(getcap(3,((a,c),)),1000)) for a,c in TILTS]
    need(all(a>=0 and c>=0 for a,c,_ in L) and L[0][1]==L[-1][0]==0,
         'ternary angles')
    L+=[(-a,c,h) for a,c,h in L[-2:0:-1]]
    L+=[(-a,-c,h) for a,c,h in L]
    polar_bound(L,TERNARY4,F(26,100))


def radial(b,w,n,H):
    need(len(w)==len(n) and sum(n)>0,'radial data')
    p=tuple((x,0) for x in w)
    C=getcap(b,p)
    need(math.prod(F(C*k,1000*sum(n)*a)**k for k,a in zip(n,w) if k)<H,
         'weighted AM-GM')
    return C


def base_six():
    C=getcap(6,((1693,0),(808,0)))
    N=50000
    for i in range(N):
        x=i+1
        y=min(N,max(0,(C*N-1693000*i)//808000+1))
        need(7*x**4*y+3*x*x*y*y*N<10*N**5*F(2706,10000),'mixture')
    return C

# A letter (b,j) represents a single exponent and |j| copies of its
# power, with sign given by j. A scalar word consists of j=1 letters.
WBASE={2:2,3:6,4:6,5:10,6:30,7:42,8:14,9:6,10:30,12:66,14:182,17:34,23:506}


def word(*bases):
    return tuple((b,1) for b in bases)


def poly(b,coeff,rest=()):
    return tuple((c,word(*([b]*j))+rest) for j,c in enumerate(coeff) if c)


@lru_cache(None)
def orbit(b,q):
    s=b%q
    L=[s]
    while L[-1]*b%q!=s:
        L.append(L[-1]*b%q)
        need(len(L)<=q,'nonperiodic orbit')
    return tuple(L)


@lru_cache(None)
def phi(q):
    return math.prod(p-1 for p in factors(q))


@lru_cache(None)
def trace(b,q):
    # c_q(h) = sum_{d|q,d|h} d mu(q/d)
    R=[(1,1)]
    for p in factors(q):
        R=[(d*p,s) for d,s in R]+[(d,-s) for d,s in R]
    z=sum(F(d*s,len(orbit(b,d))) for d,s in R)*F(1,phi(q)**2)
    need(z>=0,'nonnegative trace')
    return z


def ram(v,q):
    for p in factors(q):
        step=q//p
        sums=[sum(v[i::step]) for i in range(step)]
        v=[p*x-sums[i%step] for i,x in enumerate(v)]
    return v


def lcm(x,y):
    return (x//math.gcd(x,y))*y


def packed(q,terms):
    # The denominator of a word is the full number of independent tuples.
    ns=[math.prod(len(orbit(b,q)) for b,j in letters) for c,letters in terms]
    den=1
    for n in ns:
        den=lcm(n,den)
    bits=max(ns).bit_length()+2
    M=(1<<(bits*q))-1
    mask=(1<<bits)-1
    digits={}
    vals=[0]*q
    for (c,letters),n in zip(terms,ns):
        power=1
        for b,j in letters:
            if (b,j) not in digits:
                digits[b,j]=sum(1<<(bits*((j*r)%q)) for r in orbit(b,q))
            power=(power*digits[b,j])%M
        w=c*(den//n)
        a=0
        for i in range(q):
            v=power&mask
            power>>=bits
            a+=v
            vals[i]+=w*v
        need(a==n and power==0,'no radix carry')
    d=den*sum(c for c,_ in terms)*phi(q)**2
    row=ram(vals,q)
    need(d>0 and sum(row)==(d if q==1 else 0),'Ramanujan mean')
    return min(row),d,row


def sqrt_up(v):
    need(v>=0,'root sign')
    return F(math.isqrt(lower(v,PREC**2))+1,PREC) if v else F(0)


@lru_cache(None)
def smallq(W,lim):
    mu=mobius(lim,primes(lim))
    return tuple(q for q in range(1,lim+1) if mu[q] and math.gcd(q,W)==1)


def btrace(b,W,B):
    w=WBASE[b]
    need(w%W==0 and W%2==0,'stationary modulus')
    return B[b]*F(w*phi(W),W*phi(w))


def energy(b,W,B):
    return 3*btrace(b,W,B)+log_bounds(b)[1]*F(phi(W),2*W)


def check_terms(terms,anchors,W):
    need(len(anchors)==2 and sum(c for c,s in terms)>0,'normalization')
    # Intersect signed multiplicities before choosing the common monomial.
    required=Counter(anchors)
    common=None
    for _,s in terms:
        need(all(b>=2 and b*(b-1)%W==0 and j for b,j in s),'stationary classes')
        units=Counter((b,j) for b,j in s if abs(j)==1)
        need(all(units[b,1]+units[b,-1]>=n for b,n in required.items()),'missing anchor')
        common=units if common is None else common & units
    charged=[]
    for b in anchors:
        letter=(b,1) if common[b,1] else (b,-1)
        need(common[letter]>0,'common signed anchors')
        common[letter]-=1
        charged.append(letter)
    sig=None
    for c,s in terms:
        remain=list(s)
        for letter in charged:
            remain.remove(letter)
        need(any(abs(j) == 1 for b, j in remain),'projection factor')
        if c>0:
            profile=tuple(sorted((b,1 if j>0 else -1) for b,j in s for _ in range(abs(j))))
            if sig is not None:
                need(sig==profile,'positive costs')
            sig=profile
    target=sum(b*j for b,j in sig)
    need(all((sum(b*j for b,j in s)-target)%W==0 for c,s in terms),
         'stationary phase')
    return sig


def bound(terms,anchors,W,H,B,lim=320):
    sig=check_terms(terms,anchors,W)
    qlist=smallq(W,lim)
    val=0
    for q in qlist:
        am,d,_=packed(q,terms)
        val+=am*PREC//d
    tail=best_tails(terms,W,qlist,B)
    A=F(val,PREC)-tail
    charge=H*sqrt_up(math.prod(energy(b,W,B) for b in anchors))
    return len(sig),A,charge,A-charge


def single(b,js):
    return ((1,tuple((b,j) for j in js)),)


def simple(bs):
    return ((1,word(*bs)),)


def show(name,v):
    n,a,c,g=v
    # Round only after subtracting the unrounded bounds.
    margin=lower(g,10**6)
    print(name,n,lower(a,10**6),ceiling(c,10**6),margin,flush=True)
    return margin

# For b >= 10 a constant test function and a positive Laurent expansion suffice.
def scalar_fibre(b):
    t=F(9*b,20)
    need(10<=b<=50,'fibre base')
    a=F(0)
    for k in range(121):
        hits=sum(math.comb(k,i) for i in range(k+1) if (k-2*i)%b==0)
        a+=hits*(t*F(1,2))**k*F(1,math.factorial(k))
    a+=2*t**121*F(1,math.factorial(121))
    need(2*t<122,'fibre series ratio')
    low,high=0,10000
    while low+1<high:
        mid=(low+high)//2
        if taylor(t*F(mid,10000),75)**2>b*a*a:
            high=mid
        else:
            low=mid
    need(high<10000 and taylor(t*F(high,10000),75)**2>b*a*a,'fibre cap')
    return F(high,10000)


SCALAR={2:(897,717),3:(1532,743),4:(2090,775),5:(2612,805),6:(3104,830),
        7:(3572,850),8:(4023,867),9:(4462,881)}


def scalar_caps():
    R={}
    for b,(v,h) in SCALAR.items():
        R[b]=F(h,1000)
        radial(b,[v],[1],R[b])
    R.update((b,scalar_fibre(b)) for b in range(10,51))
    return R


def kong_bases():
    bad=set()
    for b in range(2,8):
        j=b*b
        while j<=50:
            bad.add(j)
            j*=b
    return tuple(b for b in range(2,51) if b not in bad)


def distinct(bs,anchors,B,R,lim=240):
    rest=list(bs)
    for b in anchors:
        need(b in rest,'distinct anchor')
        rest.remove(b)
    # A single word has the same modulus for every choice of signs.
    check_terms(simple(bs),anchors,2)
    H=math.prod(R[b] for b in rest)
    qlist=smallq(2,lim)
    # At each q use Cauchy with the two smallest available traces.
    error=sum(distinct_q(bs,q) for q in qlist if q>1)
    A=divisor_mass(2,lim)-error
    charge=H*sqrt_up(math.prod(energy(b,2,B) for b in anchors))
    return len(bs),A,charge,A-charge


def signed_example(b,k,nneg,r,B,lim=280):
    need(1<=nneg<k and k in (5,6,7,8),'sign pattern')
    need(F(0)<r<1,'modulus cap')
    s=[(b,1)]*(k-nneg-1)+[(b,-1)]*(nneg-1)
    if k==5:
        c=3*r*r*F(1,4)
        H=r**3*F(1,4-3*r*r)
        need(0<c<1 and (1-c)*H==r*(r*r-c)==2*c*r*F(1,6),'cubic extremum')
    elif k==6:
        c=F(829,1000)*r*r
        H=max(r*r*(r*r-c),c*c*F(1,4))*F(1,1-c)
        need(0<c<r*r<1,'quartic range')
    elif k==7:
        c=F(87,100)*r*r
        H=max(r**3*(r*r-c),sqrt_up((3*c*F(1,5))**3)*2*c*F(1,5))*F(1,1-c)
    else:
        c=F(894,1000)*r*r
        H=max(r**4*(r*r-c),4*c**3*F(1,27))*F(1,1-c)
    z=((c.denominator,tuple(s+[(b,1),(b,-1)])),(-c.numerator,tuple(s)))
    return bound(z,(b,b),WBASE[b],H,B,lim)


@lru_cache(None)
def distinct_q(bs,q):
    t=sorted((trace(b,q),b) for b in bs)
    best=sqrt_up(t[0][0]*t[1][0])
    for v,b in t[2:]:
        f=v*F(phi(q)**2,len(orbit(b,q)))
        if f<1:
            best*=sqrt_up(f)
    return best


def best_tails(terms,W,qlist,B):
    tails={b:btrace(b,W,B)-sum(trace(b,q) for q in qlist)
           for c,letters in terms for b,j in letters if abs(j)==1}
    need(min(tails.values())>=0,'available tail')
    acc=0
    for c,s in terms:
        ts=sorted(tails[b] for b,j in s if abs(j)==1)
        need(len(ts)>=2,'tail charges')
        acc+=abs(c)*sqrt_up(ts[0]*ts[1])
    return acc*F(1,sum(c for c,s in terms))


@lru_cache(None)
def divisor_mass(W,lim):
    J=50000
    flags=primes(J)
    c=PREC
    for p in range(3,J+1,2):
        if flags[p] and W%p:
            c-=up(c,(p-1)**2)
    # sum_{n>=J} 1/n^2 <= 1/(J-1)
    cw=F(c,PREC)*(1-F(1,J-1))
    need(cw>F(66,100),'Euler product')
    return cw*sum(F(1,d*math.prod(p-2 for p in factors(d))) for d in smallq(W,lim))

# Section 12.1, in column order: base and ceiling in millionths.
B_LIMITS=((2,1285627),(3,1090881),(4,1234025),(5,1232045),(6,1119249),
          (7,1069768),(8,1296446),(9,1238048),(10,1108472),(12,1122803),
          (14,1364333),(17,1281065),(23,1310895))

ROWS={5:((1695,542),(4,1),2425),
      7:((1523,1186),(3,2),2470),
      8:((1519,599,666),(3,1,1),2227),
      9:((1618,641,723),(3,1,1),2390),
      10:((1703,674,780),(3,1,1),2570),
      12:((2126,642,784),(4,1,1),2557)}

# Section 12.2: (base, multiplicities, tilts, 10^6 C, H).
RADIAL_ROWS=(
    (5,(4,1),(1695,542),1675707,F(2425,10000)),
    (7,(3,2),(1523,1186),2040487,F(2470,10000)),
    (8,(3,1,1),(1519,599,666),2048045,F(2227,10000)),
    (9,(3,1,1),(1618,641,723),2223021,F(2390,10000)),
    (10,(3,1,1),(1703,674,780),2383541,F(2570,10000)),
    (12,(4,1,1),(2126,642,784),2797198,F(2557,10000)),
)

# Section 12.5: all margins are floored in millionths.
# The two single-base columns refer to one sign and both signs.
SINGLE_MARGINS=((2,284374,322429),(3,80912,351661),(4,18006,57425),
                (5,6662,279270),(6,669,235464),(7,124872,146642),
                (8,8174,38947),(9,3208,5046),(10,41503,11735),(12,17301,14777))
MIXED_MARGINS=(('2/3',36370),('2/5',108189),('3/5',97643),('2/3/5',3848))
# Distinct lists are indexed by their length and target parity.
DISTINCT_MARGINS=((12,1,50097),(12,0,37256),(13,1,53183),(14,0,107872),(40,0,648016))


def single_tests(B):
    qs={2:(poly(2,BINARY4,word(2,2)),F(158,1000)),
        3:(poly(3,TERNARY4,word(3,3)),F(26,100)),
        4:(((100,word(4,4,4,4,4)+((4,2),)),(-19,word(4,4,4,4))),F(234,1000)),
        6:(((7,word(6,6,6,6,6,6)+((6,2),)),(3,word(6,6,6,6)+((6,2),(6,2)))),F(2706,10000))}
    caps=[]
    for b,(w,n,h) in ROWS.items():
        js=[1,1]+[i for i,j in enumerate(n,1) for _ in range(j)]
        H=F(h,10000)
        caps.append((b,n,w,radial(b,w,n,H),H))
        qs[b]=(single(b,js),H)
    need(tuple(caps)==RADIAL_ROWS,'radial support and cap table')
    print('Radial supports',*(row[3] for row in caps))
    vals=[]
    margins=[]
    for b in sorted(qs):
        z,H=qs[b]
        result=bound(z,(b,b),WBASE[b],H,B,480)
        require_positive(result)
        vals.append(result[0])
        margins.append((b,show('base-'+str(b),result)))
    need(vals==[6,6,7,8,8,9,10,10,10,11],'single table')
    need(tuple(margins)==tuple((b,g) for b,g,_ in SINGLE_MARGINS),'one-sign margins')
    return qs


def require_positive(v):
    need(v[3]==v[1]-v[2] and v[3]>F(1,10000),'strict margin')


def mixed_tests(B,R):
    rows=[('2/3',poly(2,BINARY4,word(3,3)),3,F(158,1000),220),
          ('2/5',poly(2,BINARY4,word(5,5)),5,F(158,1000),220),
          ('3/5',poly(3,TERNARY4,word(5,5,5,5)),5,F(26,100)*R[5]**2,220),
          ('2/3/5',poly(2,BINARY3,word(3,5,5)),5,F(241,1000)*R[3],480)]
    profiles=((4,2),(4,2),(4,4),(3,1,2))
    need(len(rows)==len(profiles),'mixed row count')
    mixed=[]
    for (name,terms,b,H,limit),profile in zip(rows,profiles):
        powers=tuple(int(x) for x in name.split('/'))
        expect=tuple((x,1) for x,n in zip(powers,profile) for _ in range(n))
        need(check_terms(terms,(b,b),2)==expect,'mixed profile')
        v=bound(terms,(b,b),2,H,B,limit)
        require_positive(v)
        mixed.append((name,show(name,v)))
    need(tuple(mixed)==MIXED_MARGINS,'mixed margins')
    bs=kong_bases()
    need(len(bs)==40 and sum(bs)%2==0 and bs[:9]==(2,3,5,6,7,10,11,12,13),'Kong list')
    distinct_gaps=[]
    for seq,anchors,par in [(bs[:9]+(14,17,23),(17,23),1),(bs[:9]+(15,17,23),(17,23),0),
                         (bs[:13],(14,17),1),(bs[:14],(14,17),0),(bs,(14,17),0)]:
        check_parity(seq,par)
        need(set(seq)<=set(bs) and len(set(seq))==len(seq),'inclusion')
        v=distinct(seq,anchors,B,R,180)
        require_positive(v)
        gap=show('distinct-'+('odd' if par else 'even'),v)
        distinct_gaps.append((len(seq),par,gap))
    need(tuple(distinct_gaps)==DISTINCT_MARGINS,'distinct margins')
    return rows


def both_signs(B,R):
    margins=[]
    for b,k in [(2,5),(3,5),(4,5),(5,6),(6,6),(7,6),(8,7),(9,7),(10,7),(12,8)]:
        lim=180 if b<=7 else (240 if b<=10 else 440)
        rows=[signed_example(b,k,i,R[b],B,lim) for i in range(1,k//2+1)]
        w=min(rows,key=lambda v:v[3])
        require_positive(w)
        margins.append((b,show('both-'+str(b),w)))
    need(tuple(margins)==tuple((b,g) for b,_,g in SINGLE_MARGINS),'both-sign margins')


def local_factor(p,h,sgn,count):
    need(count==sum((h-sgn*x)%p!=0 for x in range(1,p)),'local pair count')
    if p==2 and h%2:
        need(count==0,'parity obstruction')
    else:
        expected=F(p,p-1) if h%p==0 else 1-F(1,(p-1)**2)
        need(F(p*count,(p-1)**2)==expected and count>0,'singular factor')


def phase_example(q,terms,flip=False):
    _,d,vals=packed(q,terms)
    D=sum(c for c,s in terms)
    den=phi(q)**2
    test=[0]*q
    for c,s in terms:
        orbs=[orbit(b,q) for b,j in s]
        m=math.prod(len(o) for o in orbs)
        need(m<50000,'direct sample length')
        freq=[0]*q
        for ts in product(*orbs):
            shift=sum(t*j for t,(b,j) in zip(ts,s))
            freq[shift%q]+=1
        for h in range(q):
            val=sum(f*math.prod((p-1 if (h-u)%p==0 else -1) for p in factors(q))
                    for u,f in enumerate(freq))
            test[h]+=F(val*c,D*den*m)
    need(all(v==F(vals[(-h if flip else h)%q],d) for h,v in enumerate(test)),'target sign')


def sanity():
    for p,prime in enumerate(primes(71)):
        if prime:
            for h,sign in product(range(p),(-1,1)):
                local_factor(p,h,sign,p-2+int(h==0))
    for q in [1,3,5,7,11,15,21,35,105]:
        for b in [2,3,4,5,6,7,10]:
            pop=orbit(b,q)
            m=len(pop)
            counts=[0]*q
            for x,y in product(pop,repeat=2):
                counts[(x-y)%q]+=1
            need(trace(b,q)==F(ram(counts,q)[0],m*m*phi(q)**2),'direct trace')
    phase_example(7,simple([2,3,5]))
    phase_example(15,((5,((3,1),(5,-1),(2,2))),(-1,((2,1),(2,1)))))
    phase_example(13,single(3,[-1,-1,1]))
    phase_example(5,((100,word(4,4,4,4,4)+((4,2),)),(-19,word(4,4,4,4))))
    X=80
    ps=[p for p,k in enumerate(primes(X)) if k]
    # Direct ordered enumeration versus correlation of two separate arrays.
    for eps in [1,-1]:
        pairs={}
        for a,b in product(ps,repeat=2):
            h=a+eps*b
            pairs[h]=pairs.get(h,0)+1
        for h in range(-X,2*X+1):
            need(pairs.get(h,0)==sum(eps*(h-p) in ps for p in ps),'prime correlation')
            if eps==-1:
                need(sum(1<=p-h<=X for p in range(1,X+1))==max(0,X-abs(h)),
                     'difference length')
        for bases in [(2,3),(3,5),(2,2),(2,3,5)]:
            powers=[[b**i for i in range(1,8) if b**i<=X] for b in bases]
            for signs in product((-1,1),repeat=len(bases)):
                shifts=[sum(a*x for a,x in zip(signs,t)) for t in product(*powers)]
                need(all((s-sum(bases))%2==0 for s in shifts),'target parity')
                direct=[0]*(2*X+1)
                for s,p,q in product(shifts,ps,ps):
                    n=p+eps*q+s
                    if -X<=n<=X:
                        direct[n+X]+=1
                for n in range(-X,X+1):
                    need(direct[n+X]==sum(pairs.get(n-s,0) for s in shifts),'ordered counts')
    need(sum((2,3))%2==1 and sum((3,5))%2==sum((2,2))%2==0,'mixed parity')
    need(all(2**i-2**i+7-5==2 for i in range(1,200)),'zero shift example')


def extra_checks():
    need(F(26,25)*8*F(14,13)<9,'integration constant')
    need(F(1,2)+F(1,200)>F(501,1000) and 2-F(117,100)==F(83,100),
         'zero strip coverage')
    for eps,tau in product([F(0),F(1)],repeat=2):
        e=F(1,2)+eps
        need(F(5,4)+tau*F(1,2)-1-e*F(1,2)==(tau-eps)*F(1,2),'square exponent')
        need(F(9,8)+tau*F(1,4)-1-e*F(1,4)==(tau-eps)*F(1,4),'mixed exponent')
        need(F(5,4)+tau*F(1,2)-e*F(1,2)==1+(tau-eps)*F(1,2),'rare exponent')
    need(F(3,8)+F(1,8)==F(1,2) and 2*F(1,8)<F(3,8)<F(1,2),'scale separation')
    need(2*log_bounds(3)[0]>F(2197,1000),'Poisson barrier')
    need(F(1,4)-2*F(1,16)==F(1,8) and 3*H_BIG<1,'trace limit')
    need(F(49,20)*2<COST and F(2444,1000)<F(49,20),'rounding slack')
    need(F(1,2)*F(1,5)<F(1,4) and F(1,2)-F(3,4)<0,'real weights')
    need(F(49,20)*2*F(1,COST)<1 and F(3,8)-F(1,8)>0,'bottom step')
    need(min(TOP)>0 and COST==429 and COST==sum(TOP)+5,'list size')
    # For a prescribed sign split the powers of two below the top list
    # can realize all multiples of the bottom step up to their cost.
    s=3
    for a in sorted(TOP):
        need(a<=s,'complete frequency sequence')
        s+=a
    for m in range(1,32):
        need(sum((i+3)*(1<<(m-i)) for i in range(1,m+1))>=2*(1<<m),'tail size')
    need(sum(F(i+3,1<<i) for i in range(1,3))>=3,'top starting cost')


def check_parity(bs,n):
    need((n-sum(bs))%2==0,'wrong parity')


def negative_tests(I,B,R,rows):
    pair=(2,2)
    neg=[(lambda:analytic_checks(F(9,20)),'factor range'),
         (lambda:analytic_checks(F(447,1000)),'density overlap'),
         (lambda:analytic_checks(pair=F(1,10**6)),'far pairs'),
         (lambda:analytic_checks(pair=F(1,5)),'log-free rates'),
         (lambda:large_base(I,2443),'multiscale integral'),
         (lambda:fourier([(1700,0)],12),'Taylor tail'),
         (lambda:support(4,transfer(4,((2090,0),)),F(15,10)),'support rate'),
         (lambda:radial(5,(1695,542),(4,1),F(24,100)),'weighted AM-GM'),
         (lambda:constants(6,6),'fixed primes'),
         (lambda:factors(9),'square factor'),
         (lambda:check_terms(simple([2,2,3]),pair,6),'stationary classes'),
         (lambda:check_terms(simple([2,3,5]),pair,2),'missing anchor'),
         (lambda:check_terms(simple([2,2]),pair,2),'projection factor'),
         (lambda:check_terms(single(2,[1,1,2]),pair,2),'projection factor'),
         (lambda:check_terms(((2,word(2,2,2)),(-1,((2,-1),)*3)),pair,2),
          'common signed anchors'),
         (lambda:check_terms(((2,word(2,2,2)),(1,word(2,2,3))),pair,2),'positive costs'),
         (lambda:check_terms(((2,word(2,2,2)),(-1,word(2,2,3))),pair,2),'stationary phase'),
         (lambda:check_parity((2,3),6),'wrong parity'),
         (lambda:local_factor(5,10,-1,3),'local pair count'),
         (lambda:phase_example(13,single(3,[-1,-1,1]),True),'target sign'),
         (lambda:distinct(kong_bases(),(4,5),B,R),'distinct anchor'),
         (lambda:signed_example(3,5,0,R[3],B),'sign pattern'),
         (lambda:require_positive(bound(rows[0][1],(3,3),2,F(1,5),B,220)),'strict margin')]
    count=sum(reject(fn,why) for fn,why in neg)
    need(count==len(neg)==23,'mutation count')
    print('Semantic negative controls rejected',count)


def main():
    audit()
    analytic_checks()
    general_checks()
    extra_checks()
    sanity()
    print('Density, subset exponents, local factors, phases and ordered counts OK')
    integral=big_integral()
    print('Multiscale product upper in millionths',large_base(integral),'cost factor',COST)
    signed_planes()
    print('Binary and ternary supports OK. Base four caps',*seven_four())
    print('Base six support',base_six())
    R=scalar_caps()
    print('Scalar radii in ten-thousandths',*(int(10000*R[b]) for b in range(2,51)))
    flags=primes(1<<19)
    mu=mobius(NORD,flags)
    ceilings=tuple((b,ceiling(romanov_upper(b,W,flags,mu),10**6))
                   for b,W in WBASE.items())
    need(ceilings==B_LIMITS,'order sum ceilings')
    B={b:F(v,10**6) for b,v in ceilings}
    print('Trace upper bounds in millionths',*(str(b)+'='+str(v) for b,v in ceilings))
    print('Case K core_lower cost_upper margin_lower (millionths)')
    single_tests(B)
    rows=mixed_tests(B,R)
    both_signs(B,R)
    negative_tests(integral,B,R,rows)
    print('PASS')


if __name__=='__main__':
    main()
