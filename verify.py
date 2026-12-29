#!/usr/bin/env python3
"""Exact finite checks for the order 231 construction. Python 3.8+, no inputs."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, prod

PRIMES = (3, 7, 11)
ORDER = prod(PRIMES)
Q = 14131 * 2**256 + 1
RANK = 9
LIMITS = (87, 18, 9, 6, 4, 3, 3, 3, 3)
ZERO = (0, 0, 0)
TYPES = tuple(product((0, 1), repeat=3))
REAL_POLYS = ((1,1), (-1,-2,1,1), (1,3,-3,-4,1,1))
# m is an element order in the acting cyclic group. Keys are block counts.
ROWS = {
    1: {ZERO: 1}, 3: {(1,0,0): 1}, 7: {(0,1,0): 1}, 11: {(0,0,1): 1},
    33: {(1,0,1): 1}, 77: {(0,1,1): 1},
    21: {(0,1,0): 1, (1,0,0): 1, (1,1,0): 7, (1,2,0): -7, (0,2,0): -1,
         (2,1,0): -4, (2,0,0): -4, (2,2,0): 8, (3,1,0): 1, (3,0,0): -1,
         (4,1,0): -1, (4,0,0): 1, (5,1,0): -3, (5,0,0): 3},
    231: {(0,0,1): -22, (0,1,1): 1, (1,0,1): 1, (1,1,0): 18, (1,2,0): -18,
          (0,2,0): 21, (2,0,1): 7, (2,1,0): -4, (2,2,0): -3, (3,0,1): 14,
          (3,0,0): -4, (3,1,0): -10, (4,1,0): -1, (4,0,0): 1,
          (5,1,0): -3, (5,0,0): 3}
}
LABELS = tuple(sorted(set().union(*ROWS.values())))

def check(cond, what):
    if not cond:
        raise ArithmeticError(what)

def order_of(label):
    return prod(p for p,a in zip(PRIMES,label) if a)

def used(label):
    return sum((p//2)*a for p,a in zip(PRIMES,label))

def scalar(row):
    return sum(abs(c) for c in row.values())

def field_check():
    # Proth certificate. Each prime divisor is 1 modulo 2**256.
    check(14131 < 2**256 and pow(3, (Q-1)//2, Q) == Q-1, "Proth")
    check(Q % 924 == 53 and Q > 10**80, "field size or residue")
    # All primitive eigenvalues of order m have this same inverse-orbit type.
    slots = {}
    for A in TYPES[1:]:
        m = order_of(A)
        f = next(j for j in range(1,m) if pow(Q,j,m)==1)
        neg = any(pow(Q,j,m)==m-1 for j in range(f))
        slots[m] = (f//2 if neg else f, int(neg))
        check(not neg or f%2==0, "self-dual orbit")
    check([slots[p] for p in PRIMES]==[(1,1),(3,0),(5,0)], "prime slots")
    for m,(size,sign) in slots.items():
        base=sum(slots[p][0] for p in PRIMES if m%p==0)
        if m not in PRIMES:
            check(size>base, ("mixed slot",m))
    check(sum(slots[p][0] for p in PRIMES)==RANK and
          sum(slots[p][1] for p in PRIMES)%2==1, "wrong type")
    print("Proth prime and signed slots:", sorted(slots.items()))

def delete(k,i):
    return k[:i]+(0,)+k[i+1:]

def aggregate(row,key):
    z={}
    for k,c in row.items():
        a=key(k)
        z[a]=z.get(a,0)+c
    return {a:b for a,b in z.items() if b}

def check_rows():
    check(set(ROWS)=={order_of(b) for b in TYPES},"divisors")
    for m,w in ROWS.items():
        check(sum(w.values())==1 and w.get(ZERO,0)==int(m==1), ("normalization",m))
        for k in w:
            check(used(k)<RANK and m%order_of(k)==0 and min(k)>=0, ("support",m,k))
        for i,p in enumerate(PRIMES):
            check(aggregate(w,lambda k:k[i])=={int(m%p==0):1}, ("fibre",m,p))
            if m%p: continue
            v=aggregate(w,lambda k:delete(k,i))
            u=ROWS[m//p]
            check(all((v.get(k,0)-u.get(k,0))%p==0 for k in set(v)|set(u)),
                  ("rotation",m,p))
    print("Row norms:", [(m,scalar(ROWS[m])) for m in sorted(ROWS)])
    check(len(LABELS)==20 and max(map(scalar,ROWS.values()))==131, "sizes")
    # Verify the congruences again inside each centralizer fibre.
    for i,p in enumerate(PRIMES):
        for a in sorted({k[i] for k in LABELS}):
            for j,r in enumerate(PRIMES):
                if j==i: continue
                for m in ROWS:
                    if m%(p*r):continue
                    v=aggregate({k:c for k,c in ROWS[m].items() if k[i]==a},
                                lambda k:delete(k,j))
                    u={k:c for k,c in ROWS[m//r].items() if k[i]==a}
                    check(all((v.get(k,0)-u.get(k,0))%r==0 for k in set(v)|set(u)),
                          ("centralizer",i,a,j,m))
    for m in (21,231):
        print("Order sums",m,sorted(aggregate(ROWS[m],order_of).items()))
    for p in PRIMES:
        m=ORDER//p
        check(aggregate(ROWS[ORDER],order_of)[m]%p==1, ("missing prime",p))
    v=aggregate(ROWS[ORDER],lambda k:delete(k,2))
    check(v[(0,1,0)]==1 and v[ZERO]==-22,"deletion control")
    # Sign-twisted permutation trace of the earlier S8 row.
    s8={2:2,3:-3,5:0,6:1,10:-2,15:3}
    tr=sum(a*(-1 if d%2==0 else 1)*(8-sum(p for p in (2,3,5) if d%p==0))
           for d,a in s8.items())
    check(tr==-28,"S8")

def rational_subtraction():
    # Remove permutation characters of graphs over successively smaller subgroups.
    rem={m:dict(row) for m,row in ROWS.items()}
    count=0
    for d in sorted(ROWS,reverse=True):
        index=ORDER//d
        for label,b in list(rem[d].items()):
            if not b:continue
            check(b%index==0 and d%order_of(label)==0, ("graph",d,label))
            count+=1
            for m,row in rem.items():
                if d%m:continue
                c=tuple(x if m%p==0 else 0 for x,p in zip(label,PRIMES))
                row[c]=row.get(c,0)-index*(b//index)
    check(not any(v for row in rem.values() for v in row.values()),"residual rows")
    print("Graph permutation characters with nonzero coefficient:",count)

def ram(a,m):
    return prod((p-1 if not x else -1) for x,p in zip(a,PRIMES) if m%p==0)

def check_constants():
    delta=Fraction(10**5,Q)
    for p in PRIMES:
        m=ORDER//p
        num=1+sum(1 for a in {k[PRIMES.index(p)] for k in LABELS} if a)
        check(Fraction(1,m)-131*delta>num*131*(p-1)*delta, "local projective cost")
    check(Fraction(143,Q+1)+Fraction(1,Q-1)<delta, "root graph")
    roots=[tuple((a if j==r else b if j==s else 0) for j in range(RANK))
           for r,s in combinations(range(RANK),2) for a,b in product((-1,1),repeat=2)]
    check(len(roots)==144,"root count")
    dots=lambda u,v:sum(a*b for a,b in zip(u,v))
    check(max(dots(v,rho(RANK)) for v in roots)==15,"maximum height")
    nbr={v:{u for u in roots if abs(dots(u,v))==1} for v in roots}
    check(all(set().union(*(nbr[u] for u in nbr[v]))|nbr[v]==set(roots)
              for v in roots),"root paths")
    lines=[frozenset((a*(i+1),b*(j+1))) for i,j in combinations(range(RANK),2)
           for a,b in product((-1,1),repeat=2)]
    seen={lines[0]}
    for _ in range(len(lines)):
        old=len(seen)
        seen.update({v for v in lines if any(len(v & u)==1 and
                     len(set(map(abs,v|u)))==3 for u in seen)})
        if len(seen)==old:break
    check(len(seen)==144, "root subgroup connectivity")
    H,J,K,M=10**10,10**23,10**36,10**52
    check(2*M<Q and 2*144*15*M<Q-15, "weight shift")
    bound=(Fraction(ORDER,H)+144*(Fraction(2*H+1,J)+Fraction(2*J+1,K))
           +Fraction(144*(2*K+1),M))
    check(bound<Fraction(1,10**6) and ORDER*131<10**6, "large weight")
    print("Local rank costs and large-weight bounds passed.")

def vand(x):
    return prod(v-w for i,v in enumerate(x) for w in x[i+1:])

def orth(x):
    return vand(tuple(t*t for t in x))

def rho(n):
    return tuple(reversed(range(n)))

@lru_cache(None)
def signed_vand(x):
    return sum(abs(vand(tuple(a*b for a,b in zip(x,sg))))
               for sg in product((-1,1),repeat=len(x)))

@lru_cache(None)
def assignments(t,blocks):
    if not blocks:
        return orth(t)
    return sum(signed_vand(s)*assignments(tuple(x for x in t if x not in s),blocks[1:])
               for s in combinations(t,blocks[0]))

def block_sizes(k):
    return tuple(sorted((a for p,a in zip(PRIMES,k) if a for _ in range(p//2)),reverse=True))

def denominator_square(k):
    # Product over both signs of all nonsingular roots.
    e=RANK-used(k)
    return prod(p**(2*e*a+a*(a-1)//2+(p//2-1)*a*a) for p,a in zip(PRIMES,k))

def majorant(t,k):
    blocks=block_sizes(k)
    e=RANK-sum(blocks)
    den=orth(t)*orth(rho(e))*isqrt(denominator_square(k))
    den*=prod(vand(rho(a)) for a in blocks)
    return Fraction(orth(rho(RANK))*assignments(t,blocks),den)

def check_tails():
    coeff={k:sum(ram(ZERO,m)*abs(row.get(k,0)) for m,row in ROWS.items())
           for k in LABELS if k!=ZERO}
    bounds=[]
    for i,cap in enumerate(LIMITS):
        t=tuple(v+(cap if j<=i else 0) for j,v in enumerate(rho(RANK)))
        u=sum(c*majorant(t,k) for k,c in coeff.items())
        check(u<1, ("convex endpoint",i+1,u))
        bounds.append((u.numerator*10**6)//u.denominator)
    print("Floors of 10^6 times the nine bounds:",bounds)

# Polynomials are stored constant coefficient first.
def mul(f,g):
    a=[0]*(len(f)+len(g)-1)
    for i,u in enumerate(f):
        for j,v in enumerate(g):
            a[i+j]+=u*v
    return a

def angle_polynomial(k):
    # Roots are z+1/z. The three factors are real cyclotomic polynomials.
    a=[1]
    for _ in range(RANK-used(k)):
        a=mul(a,[-2,1])
    for count,f in zip(k,REAL_POLYS):
        for _ in range(count):
            a=mul(a,f)
    check(len(a)==RANK+1 and a[-1]==1, "angle degree")
    return a

def check_cyclotomics():
    def resultant(f,g):
        m,n=len(f)-1,len(g)-1
        mat=[]
        for poly,shifts in ((f,n),(g,m)):
            for r in range(shifts):
                mat.append([0]*r+list(poly)+[0]*(shifts-r-1))
        return abs(det(mat))
    for p,f in zip(PRIMES,REAL_POLYS):
        z=[0]*p
        for i,a in enumerate(f):
            poly=[1]
            for _ in range(i):
                poly=mul(poly,[1,0,1])
            for j,w in enumerate(poly):
                z[p//2-i+j]+=a*w
        check(z==[1]*p, ("cyclotomic",p))
        derivative=[i*f[i] for i in range(1,len(f))]
        check(resultant(f,derivative)==p**(p//2-1),("discriminant",p))
    for f,g in combinations(REAL_POLYS,2):
        check(resultant(f,g)==1,"mixed resultant")

def det(a):
    if not a:
        return 1
    a=[list(row) for row in a]
    sign=prev=1
    for i in range(len(a)-1):
        if not a[i][i]:
            idx=next((k for k in range(i+1,len(a)) if a[k][i]),None)
            if idx is None:return 0
            a[i],a[idx]=a[idx],a[i]
            sign=-sign
        pivot=a[i][i]
        for row in a[i+1:]:
            x=row[i]
            for j in range(i+1,len(a)):
                z=row[j]*pivot-x*a[i][j]
                row[j],rem=divmod(z,prev)
                if rem:raise ArithmeticError("nonexact elimination")
        prev=pivot
    return sign*a[-1][-1]

def cheb(k,max_b):
    f=angle_polynomial(k)
    a=[[2]+[0]*(RANK-1),[0,1]+[0]*(RANK-2)]
    while len(a)<=max_b:
        c,d=a[-2:]
        a.append([x-u-d[-1]*v for x,u,v in zip([0]+d,c,f)])
    return a

def homogeneous(k,max_b):
    # Complete symmetric functions from the natural eigenvalue multiset.
    # Each prime block contributes (1-X)/(1-X**p) and each fixed line
    # contributes 1/(1-X). Use no angle or Chebyshev polynomials here.
    a=[1]+[0]*max_b
    for _ in range(2*(RANK-used(k))):
        for j in range(1,len(a)):
            a[j]+=a[j-1]
    for count,p in zip(k,PRIMES):
        for _ in range(count):
            for j in range(len(a)-1,0,-1):
                a[j]-=a[j-1]
            for j in range(p,len(a)):
                a[j]+=a[j-p]
    return a

def orthogonal_jt(w,h):
    # At full length the orthogonal determinant sums the two associate SO
    # characters, equal on the data here because of the fixed plane.
    def value(i):
        return h[i] if i>=0 else 0
    return det([[value(a-i+j)-value(a-i-j-2) for j in range(len(w))]
                for i,a in enumerate(w)])

def weights():
    scale=1
    for x in LIMITS:
        scale=scale*x//gcd(scale,x)
    def gen(i,left,w):
        if not i:
            if sum(w)%2==0:yield w
            return
        cost=scale//LIMITS[i-1]
        for j in range(1+(left-1)//cost):
            yield from gen(i-1,left-cost*j,((w[0] if w else 0)+j,)+w)
    yield from gen(RANK,scale,())

def check_small():
    check_cyclotomics()
    r=rho(RANK)
    full=orth(r)
    mods={k:cheb(k,RANK+max(LIMITS)) for k in LABELS}
    hh={k:homogeneous(k,RANK+max(LIMITS)) for k in LABELS}
    den={k:det([v[j] for j in r]) for k,v in mods.items()}
    check(set(den.values())=={2}, "Weyl denominator")
    cnt=0
    least=(Fraction(1),())
    fourier=[[ram(A,m) for m in ROWS] for A in TYPES]
    for w in weights():
        cnt+=1
        b=tuple(j+t for j,t in zip(w,r))
        shape=tuple(x for x in w if x)
        F={}
        for k,v in mods.items():
            u=det([v[j] for j in b])
            check(u%den[k]==0, ("character",w,k))
            F[k]=u//den[k]
            check(orthogonal_jt(shape,hh[k])==(2 if w[-1] else 1)*F[k],
                  ("orthogonal determinant",w,k))
        check(full*F[ZERO]==orth(b),("dimension",w))
        traces=[sum(c*F[k] for k,c in row.items()) for row in ROWS.values()]
        nums=[sum(j*v for j,v in zip(ramrow,traces)) for ramrow in fourier]
        check(all(z>=0 and z%ORDER==0 for z in nums),("multiplicity",w,nums))
        check(sum((v//ORDER)*ram(ZERO,order_of(A)) for A,v in zip(TYPES,nums))
              ==F[ZERO], ("total",w))
        if sum(w)>2:least=min(least,(Fraction(min(nums),F[ZERO]),w))
    check(cnt==10187 and least[0]==Fraction(211,1235),"finite range")
    print("Even weights:",cnt,"  Fourier numerators:",cnt*8)
    print("Second determinant checks:",cnt*len(LABELS))
    print("Minimum numerator/dimension beyond size two:",least)
if __name__=="__main__":
    field_check()
    check_rows()
    rational_subtraction()
    check_constants()
    check_tails()
    check_small()
    print("All finite checks passed. The representation and lattice arguments are analytic.")
