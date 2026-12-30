#!/usr/bin/env python3
"""Exact certificates for orders 231, 165 and 225. Python 3.8+, no inputs."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, prod


def lcm(*values):
    """Least common multiple for positive integers, also on Python 3.8."""
    return reduce(lambda a, b: a // gcd(a, b) * b, values, 1)


def verify_231():
    """Check the split data and return the signed power rows."""
    PRIMES = (3, 7, 11)
    ORDER = prod(PRIMES)
    Q = 14131 * 2**256 + 1
    RANK = 9
    ZERO = (0, 0, 0)
    TYPES = tuple(product((0, 1), repeat=3))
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
        check([slots[m] for m in (21,33,77,231)] ==
              [(6,0),(10,0),(15,0),(30,0)], "mixed slots")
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
        quotients = {
            7: {(0,0,0):3, (0,0,1):-3, (2,0,0):-1, (2,0,1):1,
                (3,0,0):-2, (3,0,1):2},
            11: {(0,0,0):-2, (0,2,0):2, (1,1,0):1, (1,2,0):-1,
                 (2,0,0):1, (2,2,0):-1, (3,0,0):1, (3,1,0):-1}
        }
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
                diff={k:(v.get(k,0)-u.get(k,0))//p for k in set(v)|set(u)
                      if v.get(k,0)!=u.get(k,0)}
                check(diff==(quotients.get(p,{}) if m==ORDER else {}),
                      ("deletion quotient",m,p,diff))
        check([scalar(ROWS[m]) for m in sorted(ROWS)]==[1,1,1,1,43,1,1,131],
              "row norms")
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
        check(aggregate(ROWS[21],order_of)=={21:1} and
              aggregate(ROWS[231],order_of)=={7:21,11:-22,21:-21,33:22,77:1},
              "order sums")
        check(aggregate(ROWS[ORDER],lambda k:delete(k,1))[ZERO]==21,"seventh power")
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
        check(count==30,"graph count")
        print("Graph permutation characters with nonzero coefficient:",count)

    def ram(a,m):
        return prod((p-1 if not x else -1) for x,p in zip(a,PRIMES) if m%p==0)

    def exterior_control():
        # Newton identities on the natural eigenvalues of the odd lift.
        def exterior(k):
            sums=[2*(RANK-used(k))+sum(a*(p*(j%p==0)-1)
                  for a,p in zip(k,PRIMES)) for j in range(1,6)]
            e=[1]
            for i in range(1,6):
                num=sum((-1)**j*sums[j]*e[i-1-j] for j in range(i))
                check(num%i==0,"exterior integrality")
                e.append(num//i)
            return e[5]
        traces=[sum(c*exterior(k) for k,c in ROWS[m].items()) for m in sorted(ROWS)]
        check(traces==[8568,3108,462,21,273,6,0,174],"exterior traces")
        num=sum(ram((1,0,0),m)*t for m,t in zip(sorted(ROWS),traces))
        check(num==-3696 and num==-16*ORDER,"exterior control on the cover")

    def check_constants():
        delta=Fraction(10**5,Q)
        for p in PRIMES:
            m=ORDER//p
            num=1+sum(1 for a in {k[PRIMES.index(p)] for k in LABELS} if a)
            check(Fraction(1,m)-131*delta>num*131*(p-1)*delta, "local projective cost")
            check(num<=6 and Fraction(1,m)-131*delta>6*131*(p-1)*delta,
                  "uniform six-term bound")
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

    field_check()
    check_rows()
    rational_subtraction()
    exterior_control()
    check_constants()
    return ROWS


# A block count of -1 means one full block of primitive p^2-roots.
# A table entry (u,v,c) contributes c times the two-coordinate difference.
RECT = {
    225: [(-1,4,1), (2,-1,1), (2,4,-1)],
    75: [(1,-1,5), (1,4,-5), (2,-1,-3), (2,4,3)],
    45: [(-1,1,-2), (-1,2,-1), (-1,3,3), (-1,4,-1),
         (1,1,-4), (1,2,-1), (1,3,2), (1,4,-7), (1,5,10),
         (2,1,4), (2,2,-5), (2,4,-1), (3,2,5), (3,3,-2),
         (4,1,-2), (4,2,-10), (4,3,8), (5,1,2), (5,2,9), (5,3,-9),
         (6,1,1), (6,2,1), (7,1,-2), (7,2,-2), (8,1,1), (9,1,3)],
    15: [(1,1,1), (1,2,-2), (1,4,-1), (1,5,1),
         (2,1,1), (2,3,-1), (2,4,-1), (2,5,1),
         (3,1,2), (3,2,-1), (3,3,3), (3,4,-1),
         (4,2,1), (4,3,-2), (5,1,-3), (5,2,2), (6,1,1), (6,2,-2),
         (7,2,2), (9,1,-1)]
}
# For 165 the two coefficients are for the full graph and the graph
# on the pair subgroup respectively, before multiplication by its index.
PAIR = [((0,1,1),1,0), ((1,0,1),11,-2), ((1,1,0),0,-1),
        ((1,2,0),-6,0), ((1,3,0),-4,2), ((2,1,0),7,-2),
        ((2,2,0),-7,2), ((3,1,0),-5,2), ((3,2,0),7,-3),
        ((5,1,0),-2,1)]
FIELDS = {225: 15037*2**256 + 1, 165: 14131*2**256 + 1}
PRIMES = {231: (3,7,11), 105: (3,5,7), 225: (3,5), 165: (3,5,11)}
RANK = {231: 9, 105: 6, 225: 13, 165: 8}


def check(test, detail):
    if not test:
        raise ArithmeticError(detail)


def divisors(n):
    return [m for m in range(1,n+1) if n % m == 0]


def clean(row):
    return {k:v for k,v in row.items() if v}


def block_order(p,x):
    return 1 if x==0 else p*p if x==-1 else p


def block_width(p,x):
    return (p//2)*(p if x==-1 else x)


def used(t):
    return sum(block_width(p,x) for p,x in zip((3,5,11),t))


def power(t,k):
    return tuple(x if k%p else p if x==-1 and k%(p*p) else 0
                 for p,x in zip((3,5,11),t))


def ram(m,j):
    # Sum of the character with exponent j over elements of order m.
    a=1
    for p in (3,5,7,11):
        if m%p: continue
        r=p*p if m%(p*p)==0 else p
        a*= (r-r//p if j%r==0 else -r//p if j%(r//p)==0 else 0)
    return a


def certify_field(n):
    q=FIELDS[n]
    f,r,a=(2**256,2,3)
    check((q-1)%f==0 and f*f>q and pow(a,(q-1)//r,q)==q-1,'prime certificate')
    check(10**80<q<2**400 and q%4==1,'field constants')
    def orbit(m):
        j=next(i for i in range(1,m) if pow(q,i,m)==1)
        inv=any(pow(q,i,m)==m-1 for i in range(j))
        return (j//2 if inv else j,int(inv))
    slots={m:orbit(m) for m in divisors(n) if m>1}
    expected_slots=([(1,1),(2,1),(3,1),(4,0),(10,1),(12,0),(20,0),(60,0)]
                    if n==225 else [(1,1),(2,1),(5,0),(4,0),(10,0),(20,0),(20,0)])
    check(list(slots.values())==expected_slots,'signed orbit table')
    tops=[p*p if n==225 else p for p in PRIMES[n]]
    expected=[(3,1),(10,1)] if n==225 else [(1,1),(2,1),(5,0)]
    check([slots[t] for t in tops]==expected,'top orbits')
    check(sum(u for u,_ in expected)==RANK[n] and
          sum(s for _,s in expected)%2==0,'rank and sign')
    for p in PRIMES[n]:
        check(slots[p]==(p//2,int(p!=11)),('prime type',p))
    for m,(u,s) in slots.items():
        rr=[slots[t][0] for t in tops if m%t==0]
        if len(rr)>1: check(u>sum(rr),('mixed orbit',m))
    for L,t in [(23,47),(29,59)]:
        check((q-1)%L and all(t%i for i in range(2,isqrt(t)+1)) and
              q%t!=1 and pow(q,L,t)==1,('additional prime',L,t))
    print(n,'signed slots',slots,flush=True)


def family_examples(n):
    """Signed torus factors Q^k - sign, on small sets of added primes."""
    q=FIELDS[n]
    pairs=[(23,47),(29,59),(19,229) if n==225 else (31,373)]
    for L,r in pairs:
        check(all(x%i for x in (L,r) for i in range(2,isqrt(x)+1)), 'family primes')
        check(L>13 and (q-1)%L and q%r!=1 and pow(q,L,r)==1,'family degrees')
    for size in range(4):
        for chosen in combinations(pairs,size):
            rank=RANK[n]+sum(L for L,r in chosen)
            target=n*prod(r for L,r in chosen)
            # Retain each possible sign and gcd(target, torus exponent).
            states=[{(1,1)}]+[set() for _ in range(rank)]
            for k in range(1,rank+1):
                for s in (-1,1):
                    part=gcd(target,pow(q,k,target)-s)
                    for a in range(k,rank+1):
                        states[a].update((s*t,lcm(part,b)) for t,b in states[a-k])
            check((-1,target) not in states[rank] and (1,target) in states[rank],
                  ('family sign',rank,target))
            for p in PRIMES[n]+tuple(r for L,r in chosen):
                check((-1,target//p) in states[rank],('proper divisor',rank,target,p))
    print(n,'signed torus tests passed for all eight subsets',flush=True)


def extension_checks():
    'Small ranks by torus partitions, independently of the pair test.'
    def attainable(blocks,rank,sign):
        # Each bit records a required maximal prime power. Its pair (k,z)
        # means that Q^k = z at the first occurrence of either sign.
        full=(1<<len(blocks))-1
        states=[{(1,0)}]+[set() for _ in range(rank)]
        for b in range(1,rank+1):
            for s in (-1,1):
                mask=sum(1<<i for i,(k,z) in enumerate(blocks)
                         if b%k==0 and z**(b//k)==s)
                for j in range(b,rank+1):
                    states[j].update((r*s,u|mask) for r,u in states[j-b])
            if (sign,full) in states[rank]:return True
        return False

    def slot(q,P):
        k=next(i for i in range(1,P) if pow(q,i,P) in (1,P-1))
        return k,1 if pow(q,k,P)==1 else -1

    for n,period,sign in [(231,30,1),(225,60,-1),(165,20,-1)]:
        q=FIELDS[165 if n==231 else n]
        check(next(a for a in range(1,n) if pow(q,a,n)==1)==period,'period')
        powers=[p*p if n==225 else p for p in PRIMES[n]]
        next_slots=[slot(q,p*P) for p,P in zip(PRIMES[n],powers)]
        check(next_slots=={225:[(9,-1),(50,-1)],165:[(1,-1),(10,-1),(55,1)],
                           231:[(1,-1),(21,1),(55,1)]}[n],('next powers',n))
        check(next_slots[0][0]<RANK[n]<min(k for k,s in next_slots[1:]),
              ('wreath product',n))
        for a in range(1,period+1):
            blocks=[slot(pow(q,a,P),P) for P in powers]
            absent=not attainable(blocks,RANK[n],sign)
            check(absent==(gcd(a,period)==1),('field extension',n,a))

    # Through increment ten allow all possible signed lengths, including
    # degree two. Repeated identical types always fit in a single factor.
    types=[(k,s) for k in range(1,11) for s in (-1,1) if s<0 or k%2]
    for n,old,negative,positive in [
            (225,[(3,-1),(10,-1)],{2,3,4,6,8},{0,1,2,3,10}),
            (165,[(1,-1),(2,-1),(5,1)],{1,2,4,5,6,8},{0,1,2,3,5,6,9,10})]:
        least={}
        def visit(start,t,added):
            sign=-prod(z for k,z in added)
            if not attainable(old+added,RANK[n]+t,sign):
                least[sign,t]=min(len(added),least.get((sign,t),11))
            for i in range(start,len(types)):
                k,z=types[i]
                if t+k>10:break
                visit(i+1,t+k,added+[types[i]])
        visit(0,0,[])
        check(max(least.values())<=(2 if n==225 else 3),('added primes',n))
        for s,exceptions in [(-1,negative),(1,positive)]:
            check({t for t in range(11) if (s,t) not in least}==exceptions,
                  ('rank exceptions',n,s,least))
    total=sum(Fraction(1,a) for a in (3,5,7,11,13,17,19,23))
    check(total==Fraction(111429982,111546435) and total<1<total+Fraction(1,29),
          'eight and nine factors')
    check(all(sum(Fraction(1,j) for j in range(i,i+16,2))<1 for i in (4,5)),
          'reciprocal bounds')
    q=FIELDS[225]
    check((q-1)%11==0 and slot(q,13)==slot(q,169)==(6,-1),'new powers')
    print('Field periods, next powers, rank increments 0 through 10 and reciprocal bounds passed.',flush=True)


def correction_witnesses(data,rows):
    """Forget x on short P-images. Compare at x^p after restriction to regular s."""
    for i,(p,m,expected,total,center) in enumerate([
            (3,25,{5:-6},-24,Fraction(8,25)), (5,9,{3:5},10,Fraction(-2,9))]):
        # One weight per element y of each order t. Retain original graph indices.
        identity={}
        for t in divisors(m):
            u=Counter()
            pv=Counter()
            for d,graph in data.items():
                if d%t:continue
                for label,b in graph.items():
                    if d%(p*p)==0 and label[i]!=-1:
                        u[power(label,d//t)]+=225//d*b
                    elif d%(p*p) and label[i]==0:
                        pv[power(label,d//t)]+=225//d*b
            via_rows=Counter()
            for label,b in rows[p*p*t].items():
                if label[i]!=-1:via_rows[power(label,p)]+=b
            check(clean(u)==clean(via_rows),('quotient on E',p,t))
            identity[t]=u[(0,0)]
            u.update(pv)
            regular={k:b for k,b in rows[p*t].items() if k[i]==0}
            check(clean(u)==regular and not u[(0,0)],('regular compensation',p,t))
        check(clean(identity)==expected,('identity per y',p,identity))
        weight=sum(ram(t,0)*b for t,b in identity.items())
        check(weight==total and Fraction(-weight,p*m)==center,('correction',p,weight))
        print('p =',p,'identity sum',weight,'u/D center',Fraction(weight,m),
              'z/D center',center,flush=True)


def graphs(n):
    primes=PRIMES[n]
    z=(0,)*len(primes)
    data={d:Counter() for d in divisors(n)}
    data[n][z]=1-len(primes)
    for i in range(len(primes)):
        v=list(z)
        v[i]=-1 if n==225 else 1
        data[n][tuple(v)]+=1
    def rect(d,t,b):
        data[d][t]+=b
        data[d][z]+=b
        for i,u in enumerate(t):
            if u:
                v=list(z)
                v[i]=u
                data[d][tuple(v)]-=b
    if n==225:
        for d,g in RECT.items():
            for a,b,c in g: rect(d,(a,b),c)
    else:
        for t,b,c in PAIR:
            rect(n,t,b)
            rect(n//primes[t.index(0)],t,c)
    return {d:clean(g) for d,g in data.items() if clean(g)}


def check_rows(n):
    data=graphs(n)
    primes=PRIMES[n]
    z=(0,)*len(primes)
    graph_norm=sum(n//d*sum(map(abs,g.values())) for d,g in data.items())
    check(graph_norm<100000,graph_norm)
    check((sum(map(len,data.values())),graph_norm)==
          ((79,1483) if n==225 else (31,335)),'graph count and norm')
    rows={m:Counter() for m in divisors(n)}
    for d,g in data.items():
        check(n==165 or d%15==0,d)
        for t,b in g.items():
            check(all(d%block_order(p,x)==0 for p,x in zip(primes,t))
                  and used(t)<RANK[n] and min(t)>=-int(n==225),(d,t))
            for m in divisors(d):
                rows[m][power(t,d//m)]+=b*(n//d)
    rows={m:clean(r) for m,r in rows.items()}
    check([sum(map(abs,g.values())) for g in rows.values()]==
          ([1,1,1,1,719,1,731,59,3] if n==225 else [1,1,1,1,171,1,1,75]),
          'absolute row sums')
    for m,g in rows.items():
        check(sum(g.values())==1 and g.get(z,0)==int(m==1),('mass',m))
        for t,b in g.items():
            check(power(t,m)==z and used(t)<RANK[n],(m,t))
            if used(t)==RANK[n]-1:
                if n==225:
                    check(t in [(2,-1),(2,5)] and sum(map(abs,t))%2==1,('fixed plane',t))
                else:
                    check(t[2] or t[0]>=4 or t[1]>=2 or sum(t[:2])%2,
                          ('fixed plane',t))
        for i,p in enumerate(primes):
            u=Counter()
            for t,b in g.items(): u[t[i]]+=b
            expected=(0 if m%p else 1 if n==165 else p if m%(p*p) else -1)
            check(clean(u)=={expected:1},('marginal',m,p,u))
            if m%p:continue
            v=Counter()
            for t,b in g.items():v[power(t,p)]+=b
            v.subtract(rows[m//p])
            check(all(c%p==0 for c in v.values()),('rotation',m,p))
            modulus=p*p if (n//m)%p==0 else p
            check(all(c%modulus==0 for c in v.values()),('index modulus',m,p))
            push=Counter()
            for t,b in g.items():push[power(t,m//p)]+=b
            check(clean(push)==rows[p],('classwise projection',m,p))
    # Recover all graph coefficients by independent triangular subtraction.
    rem={m:Counter(g) for m,g in rows.items()}
    for d in sorted(rem,reverse=True):
        g=clean(rem[d])
        check(g=={t:b*(n//d) for t,b in data.get(d,{}).items()},('graph subtraction',d))
        for t,b in g.items():
            for m in divisors(d): rem[m][power(t,d//m)]-=b
    check(all(not clean(r) for r in rem.values()),'graph remainder')
    for i,p in enumerate(primes):
        r=p*p if n==225 else p
        check(all(d%p==0 or n==165 for d in data),'p-layer')
        parts={power(t,j)[i] for d,g in data.items() for t in g for j in divisors(d)}
        check(len(parts)<=16 and all(block_width(p,x)<=RANK[n]-2 for x in parts),
              ('p-parts and fixed dimensions',parts))
        # The short induced layer is evaluated at the generator of order p.
        # At each y, separate off the image of the full p-layer.
        for m in divisors(n//r):
            top=rows[r*m]
            if r==p:continue
            inherit=Counter()
            for t,b in top.items(): inherit[power(t,p)]+=b
            residual=Counter(rows[p*m])
            residual.subtract(inherit)
            check(all(x%p==0 for x in residual.values()),'short-layer index')
            short=Counter()
            for d,g in data.items():
                if d%(p*m) or d%r==0:continue
                for t,b in g.items():
                    short[power(t,d//(p*m))]+=b*(n//d)
            check(clean(short)==clean(residual),'short-layer graph formula')
            marg=Counter()
            for t,b in residual.items():marg[t[i]]+=b
            check(not clean(marg),'short-layer trivial coefficients')
    if n==225:
        correction_witnesses(data,rows)
        at15=[sum(225//d*b for t,b in data[d].items() if power(t,d//15)==z)
              for d in (225,75,45,15)]
        check(at15==[-1,6,-5,0],('identity at 15',at15))
        check(rows[n]=={(-1,4):1,(2,-1):1,(2,4):-1},'full row')
        check(rows[45][(2,0)]==9 and rows[75][(0,4)]==5,'short orders')
        for p,t,mass in [(3,(2,0),36),(5,(0,4),10)]:
            m=n//(p*p)
            c=sum(ram(r,0)*rows[p*p*r].get(t,0) for r in divisors(m))
            check(c==mass and c>1,'unremoved positive projective cost')
    print(n,'graph norm',graph_norm,'row norms',
          {m:sum(map(abs,g.values())) for m,g in rows.items()},flush=True)
    return rows


def constants():
    q=10**80
    eps=Fraction(1,10**60)
    # At most 4 steps per new root subgroup. Up to 26^2 * 400 generators.
    check(Fraction(4*26**2*400,q+1)+Fraction(100,q-1)<eps,'moved weights')
    # Conservative bounds, in units of eps * dim S.
    K=10**5
    short=16*5*K
    cost=16*25*K+short+5*16*5*K+5*(K+short)
    check(cost==128500000 and all(p*(p-1)*(K+short)//p<=5*(K+short)
          for p in (3,5)),'induced correction with slack')
    check((cost+K)*225*eps<1,'spare projectives')
    H,J,L,M=10**13,10**26,10**39,10**54
    for d in (8,13):
        roots=2*d*(d-1)
        h=2*d-3
        check(roots*h*M<q-h and 2*M<q,'root shifts')
        bd=Fraction(225,H)+roots*(Fraction(2*H+1,J)+Fraction(2*J+1,L)+Fraction(2*L+1,M))
        check(bd*225*K<1,'high weights')
    print('Projective cost bound',cost,'and high-weight inequalities passed.',flush=True)


def vand(t):
    return prod(x-y for i,x in enumerate(t) for y in t[i+1:])


def orth(t):
    return vand(tuple(x*x for x in t))


def rho(n):
    return tuple(range(n-1,-1,-1))


def signed(t):
    h=len(t)
    return 2**h*orth(t[::2])*orth(t[1::2])*prod(t[h%2::2])


def fixed_pairs(n,t):
    return RANK[n]-sum(block_width(p,x) for p,x in zip(PRIMES[n],t))


def blocks(primes,t):
    return tuple(sorted((1 if x<0 else x for p,x in zip(primes,t) if x
                         for _ in range((p if x<0 else 1)*(p//2))),reverse=True))


def square(primes,t,e):
    return prod(p**(2*e + (4 if p==3 else 17) if x<0 else
                    2*e*x+x*(x-1)//2+(p//2-1)*x*x)
                for x,p in zip(t,primes))


def endpoint(n,i,cap,H):
    """Clear the common gap denominator, using the degrees of D and L."""
    d,primes=RANK[n],PRIMES[n]
    q=cap.denominator
    b=tuple(q*x+(cap.numerator if j<i else 0) for j,x in enumerate(rho(d)))
    @lru_cache(None)
    def D(v):
        return D(v[1:])*prod(v[0]**2-x*x for x in v[1:]) if v else 1
    @lru_cache(None)
    def sv(v):return signed(v)
    @lru_cache(None)
    def assign(v,bs,e):
        if not bs:return D(v)
        if bs[0]==1:
            return factorial(len(bs))*2**len(bs)*sum(D(z) for z in combinations(v,e))
        return sum(sv(z)*assign(tuple(x for x in v if x not in z),bs[1:],e)
                   for z in combinations(v,bs[0]))
    f=Fraction(0)
    for t,c in H.items():
        e=fixed_pairs(n,t)
        bs=blocks(primes,t)
        check(e>0 and sum(bs)+e==d,('blocks',t))
        den=orth(rho(e))*isqrt(square(primes,t,e))*prod(vand(rho(h)) for h in bs)
        lost=d*(d-1)-e*(e-1)-sum(h*(h-1)//2 for h in bs)
        f+=Fraction(c*q**lost*assign(b,bs,e),den)
    D.cache_clear()
    assign.cache_clear()
    sv.cache_clear()
    return f*Fraction(orth(rho(d)),orth(b))


def simplex(caps):
    """Only the last d-1 gaps enter. All the first gaps remain free."""
    scale=lcm(*(c.numerator for c in caps))
    costs=[scale*c.denominator//c.numerator for c in caps]
    def visit(i,budget,v):
        if i<0:
            yield v
            return
        for k in range(1+(budget-1)//costs[i]):
            a=(v[0] if v else 0)+k
            yield from visit(i-1,budget-k*costs[i],(a,)+v)
    yield from visit(len(caps)-1,scale,())


# Angles parameterized by a=2-z-1/z. Each interval has width 1/1000.
INTERVALS=((1381,3618),(467,1652,3879))
SCALE=10**9


def angle_brackets():
    for L in INTERVALS:
        for y in L:
            def val(x):
                if len(L)==2:return x*x-5000*x+5000000
                return x**3-6000*x*x+9000000*x-3000000000
            check(val(y)*val(y+1)<0,('angle root',y))


def perm_terms(L):
    v=prod(y-x-1 for x,y in combinations(L,2))
    return [(a,prod((u+1)**i for i,u in enumerate(a)),v*SCALE**len(a))
            for a in permutations(L)]


def dd_tails(H,percent):
    """Cut at first gap zero. A successful bound covers all completions."""
    angle_brackets()
    terms=[]
    for t,L in zip(((0,1),(-1,0)),INTERVALS):
        terms.extend((a,num*H[t],den) for a,num,den in perm_terms(L))
    den=lcm(*(v for _,_,v in terms))
    terms=[(a,100*c*(den//v)) for a,c,v in terms]
    angles=sum(INTERVALS,())
    @lru_cache(maxsize=65536)
    def table(b):
        if len(b)==1:return {a:(SCALE,) for a in angles}
        sub=table(b[1:])
        z=b[0]**2
        cols={}
        for a in angles:
            vals=[SCALE]
            for m,x in enumerate(b[1:],1):
                den0=a*(z-x*x)
                num=(sub[a][m-1]+vals[-1])*(2*m)*(2*m-1)*1000
                vals.append(min(SCALE,(num+den0-1)//den0))
            cols[a]=tuple(vals)
        return cols
    def expensive(b):
        cols=table(b)
        u=0
        for a,f in terms:
            for i,j in enumerate(a): f*=cols[j][i-len(a)]
            u+=f
        return u>percent*den
    def visit(i,v):
        if i==0:
            yield v
            return
        for j in range(500):
            a=(v[0] if v else 0)+j
            b=tuple(x+y for x,y in zip((a,)*(i+1)+v,rho(13)))
            if not expensive(b):return
            yield from visit(i-1,(a,)+v)
        raise ArithmeticError(('no stopping point',i,v))
    yield from visit(12,())
    table.cache_clear()


def det(A):
    if not A:return 1
    if len(A)==1:return A[0][0]
    if len(A)==2:return A[0][0]*A[1][1]-A[0][1]*A[1][0]
    B=[list(row) for row in A]
    last=sgn=1
    for i in range(len(B)-1):
        if B[i][i]==0:
            j=next((r for r in range(i+1,len(B)) if B[r][i]),None)
            if j is None:return 0
            B[i],B[j]=B[j],B[i]
            sgn=-sgn
        t=B[i][i]
        for row in B[i+1:]:
            for j in range(i+1,len(B)):
                row[j],r=divmod(row[j]*t-row[i]*B[i][j],last)
                if r:raise ArithmeticError('inexact elimination')
        last=t
    return B[-1][-1]*sgn


def mul(f,g):
    v=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):v[i+j]+=a*b
    return v


@lru_cache(None)
def realpoly(p,squared):
    # 1+P_h+P_2h+...+P_((p-1)h/2), where h=1 or p.
    h=p if squared else 1
    r=h*(p//2)
    poly=[1]+[0]*r
    for j,f in enumerate(chebyshev(r)):
        if j and j%h==0:
            for i,a in enumerate(f):poly[i]+=a
    return tuple(poly)


def chebyshev(r):
    v=[[2],[0,1]]
    while len(v)<=r:
        f=[0]+v[-1]
        for i,x in enumerate(v[-2]):f[i]-=x
        v.append(f)
    return v


def discriminants():
    def resultant(f,g):
        m,n=len(f)-1,len(g)-1
        a=[]
        for v,s in ((f,n),(g,m)):
            for j in range(s):a.append([0]*j+list(v)+[0]*(s-1-j))
        return abs(det(a))
    for n in (231,165,225):
        ps=PRIMES[n]
        ff=[]
        for p in ps:
            for sq in range(2 if n==225 else 1):
                f=realpoly(p,sq)
                check(f[-1]==1 and sum(a*2**i for i,a in enumerate(f))==p,'real polynomial')
                h=p if sq else 1
                z=[0]*(2*len(f)-1)
                for i,a in enumerate(f):
                    for j in range(i+1):z[len(f)-1-i+2*j]+=a*comb(i,j)
                check(z==[int(j%h==0) for j in range(len(z))],('cyclotomic',p,h))
                k=(4 if p==3 else 17) if sq else (p//2-1)
                check(resultant(f,[i*x for i,x in enumerate(f) if i])==p**k,'discriminant')
                ff.append((p,f))
        for (p,f),(q,g) in combinations(ff,2):
            if p!=q: check(resultant(f,g)==1,'resultant')
    for m in range(1,11):
        t=tuple(range(m,0,-1))
        check(signed(t)==sum(abs(vand(tuple(a*b for a,b in zip(s,t))))
                             for s in product([-1,1],repeat=m)),'sign sum')


@lru_cache(None)
def matrix(n,t):
    # Remainders of P_i in decreasing Chebyshev basis (1 instead of P_0).
    # Use P_0/2 as the row of degree zero, correcting its factor globally.
    d=RANK[n]
    primes=PRIMES[n]
    e=fixed_pairs(n,t)
    f=[1]
    for _ in range(e):f=mul(f,[-2,1])
    for p,x in zip(primes,t):
        for _ in range(abs(x)):f=mul(f,realpoly(p,x<0))
    check(len(f)==d+1 and f[-1]==1,'angle degree')
    C=chebyshev(d)
    C[0]=[1]
    rem=[[2]+[0]*(d-1),[0,1]+[0]*(d-2)]
    while len(rem)<=80:
        x,y=rem[-2:]
        rem.append([a-b-y[-1]*c for a,b,c in zip([0]+y,x,f)])
    ret=[]
    for j,v in enumerate(rem):
        if j==0:v[0]=1
        u=[]
        for k in range(d-1,-1,-1):
            a=v[k]
            u.append(a)
            if a:
                for i,c in enumerate(C[k]):v[i]-=a*c
        ret.append(tuple(u))
    check(all(ret[j][d-1-j]==1 and sum(map(abs,ret[j]))==1
              for j in range(d)),'unit minor')
    return ret


def values(n,b,labels):
    # In the normalized matrix, each row with degree < d is a coordinate row.
    d=len(b)
    high=[j for j in b if j>=d]
    forced=[d-1-j for j in b if j<d]
    cols=[j for j in range(d) if j not in forced]
    sign=(-1)**(sum(cols)-len(cols)*(len(cols)-1)//2)
    values={}
    for t in labels:
        M=matrix(n,t)
        value=sign*det([[M[i][j] for j in cols] for i in high])
        check(value==det([M[i] for i in b]),('minor',b,t))
        if b[-1]:
            check(value%2==0,'half determinant')
            value//=2
        values[t]=value
    return values


@lru_cache(None)
def complete(n,t):
    # Independent expansion of the reciprocal characteristic polynomial.
    d=RANK[n]
    H=[1]+[0]*100
    for _ in range(2*fixed_pairs(n,t)):
        for j in range(1,len(H)):H[j]+=H[j-1]
    for p,x in zip(PRIMES[n],t):
        h=p if x==-1 else 1
        for _ in range(abs(x)):
            for j in range(len(H)-1,h-1,-1):H[j]-=H[j-h]
            for j in range(h*p,len(H)):H[j]+=H[j-h*p]
    return H


def second_formula(n,w,t):
    H=complete(n,t)
    shape=[a for a in w if a]
    def h(j):return H[j] if j>=0 else 0
    return det([[h(x-i+j)-h(x-i-j-2) for j in range(len(shape))]
                for i,x in enumerate(shape)])


# First-row interpolation. A frequency q=p^h contributes functions of b mod q
# with zero sum on each fibre mod q/p, times b^l. The omitted value in each
# fibre is the negative sum of the others. The zero frequency is polynomial.
def interpolate(n,t):
    d=RANK[n]
    e=fixed_pairs(n,t)
    terms=[(1,j,0,0) for j in range(2*e-1)]
    for p,x in zip(PRIMES[n],t):
        if x:
            q=block_order(p,x)
            h=q//p
            terms.extend((q,j,r,q-h+r%h) for j in range(abs(x)) for r in range(q-h))
    m=2*d-1
    check(len(terms)==m and e>0,('basis size',n,t))
    # Solve for all columns at once using b=1,...,2d-1.
    def design(b):
        return [b**j*(1 if q==1 else (b%q==r)-(b%q==s)) for q,j,r,s in terms]
    M=matrix(n,t)
    A=[design(i)+list(M[i]) for i in range(1,m+1)]
    last=1
    for i in range(m):
        k=next(k for k in range(i,m) if A[k][i])
        A[k],A[i]=A[i],A[k]
        for row in A[i+1:]:
            for j in range(i+1,m+d):
                row[j],r=divmod(A[i][i]*row[j]-row[i]*A[i][j],last)
                check(r==0,'interpolation division')
        last=A[i][i]
    sol=[None]*m
    for i in reversed(range(m)):
        sol[i]=[(A[i][m+c]-sum(A[i][k]*sol[k][c] for k in range(i+1,m)))/Fraction(A[i][i])
                for c in range(d)]
    den=lcm(*(x.denominator for row in sol for x in row))
    sol=[[int(x*den) for x in row] for row in sol]
    # Check the whole recurrence window and additional values independently.
    for b in range(1,len(M)):
        row=design(b)
        check([sum(x*y for x,y in zip(row,col)) for col in zip(*sol)]==
              [den*x for x in M[b]],('interpolation',n,t,b))
    parts={}
    for (q,j,r,s),row in zip(terms,sol):
        if not any(row):continue
        key=q,j
        arr=parts.setdefault(key,[[0]*d for _ in range(q)])
        arr[r]=row
        if q>1:arr[s]=[x-y for x,y in zip(arr[s],row)]
    return den,parts


def first_rows(n,labels):
    tables={t:interpolate(n,t) for t in labels}
    scale=lcm(*(den for den,parts in tables.values()))
    return scale,{t:{key:tuple(tuple(x*(scale//den) for x in row) for row in a)
                     for key,a in parts.items()} for t,(den,parts) in tables.items()}


def contract(n,t,w,cols,table):
    # w excludes the leading part. Its low degrees force coordinate rows.
    # The sign moves the remaining columns to the front in increasing order.
    # At full length this gives twice the trace, also for the dimension.
    M=matrix(n,t)
    r=len(cols)
    tail=[[M[w[i]+len(w)-1-i][j] for j in cols] for i in range(r-1)]
    s=(-1)**(sum(cols)-r*(r-1)//2)
    c=[s*(-1)**j*det([u[:j]+u[j+1:] for u in tail]) for j in range(r)]
    return {k:[sum(x*u[j] for j,x in zip(cols,c)) for u in v] for k,v in table.items()}


def shift(v,a):
    """Coefficients after replacing b by a+Y, ascending powers."""
    v=v[:]
    for j in range(1,len(v)):
        for k in range(len(v)-1,j-1,-1):
            v[k-1]+=a*v[k]
    return v


def envelope(terms):
    size=1+max((j for q,j in terms),default=0)
    lo=[0]*size
    hi=[0]*size
    for (_,j),v in terms.items():
        lo[j]+=min(v)
        hi[j]+=max(v)
    return lo,hi


def combine(row,F):
    """Add signed vectors at each (period, degree) before taking extrema."""
    out={}
    for t,c in row.items():
        for key,v in F[t].items():
            if key not in out:out[key]=[c*x for x in v]
            else:out[key]=[a+c*x for a,x in zip(out[key],v)]
    return out


def passes(limits,top,a,ratio):
    # For each Taylor coefficient the loss is at most max(-u*lo,v*hi).
    score=[0]*len(top)
    for u,v,(lo,hi) in limits:
        check(len(lo)==len(hi)<=len(top),'degree of ray bound')
        for j,(x,y) in enumerate(zip(shift(lo,a),shift(hi,a))):
            score[j]+=max(-u*x,v*y)
    return all(x*ratio.denominator<y*ratio.numerator for x,y in zip(score,shift(top,a)))


def free_columns(w):
    forced={i+1-x for i,x in enumerate(w) if x<=i+1}
    return tuple(j for j in range(len(w)+1) if j not in forced)


def ray_dimension(n,w,scale):
    """Same scale and degree-zero convention as the cofactor expansion."""
    d=RANK[n]
    b=tuple(x+y for x,y in zip(w,rho(d-1)))
    v=[1]
    for x in b:v=mul(v,[-x*x,0,1])
    u=scale*(2 if w[-1] else 1)*orth(b)
    den=orth(rho(d))
    check(u%den==0,('dimension scale',w))
    return [x*(u//den) for x in v]


def tails(n,H,table,scale):
    """Bound all first parts at once outside the returned set of tails."""
    def convex(group,caps,budget,expected):
        check(len(caps)==RANK[n]-1,'cap length')
        bd=[endpoint(n,i,c,group) for i,c in enumerate(caps,2)]
        check(100*max(bd)<budget,('cap',n,max(bd)))
        W=set(simplex(caps))
        check(int(max(bd)*10**6)==expected,('endpoint maximum',n))
        print(n,'endpoint floors x 10^6',[int(x*10**6) for x in bd],'tails',len(W),flush=True)
        return W
    if n==231:return convex(H,(19,9,6,4,3,3,3,3),82,809374)
    if n==165:return convex(H,(12,6,4,3,3,3,3),64,469672)
    A={t:H[t] for t in ((-1,0),(0,1))}
    B={t:H[t] for t in ((2,0),(1,1),(-1,1),(0,2))}
    C={t:h for t,h in H.items() if t not in A and t not in B}
    capB=(40,18,11,Fraction(15,2),Fraction(11,2),Fraction(9,2),Fraction(15,4))+(Fraction(7,2),)*5
    capC=(24,12,8,5,4,4,3,3,3,3,3,3)
    hard=set()
    stages=[(A,31,None,0,(25724,2842,2842)),
            (B,30,capB,294027,(37245,1581,2863)),
            (C,10,capC,91882,(5821,510,2863))]
    for group,budget,caps,maximum,counts in stages:
        W=set(dd_tails(group,budget)) if caps is None else convex(group,caps,budget,maximum)
        failed=set()
        for w in W:
            cols=free_columns(w)
            bounds=[(h,h,envelope(contract(n,t,w,cols,table[t]))) for t,h in group.items()]
            if not passes(bounds,ray_dimension(n,w,scale),w[0]+12,Fraction(budget,100)):
                failed.add(w)
        hard.update(failed)
        check((len(W),len(failed),len(hard))==counts,('tail counts',budget))
        print(n,'budget',budget,'tails',len(W),'retained',len(failed),'union',len(hard),flush=True)
    return hard


def condition_three(n,T,penalty):
    """Fix the 3-part of the exponent, then bound all other parts at once."""
    q=9 if n==225 else 3
    def lower(j):
        S={r:sum(ram(a,j)*T[a*r] for a in divisors(q)) for r in divisors(n//q)}
        return S[1]-sum(max(-penalty[r][0]*x,penalty[r][1]*x) for r,x in S.items() if r>1)
    return min(map(lower,divisors(q)))


# The values are the minimum multiplicities indexed by partition on the
# exceptional list. Concatenation denotes parts, all of them single digits.
BASE={'':0,'1':0,'2':0,'11':0}
EXCEPTIONS={
    231:{'':0,'2':0,'11':0,'31':24,'22':15,'211':21,'1111':5,
         '332':7596,'1'*8:62,'2'+'1'*8:837},
    225:{**BASE,'3':0,'21':0,'111':0,'4':30,'31':81,'22':50},
    165:{**BASE,'3':1,'21':2,'111':1,'4':8,'1111':5}
}


def weyl(n,rows):
    """Prove a strict margin off a computed finite list, then check equality."""
    d,pr=RANK[n],PRIMES[n]
    zero=(0,)*len(pr)
    r=rho(d)
    div=divisors(n)
    labels=sorted(set().union(*rows.values()))
    H={t:sum(ram(m,0)*abs(row.get(t,0)) for m,row in rows.items())
       for t in labels if t!=zero}
    minimum={231:Fraction(211,1235),225:Fraction(15,52),165:Fraction(6,17)}[n]
    lim=1-minimum
    check(Fraction({231:82,225:71,165:64}[n],100)<lim,'strict outer margin')
    penalty={m:(ram(m,0),-min(ram(m,j) for j in div)) for m in div if m>1}
    check(all(v*(min(p for p in pr if m%p==0)-1)==u for m,(u,v) in penalty.items()),
          'one-sided Ramanujan limits')
    scale,table=first_rows(n,labels)
    W=tails(n,H,table,scale)
    tested={}
    conditional=0
    equal=[]
    small={}
    prefixes=Counter()
    count=0
    for w in sorted(W):
        # The ray begins at b_1=b_2+1. No parity cut is used on an infinite ray.
        a=w[0]+d-1
        cols=free_columns(w)
        F={t:contract(n,t,w,cols,table[t]) for t in labels}
        top=ray_dimension(n,w,scale)
        low,high=envelope(F[zero])
        check(low==high==top,('identity polynomial',n,w))
        limits=[(u,v,envelope(combine(rows[m],F))) for m,(u,v) in penalty.items()]
        # A failed loop raises below. It never silently discards larger gaps.
        for gap in range(50):
            b=a+gap
            if passes(limits,top,b,lim):break
            part=(w[0]+gap,)+w
            if n==231 and sum(part)%2:continue
            count+=1
            deg=tuple(x+y for x,y in zip(r,part))
            f=values(n,deg,labels)
            check(f[zero]*orth(r)==orth(deg),('dimension',n,part))
            for t,v in f.items():
                trace=(2 if part[-1] else 1)*v
                check(second_formula(n,part,t)==trace,('Jacobi-Trudi',n,t,part))
                check(sum(b**j*V[b%q] for (q,j),V in F[t].items())==scale*trace,
                      ('first row',n,t,part))
            T={m:sum(c*f[t] for t,c in row.items()) for m,row in rows.items()}
            if n==225 and part==(4,)+(0,)*12:
                check([T[m] for m in div]==[23400,4743,0,8625,18,105,0,-12,0] and
                      sum(abs(c*f[t]) for t,c in rows[45].items())==658950,'signed example')
            loss=sum(max(-u*T[m],v*T[m]) for m,(u,v) in penalty.items())
            if loss*lim.denominator<lim.numerator*T[1]:continue
            conditional+=1
            if condition_three(n,T,penalty)>minimum*T[1]:continue
            shape=tuple(x for x in part if x)
            nums={n//j:sum(ram(m,j)*T[m] for m in div) for j in div}
            check(all(v>=0 and v%n==0 for v in nums.values()),('Fourier',n,part,nums))
            check(sum(ram(m,0)*v for m,v in nums.items())==n*T[1],('degree',n,part))
            tested[shape]=min(nums.values())//n
            if sum(part)>(2 if n==231 else 3):
                check(min(nums.values())>=minimum*T[1],('minimum',n,part))
                equal.extend((shape,m) for m,v in nums.items() if v==minimum*T[1])
            else:small[shape]=(T[1],tuple(nums[m]//n for m in div))
        else:raise ArithmeticError(('no ray cutoff',n,w))
        prefixes[gap]+=1
    check(tested=={tuple(map(int,k)):v for k,v in EXCEPTIONS[n].items()},
          ('exception table',n,tested))
    expect={231:((3,3,2),3),225:((4,),15),165:((4,),165)}
    check(equal==[expect[n]],('attainment',n,equal))
    checks={231:(1233,16,69,62,1380),225:(2863,9,896,25,43008),165:(277,9,48,23,864)}
    check((len(W),max(prefixes),count,conditional,count*len(labels))==checks[n],
          ('ray totals',n,prefixes,count,conditional))
    if n==231:
        check(small=={():(1,(1,0,0,0,0,0,0,0)), (1,1):(153,(9,0,2,4,1,1,1,0)),
                      (2,):(170,(8,1,3,5,1,1,1,0))},'small multiplicity rows')
    print(n,'signed rays',len(W),'cutoffs',sorted(prefixes.items()),flush=True)
    print(n,'prefix weights',count,'Jacobi-Trudi',count*len(labels),'conditioned',conditional,
          'Fourier weights',len(tested),'numerators',len(tested)*len(div),flush=True)
    print(n,'sharp ratio',minimum,'at (partition, character order)',equal[0],flush=True)
    return len(W),count,len(tested),len(tested)*len(div)


def bezout(x,y):
    if not y:return abs(x),1 if x>=0 else -1,0
    q,r=divmod(x,y)
    g,a,b=bezout(y,r)
    return g,b,a-q*b


def reject_integer_system(constraints):
    """Prove emptiness using primitive directions and unimodular operations."""
    intervals={}
    for row,lo,hi in constraints:
        a=row[0]
        g=reduce(gcd, row[1:], 0)
        if g==0:
            if not lo<=a<=hi:return 1
            continue
        v=tuple(x//g for x in row[1:])
        lo,hi=-((a-lo)//g),(hi-a)//g
        if next(x for x in v if x)<0:
            v=tuple(-x for x in v)
            lo,hi=-hi,-lo
        if v in intervals:
            L,U=intervals[v]
            lo,hi=max(lo,L),min(hi,U)
        if lo>hi:return 1
        intervals[v]=(lo,hi)
    check(intervals,'surviving integer solution')
    rows=[(list(v),lo,hi) for v,(lo,hi) in intervals.items()]
    rows.sort(key=lambda r:r[2]-r[1])
    t,lo,hi=rows[0]
    # Reduce the first primitive direction to (1,0,...,0).
    i=next(j for j,b in enumerate(t) if b)
    for r,_,_ in rows:r[0],r[i]=r[i],r[0]
    for j in range(1,len(t)):
        x,y=t[0],t[j]
        if not y:continue
        g,a,b=bezout(x,y)
        check(a*x+b*y==g and x%g==y%g==0,'unimodular change')
        for r,_,_ in rows:
            r[0],r[j]=a*r[0]+b*r[j],(-y*r[0]+x*r[j])//g
    check(t==[1]+[0]*(len(t)-1),'primitive direction')
    return 1+sum(reject_integer_system([([z*r[0]]+r[1:],l,h)
                   for r,l,h in rows[1:]]) for z in range(lo,hi+1))


def rank_six():
    """All disjoint-prime aggregate rows in the rank-six sign model."""
    ps=(3,5,7)
    types=list(product((0,1),repeat=3))
    zero=(0,0,0)
    def single(j,x):
        return tuple(x if i==j else 0 for i in range(3))
    pairs=[t for t in product(range(7),range(4),range(3))
           if t.count(0)==1 and t[0]+2*t[1]+3*t[2]<=6 and t!=(2,2,0)]
    check(len(pairs)==9,'rank-six pair list')
    # Coordinate 0 is the constant term. Each pair has two variables.
    rows=[]
    for support in types:
        base=Counter({zero:1-sum(support)})
        for i,x in enumerate(support):
            if x:base[single(i,1)]+=1
        cols=[base]
        for t in pairs:
            j=t.index(0)
            rect={zero:1,t:1}
            for i,x in enumerate(t):
                if x:rect[single(i,x)]=-1
            fits=all(not x or support[i] for i,x in enumerate(t))
            cols.extend([rect if fits else {},
                         {v:c*ps[j] for v,c in rect.items()}
                         if fits and not support[j] else {}])
        rows.append(cols)
    constraints=[([r.get(zero,0) for r in cols],0,0)
                 for s,cols in zip(types,rows) if sum(s)>=2]
    def partitions(m,cap):
        if m==0:yield ()
        for i in range(min(m,cap),0,-1):
            for v in partitions(m-i,i):yield (i,)+v
    labels={t for cols in rows for r in cols for t in r}
    for m in range(2,6):
        for w in partitions(m,m):
            b=tuple(x+y for x,y in zip(w+(0,)*(6-len(w)),rho(6)))
            F={t:det([matrix(105,t)[i] for i in b]) for t in labels}
            check(F[zero]*orth(rho(6))==orth(b),'D6 dimension')
            traces=[[sum(c*F[t] for t,c in r.items()) for r in cols] for cols in rows]
            for a in types:
                mult=prod(p-1 for p,i in zip(ps,a) if i)
                factors=[prod(-1 if x else p-1 for p,x,y in zip(ps,a,s) if y) for s in types]
                nums=[sum(c*f for c,f in zip(col,factors)) for col in zip(*traces)]
                constraints.append((nums,0,105*(F[zero]//mult)))
    count=reject_integer_system(constraints)
    check((len(constraints),count)==(140,22),'rank-six elimination')
    print('D6 obstruction. Constraints',len(constraints),'elimination nodes',count,flush=True)



if __name__=='__main__':
    split_rows=verify_231()
    constants()
    discriminants()
    rank_six()
    extension_checks()
    stats=[weyl(231,split_rows)]
    for order in (225,165):
        certify_field(order)
        family_examples(order)
        stats.append(weyl(order,check_rows(order)))
    totals=tuple(map(sum,zip(*stats)))
    check(totals==(4373,1013,29,242),'certificate totals')
    print('Signed rays, prefix weights, full Fourier weights, numerators:',totals)
    print('All finite checks passed. The lattice and family arguments are mathematical.')
