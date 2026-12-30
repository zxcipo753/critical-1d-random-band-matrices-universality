#!/usr/bin/env python3
"""Finite, deterministic tests for the critical band matrix manuscript. No data, network, or third-party packages.
The probabilistic bounds, limit passages and external theorem inputs are not certified by this code.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
from collections import Counter


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


class Z:
    """Complex rational."""
    def __init__(self, x=0, y=0):
        if isinstance(x, Z):
            self.x, self.y = x.x, x.y
        else:
            self.x, self.y = F(x), F(y)

    def __add__(self, b):
        b = Z(b)
        return Z(self.x+b.x, self.y+b.y)

    __radd__ = __add__

    def __neg__(self):
        return Z(-self.x, -self.y)

    def __sub__(self, b):
        return self + (-Z(b))

    def __rsub__(self, b):
        return Z(b) + (-self)

    def __mul__(self, b):
        b = Z(b)
        return Z(self.x*b.x-self.y*b.y, self.y*b.x+self.x*b.y)

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = Z(b)
        return self*b.bar()*Z(1/(b.x*b.x+b.y*b.y))

    def __eq__(self, b):
        b = Z(b)
        return self.x == b.x and self.y == b.y

    def bar(self):
        return Z(self.x, -self.y)

    def __repr__(self):
        return '(' + str(self.x) + ',' + str(self.y) + ')'


ii = Z(0, 1)


def finite():
    # Directed walks. Use numerator units of 1/(4W), pairings for the
    # Gaussian and finite phase sums by the four-element character table.
    # The fourth roots have average character 1 exactly at multiples of 4.
    phase = {(p, q): int((p-q) % 4 == 0)
             for p in range(5) for q in range(5)}
    for W in range(1, 5):
        N = 4*W
        a = [[(2, 1, 0, 1)[(i//W-j//W) % 4] for j in range(N)] for i in range(N)]
        mat = [[0]*N for _ in range(N)]
        for i, j, k, l in product(range(N), repeat=4):
            arcs = [(i,j), (j,k), (k,l), (l,i)]
            if any(not a[u][v] for u,v in arcs):
                continue
            cnt = Counter(arcs)
            g = h = 1
            for u,v in {(min(x,y), max(x,y)) for x,y in arcs}:
                p = cnt[u,v]
                q = cnt[v,u] if u != v else 0
                if (p+q) % 2:
                    g = h = 0
                    break
                weight = a[u][v]**((p+q)//2)
                if u == v:
                    g *= factorial(p)//(factorial(p//2)*2**(p//2))*weight
                    h *= weight
                else:
                    g *= factorial(p)*int(p == q)*weight
                    h *= phase[p,q]*weight
            mat[i][j] += g-h
        check(all(mat[i][j] == (1+(i == j))*a[i][j]**2
                  for i,j in product(range(N), repeat=2)), 'four-step tensor')
        def bil(q,r):
            return sum(F(mat[i][j]*q[i]*r[j], N*(4*W)**2)
                       for i,j in product(range(N), repeat=2))
        flat = [1]*N
        alt = [(-1)**(i//W) for i in range(N)]
        other = [F([2,-1,0,1][i//W],2) for i in range(N)]
        for q,r in [(alt,alt),(alt,other),(other,other)]:
            pol = sum(x*y*bil([1+x*b for b in q],[1+y*b for b in r])
                      for x,y in product([-1,1],repeat=2))/4
            check(pol == bil(q,r),'positive polarization')
        check(bil(flat,flat)==F(3,8*W)+F(1,4*W**2),'flat')
        check(bil(alt,alt)==F(1,8*W)+F(1,4*W**2),'alternating')
        print('W',W,'flat',bil(flat,flat),'alternating',bil(alt,alt))
    m = [F(9,25),F(16,25)]
    check(sum(m)==1 and sum(x*x for x in m)==F(337,625),'mark collision')
    law = [(Z(2),1), (Z(-1),2), (ii,3), (-ii,3), (Z(0),3)]
    for f,t in [(lambda x: x,0),(lambda x:x*x,0),(lambda x:x*x.bar(),1),
                (lambda x:x*x*x.bar(),F(1,2))]:
        check(sum(n*f(x) for x,n in law)==12*t,'unmatched third')
    print('Mark mass 1 and squared mass sum 337/625. Mixed third moment 1/2.')


def eye(n):
    return [[Z(i==j) for j in range(n)] for i in range(n)]


def star(a):
    return [[Z(x).bar() for x in row] for row in zip(*a)]


def sm(c,a):
    return [[c*x for x in row] for row in a]


def add(a,*more):
    for b in more:
        check(len(a)==len(b) and len(a[0])==len(b[0]), 'sum sizes')
        a = [[x+y for x,y in zip(q,r)] for q,r in zip(a,b)]
    return a


def sub(a,b):
    return add(a,sm(-1,b))


def mul(a,*more):
    for b in more:
        check(len(a[0])==len(b), 'product sizes')
        a = [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    return a


def inv(a):
    n = len(a)
    b = [list(map(Z,row))+e for row,e in zip(a,eye(n))]
    for i in range(n):
        j = next(k for k in range(i,n) if b[k][i]!=0)
        b[i], b[j] = b[j], b[i]
        b[i] = [x/b[i][i] for x in b[i]]
        for k in range(n):
            if k!=i:
                b[k] = [x-b[k][i]*y for x,y in zip(b[k],b[i])]
    return [row[n:] for row in b]


def block(a,b,c,d):
    return [x+y for x,y in zip(a,b)] + [x+y for x,y in zip(c,d)]


def cut(a,i,j,m=2,n=2):
    return [r[j:j+n] for r in a[i:i+m]]


def test_layer():
    # b=1/4, E=6/5, s=4/5. Both resolvent signs occur.
    a = Z(F(-3,5),F(-4,5))
    E,b = F(6,5),F(1,4)
    c = 1-2*b
    z = -E-(1-b)*a
    check(a*(z-b*a)==1,'lead')
    eta = z.y
    I = eye(2)
    O = sm(0,I)
    A = [[2,1-ii],[1+ii,-1]]
    B = [[1+ii,2],[ii,1-ii]]
    C = [[2,ii],[1-ii,3]]
    Hf = [[-2,ii],[-ii,1]]
    Hn = [[1,2-ii],[2+ii,2]]
    Kf = add(Hf,sm(z,I))
    Kn = add(Hn,sm(z,I))
    X = sub(mul(star(C),inv(Kf),C),Hn)
    K = sub(sm(z,I),X)
    R = inv(K)
    old = inv(block(Kf,C,star(C),Kn))
    scatter = sub(eye(4),sm(2*ii*eta,old))
    check(mul(scatter,star(scatter))==eye(4),'unitarity')
    D,U,V,S = [cut(scatter,x,y) for x,y in [(0,0),(0,2),(2,0),(2,2)]]
    check(cut(old,2,2)==R,'input')
    G = inv(block(sub(sub(A,sm(E,I)),X),B,star(B),sm(z,I)))
    L = mul(K,cut(G,0,2))
    Lh = mul(cut(G,2,0),K)
    delta = sub(mul(K,cut(G,0,0),K),K)
    gamma = Z(-1)/(2*ii*eta)
    full = inv(block(block(Kf,C,star(C),add(A,Hn,sm(-E,I))),O+B,
                     star(O+B),sm(z,I)))
    new = sub(eye(4),sm(2*ii*eta,block(cut(full,0,0),cut(full,0,4),
                                          cut(full,4,0),cut(full,4,4))))
    predict = block(add(D,sm(gamma,mul(U,delta,V))),mul(U,L),
                    mul(Lh,V),sub(I,sm(2*ii*eta,cut(G,2,2))))
    check(new==predict,'one-layer scattering')
    n = sm(gamma,delta)
    check(mul(L,star(L))==add(I,mul(n,S),star(mul(n,S)),
          sm(-1,mul(n,sub(I,mul(S,star(S))),star(n)))),'Ward forward')
    check(mul(star(Lh),Lh)==add(I,mul(S,n),star(mul(S,n)),
          sm(-1,mul(star(n),sub(I,mul(star(S),S)),n))),'Ward reverse')
    # Joint closure (10.2). Physical path = one block, attached to two endpoints.
    H = [[1,ii],[-ii,-2]]
    J = [[1+ii,2],[1-ii,3*ii]]
    CP = star(B+C)
    X = mul(star(CP),inv(H),CP)
    w = mul(star(CP),inv(H),J)
    K = sub(sm(z,eye(4)),X)
    R = inv(K)
    Y = mul(star(R),w)
    kp = add(mul(star(J),inv(H),J),mul(star(w),R,w))
    check(sub(kp,star(kp))==sm(-2*ii*eta,mul(star(Y),Y)),'probe Gram')
    end = block(sub(A,sm(E,I)),O,O,sub(Hf,sm(E,I)))
    middle = Hn
    bond = C+star(B)
    dc = sub(end,X)
    tc = sm(-1,mul(inv(dc),bond))
    f = add(sm(-E,I),mul(star(bond),tc))
    p = mul(star(tc),star(K),Y)
    g = inv(block(dc,bond,star(bond),sm(-E-c*a,I)))
    l = mul(K,cut(g,0,4,4,2))
    mm = inv(sub(f,sm(c*a,I)))
    check(mul(star(p),star(mm),mm,p)==mul(star(Y),l,star(l),Y),'relative frame')
    alt = add(kp,mul(star(Y),K,sub(cut(g,0,0,4,4),R),star(K),Y),
              mul(star(p),sub(inv(add(f,middle)),mm),p))
    ffull = block(block(H,CP,star(CP),end),O+bond,star(O+bond),
                  sub(middle,sm(E,I)))
    check(alt==mul(star(J),cut(inv(ffull),0,0),J),'physical closure')
    port = inv(block(inv(old),J+O,star(J+O),sm(ii,I)))
    check(cut(port,4,4)==inv(sub(sm(ii,I),mul(star(J),cut(old,0,0),J))),
          'joint tag Cayley transform')
    # Matched ports in (8.5), masses with rational square roots.
    s = -a.y
    root = diag([F(2,3), F(5,4)])
    mass = mul(root,root)
    ktag = mul(star(J),cut(old,0,0),J)
    z = sub(I,sm(2*ii*s,mul(root,inv(sub(sm(a.bar(),mass),ktag)),root)))
    centered = sm(ii,sub(mass,sm(2,mul(root,inv(sub(I,z)),root))))
    check(sm(s,centered)==sub(ktag,sm(a.x,mass)), 'matched probe normalization')
    check(sub(I,sm(2*ii*s,mul(root,inv(sm(a.bar()-a,mass)),root)))==O,
          'matched birth at zero')
    scalar = Z(F(2,5),F(-1,3))
    cayley = ii-2*ii/(1-scalar)
    check(-cayley.y == (1-scalar*scalar.bar())/((1-scalar)*(1-scalar.bar())),
          'single tag density ratio')
    print('Exact noncommuting layer, two Ward identities, matched tags and ring closure passed.')


def trace(a):
    return sum(r[k] for k,r in enumerate(a))


def diag(d):
    return [[Z(v if i==j else 0) for j in range(len(d))] for i,v in enumerate(d)]


def test_generator(chi):
    # Formal Brownian increment D+e A. Average the coefficients of e and e^2.
    # Use all real / imaginary matrix units with half weight, i.e. E|B_ij|^2=1.
    for ranks in [[(3,4,5)],[(3,4,5),(5,12,13)],[(0,1,1),(4,3,5),(8,15,17)]]:
        d = len(ranks)
        I,O = eye(d),sm(0,eye(d))
        D = diag([F(a,c) for a,b,c in ranks])
        root = diag([F(b,c) for a,b,c in ranks])
        T = mul(root,root)
        check(T==sub(I,mul(star(D),D)),'defects')
        ps = [Z(d)]
        cur = I
        for j in range(1,10):
            cur = mul(cur,T)
            ps.append(trace(cur))
        dr = [Z() for _ in range(5)]
        cov = [[Z() for _ in range(5)] for _ in range(5)]
        for i,j,h in product(range(d),range(d),[Z(1),ii]):
            B = sm(0,I)
            B[i][j] = h
            if chi:
                # Symmetric complex Brownian matrix. At i=j include two
                # copies of each direction to double the variance.
                if i > j:
                    continue
                B[j][i] = h
            weight = F(1) if chi and i == j else F(1,2)
            A = mul(root,B,root)
            X = sm(-1,add(mul(star(A),D),mul(star(D),A)))
            Y = sm(-1,mul(star(A),A))
            f0,f1,f2 = I,O,O
            df = [Z()]
            for k in range(1,5):
                f0,f1,f2 = (mul(f0,T),add(mul(f1,T),mul(f0,X)),
                    add(mul(f2,T),mul(f1,X),mul(f0,Y)))
                df.append(trace(f1))
                dr[k] += trace(f2)*weight
            for k,l in product(range(1,5),repeat=2):
                cov[k][l] += df[k]*df[l]*weight
        for k in range(1,5):
            expected = -k*ps[1]*ps[k]+k*sum(ps[r]*ps[k-r]-ps[r+1]*ps[k-r]
                                                  for r in range(1,k))
            expected += chi*(k*(k-1)*ps[k]-k*k*ps[k+1])
            check(dr[k]==expected,'drift (7.1)')
            for l in range(1,5):
                check(cov[k][l]==2*(1+chi)*k*l*(ps[k+l]-ps[k+l+1]),'bracket (7.1)')
    print('beta', 2-chi, 'transmission generator passed in ranks 1, 2, 3 through powers 1 to 4.')



def exponents():
    # Bounds in powers of d. The inequalities checked here are algebraic only.
    t,m,ell = F(-3,4),F(1,40),F(-39,40)
    check(1+ell==m,'bin population')
    osc = 1-t+m+ell+max(ell,(t+m-1)/2)
    check(osc==-F(1,16),'orbit oscillation')
    check(max(osc/2,-F(1,250),-m,-F(9,1000))<0,'fixed-window frame')
    check(F(-7,8)+F(1,16)<t<2*F(-1,8)-F(1,16),'fixed energy DBM times')
    check(F(1,8)<F(1,4)<F(1,3),'dyadic amplification')
    check(2*F(1,100)-F(1,16)<0,'transient loss')
    check(F(1,4)-F(1,2)+F(1,32)<-F(1,8),'piecewise drift')
    check(t+F(8,100)<0,'diagonal addition')
    check(F(9,8)-1==F(1,8) and F(7,8)-F(1,2)==F(3,8),'singular split')
    check(-F(3,2)+F(3,8)+1==-F(1,8),'accumulated third')
    for k in range(3,12):
        check(t+2-F(k,2)+F(k,25)<0,'OU removal')
    # Local-law moment estimates. Check both endpoints of y=d^(-a).
    for j in range(3,33):
        for a in (0,1):
            psi = F(a-1,2)
            for k in range(j):
                e = (1+F(a,2) if k<=j-3 else
                     F(1,2)+a if k==j-2 else F(3*a,2))
                check(e-F(j,2)<=(k+1)*psi,'cumulant count')
    check(F(1,2)+1==F(3,2),'mixed-derivative exponent identity')
    print('Power bookkeeping passed, including the mixed-derivative exponent identity.')


def test_chains():
    # i=0, j=1. Compare each orientation to direct matrix-unit multiplication.
    g = [[Z(2,1), Z(1,3)], [Z(-1,2), Z(4,-1)]]
    p = [[Z(-1,1), Z(1)], [Z(1,2), Z(2)]]
    counts = {}
    for r in range(2,15):
        totals = Counter()
        for bits in product((0,1), repeat=r-1):
            row = 1
            factors = []
            for bit in bits:
                factors.append((row, bit))
                row = 1-bit
            off = sum(x!=y for x,y in factors)
            check(len(factors)==r-1, 'internal count')
            totals[row,off] += 1
            if r<=7:
                direct = g
                val = Z(1)
                for bit,(x,y) in zip(bits,factors):
                    unit = sm(0,eye(2))
                    unit[bit][1-bit] = Z(1)
                    direct = mul(direct,unit,g)
                    val *= g[x][y]
                check(mul(direct,p)[1] == sm(val,mul(g,p))[row],
                      'orientation evaluated as matrix units')
        check(totals[r%2,0]==1 and totals[1-r%2,0]==0,
              'all-diagonal alternating chain')
        check(sum(totals.values())==2**(r-1),'orientation total')
        counts[r]=totals
    check(counts[3]==Counter({(1,2):1,(1,0):1,(0,1):2}), 'r=3 gain')
    check(counts[4][0,0]==1, 'r=4 diagonal')
    print('Cumulant orientations through r=14; explicit matrix chains through r=7.')


def test_transpose_covariance():
    # Real symmetric atoms with diagonal variance doubled; contrast with
    # real and imaginary Hermitian unit directions in the circular case.
    G = [[Z(1,2),Z(-1,1),Z(3)], [Z(4),Z(0,-1),Z(-2,5)],
         [Z(1),Z(2,3),Z(0,1)]]
    S = [[F(1,3),F(1,6),F(1,7)], [F(1,6),F(1,2),F(1,5)],
         [F(1,7),F(1,5),F(1,4)]]
    for chi in (0,1):
        total = sm(0,eye(3))
        for i in range(3):
            for j in range(i,3):
                phases = [Z(1)] if chi or i==j else [Z(1),ii]
                for phase in phases:
                    h = sm(0,eye(3))
                    h[i][j] = phase
                    h[j][i] = phase.bar()
                    total = add(total,sm(S[i][j]*(1+chi*(i==j))/len(phases),
                                         mul(h,G,h)))
        calc = diag([sum(S[i][j]*G[j][j] for j in range(3)) for i in range(3)])
        for i,j in product(range(3),repeat=2):
            calc[i][j] += chi*S[i][j]*G[j][i]
        check(total==calc,'transpose covariance map (3.1)')
    print('Exact covariance maps checked, including the diagonal normalization.')


def test_leads():
    # Nonconstant imaginary parts. Use rational square roots.
    a, s = Z(F(-3,5),F(-4,5)), F(4,5)
    E = F(6,5)
    h = diag([F(9,16), F(16,25)])
    rh = diag([F(3,4), F(4,5)])
    hi = inv(rh)
    z = sub(sm(-E,eye(2)),sm(a,h))
    r4 = block(rh,sm(0,h),sm(0,h),rh)
    for cplx in [Z(0),ii]:
        A = [[2,1-cplx],[1+cplx,-1]]
        B = [[1+cplx,2],[0,1-cplx]]
        C = [[2,cplx],[1-cplx,3]]
        kf,kn = add(z,A),add(z,sm(-1,A))
        X = sub(mul(star(C),inv(kf),C),sm(-1,A))
        K = sub(z,X)
        R = inv(K)
        old = inv(block(kf,C,star(C),kn))
        def scatter(g):
            return sub(eye(4),sm(2*ii*s,mul(r4,g,r4)))
        S0 = scatter(old)
        D,U,V,S = [cut(S0,i,j) for i,j in [(0,0),(0,2),(2,0),(2,2)]]
        G = inv(block(sub(sub(A,sm(E,eye(2))),X),B,star(B),z))
        delta = mul(hi,sub(mul(K,cut(G,0,0),K),K),hi)
        L = mul(hi,K,cut(G,0,2),rh)
        Lh = mul(rh,cut(G,2,0),K,hi)
        O = sm(0,h)
        allg = inv(block(block(kf,C,star(C),sm(-E,eye(2))),O+B,star(O+B),z))
        exact = scatter(block(cut(allg,0,0),cut(allg,0,4),cut(allg,4,0),cut(allg,4,4)))
        predicted = block(add(D,sm(-Z(1)/(2*ii*s),mul(U,delta,V))),mul(U,L),
                          mul(Lh,V),sub(eye(2),sm(2*ii*s,mul(rh,cut(G,2,2),rh))))
        check(exact==predicted and mul(exact,star(exact))==eye(4),'variable leads')
        if cplx==0:
            check(exact==[list(r) for r in zip(*exact)], 'Takagi symmetry')
        defect = sub(eye(2),mul(S,star(S)))
        for i in range(2):
            ah = sum(R[i][j]*R[i][j].bar()*h[j][j] for j in range(2))
            check(1-ah==(R[i][i]-a).y/s+defect[i][i]/(4*s*s*h[i][i]), 'Ward')
        M = inv(sub(A,sm(a,h)))
        check(mul(M,h,star(M))==mul(star(M),h,M),'weighted imaginary identity')
        check(mul(M,star(M))!=mul(star(M),M),'nonnormal witness')
    print('Same nonconstant lead at both ends, reciprocity and nonnormal closure passed.')


def col(seq):
    return [[Z(z)] for z in seq]


def test_profile():
    # Exact scalar convolution profiles, including a disconnected support
    # outside the core. A0 and A1 are trial inputs for the Riccati identities.
    for weights in ([2,2,2], [7,5,3,1], [7,4,0,1], [4,1,3]):
        d = 2*len(weights)-1
        scale = 2*sum(weights)-weights[0]
        def prob(k):
            return F(weights[abs(k)],scale) if abs(k)<len(weights) else F(0)
        C = [[prob(i-j) for j in range(d)] for i in range(d)]
        B = [[prob(d+j-i) for j in range(d)] for i in range(d)]
        I = eye(d)
        one = col([1]*d)
        x = col(F(i,d) for i in range(d))
        h = sub(one,mul(star(B),one))
        check(add(mul(C,x),mul(B,add(x,one)),mul(star(B),sub(x,one)))==x,'harmonic')
        J = sum(B[i][j]*(1+x[j][0]-x[i][0]) for i,j in product(range(d),repeat=2))
        check(J==sum(F(k*k,d)*prob(k) for k in range(1,d)), 'cut flux')
        H = add(C,mul(B,star(B)))
        A0 = inv(diag([r[0] for r in h]))
        def P(A):
            return mul(inv(sub(I,mul(H,A))),B)
        def step(A):
            return add(I,mul(star(B),A,P(A)))
        A1=step(A0)
        check(mul(A1,h)==one and mul(P(A1),h)==h,'constant conservation')
        A2 = add(A1,sm(F(1,17),mul(x,star(one))))
        check(sub(step(A2),step(A0))==mul(star(P(star(A2))),sub(A2,A0),P(A0)),
              'two-sided Riccati difference, nonsymmetric')
        # Independent solve of the full top/bottom ladder.
        f = col([(-1)**i for i in range(d)])
        for phase in [Z(1),Z(F(-7,25),F(24,25))]:
            HH = add(C,sm(phase,mul(B,star(B))))
            transfer = sm(phase,mul(inv(sub(I,mul(HH,A1))),B))
            top = sub(I,mul(A1,C))
            G = inv(block(top,sm(-1,mul(A1,B)),sm(-phase,star(B)),I))
            src = col([0]*d)+sm(phase,f)
            sol = mul(G,src)
            calculated = add(mul(C,sol[:d]),mul(B,sol[d:]))
            check(calculated==mul(transfer,f),'eliminated response')
    print('Four convolution profiles including support zeros. Harmonic coordinates, response, cuts and Riccati differences passed.')


def test_stationary():
    # Construct an exact asymmetric forward kernel with a known positive
    # Riccati solution, then independently solve for the stationary row.
    d=3
    I=eye(d)
    one=col([1]*d)
    B=sm(F(1,100),[[1,1,2],[4,2,1],[3,4,1]])
    r,l=mul(B,one),mul(star(B),one)
    Kinv=add(diag([v[0] for v in r]),sm(F(1,10),sub(sm(d,I),mul(one,star(one)))))
    K=inv(Kinv)
    R=sub(I,mul(star(B),K,B))
    C=sub(R,Kinv)
    check(all(x.y==0 and x.x>0 for row in C for x in row),'positive C')
    check(add(mul(C,one),l,r)==one,'stochastic')
    h=sub(one,l)
    H=add(C,mul(B,star(B)))
    A=inv(R)
    P=mul(inv(sub(I,mul(H,A))),B)
    check(A==add(I,mul(star(B),A,P)),'exact fixed point')
    check(P==mul(R,K,B,A) and mul(P,h)==h, 'similarity')
    p=mul(inv(add(sub(I,star(P)),mul(one,star(h)))),one)
    check(mul(star(P),p)==p and mul(star(h),p)==[[Z(1)]], 'stationary normalization')
    W=mul(inv(sub(I,mul(H,A))),H)
    buck=add(C,B,star(B))
    x=mul(inv(add(sub(I,buck),mul(one,star(one)))),sub(r,l))
    check(add(mul(C,x),mul(B,add(x,one)),mul(star(B),sub(x,one)))==x,'corrector')
    J=sum(B[i][j]*(1+x[j][0]-x[i][0]) for i,j in product(range(d),repeat=2))
    check(mul(star(p),W,p)[0][0]*J==1,'inverse conductance')
    check(mul(star(p),R,K,R,p)==mul(star(p),W,p),'stationary compression')
    print('Exact nonconstant fixed point; stationary contraction times flux = 1.')


def test_entrance():
    from math import comb
    a=[F(0)]+[sum(F((-1)**j*comb(k-1,j),2*j+1) for j in range(k)) for k in range(1,25)]
    for k in range(2,25):
        rhs = k*(sum(a[r]*a[k-r] for r in range(1,k))-
                 sum(a[r+1]*a[k-r] for r in range(1,k-1)))
        check((2*k-1)*a[k]==rhs,'entrance recurrence')
    vals=[F(13,14), F(4,5), F(3,5), F(2,9)]
    for beta in (1,2):
        for x in vals:
            n=len(vals)
            norm=beta*n+2-beta
            standard = -x+2*x/norm*(1-x+F(beta,2)*sum(
                (x+y-2*x*y)/(x-y) for y in vals if x!=y))
            drift=-F(2,beta)*x*x+2*x*(1-x)*sum(y/(x-y) for y in vals if x!=y)
            check(standard*norm/beta == drift, 'DMPK time')
            smooth = -F(2,beta)*x*x - 2*(n-1)*x*(1-x)
            singular = 2*x*x*(1-x)*sum(1/(x-y) for y in vals if x != y)
            check(smooth + singular == drift, 'DMPK chamber drift split')
            check(F(4,norm)*x*x*(1-x)*norm/beta==2*(1+(beta==1))*x*x*(1-x),
                  'DMPK variance')
    print('Entrance integrals through k=24 and both normalizations of finite DMPK.')


def test_varying_cells():
    # No common invariant vector is inserted. The time step uses the current
    # probability, and the end weights change even on a single step.
    I,one=eye(2),col([1,1])
    O=sm(0,I)
    bonds=[sm(F(1,50),x) for x in [
        [[1,2],[4,1]], [[2,0],[5,3]], [[0,1],[3,1]], [[3,2],[1,4]]]]
    h=sub(one,mul(star(bonds[0]),one))
    A=inv(diag([z[0] for z in h]))
    pi=[[Z(F(1,2)),Z(F(1,2))]]
    rates=[]
    diagonal_blocks = []
    initial_A, initial_p = A, mul(pi, A)
    energy_terms = []
    for j,B in enumerate(bonds[1:]):
        hn=sub(one,mul(star(B),one))
        row=sub(h,mul(B,one))
        c=F(4+j,40)
        C=[[row[0][0]-c,Z(c)],[Z(c),row[1][0]-c]]
        check(mul(C,one)==row and h!=hn,'inhomogeneous row budget')
        diagonal_blocks.append(sub(inv(initial_A) if j == 0 else I, C))
        H=add(C,mul(B,star(B)))
        bound=inv(sub(I,mul(H,A)))
        P,W=mul(bound,B),mul(bound,H)
        Q=mul(inv(diag([r[0] for r in h])),P,diag([r[0] for r in hn]))
        check(mul(P,hn)==h and mul(Q,one)==one,'two different leads')
        # Full solution of the source equations with no bottom elimination.
        block_variance=block(C,B,star(B),O)
        propagator=block(A,O,O,I)
        response=inv(sub(eye(4),mul(propagator,block_variance)))
        check(cut(response,2,2)==add(I,mul(star(B),A,P)),'full output')
        full_scattering=mul(block_variance,response)
        check(cut(full_scattering,0,0)==W,'uneliminated source response')
        check(cut(full_scattering,0,2)==P,'full transfer')
        p=mul(pi,inv(diag([r[0] for r in h])))
        rate=mul(p,W,star(p))[0][0]
        check(rate.y==0 and rate.x>0,'finite clock positivity')
        rates.append(rate.x)
        R = inv(A)
        K = inv(sub(R,C))
        L = mul(K,B)
        sigma = mul(p,R)
        energy_terms.append(mul(sigma,K,star(sigma))[0][0])
        check(mul(L,one)==one, 'stochastic harmonic extension')
        A=cut(response,2,2)
        h=hn
        pi=mul(pi,Q)
        check(mul(A,h)==one and mul(pi,one)==[[Z(1)]],'changing conservation')
        pn = mul(pi,inv(diag([r[0] for r in hn])))
        check(mul(pn,inv(A))==mul(sigma,L), 'transport of source charge')
    check(len(set(rates))==3,'varying clock')
    # Independently solve the six-dimensional grounded network, leaving
    # the last (fourth) cell at potential zero.
    network = []
    for j in range(3):
        row_blocks = []
        for k in range(3):
            if j == k:
                part = diagonal_blocks[j]
            elif k == j+1:
                part = sm(-1,bonds[k])
            elif j == k+1:
                part = sm(-1,star(bonds[j]))
            else:
                part = O
            row_blocks.append(part)
        network.extend([sum((a[i] for a in row_blocks), []) for i in range(2)])
    gram = cut(inv(network),0,0)
    source = mul(initial_p,inv(initial_A))
    energy = mul(source,gram,star(source))[0][0]
    check(energy==sum(energy_terms), 'grounded energy via elimination')
    final_source = mul(pn,inv(A))
    endpoint = (mul(final_source,A,star(final_source))[0][0]
                - mul(source,initial_A,star(source))[0][0])
    check(energy + endpoint == sum(rates), 'clock telescoping')
    wired = mul(inv(gram),one)
    resistance = Z(1)/mul(star(one),wired)[0][0]
    wired = sm(resistance,wired)
    check(mul(star(wired),gram,star(source))==[[resistance]], 'wired reciprocity')
    print('Three changing cells. Full ladder, grounded energy and wired reciprocity passed.')


def test_real_closure():
    # Nonconstant, noncommuting leads in (10.1)-(10.2), real P.
    a=Z(F(-3,5),F(-4,5))
    s,E=F(4,5),F(6,5)
    h=diag([F(4,5),F(5,7),F(2,3)])
    v=diag([F(1,3),F(2,5)])
    Hpath=[[1,2],[2,-3]]
    C=[[1,0,1],[2,1,4]]
    J=[[1,-2],[2,1]]
    B=[[1,1],[-1,1],[3,2]]
    top=[[2,1,0],[1,3,1],[0,1,-1]]
    final=[[1,1],[1,2]]
    X=mul(star(C),inv(Hpath),C)
    w=mul(star(C),inv(Hpath),J)
    K=sub(sub(sm(-E,eye(3)),sm(a,h)),X)
    R=inv(K)
    Y=mul(star(R),w)
    kp=add(mul(star(J),inv(Hpath),J),mul(star(w),R,w))
    check(sub(kp,star(kp))==sm(-2*ii*s,mul(star(Y),h,Y)),'two weights (10.1)')
    dc=sub(top,X)
    tc=sm(-1,mul(inv(dc),B))
    f=add(sm(-E,eye(2)),mul(star(B),tc))
    p=mul(star(tc),w)
    check(all(z.y==0 for row in p for z in row),'real final frame')
    g=inv(block(dc,B,star(B),sub(sm(-E,eye(2)),sm(a,v))))
    mm=inv(sub(f,sm(a,v)))
    gm=mul(K,cut(g,0,3,3,2))
    check(mul(star(p),star(mm),v,mm,p)==mul(star(Y),gm,v,star(gm),Y),
          'relative gram with nonconstant weights')
    exact=block(block(Hpath,C,star(C),top),sm(0,eye(2))+B,
                star(sm(0,eye(2))+B),sub(final,sm(E,eye(2))))
    pred=add(kp,mul(star(Y),K,sub(cut(g,0,0,3,3),R),star(K),Y),
             mul(star(p),sub(inv(add(f,final)),mm),p))
    check(pred==mul(star(J),cut(inv(exact),0,0),J),'actual real closure (10.2)')
    middle = mul(star(Y),K,sub(cut(g,0,0,3,3),R),star(K),Y)
    gram = mul(star(p),star(mm),v,mm,p)
    check(sub(middle,star(middle)) == sm(2*ii*s,sub(mul(star(Y),h,Y),gram)),
          'exact terminal imaginary-part correction')
    unit=mul(R,star(K))
    check(mul(star(unit),unit)!=eye(3),'nonunitary endpoint product')
    print('Exact real closure, terminal Gram correction and nonunitary lead product checked.')



def test_source_polynomials():
    """Finite duality and residues for distinct, rational source spectra."""
    from math import comb, prod

    def gaussian_transform(coeffs, variance):
        # E p(x + sqrt(variance) Z), continued polynomially to -v.
        out = [F(0)] * len(coeffs)
        for k, c in enumerate(coeffs):
            for j in range(k // 2 + 1):
                moment = factorial(2*j) // (2**j * factorial(j))
                out[k-2*j] += c * comb(k, 2*j) * moment * variance**j
        return out

    def evaluate(coeffs, x):
        return sum(c*x**k for k, c in enumerate(coeffs))

    for d in range(1, 8):
        nodes = [F(i*i-5, i+2) for i in range(d)]
        for i, a in enumerate(nodes):
            poly = [F(1)]
            for b in nodes:
                if b != a:
                    poly = [(u-b*v)/(a-b)
                            for u, v in zip([0]+poly, poly+[0])]
            for v in (F(1, 3*d), F(5, 7*d)):
                dual = gaussian_transform(poly, -v)
                recovered = gaussian_transform(dual, v)
                for j, b in enumerate(nodes):
                    check(evaluate(recovered, b) == int(i == j),
                          'shifted Gaussian duality')
            for k in range(d+1):
                w = F(11+k)
                residue = prod(w-b for b in nodes) / (
                    (w-a) * prod(a-b for b in nodes if b != a))
                check(evaluate(poly, w) == residue, 'source residue')
    print('External source sizes 1 to 7. Gaussian duality and residues passed.')


if __name__ == '__main__':
    finite()
    test_chains()
    test_transpose_covariance()
    test_layer()
    test_leads()
    test_profile()
    test_stationary()
    test_varying_cells()
    test_real_closure()
    for chi in (0,1):
        test_generator(chi)
    test_entrance()
    test_source_polynomials()
    exponents()
    print('PASS. All checks are finite. No stochastic limits are certified.')

