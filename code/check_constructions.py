"""Exact, dependency-free finite examples for the message-complexity paper."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product


def least(pmf, gain, n):
    incidence = defaultdict(list)
    for (theta, row), mass in sorted(pmf.items()):
        assert mass > 0
        for i in range(n):
            incidence[i, row[i]].append((theta, row, mass))
    active, order = set(), []
    def numerator(v):
        i, unused = v
        return sum((p * gain(theta, i, sum((j, t) in active for j, t in enumerate(row) if j != i))
                    for theta, row, p in incidence[v]), Q(0))
    # Eligible types activate irreversibly. Sequential order is not imposed.
    while True:
        added = False
        for v in incidence:
            if v not in active and numerator(v) > 0:
                active.add(v)
                order.append(v)
                added = True
        if not added:
            break
    assert all(numerator(v) >= 0 if v in active else numerator(v) <= 0 for v in incidence)
    law = defaultdict(Q)
    for (theta, row), p in pmf.items():
        a = tuple(int((i,t) in active) for i,t in enumerate(row))
        law[theta, a] += p
    return dict(law), order, [len({t for j,t in incidence if j == i}) for i in range(n)]


def tv(x, y):
    return sum((abs(x.get(k,0)-y.get(k,0)) for k in x.keys() | y.keys()), Q(0))/2


def check_prior(pmf, prior):
    out = defaultdict(Q)
    for (theta, _), mass in pmf.items():
        out[theta] += mass
    assert dict(out) == prior


def gain_alternating(rho, cold):
    return lambda theta,i,k: Q(1) if theta == 'G' else -cold if theta == 'C' else rho if k else Q(-1)


def path(K, rho, lam, p, q, c, cold, s_override=None, q_override=None):
    gain = gain_alternating(rho,cold)
    T=2*(K-1)
    path_mass=q if q_override is None else q_override
    xs=[]
    for j in range(T-1):
        xs.append(lam*((1 if j<2 else 0)+rho*(xs[-1] if xs else 0)))
    s=path_mass/sum(xs) if s_override is None else s_override
    if s_override is not None:
        xs = [x*(path_mass/s)/sum(xs) for x in xs]
    assert 0<s<=p
    pmf=defaultdict(Q)
    for j,x in enumerate(xs):
        row=(j+1,j+2) if j%2==0 else (j+2,j+1)
        pmf['B',row]+=s*x
    pmf['G',(1,2)]+=s
    if p>s: pmf['G',(0,0)]+=p-s
    if q>path_mass: pmf['B',(0,0)]+=q-path_mass
    pmf['C',(0,0)]+=c
    check_prior(pmf,{'G':p,'B':q,'C':c})
    law, order, alph = least(pmf,gain,2)
    assert len(order)==T and max(alph)==K
    assert law['B',(1,1)]==path_mass and law.get(('G',(1,1)),Q(0))==s
    return law, s


def check_path():
    checks=0
    for p,q,c,cold in [(Q(1,4),Q(1,2),Q(1,4),Q(1)),(Q(1,3),Q(1,3),Q(1,3),Q(2))]:
        target={('G',(0,0)):p, ('C',(0,0)):c, ('B',(1,1)):q}
        for rho in [Q(1,4),Q(1,2),Q(1),Q(3,2),Q(2)]:
            for K in range(3,13):
                T = 2*K-2
                psi=1+(1+rho)*sum(rho**j for j in range(T-2))
                bound=q/psi
                lam=1-Q(1,10000*T*T)
                result,s=path(K,rho,lam,p,q,c,cold)
                assert tv(result,target)==s
                assert bound<s<bound*Q(101,100)
                checks+=1
    out,_=path(3,Q(1),Q(99,100),Q(1,4),Q(1,2),Q(1,4),Q(1),
               s_override=Q(1,4),q_override=Q(1,4))
    assert sum(x for (_,a),x in out.items() if a==(1,1))==Q(1,2)
    print("Path and true least-equilibrium checks:",checks)
    print("Unconditional control: exact half high, state/action target not exact")


def add(dst,key,mass):
    if mass: dst[key]+=mass


def revealed(prior,gain,n):
    P={}
    for theta,prob in prior.items():
        path=[]
        while True:
            opts=[i for i in range(n) if i not in path and gain(theta,i,len(path))>0]
            if not opts: break
            path.append(opts[0])
        P[theta,tuple(path)]=prob
    return P


def compile_case(n,rho,delta,mode):
    prior={'G':Q(1,4),'C':Q(1,4),'B':Q(1,2)}
    gain=lambda s,i,k: Q(1) if s=='G' else Q(-1) if s=='C' else -1+(rho+1)*Q(k,n-1)
    D=max(abs(gain(theta,i,k)) for theta in prior for i in range(n) for k in range(n))
    m=min(gain('G',i,0) for i in range(n))
    p=prior['G']
    target={('G',(0,)*n):p,('C',(0,)*n):prior['C'],('B',(1,)*n):prior['B']}
    weak={('G',()):p,('C',()):prior['C']}
    orders=list(permutations(range(n)))
    for a in orders: weak['B',a]=prior['B']/len(orders)
    ref=revealed(prior,gain,n)
    mix=defaultdict(Q)
    for e,v in weak.items(): add(mix,e,(1-delta)*v)
    for e,v in ref.items(): add(mix,e,delta*v)
    seed=delta*p*m/(2*D)
    residual=dict(mix)
    residual['G',tuple(range(n))]-=seed
    sig=[]
    for i in range(n):
        numerator=sum(w*gain(s,i,a.index(i)) for (s,a),w in residual.items() if i in a)
        m_act=sum(w for (s,a),w in residual.items() if i in a)
        assert numerator>0
        sig.append(numerator/m_act)
    # Each mode implements the same exact perturbation, not an altered prior.
    if mode=='cyclic':
        L=max(n,int(D*(n-1)/(seed*m))+1)
        weights=[Q(1,L)]*L
        bnd=list(range(1,n))
        label=lambda z,r: 1+(z+r-1)%L
    else:
        sigma=min(sig); r=1+sigma/(4*n*D); J=n
        while True:
            ww=[r**min(z,2*J-z) for z in range(2*J+1)]
            Z=sum(ww)
            if Z>2*(n-1)*D*r**(n-1)/(seed*m): break
            J+=1
        weights=[w/Z for w in ww]
        bnd=list(range(1,n))+list(range(2*J+2,2*J+n+1))
        L=2*J+n
        label=lambda z,r:z+r
    full=defaultdict(Q)
    for (s,a),mass in residual.items():
        for z,w in enumerate(weights):
            row=[0]*n
            for rank,i in enumerate(a,1): row[i]=label(z,rank)
            add(full,(s,tuple(row)),mass*w)
    for x in bnd: add(full,('G',(x,)*n),seed/len(bnd))
    check_prior(full,prior)
    got,order,K=least(full,gain,n)
    want=defaultdict(Q)
    for (s,a),mass in mix.items(): add(want,(s,tuple(int(i in a) for i in range(n))),mass)
    assert got==dict(want)
    assert max(K)<=L+1 and tv(got,target)<=delta
    print(mode,n,str(rho),str(delta),max(K),str(tv(got,target)))


if __name__=="__main__":
    check_path()
    for test in [(2,Q(1),Q(1,3),'cyclic'),(3,Q(1),Q(1,3),'cyclic'),
                 (2,Q(2),Q(1,4),'tent'),(3,Q(3,2),Q(1,2),'tent')]:
        compile_case(*test)
