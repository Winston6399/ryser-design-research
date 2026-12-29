"""Exact support bounds, Dyck-path error bounds and comparisons at plane margins."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, factorial, isqrt, prod
import json
from pathlib import Path

from dense_gap_supports import canonical, prune, support_catalog, transpose


def identify(rows,i,j):
    return tuple(m | rows[j] if h==i else m for h,m in enumerate(rows) if h!=j)


@cache
def bound(rows,k):
    """Return u,v for |hom_A-hom_P| <= M*u+v, independently of M."""
    core, h = prune(rows)
    if not core:
        return 0,0
    if h:
        a,b = bound(core,k)
        return k**h*a,k**h*b
    cols=transpose(core)
    v=len(core)+len(cols)
    if all(x.bit_count()==2 for x in core+cols):
        return 4*comb(v//2,2)*k**(v-4),0
    for i,j in combinations(range(len(core)),2):
        common=core[i]&core[j]
        if common.bit_count()>=2:
            a,b=[u for u in range(len(cols)) if common>>u&1][:2]
            merge_rows=identify(core,i,j)
            merge_cols=transpose(identify(cols,a,b))
            both=transpose(identify(transpose(merge_rows),a,b))
            U,V=4*k**(v-4),0
            for g in [merge_rows,merge_cols,both]:
                u,w=bound(canonical(tuple(sorted(g))),k)
                U+=u
                V+=w
            return U,V
    # A cycle extended to a spanning unicyclic graph. Its length is <=v.
    return 4*comb(v//2,2)*k**(v-4),4*k**v


def coefficient_bound(catalog,j,k):
    """Signed coefficient difference >= M*F_j(k)-V_j(k)."""
    lower=Q(0)
    overhead=Q(0)
    for (core,leaves),w in catalog.items():
        if not core:
            continue
        c=(-1)**j*w*k**leaves
        if core==(3,3):
            lower+=4*c
            continue
        if c>=0 and all(m.bit_count()==2 for m in core+transpose(core)):
            continue
        u,v=bound(core,k)
        lower-=abs(c)*u
        overhead+=abs(c)*v
    return lower,overhead


def forward_differences(values):
    result=[]
    while values:
        result.append(values[0])
        values=[b-a for a,b in zip(values,values[1:])]
    return result


def moment_certificate(catalogs,K):
    rows=[]
    for j in range(4,len(catalogs)):
        # Square contractions reduce the number of vertices; u has degree <=j-4.
        bounds=[coefficient_bound(catalogs[j],j,k) for k in range(K,K+j-2)]
        diffs=forward_differences([v[0] for v in bounds])
        assert diffs[-1]==0
        rows.append((j,diffs[:-1],bounds[0][1]))
    return rows


def decay(k,j):
    """k^j/(n-4)_(j-4); factorized for the monotonicity argument."""
    n=k*k-k+1
    v=Q(k**j)
    for i in range(4,j):
        v/=n-i
    return v


def dyck_count(j):
    return sum(comb(2*j,j-L) for L in range(6,j+1,2))


@cache
def marked_walks(k,last):
    """Half the upper bound for both sides is already incorporated in the n roots."""
    levels=[(1,0)]
    n=k*k-k+1
    out=[Q(0)]
    for step in range(1,2*last+1):
        nxt=[[0,0] for _ in range(len(levels)+1)]
        for height,(ways,marks) in enumerate(levels):
            if height:
                nxt[height-1][0]+=ways
                nxt[height-1][1]+=marks
            weight=k-1 if height else k
            eligible=max(0,(height+1-4)//2)
            nxt[height+1][0]+=weight*ways
            nxt[height+1][1]+=weight*(marks+eligible*ways)
        levels=nxt
        if step%2==0:
            out.append(Q(n*levels[0][1],(k-1)**2))
    return out


def shifted_case(catalogs,k,M,T,U,N,H):
    n=k*k-k+1
    R=4*(k-1)
    s=n*k//(U-k)
    shape=n-3+s
    upper=sum(Q(U**i,factorial(i)) for i in range(shape))*Q(1000,2718)**U
    Z=1-upper-poisson_upper(shape,T)
    assert Z>0 and T>R and U>T and N-4<shape
    def inverse(a):
        return 1/(Z*prod(shape-i for i in range(1,a+1)))
    contributions=[]
    for j in range(4,len(catalogs)):
        f,v=coefficient_bound(catalogs[j],j,k)
        c=f-v/M
        contributions.append(c/(n+T+1)**(j-4) if c>=0 else c*inverse(j-4))
    walks=marked_walks(k,H)
    finite=sum(walks[j]*inverse(j-4)/j for j in range(len(catalogs),N))/M
    folded=sum(walks[j]/(j*T**(j-N)) for j in range(N,H))
    folded+=Q(n*R**H,H*T**(H-N))/(1-Q(R,T))
    rem=folded*inverse(N-4)/M
    relative_gamma=Q(factorial(n)*T**s,factorial(shape-1))
    near=relative_gamma*poisson_upper(n+1,T)/Z
    return sum(contributions),finite,rem,(near+root_interval(k))/M


def tail_budget(k,M,start,stop):
    # n*k*(k-1)^(L-3) <= k^L, L>=6. T=5k.
    finite=sum(decay(k,j)*dyck_count(j)/(M*j) for j in range(start,stop))
    rest=5*4**stop*decay(k,stop)/(M*stop)
    return finite+rest


def poisson_upper(shape,x):
    return (Q(1000,2718)**(x//1) * Q(x**shape,factorial(shape))
            / (1-Q(x,shape+1)))


def root_interval(k):
    n=k*k-k+1
    R=4*(k-1)
    qmin=(1-Q(R,n))**((n*k+R-1)//R)
    e=Q(2719,1000)
    small=2*n**4*e*(e*Q(1415*k,1000*n))**n/qmin
    split=Q(7*R,8)
    def rms(t):
        return 1-2*k/t+k*(2*k-1)/t**2
    factor=max(rms(Q(R,2)),rms(split))**(n//2)
    exponent=Q(n*k,R)+Q(n*k*(2*k-1),2*R**2)
    gamma_scale=2*factorial(n)*e**(n+1)/(n**(n-4)*qmin)
    middle=gamma_scale*(factor*poisson_upper(n+1,split)
                        +Q(1000,2718)**(exponent//1)*poisson_upper(n+1,R))
    return small+middle


def phi(k,j):
    n=k*k-k+1
    return prod(n-i for i in range(4,j))


def crosscheck(catalogs):
    import check_dense_design_gap as first
    common = []
    for j in range(1,10):
        expected = {}
        for (leaves,cols),weight in first.coefficient_catalog(j).items():
            core = canonical(tuple(sorted(transpose(cols)))) if cols else ()
            expected[core,leaves] = Q(weight,factorial(j))
        assert expected == catalogs[j]
        common.append(len(expected))
    verified = []
    for n, shifts in [(7,(0,1,3)),(7,(0,1,2)),(7,(0,1,2,3)),(11,(1,3,4,5,9))]:
        rows = first.cyclic(n,shifts)
        degree = len(shifts)
        counts = first.matching_counts(rows)+[0]*12
        derivative = [0]
        hom = cache(lambda core: first.core_hom(rows,transpose(core)) if core else n)
        for j in range(1,12):
            derivative.append(j*counts[j]-sum(derivative[i]*counts[j-i] for i in range(1,j)))
            actual = sum(w*degree**leaves*hom(core) for (core,leaves),w in catalogs[j].items())
            assert j*actual == derivative[j]
        verified.append(dict(n=n,degree=degree,shifts=shifts,derivative=derivative[1:]))
    plane_walk_checks=[]
    for n,shifts in [(7,(0,1,3)),(13,(0,1,3,9))]:
        rows=first.cyclic(n,shifts)
        k=len(shifts)
        assert all((a&b).bit_count()==1 for a,b in combinations(rows,2))
        r=first.matching_counts(rows)+[0]*31
        # Independent Catalan decomposition into excursions from the root.
        returns=[1]
        powers=[0]
        upper=marked_walks(k,30)
        for j in range(1,31):
            returns.append(sum(k*(k-1)**(l-1)*comb(2*l-2,l-1)//l*returns[j-l]
                               for l in range(1,j+1)))
            powers.append((-1)**(j+1)*j*r[j]
                          -sum((-1)**i*r[i]*powers[j-i] for i in range(1,j)))
            deficit=n*returns[j]-powers[j]
            assert 0<=deficit<=upper[j]
            if j<=6:
                assert deficit==upper[j] if j<6 else deficit>0
        plane_walk_checks.append(dict(n=n,degree=k,last_moment=30,deficit_at_30=deficit))
    return dict(partition_term_counts=common,independent_matching_DP=verified,
                marked_walk_checks=plane_walk_checks)


def main():
    root = Path(__file__).resolve().parents[1]
    catalogs = support_catalog(11)
    exact = [[[list(c),h,str(v)] for (c,h),v in sorted(layer.items()) if v] for layer in catalogs]
    assert exact == json.loads((root/'results/dense-gap-supports-stage102.json').read_text(encoding='utf8'))
    check = crosscheck(catalogs)
    small = []
    for k in range(8,32):
        M = k+1-isqrt(4*k)
        n = k*k-k+1
        T = 29 if k==8 else 4*k
        H = 260 if k==8 else 90
        values = shifted_case(catalogs,k,M,T,n+2*k,32,H)
        margin = values[0]-sum(values[1:])
        assert margin>Q(1,50)
        # Directed rounding: numerator lower bound and three loss upper bounds.
        scale=1000000
        rounded=[values[0]*scale//1, *[-((-v*scale)//1) for v in values[1:]]]
        small.append(dict(k=k,M_min=M,T=T,U=n+2*k,N=32,H=H,
                          lower_and_loss_bounds_in_millionths=rounded))
    K=32
    M=K+1-isqrt(4*K)
    rows=moment_certificate(catalogs,K)
    assert all(min(diffs)>=0 for j,diffs,v in rows)
    overhead=sum(v/(M*phi(K,j)) for j,diffs,v in rows)
    assert all(v==0 for j,diffs,v in rows if j<=8)
    tail=tail_budget(K,M,12,24)
    assert 6*993**4*Q(3,5)**993 < Q(1,1000)
    assert overhead+tail+Q(1,1000)<Q(1,10)
    report=dict(support_terms=[len(x) for x in catalogs[1:]],validation=check,
                finite_degrees=small,unbounded_degrees=dict(
                    starts_at=K,positive_forward_differences={j:list(map(str,d)) for j,d,v in rows},
                    normalized_overhead=str(overhead),normalized_tail=str(tail),
                    margin_lower_bound="9/10"))
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
