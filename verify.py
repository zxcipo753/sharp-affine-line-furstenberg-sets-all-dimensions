#!/usr/bin/env python3
"""Finite checks for Sharp affine-line Furstenberg bounds in all dimensions.

The tests use the standard library and fixed seeds. Arithmetic is exact
except in the entropy calculations and the exponential tail check.
These finite examples do not certify the analytic estimates or the
passage to Hausdorff dimension.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, floor, fsum, gcd, log, log2
from random import Random

if not __debug__:
    raise RuntimeError("Use an interpreter with assertions enabled.")


def index_and_widths():
    # Scale s,t by D and gains by 2D for exact half-slopes.
    D = 12
    branches = transitions = 0
    for s in range(1, D + 1):
        def h(u):
            return min(2*u, s+u, 2*D)

        def g(t):
            j, u = divmod(t, 2*D)
            return 2*j*D + h(u)

        best = [0]
        for m in range(1, 15):
            prev, best = best, []
            for t in range(2*m*D+1):
                j, u = divmod(t, 2*D)
                a = max(0, min(D, t-D))
                b = t-a
                assert g(t) == t+min(u, s, 2*D-u)
                assert 0 <= g(t) <= min(2*m*D, 2*t, 2*b)
                assert g(t) == h(min(t, 2*D)) + g(max(0, t-2*D))
                if u == 0 and j:
                    assert g(t) == 2*(j-1)*D+h(2*D)
                if s == D:
                    assert g(t) == 2*j*D+2*min(u,D)
                # Independent minimization over every possible row split.
                lo, hi = max(0, t-len(prev)+1), min(2*D, t)
                best.append(min(prev[t-v]+h(v) for v in range(lo,hi+1)))
                assert best[-1] == g(t)
                branches += 1
                transitions += hi-lo+1

    cap = wrong = algebra = 0
    for t in range(1, 16*D+1):
        a = max(0, min(D, t-D))
        b = t-a
        for k in (1, 5, 11, 17, 23):
            for w in range(k+1):  # depths, w is the narrow side
                for r in range(w+1):
                    assert a*w+b*r >= D*(w+r) - max(2*D-t,0)*k
                    for p in range(k+1):  # independent cap depth
                        lhs = a*max(w,p)+b*max(r,p)
                        rhs = D*(w+r)+(t-2*D)*p
                        if t >= 2*D:
                            assert lhs >= rhs
                        else:
                            wrong += int(lhs < rhs)
                        cap += 1
                    # (17) with several strict deficits and positive excess.
                    for dstar in (0, b//2, b):
                        gamma_k, excess = 3, 2
                        log_mass = gamma_k-a*w-b*r+excess
                        paid = r*dstar+t*w+log_mass+(k-w)*dstar
                        assert paid == k*dstar+gamma_k+(b-dstar)*(w-r)+excess
                        assert paid > k*dstar+gamma_k
                        algebra += 1
    assert wrong
    print("index:",branches,"values,",transitions,"splits;",cap,
          "caps,",wrong,"invalid extensions below 2 rejected;",algebra,"peel identities")


def cell(point, depth):
    return tuple(floor(x*(1 << depth)) for x in point)


def rowproj(L, v):
    return tuple(L[r]+sum(c*L[2*i+r] for i,c in enumerate(v,1)) for r in (0,1))


def check_projection():
    # Model uniform grids with a few very heavy atoms. Each ordinate in L
    # is in integer mesh units. R0 is a full planar grid. u extra coordinates
    # are free in the remaining rows and all other coordinates are coupled.
    rng = Random(314159)
    runs = tests = cond = discarded = small = wrong = time_mixes = 0
    for m,N,u in [(2,4,1),(3,4,1),(3,3,2),(4,3,2),(5,2,3),(7,2,4)]:
        M = 1 << N
        for rep in range(3):
            weights = [rng.choice((-3,-2,-1,1,2,3)) for _ in range(m-1)]
            den = 64*m
            def proj(L):
                return tuple(L[j] + sum(w*L[2*i+j] for i,w in enumerate(weights,1))//den
                             for j in (0,1))

            def ancestor(L,k):
                return tuple(x >> (N-k) for x in L)

            data = []
            full = [Counter() for _ in range(N+1)]
            local = [Counter() for _ in range(N+1)]
            for x in product(range(M),repeat=2+u):
                L = x + tuple((x[2+(j%u)]+j+rep)%M for j in range(2*m-2-u))
                w = 9 if rng.randrange(67)==0 else 1
                U = proj(L)
                data.append((L,w,U))
                for k in range(N+1):
                    full[k][ancestor(U,k)] += w
                    local[k][U,ancestor(L,k)] += w
            W = sum(full[N].values())
            keep = defaultdict(list)
            for L,w,U in data:
                good = True
                for k in range(N+1):
                    if full[k][ancestor(U,k)] * 4**k > 2*W:
                        good = False
                    if local[k][U,ancestor(L,k)] * M*M*2**(u*k) > 2*W:
                        good = False
                    tests += 2
                if full[N][U]*2*M*M < W:
                    good = False
                    small += w
                if good:
                    keep[U].append((L,w))
            for k in range(N+1):
                # Raw test can pass when the test on a probability in Q fails.
                qmass = Counter()
                for (U,Q),mass in local[k].items():
                    qmass[Q] += mass
                assert sum(qmass.values()) == W
                for (U,Q),mass in local[k].items():
                    x = mass*M*M*2**(u*k)
                    wrong += int(2*qmass[Q] < x <= 2*W)
            survivors = []
            for U,lst in keep.items():
                total = sum(w for L,w in lst)
                if 2*total < full[N][U]:
                    continue
                assert 4*total*M*M >= W
                survivors.extend((U,L,w) for L,w in lst)
                for k in range(N+1):
                    masses = Counter()
                    qs = defaultdict(set)
                    for L,w in lst:
                        B = ancestor(L[2:],k)
                        masses[B] += w
                        qs[B].add(ancestor(L,k))
                    for B,b in masses.items():
                        # U and coarse B fix R0 to O(1) coarse cells.
                        assert len(qs[B]) <= 9
                        assert b <= sum(local[k][U,Q] for Q in qs[B])
                        assert all(local[k][U,Q]*M*M*2**(u*k) <= 2*W for Q in qs[B])
                        assert b * 2**(u*k) <= 8*len(qs[B])*total
                        cond += 1
                # Nonconstant time kernels, left or right half of grid.
                mix = Counter()
                for L,w in lst:
                    side = sum(L)%2
                    for x in range(side*M//2,(side+1)*M//2):
                        mix[x] += w
                assert sum(mix.values()) == total*M//2
                for k in range(N+1):
                    bins = Counter()
                    for x,weight in mix.items():
                        bins[x >> (N-k)] += weight
                    assert max(bins.values()) * (1 << k) <= total*M
                    time_mixes += 1
            W1 = sum(w for U,L,w in survivors)
            assert W1 > W//5
            discarded += W-W1
            for k in range(N+1):
                hist = Counter()
                for U,L,w in survivors:
                    hist[ancestor(U,k)] += w
                assert max(hist.values())*4**k <= 2*W
            runs += 1
    assert small and discarded and wrong
    # Pencil: dimension-two grid, projected at v=0 into only M cells.
    for M in [8,32,128]:
        grid = [(0,i,0,j) for i,j in product(range(M), repeat=2)]
        assert len(set(grid))==M*M and len({L[:2] for L in grid})==M
        assert len({rowproj(L,[F(1,8)])[1]//1 for L in grid}) <= 2*M
    print("projection:",runs,"experiments,",tests,"tests,",cond,"fiber bounds,",
          time_mixes,"time mixtures,",wrong,"wrong normalizations rejected,",
          small,"small-cell weight discarded")


def geometry():
    # Each K is sheared over [-1/A,1/A]^d and rotated transversely.
    # In mesh units P is given by a unit square about a graph over that box.
    # Check exact vertex containment against the support function, then
    # compare contained pairs in one common frame at the special slices.
    rng = Random(271828)
    cases = contained = rejected = pairs = 0
    for h,j,c in [(3,4,5),(5,12,13),(8,15,17),(0,1,1)]:
        assert h*h+j*j == c*c

        def rotate(row):
            x,y = row
            return h*x+j*y, -j*x+h*y

        for d in (1,2,3,5,7):
            A = 64*d
            for narrow,wide in [(2,5),(3,32),(7,7),(12,95)]:
                # Integer centers and slopes. The common affine shear is
                # deliberately much larger than the narrow width.
                core = tuple((rng.randrange(-10000,10001),rng.randrange(-10000,10001))
                             for i in range(d+1))
                family = []
                for trial in range(24):
                    scale = (1,1,3,5)[trial%4]
                    L = []
                    for i,(x,y) in enumerate(core):
                        mult = (A//d if i else 1)*scale
                        u = rng.randint(-narrow*mult,narrow*mult)
                        v = rng.randint(-wide*mult,wide*mult)
                        if scale == 1:
                            u //= 6
                            v //= 6
                        if trial == 0:
                            u = v = 0
                        L.append((x+(h*u-j*v)//c,y+(j*u+h*v)//c))
                    coeff = [rotate((x-a,y-b)) for (x,y),(a,b) in zip(L,core)]
                    ok = all(A*(abs(coeff[0][k])+h+j) + sum(abs(v[k]) for v in coeff[1:])
                             <= c*A*r for k,r in enumerate([narrow,wide]))
                    # All 2^d vertices and the four transverse corners.
                    direct = True
                    for signs in product((-1,1),repeat=d):
                        r0 = [A*coeff[0][k]+sum(s*v[k] for s,v in zip(signs,coeff[1:]))
                              for k in (0,1)]
                        for z in product((-1,1),repeat=2):
                            t = rotate(z)
                            if abs(r0[0]+A*t[0])>c*A*narrow or abs(r0[1]+A*t[1])>c*A*wide:
                                direct = False
                    assert ok == direct
                    cases += 1
                    if ok:
                        family.append(coeff)
                        contained += 1
                    else:
                        rejected += 1
                for left,right in combinations(family,2):
                    for k,r in enumerate((narrow,wide)):
                        diff0 = left[0][k]-right[0][k]
                        assert abs(diff0) <= 2*c*r
                        for i in range(1,d+1):
                            diff = left[i][k]-right[i][k]
                            assert abs(A*diff0+diff) <= 2*A*c*r
                            assert abs(diff) <= 4*A*c*r
                            pairs += 1
    assert contained > 100 and rejected > 100 and pairs > 100
    print("planks:", cases,"exact vertex tests,",contained,"inside,",rejected,
          "outside,",pairs,"common-frame inequalities")


def powers():
    # Exponents of delta in (7e)-(7h), using rational parameter values.
    checked = crossings = 0
    for m in list(range(2, 101)) + [127, 4096, 10**12]:
        for chi in [F(j, 37) for j in range(1, 37)] + [F(1, 2**90)]:
            eta = chi / 2
            theta = eta / (10*(m+1))
            tau = eta*theta / 10
            original_over_H = chi-eta
            first = -tau
            near = -theta-2*tau
            inverted_area = -2*theta-theta
            aligned = first+(m-1)*near+inverted_area+original_over_H
            assert aligned == eta-(m+2)*theta-(2*m-1)*tau > 0
            cross = eta*theta-3*tau
            joint = min(theta/m, cross, aligned)
            assert joint > 0
            for K in [1, 2, F(31, 3), 10**9]:
                assert min(eta, tau/(2*K), tau, joint/m) > 0
                checked += 1
    # Use sigma=delta^s, w=delta^a, T=delta^b, r=delta^d,
    # H=delta^-h. Check all four scale orders and cancellation.
    eta, tau = F(1, 4), F(1, 6400)
    for s in range(1, 13):
        for a in range(s+1):
            for b in range(a+1):
                for d in range(b+1):
                    for h in (0, s, a+d):
                        n1 = h-a-d-tau
                        cap = -h+b+d+eta*(s-b)
                        n2 = cap-(-h+a+d+2*tau)
                        one = -h+2*a+d-b+eta*(s-a)
                        assert n1+n2+one == -3*tau+eta*(2*s-b-a)
                        assert n1+n2+one >= -3*tau+eta*(a-b)
                        assert n1+n2+one-eta*(2*s-b-a) < 0
                        crossings += 1
    assert 1+F(1, 2)+min(F(1), (F(1, 2)+1)/2, 1) == F(9, 4)
    assert F(1, 2)+F(3, 2) == 2
    print("losses:", checked, "parameter triples,", crossings,
          "crossing ledgers; (4,1/2,3) gives 9/4 vs 2")


def scale_selection():
    # Weighted examples of the pointwise score, eta=1/4. All comparisons
    # use fourth powers in integer mesh units. Count projected mass in
    # the original law before restricting to marked centers.
    rng = Random(78123)
    trials = inequalities = disjoint = coarser = strict = 0
    selected = set()
    for M in (64, 256, 1024):
        radii = [1 << j for j in range(M.bit_length())]
        for mode in range(5):
            points = Counter()
            for i, j in product(range(14), repeat=2):
                if mode == 0:
                    xy = i, j
                elif mode == 1:
                    xy = (M*i//14, M*j//14)
                elif mode == 2:
                    xy = (i//2, (M//2)*(j % 2) + j//2)
                elif mode == 3:
                    xy = (M*i//14, 0)
                else:
                    xy = (rng.randint(0, M//3), rng.randint(-M//4, M//4))
                points[xy] += 1+rng.randrange(9)
            total = sum(points.values())
            def dist(a, b):
                return max(abs(a[0]-b[0]), abs(a[1]-b[1]))
            groups = defaultdict(list)
            for xy in points:
                hist = Counter()
                for uv, wt in points.items():
                    hist[dist(xy, uv)] += wt
                mass = {r: sum(wt for n, wt in hist.items() if n <= r)
                        for r in radii}
                sigma = max(radii, key=lambda r: F(mass[r]**4, r**7))
                selected.add(sigma)
                coarser += sigma > 1
                trials += 1
                for r in radii:
                    assert mass[r]**4*sigma**7 <= mass[sigma]**4*r**7
                    if r >= sigma:
                        # Exact density comparison at wider squares.
                        assert (mass[r]*sigma**2)**4*r <= (mass[sigma]*r**2)**4*sigma
                    strict += mass[r]**4 > mass[1]**4*r**7
                    inequalities += 1
                density = F(mass[sigma]*M*M, total*sigma*sigma)
                H = F(1)
                while H > density:
                    H /= 2
                while 2*H <= density:
                    H *= 2
                assert H <= density < 2*H
                groups[sigma, H].append(xy)
            for (sigma, H), centers in groups.items():
                chosen = []
                for xy in centers:
                    if all(dist(xy, q) > 2*sigma for q in chosen):
                        chosen.append(xy)
                assert len(chosen)*H*sigma**2 <= M**2
                assert all(any(dist(xy, q) <= 2*sigma for q in chosen)
                           for xy in centers)
                disjoint += 1
    assert len(selected) >= 4 and 0 < coarser < trials and strict > 0
    # Negative control. On an M-by-M lattice the horizontal and vertical
    # partitions meet in singletons. A flat cap allows exact cancellation.
    # At M=2^16 even the largest fine score is below the unit-scale score.
    for M in (4, 8, 32):
        a = [{(i,j) for j in range(M)} for i in range(M)]
        b = [{(i,j) for i in range(M)} for j in range(M)]
        assert sum(len(x & y) for x in a for y in b) == M*M
        assert all(len(x & y) == 1 for x in a for y in b)
    assert 9**4 < 2**16
    print("maximal scale:", trials, "centers,", coarser, "coarsened,",
          inequalities, "comparisons,", disjoint, "packing tests,",
          strict, "violations of forcing the finest radius")


def clip(poly, u, v, h):
    # Intersect a polygon with u*x+v*y <= h, exactly.
    out = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        a = u*p[0]+v*p[1]-h
        b = u*q[0]+v*q[1]-h
        if a <= 0:
            out.append(p)
        if (a > 0) != (b > 0):
            t = F(a, a-b)
            out.append(tuple(x+t*(y-x) for x, y in zip(p, q)))
    return out


def crossing_geometry():
    # Two long rectangles with a specified common point. Check the
    # enclosure of the entire second rectangle and the actual clipped area.
    rotations = [(1,0,1), (0,1,1), (4,3,5), (3,-4,5), (-12,5,13),
                 (60,11,61), (399,40,401), (9999,-200,10001)]
    cases = parallel = far = 0
    for w, r in [(1,1), (1,2), (1,4), (1,32), (2,83), (3,4096)]:
        for x, y, den in rotations:
            c, s = F(x,den), F(y,den)
            assert c*c+s*s == 1
            T = max(w, r*abs(s))
            if (w,r,x,y) == (1,32,4,3):
                assert T/64 == F(3,10)
            for i,j,l,h in product((-1,0,1), repeat=4):
                p = i*r, j*w
                cx, cy = p[0]-l*r*c+h*w*s, p[1]-l*r*s-h*w*c
                corners = [(cx+t*r*c-v*w*s, cy+t*r*s+v*w*c)
                           for t, v in [(-1,-1),(1,-1),(1,1),(-1,1)]]
                assert all(abs(a) <= 5*r and abs(b) <= 5*T for a,b in corners)
                poly = corners
                for u,v,k in [(1,0,r),(-1,0,r),(0,1,w),(0,-1,w)]:
                    poly = clip(poly, u, v, k)
                twice = abs(sum(a*d-b*c0 for (a,b),(c0,d)
                                in zip(poly, poly[1:]+poly[:1])))
                assert twice <= 8*r*w
                if s:
                    assert twice*abs(s) <= 8*w*w
                    assert all(abs(a-p[0])*abs(s) <= 4*w for a,b in poly)
                    far += T >= 8*w
                else:
                    parallel += 1
                cases += 1
    assert parallel and far
    print("rectangles:", cases, "rational clips,", parallel, "parallel,",
          far, "with T/w >= 8")


def singular_probes():
    # R1 ranges over a square grid, all other rows vanish. For |v1| <=
    # delta the entire grid goes into a single centered test square.
    # The common-box constant 16 follows from adjoining disjoint grid
    # cells in the analytic argument. An O(delta^2) mean is impossible.
    trials = 0
    for M in (32, 64, 128, 256):
        sites = list(product(range(M),repeat=2))
        for v in (F(1,M), -F(1,M), F(0)):
            vals = [tuple(v*w for w in p) for p in sites]
            assert all(max(x)-min(x) <= 1 for x in zip(*vals))
            trials += 1
        assert F(1,M) > F(16,M*M)
    # With chi=1/2, choose the fourth root scale for a tail test.
    for N in (12, 16, 20, 24, 32):
        M = 2**N
        v = F(1, 8*(2**(N//4)))
        one_sided = floor(1/v)
        assert one_sided < M//2
        assert F(one_sided**2, M**2) >= F(16, M*2**(N//2))
        trials += 1
    print("singular probes:", trials, "diameter and tail checks")


def label_tests():
    # A finite model of (7c), (7f) and Jensen's common (a,L).
    # Bins form a finite test list, not a net of all possible rectangles.
    rng = Random(619413)
    m = 3
    matrices = [(i, j, (2*i+j)%7, (i-3*j)%7, k, (i+j+2*k)%7)
                for i,j,k in product(range(7),range(7),range(3))]
    wt = [rng.randrange(1,5) for _ in matrices]
    total = sum(wt)
    def mass(S):
        return sum(wt[i] for i in S)
    def project(u,L):
        return tuple(sum(u[j]*L[2*j+d] for j in range(m)) for d in (0,1))
    bases = [(1,0,0), (0,1,0), (0,0,1), (1,1,1), (0,0,0), (1,-1,1)]
    probes = list(product(bases, (0,1,2)))  # z in eighths
    trimmed = kept = discarded = successes = trials = 0
    histories = {}
    for a in ((1,0,0), (1,-1,0), (0,0,0), (0,1,1)):
        projected = [project(a,L) for L in matrices]
        marked = {i for i,(x,y) in enumerate(projected) if (2*x+y+i)%5 <= 1}
        success = []
        for u,z in probes:
            # Eight times the first probe. Never use z in constructing
            # the candidate bins once b,u are specified.
            b = tuple(8*x-z*y for x,y in zip(a,u))
            coeff = [(project(b,L), project(u,L)) for L in matrices]
            for i, (B,C) in enumerate(coeff):
                assert tuple(x+z*y for x,y in zip(B,C)) == tuple(8*x for x in projected[i])
                trials += 1
            residual = set(range(len(matrices)))
            pieces = []
            tests = []
            for c,s,d in [(1,0,1),(0,1,1),(4,3,5),(-3,4,5)]:
                bins = defaultdict(set)
                for i, ((x,y),(X,Y)) in enumerate(coeff):
                    key = ((c*x+s*y)//(8*d*5),(-s*x+c*y)//(8*d*3),
                           (c*X+s*Y)//(d*5),(-s*X+c*Y)//(d*3))
                    bins[key].add(i)
                for family in bins.values():
                    tests.append(family)
                    live = family & residual
                    if mass(live) >= 12:
                        pieces.append(live)
                        residual -= live
            assert all(mass(test & residual) < 12 for test in tests)
            assert 12*len(pieces) <= total
            assert sum(map(mass,pieces))+mass(residual) == total
            key = b,u
            if key in histories:
                assert histories[key] == pieces
            histories[key] = pieces
            labels = [set(p & marked) for p in pieces]
            yes = [p for p in labels if mass(p) >= 3]
            live = set().union(*yes)
            assert sum(map(mass,yes)) == mass(live)
            drop = mass(marked-residual-live)
            assert drop <= 3*len(pieces) <= F(total,4)
            kept += len(yes)
            trimmed += len(pieces)-len(yes)
            discarded += drop
            success.append(live)
        counts = [sum(i in S for S in success) for i in range(len(wt))]
        jensen_lhs = sum(w*q for w,q in zip(wt,counts))**m
        joint = sum(w*q**m for w,q in zip(wt,counts))
        assert jensen_lhs <= total**(m-1)*joint
        assert joint == sum(mass(x & y & z) for x,y,z in product(success, repeat=m))
        successes += joint
    assert trimmed and kept and discarded and successes
    print("probe labels:",trials,"identities,",len(histories),"probe pairs,",
          kept,"kept,",trimmed,"trimmed,",discarded,"trimmed weight;",
          len(probes)**m*4,"common-probe tuples")


def alignment():
    # U is the identity except for the last row e1 + (1/B)*e_m.
    # Invert the probe basis at exactly that determinant. Check full
    # rows, including the two different inflation factors in (7h).
    rng = Random(663)
    checks = singular = 0
    for m in (2,3,4,8,11):
        for B in (1,2,8,64,256):
            for w,r in [(1,1),(1,32),(1,512),(3,4096)]:
                for _ in range(8):
                    rows = []
                    for i in range(m):
                        t = F(rng.randint(-B*w,B*w), 2*r) if i else F(0)
                        c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
                        assert c*c+s*s == 1 and r*abs(s) <= B*w
                        x,y = rng.randint(-r,r),rng.randint(-w,w)
                        rows.append((c*x-s*y,s*x+c*y))
                    delta_L = rows[:-1]+[tuple(B*(y-x) for x,y in zip(rows[0],rows[-1]))]
                    assert tuple(x+y/B for x,y in zip(delta_L[0],delta_L[-1])) == rows[-1]
                    assert all(abs(x) <= 4*B*r and abs(y) <= 4*B*B*w for x,y in delta_L)
                    checks += m
        # Identical projections on a rank-deficient matrix of probes.
        L = [(0,0)]*(m-1)+[(0,1)]
        for j in list(range(m-1))+[0]:
            assert L[j] == (0,0)
        assert L[-1] != (0,0)
        singular += 1
    print("aligned recovery:", checks,"rows,",singular,"singular controls")


def weighted_sections():
    # Integral-grid analogue of the last paragraph in (P). Test the
    # implication from one good incidence to *all* weights at a point.
    rng = Random(252671)
    good = bad = checks = 0
    for m in (2,3,4,6):
        matrices = [tuple(rng.randrange(-4,5) for _ in range(2*m)) for i in range(36)]
        matrices += matrices[:5]
        weights = [rng.randrange(1,8) for L in matrices]
        for x in product((-1,0,1),repeat=m-1):
            centers = [rowproj(L,x) for L in matrices]
            mass = [sum(w for w,(a,b) in zip(weights,centers)
                        if max(abs(X-a),abs(Y-b)) <= 2) for X,Y in centers]
            incidences = defaultdict(set)
            for i,(X,Y) in enumerate(centers):
                for u,v in product((-1,0,1),repeat=2):
                    incidences[X+u,Y+v].add(i)
            cut = 24
            good_count = 0
            for S in incidences.values():
                multiplicity = sum(weights[i] for i in S)
                for i in S:
                    assert multiplicity <= mass[i]
                    checks += 1
                if any(mass[i] <= cut for i in S):
                    assert multiplicity <= cut
                    good_count += 1
            g = sum(w for w,q in zip(weights,mass) if q <= cut)
            assert 9*g <= cut*good_count
            good += g
            bad += sum(weights)-g
    assert good and bad
    print("weighted sections:", checks, "multiplicity comparisons")


def translation_tails():
    for m in (2,4,7,12):
        for N in (2**(2*m+8),2**(2*m+12)):
            assert 2*m*(N+2)*log(2)+2*exp(1)-(N**2)/2**(2*m) < -N


def entropy(ws):
    total = sum(ws)
    return log2(total)-fsum(w*log2(w) for w in ws if w)/total


def experiment(events):
    # Rows have the form (weight, label_1, label_2, ...).
    def H(*idx):
        hist = Counter()
        for event in events:
            hist[tuple(event[i] for i in idx)] += event[0]
        return entropy(list(hist.values()))

    def I(i,j,*cond):
        return H(i,*cond)+H(j,*cond)-H(*cond)-H(i,j,*cond)
    return H,I


def information():
    rng = Random(299792)
    mixtures = panels = 0
    negative = []
    for m in [2,3,4,7]:
        for rep in range(5):
            M = 8
            marks = []
            for num in range(20):
                L = tuple(rng.randrange(M) for i in range(2*m))
                times = rng.sample(range(M),rng.randrange(3,9))
                for x in times:
                    y = tuple((L[i]*M+L[i+1]*x)//M for i in range(0,len(L),2))
                    # Vary the law of X with L, including dependence on fine digits.
                    marks.append((1+(L[-1]+3*x)%5,L,x,(x,)+y))
            # Partitions J and F are nested functions of the input.
            obs = [(w,L,Y,L[:2],L[2:],tuple(x//2 for x in L),L[0]//4,x)
                   for w,L,x,Y in marks]
            H,I = experiment(obs)
            assert abs(I(1,2)-I(3,2)-I(4,2,3)) < 1e-10
            assert abs(I(1,2)-I(6,2)-I(5,2,6)-I(1,2,5)) < 1e-10
            assert abs(H(2)-I(1,2)-(H(7,1)-H(1))) < 1e-10
            # Signed log likelihoods in Lemma 2 for the first row.
            a,b,c = Counter(),Counter(),Counter()
            for w,L,x,Y in marks:
                key = L[:2],Y[:2]
                a[key[0]] += w
                b[key[1]] += w
                c[key] += w
            total = sum(c.values())
            info = [w/total*log2(w*total/(a[r]*b[z])) for (r,z),w in c.items()]
            neg = -fsum(q for q in info if q<0)
            assert neg <= 1/(exp(1)*log(2))+1e-12
            negative.append(neg)
            panels += 1
            shifts = [tuple(rng.randrange(M) for i in range(2*m)) for _ in range(5)]
            joint = []
            for j,shift in enumerate(shifts):
                for w,L,x,Y in marks:
                    Lt = tuple(a+b for a,b in zip(L,shift))
                    Yt = (x,)+tuple(Lt[i]+Lt[i+1]*x//M for i in range(0,len(L),2))
                    Yrec = (x,)+tuple(Y[i//2+1]+shift[i]+shift[i+1]*x//M
                                       for i in range(0,len(L),2))
                    assert all(0<=a-b<=1 for a,b in zip(Yt,Yrec))
                    joint.append((w,L,Y,Lt,Yt,j))
            H,I = experiment(joint)
            assert I(3,4) <= H(5)+I(1,2)+m+1e-10
            assert abs(I(1,2,5)-I(1,2))<1e-10
            mixtures += 1
    assert max(negative)>0
    print("information:",panels,"dependent-time channels,",mixtures,
          "shifted channels; largest negative part %.5f bits" % max(negative))


def translations():
    rng = Random(123456)
    trials = 0
    for m in [2,4,6]:
        for N in (4,5):
            M = 2**N
            for t in (1,2,3):
                # Vary first t coordinates freely after two fixed leading bits.
                # Compute the exact maximum law constant after shifting via
                # products of interval overlaps (short, explicitly enumerated grid).
                width = M//4
                C = 4**t
                shifts = [tuple(rng.randrange(M) for _ in range(2*m))
                          for _ in range(C)]
                maxratio = 0
                for k in range(N+1):
                    side = M >> k
                    dist = Counter()
                    for sh in shifts:
                        fixed = tuple(s//side for s in sh[t:])
                        ranges = [range(s//side,(s+width-1)//side+1) for s in sh[:t]]
                        for cellid in product(*ranges):
                            count = 1
                            for x,q in zip(sh[:t],cellid):
                                count *= min(x+width,(q+1)*side)-max(x,q*side)
                            dist[cellid+fixed] += count
                    assert sum(dist.values()) == C*width**t
                    ratio = F(max(dist.values())*2**(t*k),C*width**t)
                    maxratio = max(ratio,maxratio)
                assert maxratio <= N*N
                assert maxratio < C
                trials += 1
    print("normalization:",trials,"multiscale ensembles of translates")


def recovery():
    rng = Random(1234)
    tests = roots = 0
    # Use a rational common frame with descending and ascending roots.
    for f0,f1,c in [(-3,4,5),(0,1,1),(5,12,13),(1,0,1),(-8,15,17)]:
        assert f0*f0+f1*f1 == c*c
        for m in (2,3,7,12):
            for N,a in [(10,3),(14,9),(26,17),(60,31),(110,83)]:
                M,A = 2**N,2**a
                for _ in range(25):
                    # Arbitrary two-dimensional rows with exact rational tails.
                    L = tuple(F(rng.randrange(M*37),37*M) for _ in range(2*m))
                    X = F(rng.randrange(13*M),13*M)
                    Q = tuple(F(j,A) for j in cell(L,a))
                    Xn = F(floor(M*X),M)
                    # Both the graph inverse and the normalized observation.
                    for i in range(0,len(L),2):
                        x,y = L[i:i+2]
                        q0,q1 = Q[i:i+2]
                        z = x+y*X
                        zn = F(floor(z*M),M)
                        actual = A*((x-q0)+(y-q1)*X)
                        inferred = A*(zn-q0-q1*Xn)
                        assert abs(actual-inferred) <= F(2*A,M)
                        assert abs(floor(actual*(M//A))-floor(inferred*(M//A))) <= 2
                        # e=(-f1,f0)/c. Known narrow coordinate to 1/A.
                        epart = F(-f1*x+f0*y,c)
                        ep = F(floor(epart*A),A)
                        fpart = F(f0*x+f1*y,c)
                        v = (f0+f1*Xn)/c
                        if abs(v)>=F(1,16):
                            recovered = (zn-ep*((-f1+f0*Xn)/c))/v
                            assert abs(recovered-fpart) <= 4/(A*abs(v))
                        tests += 1
        for h in range(1,10):
            grid = 1<<12
            bad = [i for i in range(grid) if abs(f0*grid+f1*i)*(1<<h)<c*grid]
            if bad:
                assert (bad[-1]-bad[0])*(1<<h) <= 8*grid
                roots += 1
    # Wrong order of subtraction: slope 1/2, time just short of a coarse bin.
    N,a = 151,101
    x = F(2**a-1,2**N)
    z = F(1,2)*x
    zn = F(floor(z*2**N),2**N)
    wrong = abs(zn-F(1,2)*F(floor(x*2**(N-a)),2**(N-a)))*2**N
    assert wrong >= 2**99
    print("recovery:",tests,"normalized row observations,",roots,
          "exceptional windows; coarse-time substitution loses >=2^99 cells")


def peeling():
    # Test a finite list of overlapping pencil windows in a diffuse family.
    # Positive threshold loss of one bit at t=2. These law tests exercise
    # the labels, the two widths and the use of original masses.
    totalpieces = cancellations = rejects = coarse = 0
    depths = set()
    for m in (2,3,4,8):
        N, M = 5,32
        atoms = Counter()
        for i,j in product(range(M),repeat=2):
            L = (i,j,(i+3*j)%M,(2*i+7*j)%M) + tuple(
                 (r*i+3*j)%M for r in range(2*m-4))
            atoms[L] += 1
        # Many lines have a common intercept tuple. Vary the slope width.
        for p,offset,wt in [(0,1,1),(1,9,2),(2,21,4)]:
            for i,j in product(range(M>>p),repeat=2):
                L = (offset,i,offset,j) + (offset,0)*(m-2)
                atoms[L] += wt+(i==j)
        W = sum(atoms.values())

        def Q(L,k):
            return tuple(x >> (N-k) for x in L)

        C = F(1)
        for k in range(N+1):
            mass = Counter()
            for L,w in atoms.items():
                mass[Q(L,k)] += w
            C = max(C,F(max(mass.values())*4**k,W))
        remaining = set(atoms)
        ledger = []
        windows = [(0,5,1),(1,5,1),(2,4,21),(1,5,9),(2,5,21),
                   (0,4,1),(0,5,9),(0,5,21),(1,4,9),(1,4,21)]
        def in_window(L,p,a,o):
            return all(abs(v-o) <= M//2**a for v in L[::2]) and max(L[1::2]) < M//2**p
        for p,a,o in windows:
            chosen = {L for L in remaining if in_window(L,p,a,o)}
            mass = sum(atoms[L] for L in chosen)
            if mass*2**(p+a) <= 2*W:
                rejects += 1
                continue
            remaining.difference_update(chosen)
            ledger.append((p,a,chosen,mass))
            depths.add((p,a))
            counts = Counter()
            for L in chosen:
                counts[Q(L,a)] += atoms[L]
            assert len({Q(L,p) for L in chosen}) <= 3**(2*m)
            for bq in counts.values():
                c_q = C*W/(4**a*bq)
                assert c_q >= 1
                assert F(mass,bq)/c_q == F(4**a*mass,W)/C
                cancellations += 1
        assert remaining and len(ledger)>=3
        assert sum(mass for p,a,P,mass in ledger)+sum(atoms[L] for L in remaining)==W
        assert len(remaining)+sum(len(P) for p,a,P,mass in ledger)==len(atoms)
        for p,a,o in windows:
            mass = sum(atoms[L] for L in remaining if in_window(L,p,a,o))
            assert mass*2**(p+a) <= 2*W
        totalpieces += len(ledger)
        # (15) and both data-processing steps of (16). The application
        # of (12) with input W remains an analytic argument.
        labels = {L:(0,(-1,-1),0) for L in remaining}
        for j,(p,a,P,mass) in enumerate(ledger,1):
            labels.update({L:(j,(p,a),p) for L in P})
        events = []
        for L,b in atoms.items():
            j,f,p = labels[L]
            for x in (0,7,17,29):
                y = tuple(L[i]+x*L[i+1]//M for i in range(0,len(L),2))
                Wp = Q(L,p)
                # Units of Wp are 2^-p. Use the actual X in Wp*w(X).
                Zp = (x >> (N-p),) + tuple(Wp[i]+Wp[i+1]*x//M
                                            for i in range(0,len(Wp),2))
                source = Q((x,)+y,p)
                assert source[0] == Zp[0]
                assert all(0 <= a-b0 <= 2 for a,b0 in zip(source,Zp))
                coarse += 1
                events.append((b*(1+(x+sum(L))%3),L,(x,)+y,j,f,Wp,Zp))
        H,I = experiment(events)
        assert abs(I(1,2)-I(4,2)-I(3,2,4)-I(1,2,3))<1e-9
        assert I(3,2,4) >= I(5,2,4)-(H(5,3,4)-H(3,4))-1e-9
        ambiguity = H(6,2,4)-H(2,4)
        assert ambiguity <= m*log2(3)+1e-9
        assert I(5,2,4) >= I(5,6,4)-ambiguity-1e-9
        assert H(4) <= log2(1+(N+1)**2)
    print("peeling:",totalpieces,"pieces,",len(depths),"depth pairs,",rejects,
          "rejected windows,",cancellations,"cellwise cancellations,",coarse,"coarse observations")


def content_and_examples():
    # Dyadic squares through depth 2 at exponent 1. Unit = one leaf capacity.
    bits = [bin(i).count('1') for i in range(1 << 16)]
    covers = []
    for selected in range(16):
        mask = sum(15 << (4*i) for i in range(4) if selected & (1<<i))
        covers.append((mask,2*bits[selected]))
    for S in range(1,1<<16):
        leaves = [(S >> (4*i)) & 15 for i in range(4)]
        assigned = [min(2,bits[L]) for L in leaves]
        flow = min(4,sum(assigned))
        brute = min(4,min(cost+bits[S & ~mask] for mask,cost in covers))
        assert brute == flow
        left = flow
        for L,cap in zip(leaves,assigned):
            n = min(left,cap)
            assert n<=2 and n<=bits[L]
            left -= n
        assert left==0
    intervals = numerators = products = 0
    for Q in (2,4,8,16,32,64):
        times = sorted(F(p,q) for q in range(1,Q+1) for p in range(q+1) if gcd(p,q)==1)
        assert all(b-a >= F(1,Q*Q) for a,b in zip(times,times[1:]))
        assert len(times) <= Q*Q+1
        for i in range(16):
            left,right = F(i,16), F(i+1,16)
            count = sum(left<=x<right for x in times)
            assert count <= Q*Q//16 + 1
            if Q>=16:
                assert count >= 1
            intervals += 1
        if Q>16:
            continue
        for M in (1,2,4,8,16,32):
            for theta in times:
                p,q = theta.numerator,theta.denominator
                nums = {(q-p)*i+p*j for i,j in product(range(M),repeat=2)}
                assert len(nums) <= min(M*M,q*M)
                numerators += 1
                for scale in (4,16,64,256):
                    occ = {n*scale//(q*M) for n in nums}
                    assert len(occ) <= min(M*M,q*M,scale)
                    for free in (0,1,2,7):
                        assert len(occ)*scale**free <= min(M*M,Q*M,scale)*scale**free
                        products += 1
    print("content and examples: 65535 occupied trees,",intervals,"Farey intervals,",
          numerators,"numerator sets,",products,"trace bounds")


def list_selection():
    # Independent input and time with unequal rational weights. Test every
    # nonempty selection on a 3 by 3 product. The list at time x consists
    # of the distinct ordinates of the selected pairs at that time.
    lines, times = [1,3,5], [1,2,4]
    rows = [(0,2),(2,-2),(1,0)]
    W = sum(lines)*sum(times)
    trimmed = cases = 0
    for mask in range(1,1<<9):
        hits = [(i,x) for i,x in product(range(3),repeat=2)
                if mask & (1 << (3*i+x))]
        occ = Counter()
        lists = defaultdict(set)
        for i,x in hits:
            occ[i] += times[x]
            a,b = rows[i]
            lists[x].add(2*a+b*x)
        B = sum(lines[i]*t for i,t in occ.items())
        events = []
        for i,x in hits:
            if 2*W*occ[i] < B*sum(times):
                continue
            a,b = rows[i]
            z = 2*a+b*x
            events.append((lines[i]*times[x],i,x,(x//2,z),z))
        D = sum(e[0] for e in events)
        assert 0 < B <= 2*D <= 2*B
        trimmed += D < B
        H,I = experiment(events)
        rhs = fsum(w*log2(sum(times)/occ[i]) for w,i,*_ in events)/D
        marginal = Counter()
        for w,i,x,y,z in events:
            marginal[x] += w
        kl = fsum(v*log2(v*sum(times)/(D*times[x]))
                  for x,v in marginal.items())/D
        assert abs(rhs-I(1,2)-kl) < 1e-10
        assert I(1,2) <= rhs+1e-10 <= log2(2*W/B)+2e-10
        assert I(1,3) <= I(1,2)+H(4,2)-H(2)+1e-10
        assert H(4,2)-H(2) <= log2(max(map(len,lists.values())))+1e-10
        cases += 1
    assert trimmed and cases == 511
    print("lists:",cases,"nonempty selections,",trimmed,"trimmed")


def end_reductions():
    # Work at 1/16 increments through 40 rows. Follow the admissible
    # reduction at each step and check its stopping rule.
    D = 16
    budgets = freq = end = 0
    for m in range(2,41):
        for t in range(1,2*m*D+1):
            e = 2*m*D-t
            k0 = max(1, (min(t,e)+D-1)//D)
            assert 1 <= k0 <= m
            h,u = m,t
            while h > k0:
                if u <= D*(h-1):
                    h -= 1
                else:
                    assert u >= D*(h+1)
                    h,u = h-1,u-2*D
                    assert u > 0
                    # Exponent in the restricted frequency annulus.
                    assert 2*(h+1)*D-(u+2*D)-h*D <= 0
                    freq += 1
            assert (h,u) == (k0,t-2*D*(m-k0) if t>m*D else t)
            assert 0 < u <= 2*h*D
            if h>1:
                assert (h-1)*D < u < (h+1)*D
            if min(t,e) <= 2*D:
                assert h <= 2
                assert (h == 1) == (min(t,e) <= D)
                end += 1
            for p,N in ((0,20),(7,8),(16,16),(69,105)):
                assert -2*p*t-2*D*(N-p)+p*t == -2*D*N-p*(t-2*D)
            budgets += 1
    # Exact integer model of the frequency map (z,v_i z).
    # At radius R the grid v_i=j_i/R lands with uniformly bounded
    # multiplicity in each unit ball, independent of R.
    count = 0
    for R in (8,16,32):
        for z in ((R,0),(0,-R),(R//2+1,R//2),(-R//2,-R//2-1)):
            assert R**2 < 4*sum(q*q for q in z) <= 4*R**2
            for d in (1,2,3):
                bins = Counter(tuple(j*a//R for j in v for a in z)
                               for v in product(range(-R//2,R//2+1),repeat=d))
                assert max(bins.values()) <= 3**d
                assert sum(bins.values()) == (R+1)**d
                count += len(bins)
    # Conditional two-sample identities and interpolation including ties.
    rng = Random(64812)
    trials = 0
    for m in (2,3,5,9):
        for N in (4,6,9):
            M = 2**N
            events = []
            for i in range(22):
                L = tuple(rng.randrange(M) for _ in range(2*m))
                times = rng.sample(range(M),6)
                def obs(x):
                    return (x,)+tuple(L[j]+x*L[j+1]//M for j in range(0,2*m,2))
                for x,y in product(times,repeat=2):
                    X,Y = obs(x),obs(y)
                    events.append((1,L,X,Y,(X,Y)))
                    if x==y:
                        continue
                    for j in range(m):
                        num = (X[j+1]-Y[j+1])*M
                        assert abs(num-(x-y)*L[2*j+1]) < M
                        assert abs((X[j+1]-L[2*j])*(x-y)*M-x*num) < 2*M*M
                    trials += 1
            H,I = experiment(events)
            assert abs(I(1,4)+I(2,3)-2*I(1,2)) < 1e-10
    print("end reductions:",budgets,"dimension budgets,",end,"outer cases,",
          freq,"high steps,",count,"frequency bins,",trials,"two-time pairs")


if __name__ == "__main__":
    index_and_widths()
    check_projection()
    geometry()
    powers()
    scale_selection()
    singular_probes()
    crossing_geometry()
    label_tests()
    alignment()
    weighted_sections()
    translation_tails()
    information()
    translations()
    recovery()
    peeling()
    content_and_examples()
    list_selection()
    end_reductions()
    print("PASS: finite checks only. The theorem and analytic inputs are not machine-proved.")
