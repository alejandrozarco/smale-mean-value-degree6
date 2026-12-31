"""Independent exact check of the degree-6 SOS certificate in Zenodo 24988335 (M. Fischetti).
Input: cert.json (the data literal of verify_smale_d6_sos.py; that script is not executed).
Written from the paper's statements (eqs. 1-7).  Not used: Cholesky witnesses l_tri, S5-orbit
bookkeeping, stored syzygies.  All arithmetic is exact (Python int, flint fmpz/fmpq).
usage: check_d6_sos.py cert.json A|B|C   (A: identity and controls; B: definiteness, uniqueness; C: direct evaluation at points)"""
import sys, json, copy, time, random
from itertools import permutations
from flint import fmpz, fmpq, fmpz_mat

PERMS = list(permutations(range(5)))
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def act(a, p):                       # u_k -> u_{p[k]}
    r = [0]*5
    for k in range(5): r[p[k]] += a[k]
    return tuple(r)
def mons(d, n=5):
    if n == 1: return [(d,)]
    return [(i,)+t for i in range(d+1) for t in mons(d-i, n-1)]
def pmul(f, g):
    h = {}
    for a, x in f.items():
        for b, y in g.items():
            k = add(a, b); h[k] = h.get(k, 0) + x*y
    return {k: v for k, v in h.items() if v}
E = [tuple(int(i == k) for i in range(5)) for k in range(5)]
Z = (0,)*5

def elem():
    e = [{Z: 1}] + [{} for _ in range(5)]
    for k in range(5):
        for m in range(5, 0, -1):
            for a, c in e[m-1].items():
                b = add(a, E[k]); e[m][b] = e[m].get(b, 0) + c
    return e
ELEM = elem()

def T60(j):
    # P' = sum (-1)^m e_m z^m, so P(z)/z = sum (-1)^m e_m z^m/(m+1); at z = 1/u_j times 60 u_j^5
    r = {}
    for m in range(6):
        for a, c in ELEM[m].items():
            b = add(a, tuple((5-m)*x for x in E[j]))
            r[b] = r.get(b, 0) + (-1)**m * c * (60//(m+1))
    r = {a: c for a, c in r.items() if c}
    assert all(a[j] >= 1 for a in r)                         # divisible by u_j
    return {tuple(x-(i == j) for i, x in enumerate(a)): c for a, c in r.items()}

def absq(f):                         # f: {(a,b): c} meaning c u^a conj(u)^b, c real -> |f|^2
    h = {}
    for (a, b), x in f.items():
        for (c, d), y in f.items():
            k = (add(a, d), add(b, c)); h[k] = h.get(k, 0) + x*y
    return h
def acc(h, f, s=1):
    for k, v in f.items(): h[k] = h.get(k, 0) + s*v

def weight(cert):
    W = {}
    for t in cert["W0_terms"]:
        w = int(t["w"]); assert w > 0
        f = {}
        for a, b, c in t["poly"]:
            k = (tuple(a), tuple(b)); f[k] = f.get(k, 0) + int(c)
        assert {(sum(a), sum(b)) for a, b in f} in ({(2, 0)}, {(1, 1)})
        reps = [(0,1,2,3,4)] if t["is_s4"] else [(0,4,2,3,1), (0,1,4,3,2), (0,1,2,4,3), (0,1,2,3,4)]
        for p in reps: acc(W, absq({(act(a, p), act(b, p)): c for (a, b), c in f.items()}), w)
    for i in range(1, 5):
        for k in range(1, 5):
            m = add(E[i], E[k]); W[(m, m)] = W.get((m, m), 0) + 1   # anchor (sum_{k>=2}|u_k|^2)^2
    W = {k: v for k, v in W.items() if v}
    for p in PERMS:                                                   # W_1 symmetric in u_2..u_5
        if p[0] == 0:
            assert {(act(a, p), act(b, p)): c for (a, b), c in W.items()} == W, "W_1 not S4-invariant"
    return W

def target(W, num=25):
    """3600 Delta_6 = sum_j W_j (100*num |u_j|^8 - |60 T_j|^2); num = 25 is the claim"""
    D = {}
    for j in range(5):
        p = list(range(5)); p[0], p[j] = j, 0
        Wj = {(act(a, p), act(b, p)): c for (a, b), c in W.items()}
        e4 = tuple(4*x for x in E[j]); g = {(e4, e4): 100*num}
        acc(g, absq({(a, Z): c for a, c in T60(j).items()}), -1)
        for (a, b), x in Wj.items():
            for (c, d), y in g.items():
                k = (add(a, c), add(b, d)); D[k] = D.get(k, 0) + x*y
    return {k: v for k, v in D.items() if v}

def grams(cert):
    L, g = int(cert["lcm_c"]), int(cert["g_all"]); assert L > 0 and g > 0 and L % g == 0
    v = [int(x)*L for x in cert["g_round_int"]]
    assert len(set(cert["piv_cols"])) == len(cert["piv_cols"]) == len(cert["num_c"])
    for c, n in zip(cert["piv_cols"], cert["num_c"]): v[c] += int(n)
    assert all(x % g == 0 for x in v); v = [x//g for x in v]
    out, cur = [], 0
    for B in cert["blocks"]:
        r = B["r"]; M = [[0]*r for _ in range(r)]
        for i in range(r):
            for j in range(i+1): M[i][j] = M[j][i] = v[cur]; cur += 1
        out.append(M)
    assert cur == len(v)
    return L//g, out

def is_pd(M):
    """exact: fraction-free (Bareiss) elimination without pivoting; PD iff all leading minors > 0"""
    n = len(M); A = [[fmpz(x) for x in r] for r in M]; prev = fmpz(1)
    for k in range(n):
        if A[k][k] <= 0: return False
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, r = divmod(A[i][j]*A[k][k] - A[i][k]*A[k][j], prev)
                assert r == 0
                A[i][j] = q
        prev = A[k][k]
    return True

def basis(B):
    p, q = B["sec"][:2]; assert p+q == 6
    return [(a, b) for a in mons(p) for b in mons(q)]
def umat(B, D):
    U = [[0]*B["r"] for _ in range(D)]; seen = set()
    for i, j, v in B["u_nz"]:
        assert (i, j) not in seen; seen.add((i, j)); U[i][j] = int(v)
    return U

def sos_poly(cert, G):
    F = {}; T = {}
    for B, M in zip(cert["blocks"], G):                           # sum of U G U^T over the blocks of a sector
        D = len(basis(B)); Um = fmpz_mat(umat(B, D)); X = Um*fmpz_mat(M)*Um.transpose()
        k = tuple(B["sec"][:2]); T[k] = (T[k][0]+X, T[k][1]) if k in T else (X, basis(B))
    for X, bs in T.values():
        for (a, b), row in zip(bs, X.tolist()):
            for (c, d), x in zip(bs, row):
                if x:                                             # conj(m_i) m_j
                    k = (add(b, c), add(a, d)); F[k] = F.get(k, 0) + x
    S = {}
    for p in PERMS:                                               # full sum over S5, no orbit shortcut
        pm = {}
        for (a, b), x in F.items():
            a2 = pm.get(a) or pm.setdefault(a, act(a, p)); b2 = pm.get(b) or pm.setdefault(b, act(b, p))
            k = (a2, b2); S[k] = S.get(k, 0) + x
    return {k: int(v) for k, v in S.items() if v != 0}

def gmul(x, y): return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def point_check(cert, W, LG, G, u):
    """both sides of (7) at a Gaussian-integer point; left side from P built out of its critical points"""
    def pw(x, n):
        r = (fmpq(1), fmpq(0))
        for _ in range(n): r = gmul(r, x)
        return r
    U = [(fmpq(a), fmpq(b)) for a, b in u]; Uc = [(a, -b) for a, b in U]
    def ev(f, V, Vc):
        s = (fmpq(0), fmpq(0))
        P = [[pw(v, n) for n in range(7)] for v in V]; Q = [[pw(v, n) for n in range(7)] for v in Vc]
        for (a, b), c in f:
            t = (fmpq(c), fmpq(0))
            for k in range(5):
                if a[k]: t = gmul(t, P[k][a[k]])
                if b[k]: t = gmul(t, Q[k][b[k]])
            s = (s[0]+t[0], s[1]+t[1])
        return s
    dP = [(fmpq(1), fmpq(0))]
    for x in U:
        n = dP + [(fmpq(0), fmpq(0))]
        for i, c in enumerate(dP):
            t = gmul(c, x); n[i+1] = (n[i+1][0]-t[0], n[i+1][1]-t[1])
        dP = n
    lhs = fmpq(0); ratios = []
    for j in range(5):
        nn = U[j][0]**2+U[j][1]**2; z = (U[j][0]/nn, -U[j][1]/nn)
        s = (fmpq(0), fmpq(0)); zp = (fmpq(1), fmpq(0))
        for m, c in enumerate(dP):
            t = gmul(c, zp); s = (s[0]+t[0]/(m+1), s[1]+t[1]/(m+1)); zp = gmul(zp, z)
        a2 = s[0]**2+s[1]**2; ratios.append(a2)
        p = list(range(5)); p[0], p[j] = j, 0
        w = ev(W.items(), [U[i] for i in p], [Uc[i] for i in p]); assert w[1] == 0 and w[0] > 0
        lhs += w[0]*nn**4*(fmpq(25, 36)-a2)
    rhs = fmpz(0); secs = {}
    for B, M in zip(cert["blocks"], G):
        bs = basis(B); secs.setdefault(tuple(B["sec"][:2]), (bs, []))[1].append(
            (fmpz_mat(umat(B, len(bs))).transpose(), fmpz_mat(M)))
    def ipw(x):
        r = [(1, 0)]
        for _ in range(6): r.append(gmul(r[-1], x))
        return r
    for p in PERMS:
        P = [ipw(u[i]) for i in p]; Q = [ipw((u[i][0], -u[i][1])) for i in p]
        def val(a, T):
            t = (1, 0)
            for k in range(5): t = gmul(t, T[k][a[k]])
            return t
        for bs, L in secs.values():
            m = [gmul(val(a, P), val(b, Q)) for a, b in bs]
            mv = fmpz_mat([list(x) for x in m])                   # columns: real and imaginary part
            for Ut, M in L:
                q = Ut*mv; f = q.transpose()*M*q; part = f[0, 0]+f[1, 1]
                assert part >= 0; rhs += part
    rhs = fmpq(rhs)
    return 86400*LG*lhs == rhs, min(float(int(x.p))/float(int(x.q)) for x in ratios)**.5

def uniqueness(cert):
    """e_k * monomial (k = 1..4) lie in the rational span of the S5-translates of the (6,0) forms"""
    idx = {m: i for i, m in enumerate(mons(6))}; rows = set()
    for B in cert["blocks"]:
        if B["sec"][:2] == [6, 0]:
            bs = basis(B); c = [[] for _ in range(B["r"])]
            for i, j, v in B["u_nz"]: c[j].append((bs[i][0], v))
            for f in c:
                for p in PERMS:
                    r = [0]*210
                    for a, v in f: r[idx[act(a, p)]] += v
                    rows.add(tuple(r))
    R = fmpz_mat([list(r) for r in rows]); rk = R.rank(); res = []
    for k in range(1, 5):
        g = pmul(ELEM[k], {tuple(int(i < 6-k) for i in range(5)): 1}); r = [0]*210
        for a, c in g.items(): r[idx[a]] = c
        res.append(fmpz_mat(R.tolist()+[r]).rank() == rk)
    return rk, res

def identity(cert, num=25, G=None, LG=None):
    if G is None: LG, G = grams(cert)
    L = target(weight(cert), num); R = sos_poly(cert, G)
    return sum(24*LG*L.get(k, 0) != R.get(k, 0) for k in set(L) | set(R)), len(L), len(R)

def main():
    cert = json.load(open(sys.argv[1])); part = sys.argv[2]; t0 = time.time()
    log = lambda *a: print("[%s %5.1fs]" % (part, time.time()-t0), *a, flush=True)
    ok = True; W = weight(cert); LG, G = grams(cert)
    if part == "A":
        log("W_1: positive SOS terms + anchor, S4-invariant, monomials", len(W))
        log("L_G digits", len(str(LG)), "blocks", len(G), "rows", sum(map(len, G)))
        mis, nl, nr = identity(cert, 25, G, LG); ok &= mis == 0
        log("identity (7): mismatching coefficients", mis, "| nonzero left/right", nl, nr, "of 44100")
        n = identity(cert, 24, G, LG)[0]; ok &= n > 0; log("control 25/36 -> 24/36: mismatches", n)
        for name in ("one Gram entry", "one basis entry", "one weight"):
            c = copy.deepcopy(cert)
            if name == "one Gram entry": c["g_round_int"][5000] = str(int(c["g_round_int"][5000])+1)
            if name == "one basis entry": c["blocks"][12]["u_nz"][7][2] += 1
            if name == "one weight": c["W0_terms"][3]["w"] += 1
            n = identity(c)[0]; ok &= n > 0; log("control", name, "+1: mismatches", n)
    if part == "B":
        rk, res = uniqueness(cert); ok &= all(res); log("(6,0) span rank", rk, "of 210; contains g1..g4:", res)
        pd = [is_pd(M) for M in G]; ok &= all(pd) and LG > 0
        log("Gram blocks positive definite (exact leading minors):", sum(pd), "of", len(pd))
        M = [r[:] for r in G[4]]; M[1][1] = -M[1][1]; n = is_pd(M); ok &= not n; log("control negated diagonal: PD test says", n)
    if part == "C":
        rng = random.Random(20261231)
        for n in range(2):
            u = [(rng.randint(-5, 5), rng.randint(1, 5)) for _ in range(5)]
            e, m = point_check(cert, W, LG, G, u); ok &= e; log("point", u, "both sides equal:", e, "min|S_j| = %.4f" % m)
    log("PART %s: ALL CHECKS PASS" % part if ok else "PART %s FAILED" % part); sys.exit(not ok)
main()
