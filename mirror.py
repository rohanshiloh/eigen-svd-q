"""eig.q in NumPy, line for line, then checked against LAPACK. Prints the paper's figures; needs no q.
`python3 mirror.py real` repeats real.q on Kenneth French's files, using LAPACK throughout."""
import io, json, os, sys, zipfile
import numpy as np
np.seterr(all='ignore')
eye = np.eye
# ---- hh.q ----
def house(x):
    a, t = x[0], x[1:]
    if not t.any(): return np.r_[1., t], 0., a
    m = abs(x).max(); n = m*np.sqrt(((x/m)**2).sum()); b = n if a < 0 else -n
    return np.r_[1., t/(a-b)], (b-a)/b, b
def qr(C):
    C = np.array(C, float); V, T, R = [], [], []
    for k in range(len(C)):
        v, t, b = house(C[0]); D = C[1:]; D = D-np.outer(t*(D@v), v)
        R.append(np.r_[np.zeros(k), b, D[:, 0]]); V.append(v); T.append(t); C = D[:, 1:]
    return V, T, np.array(R)
def hit(y, k, v, t): u = y[k:]; return np.r_[y[:k], u-v*t*(v@u)]
def qty(f, y):
    for k, (v, t) in enumerate(zip(f[0], f[1])): y = hit(y, k, v, t)
    return y
def qy(f, y):
    for k in range(len(f[1]))[::-1]: y = hit(y, k, f[0][k], f[1][k])
    return y
def bsub(R, b):
    x = np.zeros(len(b))
    for i in range(len(b))[::-1]: x[i] = (b[i]-R[i]@x)/R[i, i]
    return x
def hhls(C, y): f = qr(C); return bsub(f[2], qty(f, y)[:len(C)])
def hhfold(R, C): return qr(np.hstack([R.T, C]))[2]
# ---- givens.q ----
def rot(A, i, j, c, s): A = A.copy(); A[i], A[j] = c*A[i]+s*A[j], c*A[j]-s*A[i]; return A
def pairs(n): return [(i, j) for i in range(n-1) for j in range(i+1, n)]
def gvjacobi(A):
    A = np.array(A, float); n = len(A); V = eye(n); tol = 1e-14*np.sqrt((A*A).sum()); k = 0
    while k < 50 and tol < np.sqrt(((A*(1-eye(n)))**2).sum()):
        for i, j in pairs(n):
            if A[i, j] == 0: continue
            tau = (A[j, j]-A[i, i])/(2*A[i, j]); t = (-1. if tau < 0 else 1.)/(abs(tau)+np.sqrt(1+tau*tau))
            c = 1/np.sqrt(1+t*t); s = -t*c; A = rot(rot(A, i, j, c, s).T, i, j, c, s).T; V = rot(V, i, j, c, s)
        k += 1
    d = np.diag(A); o = np.argsort(-d, kind='stable'); return d[o], V[o], k
# ---- eig.q ----
def center(C): return C-C.mean(1, keepdims=True)
def z(C): c = center(np.asarray(C, float)); return c/np.sqrt((c*c).mean(1, keepdims=True))
def sgn(V): return np.array([np.sign(v[np.argmax(abs(v))]) for v in V])
def align(P, V): return V*np.where((P*V).sum(1) >= 0, 1., -1.)[:, None]
def turn(P, V): U, _, W, _ = svd(V@P.T); return (U.T@W)@V
def cosines(P, V): return svd(V@P.T)[1]
def ridge(lam): return lambda s: s/(lam+s*s)
def drop(k): return lambda s: (np.arange(len(s)) < k)/s
def fit(C, y, g): U, S, V, _ = svd(C); return V.T@((U@y)*g(S))
def tls(x, y): v = pca(np.array([x, y]))[1][-1]; return -v[0]/v[1]
def rebuild(d, V): return V.T@(d[:, None]*V)
def top(C, tol):
    v = C@C[np.argmax((C*C).sum(1))]; v /= np.sqrt(v@v); e, k = 1., 0
    while tol < e and k < 5000:
        w = C@(v@C); w /= np.sqrt(w@w); e = abs(w-v).max(); v = w; k += 1
    u = v@C; return np.sqrt(u@u), v, k
def tops(C, k, tol):
    r = []
    for _ in range(k): t = top(C, tol); C = C-np.outer(t[1], t[1]@C); r.append(t)
    V = np.array([t[1] for t in r]); return np.array([t[0] for t in r]), V*sgn(V)[:, None], [t[2] for t in r]
def sym(A): d, V, k = gvjacobi(A); return d, V*sgn(V)[:, None], k
def tri(R):
    W = np.array(R, float).T.copy(); n = len(W); V = eye(n); tol = n*2.3e-16; k = 0; turned = 1; hist = []
    while turned and k < 40:
        turned = 0
        for i, j in pairs(n):
            a, b = W[i], W[j]; g = a@b; aa = a@a; bb = b@b
            if abs(g) <= tol*np.sqrt(aa*bb): continue
            q = (bb-aa)/(2*g); t = (-1. if q < 0 else 1.)/(abs(q)+np.sqrt(1+q*q)); c = 1/np.sqrt(1+t*t); s = -t*c
            W[i], W[j] = c*W[i]+s*W[j], c*W[j]-s*W[i]; V[i], V[j] = c*V[i]+s*V[j], c*V[j]-s*V[i]; turned += 1
        k += 1; hist.append(turned)
    s = np.sqrt((W*W).sum(1)); o = np.argsort(-s, kind='stable'); g = sgn(V[o])[:, None]
    return g*W[o], s[o], g*V[o], hist
def svd(C):
    C = np.asarray(C, float)
    if len(C) > C.shape[1]: U, S, V, k = svd(C.T); return V, S, U, k
    f = qr(C); W, S, V, k = tri(f[2]); n, m = C.shape
    U = np.array([qy(f, np.r_[np.nan_to_num(w/s), np.zeros(m-n)]) for w, s in zip(W, S)])
    return U, S, V, k
def pca(C): C = center(np.asarray(C, float)); _, s, V, _ = tri(qr(C)[2]); v = s*s; return v/C.shape[1], V, v/v.sum()
def score(p, C, k): return p[1][:k]@center(C)
def pinv(C, tol): U, S, V, _ = svd(C); k = S > tol*S[0]; return V[k].T@(U[k]/S[k][:, None])
def ls(C, y, tol): U, S, V, _ = svd(C); k = S > tol*S[0]; return V[k].T@((U[k]@y)/S[k]), int(k.sum()), S[0]/S[-1], V[~k]
def mp(q, s2): return s2*(1+np.array([-1, 1])*np.sqrt(q))**2
def cov(C): c = center(C); return c@c.T/C.shape[1]
def clean(C):
    n, T = C.shape; c = center(C); sd = np.sqrt((c*c).mean(1)); l, V, _ = pca(C/sd[:, None])
    e = mp(n/T, 1-l[0]/n)[1]; d = np.where(l <= e, l[l <= e].mean(), l); R = rebuild(d, V)
    h = sd/np.sqrt(np.diag(R)); return R*np.outer(h, h), int((l > e).sum()), e, l
def gmv(S): w = hhls(S, np.ones(len(S))); return w/w.sum()
def fold(lam, R, C): return hhfold(np.sqrt(lam)*R, np.vstack([np.ones(C.shape[1]), C]))
def live(R): n = R[0, 0]**2; _, s, V, _ = tri(R[1:, 1:]); return n, R[0, 1:]/R[0, 0], s*s/n, V
# ---- lab data ----
def unif(s, n):
    o = np.empty(n)
    for i in range(n): s = 48271*s % 2147483647; o[i] = s
    return o/2147483647
def norm(s, n):
    h = -(-n//2); u = unif(s, 2*h); r = np.sqrt(-2*np.log(u[0::2])); a = 2*np.arccos(-1.)*u[1::2]
    return np.r_[r*np.cos(a), r*np.sin(a)][:n]
def mat(s, n, T): return norm(s, n*T).reshape(n, T)
def lauchli(x): return np.array([[1, x, 0], [1, 0, x]], float)
TEN = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30.])
def curve(s, T):
    a = TEN/4; e = np.exp(-a); b = (1-e)/a; L = np.array([np.ones(9), b-b.mean(), (b-e)-(b-e).mean()])
    return L.T@(np.array([5, 7, 7.])[:, None]*mat(s, 3, T))+1.4*mat(s+1, 9, T)
FV = np.array([1, .3, .4, .6, .6, .6, .6, .6])
def eq(s, n, T):
    x = z(mat(s, 3, n)); sec = np.arange(n) % 5
    B = np.vstack([1+.25*x[0], x[1], x[2], (sec == np.arange(5)[:, None])*1.]); sd = 1.2+.8*unif(s+1, n)
    r = B.T@(FV[:, None]*mat(s+2, 8, T))+sd[:, None]*mat(s+3, n, T)
    return dict(ret=r, B=B, sd=sd, ind=x[[1, 1, 2, 2]]+.6*mat(s+4, 4, n))
def truth(e): return e['B'].T@((FV**2)[:, None]*e['B'])+np.diag(e['sd']**2)
def expo(e): i = z(e['ind']); s = e['B'][3:]; return np.vstack([e['B'][0], z(np.array([i[:2].mean(0), i[2:].mean(0)])), s[:4]-s[4]])
def r2(C, Y, k): F = score(pca(C), C, k); F = F/np.sqrt((F*F).sum(1))[:, None]; y = center(Y); return ((y@F.T)**2).sum(1)/(y*y).sum(1)
def fitted(B, Y): return ((B.T@pinv(B, 1e-10)@Y)**2).sum()/(Y*Y).sum()
def fly(p): v = p[1][:2]; return hhls(np.array([v[:, 1], v[:, 8]]), v[:, 5])
def walk(e, w, h):
    C = e['ret']; n, T = C.shape; V = truth(e); r = [[], [], [], []]; g = []; pr = []; kept = []
    for t in range(0, (T-w)//h*h, h):
        X, Y = C[:, t:t+w], C[:, t+w:t+w+h]; c = clean(X); S = cov(X)
        W = [gmv(S), gmv(c[0]), np.ones(n)/n, gmv(V)]; M = [S, c[0], S, V]
        for i in range(4): r[i].append(W[i]@Y)
        g.append([abs(x).sum() for x in W]); pr.append([x@m@x for x, m in zip(W, M)]); kept.append(c[1])
    return np.sqrt(np.mean(pr, 0)), [np.std(np.concatenate(x)) for x in r], np.mean(g, 0), kept

# ---- real returns ----
RAW = next((p for p in ("data/raw/", "../bayes-hmm/data/raw/") if os.path.isdir(p)), None)
FF = dict(industry="49_Industry_Portfolios_daily", sizevalue="100_Portfolios_10x10_Daily")
def french(z):
    with zipfile.ZipFile(RAW+z+"_CSV.zip") as f: t = f.read(f.namelist()[0]).decode("latin1").splitlines()
    h = next(i for i, x in enumerate(t) if x.startswith(",")); e = h+1
    while e < len(t) and t[e][:8].strip().isdigit(): e += 1
    X = np.loadtxt(io.StringIO("\n".join(t[h+1:e])), delimiter=","); X = X[X[:, 0] >= 19951201]; C = X[:, 1:].T
    return X[:, 0].astype(int), C[~(C <= -99).any(1)]
def shuffle(s, C): u = unif(s, C.size).reshape(C.shape); return np.array([c[np.argsort(x, kind='stable')] for c, x in zip(C, u)])
def lclean(C):
    n, T = C.shape; c = center(C); sd = np.sqrt((c*c).mean(1)); l, V = np.linalg.eigh(cov(C)/np.outer(sd, sd)); e = mp(n/T, 1-l[-1]/n)[1]
    R = (V*np.where(l <= e, l[l <= e].mean(), l))@V.T; h = sd/np.sqrt(np.diag(R)); return R*np.outer(h, h), int((l > e).sum()), e, l[::-1]
def real():
    out = {}; g = lambda S: (lambda w: w/w.sum())(np.linalg.solve(S, np.ones(len(S))))
    for name, z in FF.items():
        d, C = french(z); n = len(C); print(name, C.shape, d[0], d[-1])
        for T in (200, 1000):
            X = C[:, -T:]; c = lclean(X); s = np.linalg.eigvalsh(np.corrcoef(shuffle(5, X)))[-1]
            print(f"  band, {T} days: top {c[3][0]:.7g} edge {c[2]:.7g} above {c[1]} shuffled {s:.7g} edge for noise {mp(n/T, 1)[1]:.7g}"); out[f"{name}{T}"] = [c[2], c[1], s]
        for w in ((100, 200, 500) if n < 90 else (200, 500)):
            r = [[], [], []]; pr = []; gr = []; kept = []
            for t in range(0, (C.shape[1]-w)//20*20, 20):
                X, Y = C[:, t:t+w], C[:, t+w:t+w+20]; c = lclean(X); S = cov(X); W = [g(S), g(c[0]), np.ones(n)/n]
                for i in range(3): r[i].append(W[i]@Y)
                pr.append([x@m@x for x, m in zip(W, (S, c[0], S))]); gr.append([abs(x).sum() for x in W]); kept.append(c[1])
            v = [float(np.concatenate(x).std()) for x in r]; p = np.sqrt(np.mean(pr, 0)); out[f"{name}w{w}"] = [p.tolist(), v]
            print(f"  {w} days: promised", p, "realised", np.array(v), "gross", np.mean(gr, 0), "kept", np.mean(kept))
    return out

if __name__ == "__main__":
    np.set_printoptions(precision=7, suppress=True, linewidth=160); J = {}
    if 'real' in sys.argv:
        o = real()
        if '--json' in sys.argv: json.dump(o, open('real.json', 'w'))
        sys.exit()
    def ok(name, e, tol): print(f"{name:52s}{e:12.2e}  {'agrees' if e <= tol else 'DIFFERS'}"); return e <= tol
    good = True
    print("against LAPACK"); A = mat(3, 8, 40); U, S, V, k = svd(A); L = np.linalg.svd(A.T, full_matrices=False)
    good &= ok("singular values, 40 x 8", abs(S-L[1]).max(), 1e-13)
    good &= ok("V, up to sign", abs(abs(V)-abs(L[2])).max(), 1e-13)
    good &= ok("U, up to sign", abs(abs(U.T)-abs(L[0])).max(), 1e-13)
    good &= ok("Jacobi eigenvalues, X'X", abs(sym(A@A.T)[0]-np.linalg.eigvalsh(A@A.T)[::-1]).max(), 1e-11)
    e = eq(11, 100, 600); X = e['ret'][:, :200]; sv = svd(X)
    good &= ok("singular values, 200 x 100", abs(sv[1]-np.linalg.svd(X)[1]).max(), 1e-11)
    print("  columns still turning in each sweep", sv[3]); J['sweeps'] = sv[3]
    D = np.vstack([np.ones(100), (np.arange(100) % 5 == np.arange(5)[:, None])*1.])
    good &= ok("pseudo-inverse, rank 5 of 6", abs(pinv(D, 1e-10)-np.linalg.pinv(D.T)).max(), 1e-13)
    print("\nby hand"); print(svd([[3, 0], [4, 5]])[:3])
    sw = []
    for p in range(1, 13):
        x = 10.**-p; C = lauchli(x); d = sym(C@C.T)[0][-1]
        sw.append((p, abs(svd(C)[1][-1]/x-1), abs(np.sqrt(max(d, 0))/x-1)))
    J['sw'] = sw; print("e, svd error, X'X error"); [print(*r) for r in sw]
    print("\nthe yield curve"); Y = curve(7, 500); p = pca(Y); print(p[1][:3]); print("share", p[2][:4], p[2][:3].sum()); print("sd, bp", np.sqrt(p[0]))
    J['curve'] = p[1][:3].tolist(); J['share'] = p[2].tolist(); w = fly(p); s3 = score(p, Y, 3)
    print("power steps", tops(center(Y), 4, 1e-12)[2])
    for u in ([.5, .5], w): f = Y[5]-u[0]*Y[1]-u[1]*Y[8]; print("fly", np.array(u), f.std(), [np.corrcoef(f, s)[0, 1] for s in s3])
    print("30s on 10s, 10s on 30s inverted, orthogonal", np.cov(Y[5], Y[8])[0, 1]/np.var(Y[5], ddof=1), np.var(Y[8], ddof=1)/np.cov(Y[5], Y[8])[0, 1], tls(Y[5], Y[8]))
    print("uncentred, drift 20: first vector", pca(Y)[1][0][:3], sym((Y+np.linspace(20, 0, 9)[:, None])@(Y+np.linspace(20, 0, 9)[:, None]).T)[1][0])
    print("\nfactors and noise"); c = clean(X); print("edge", c[2], "kept", c[1], "above 1", (c[3] > 1).sum(), c[3][:9]); J['eq'] = c[3].tolist(); J['edge'] = c[2]; J['s2'] = 1-c[3][0]/100
    g = pca(z(mat(21, 100, 200)))[0]; print("noise", g[0], g[-1], (g > 1).sum(), mp(.5, 1)); J['noise'] = g.tolist()
    B = expo(e); FR = pinv(B, 1e-10)@e['ret']; print("r2", r2(e['ret'], FR, 7))
    V7 = pca(e['ret'][:, :300])[1][:7]; print("fitted", [[fitted(b, e['ret'][:, s]) for s in (slice(0, 300), slice(300, 600))] for b in (V7, B)])
    W = walk(e, 200, 20); print("walk", *W, sep="\n"); J['walk'] = [list(map(float, W[0])), list(map(float, W[1]))]
    print("\ndependent columns"); y = e['ret'][:, 0]; r = ls(D, y, 1e-10); b0 = r[0]-r[3][0]*r[0][1:].sum()/r[3][0][1:].sum(); print(r[0], r[1]); print(b0); print(hhls(D, y))
    Zc = center(curve(31, 1000)); Zx, Zy = np.delete(Zc, 5, 0), Zc[5]; H = Zx[:, :30]; bs = [fit(H, Zy[:30], u) for u in (lambda s: 1/s, ridge(200.), drop(3))]
    good &= ok("ridge against its own equations", abs(bs[1]-np.linalg.solve(H@H.T+200*eye(8), H@Zy[:30])).max(), 1e-12)
    for nm, v in zip(("all", "ridge", "three"), bs): print(nm, np.sqrt(v@v), np.sqrt(((Zy[:30]-v@H)**2).mean()), np.sqrt(((Zy[30:]-v@Zx[:, 30:])**2).mean()))
    V1, V2 = [pca(e['ret'][:, s])[1][:7] for s in (slice(0, 300), slice(300, 600))]; Vt = turn(V1, V2)
    a, _, b = np.linalg.svd(V1@V2.T); good &= ok("Procrustes against LAPACK", abs(Vt-a@b@V2).max(), 1e-12)
    print("cosines", cosines(V1, V2)); print("before", abs((V1*V2).sum(1))); print("turned", (V1*Vt).sum(1))
    print("\nstreaming"); R = np.zeros((10, 10))
    for t in range(0, 500, 25): R = fold(1, R, Y[:, t:t+25])
    l = live(R); good &= ok("20 batches against one PCA", abs(l[2]-p[0]).max(), 1e-11)
    cloud = np.array([[.9, .3], [.5, .9]])@mat(5, 2, 240); q = pca(cloud); J['cloud'] = cloud.tolist(); J['cl'] = [q[0].tolist(), q[1].tolist()]; print("cloud", q)
    Rr = {1.: np.zeros((10, 10)), .97: np.zeros((10, 10))}; YY = np.hstack([curve(7, 300), curve(7, 600)[:, 300:]*2.]); tr = {1.: [], .97: []}
    for t in range(600):
        for lam in Rr:
            Rr[lam] = fold(lam, Rr[lam], YY[:, t:t+1])
            if t >= 20 and t % 5 == 0: tr[lam].append(float(np.sqrt(live(Rr[lam])[2][0])))
    J['live'] = [tr[1.], tr[.97]]; print("live level sd", tr[1.][-1], tr[.97][-1], tr[1.][55])
    print("\nall agree" if good else "\nSOMETHING DIFFERS")
    if '--json' in sys.argv: json.dump(J, open('res.json', 'w'), default=float)
