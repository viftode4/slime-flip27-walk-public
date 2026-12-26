# Flip-graph random walk for a GF(2) 4-tensor: three-input product in A = GF(2)[x,y]/(x^3,y^2).
# Terms are (u,v,w,z) bitmasks over 6 basis monomials. A flip keeps two modes of a pair of terms
# shared and rewrites the other two modes, so every term stays rank one. Run with -I.
import random, sys, time

MON = [(p, q) for p in range(3) for q in range(2)]  # basis x^p y^q, index = bit position
IDX = {m: i for i, m in enumerate(MON)}

def mul(i, j):
    p = MON[i][0] + MON[j][0]; q = MON[i][1] + MON[j][1]
    if p >= 3 or q >= 2:
        return None
    return IDX[(p, q)]

# target: T[i][j][k] = product e_i e_j e_k as a vector over l
def target():
    S = set()
    for i in range(6):
        for j in range(6):
            for k in range(6):
                ij = mul(i, j)
                if ij is None:
                    continue
                l = mul(ij, k)
                if l is None:
                    continue
                S.add((i, j, k, l))
    return S

def tensor_of(terms):
    acc = {}
    for t in terms:
        for a in range(6):
            if not (t[0] >> a) & 1: continue
            for b in range(6):
                if not (t[1] >> b) & 1: continue
                for c in range(6):
                    if not (t[2] >> c) & 1: continue
                    for d in range(6):
                        if not (t[3] >> d) & 1: continue
                        key = (a, b, c, d)
                        acc[key] = acc.get(key, 0) ^ 1
    return {k for k, v in acc.items() if v}

def verify(terms, T):
    return tensor_of(terms) == T

def reduce_terms(terms):
    # drop zero factors; cancel equal pairs; merge two terms equal in three modes
    # (a⊗b⊗c⊗d + a⊗b⊗c⊗e = a⊗b⊗c⊗(d+e)), which lowers rank by one
    out = [t for t in terms if all(t)]
    cnt = {}
    for t in out: cnt[t] = cnt.get(t, 0) ^ 1
    out = [t for t, c in cnt.items() if c]
    changed = True
    while changed:
        changed = False
        for i in range(len(out)):
            for j in range(i + 1, len(out)):
                ti, tj = out[i], out[j]
                diff = [m for m in range(4) if ti[m] != tj[m]]
                if len(diff) == 1:
                    m = diff[0]
                    merged = list(ti); merged[m] = ti[m] ^ tj[m]
                    if not merged[m]:
                        out = [t for k, t in enumerate(out) if k not in (i, j)]
                    else:
                        out[i] = tuple(merged); del out[j]
                    changed = True
                    break
            if changed: break
    return out

def walk(T, seed, flips, start=None):
    rng = random.Random(seed)
    terms = list(start)
    # naive start: T is already a set of unit terms
    best = len(terms); best_terms = list(terms)
    for step in range(flips):
        n = len(terms)
        if n < 2: break
        # collect candidate pairs sharing two modes (flattenable)
        i = rng.randrange(n)
        mi = rng.randrange(4)
        # pick j sharing the same factor in mode a and another mode b
        cands = []
        ti = terms[i]
        for j in range(n):
            if j == i: continue
            tj = terms[j]
            shared = [m for m in range(4) if ti[m] == tj[m]]
            if len(shared) >= 2:
                cands.append((j, shared))
        if not cands: continue
        j, shared = rng.choice(cands)
        tj = terms[j]
        s1, s2 = shared[0], shared[1]
        rest = [m for m in range(4) if m not in (s1, s2)]
        p, q = rest
        # term i: (x=ti[p], y=ti[q]); term j: (tj[p], tj[q]); shared modes s1,s2 identical
        # m*(x_i) y_i + m*x_j y_j in modes p,q: rewrite as flip on p with y
        a = ti[p]; b = ti[q]; c = tj[p]; d = tj[q]
        ni = list(ti); nj = list(tj)
        if rng.random() < 0.5:
            # a⊗b + c⊗d = (a+c)⊗b + c⊗(b+d)
            ni[p] = a ^ c; ni[q] = b
            nj[p] = c; nj[q] = b ^ d
        else:
            # a⊗b + c⊗d = a⊗(b+d) + (a+c)⊗d
            ni[p] = a; ni[q] = b ^ d
            nj[p] = a ^ c; nj[q] = d
        terms[i] = tuple(ni); terms[j] = tuple(nj)
        terms = reduce_terms(terms)
        if len(terms) < best and verify(terms, T):
            best = len(terms); best_terms = list(terms)
    return best, best_terms

if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    flips = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    T = target()
    naive = [(1 << a, 1 << b, 1 << c, 1 << d) for (a, b, c, d) in T]
    print('target entries', len(T), 'naive rank', len(naive), 'naive verified', verify(naive, T), flush=True)
    t0 = time.time()
    best, bt = walk(T, seed, flips, start=naive)
    ok = verify(bt, T)
    print('seed', seed, 'best rank', best, 'verified', ok, 'secs', round(time.time() - t0, 1), flush=True)
