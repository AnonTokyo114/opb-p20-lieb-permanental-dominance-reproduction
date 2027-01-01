import sys, time, json, os
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import ROOT, TASK_DIR, SUBMISSION_DIR
import sos_target as S
import cvxpy as cp
import numpy as np

TARGETS = {"A4": F(3,2), "C5": F(6), "D5+": F(5), "D5-": F(7), "F20_0": F(6), "F20_2": F(4)}
# A4 target is sharp (max=lambda 0); use slightly smaller rational margin for interior PSD.
USE = dict(TARGETS); USE["A4"] = F(2999999, 2000000)   # 1.4999995
K = 1 << 30   # denominator for rounding free variables

def build(case):
    G, basis = S.target(case, F(0))
    G1, _ = S.target(case, F(1))
    norm = {e: G.get(e, F(0)) - G1.get(e, F(0)) for e in set(G)|set(G1)}
    norm = {e:v for e,v in norm.items() if v}
    return G, norm, basis

def solve_q(case, G, norm, basis, cval):
    M = len(basis)
    Q = cp.Variable((M, M), symmetric=True)
    lam = cp.Variable()
    pairs = {}
    for i in range(M):
        for j in range(M):
            e = tuple(a+b for a,b in zip(basis[i], basis[j]))
            pairs.setdefault(e, []).append((i,j))
    cons = [Q >> lam*np.eye(M)]
    for e, lst in pairs.items():
        lhs = sum(Q[i,j] for i,j in lst)
        rhs = float(G.get(e, 0)) - float(cval) * float(norm.get(e, 0))
        cons.append(lhs == rhs)
    prob = cp.Problem(cp.Maximize(lam), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    return np.array(Q.value), float(lam.value), prob.status

def rref_exact(A, b):
    # A: list of rows (Fractions), b: list Fraction; returns RREF rows, rhs, pivots
    m = len(A); n = len(A[0])
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    piv = []; r = 0
    for col in range(n):
        p = None
        for i in range(r, m):
            if M[i][col] != 0:
                p = i; break
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][col]
        M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][col] != 0:
                fac = M[i][col]
                M[i] = [a - fac*bb for a, bb in zip(M[i], M[r])]
        piv.append(col); r += 1
        if r == m: break
    # consistency
    for i in range(r, m):
        if M[i][n] != 0:
            raise Exception('inconsistent')
    return M, piv, r

def rationalize(case, cval, K):
    G, norm, basis = build(case)
    M = len(basis)
    Qv, lam, status = solve_q(case, G, norm, basis, cval)
    cols = [(i,j) for i in range(M) for j in range(i, M)]
    colidx = {p:k for k,p in enumerate(cols)}
    exps = {}
    for i in range(M):
        for j in range(M):
            e = tuple(a+b for a,b in zip(basis[i], basis[j]))
            exps[e] = exps.get(e, 0) + 1
    all_exp = sorted(set(exps) | set(G) | set(norm))
    A = []; b = []
    for e in all_exp:
        row = [F(0)]*len(cols)
        for i in range(M):
            for j in range(M):
                if tuple(a+b for a,b in zip(basis[i], basis[j])) == e:
                    k = colidx[(min(i,j), max(i,j))]
                    row[k] += 1
        A.append(row)
        b.append(F(G.get(e, 0)) - cval * norm.get(e, 0))
    Mx, piv, rank = rref_exact(A, b)
    free = [k for k in range(len(cols)) if k not in piv]
    # round free values from Qv
    y = {}
    for k in free:
        i, j = cols[k]
        val = float(Qv[i, j])
        num = round(val * K)
        y[k] = F(num, K)
    q = {}
    for k in piv:
        i, j = cols[k]
        # pivot row index = piv.index(k)
        row = Mx[piv.index(k)]
        val = row[-1]
        for f in free:
            if row[f] != 0:
                val -= row[f] * y[f]
        q[k] = val
    for k in free:
        q[k] = y[k]
    Q = [[F(0)]*M for _ in range(M)]
    for k, (i, j) in enumerate(cols):
        Q[i][j] = q[k]; Q[j][i] = q[k]
    # verify exact identity and PSD using checker funcs
    import importlib.util
    spec = importlib.util.spec_from_file_location('permcheck', str(TASK_DIR / 'check.py'))
    ck = importlib.util.module_from_spec(spec); spec.loader.exec_module(ck)
    proof = {"case": case, "margin": str(cval), "gram": [[str(x) for x in row] for row in Q]}
    try:
        ck.verify(proof)
        ok = True; err = ''
    except Exception as ex:
        ok = False; err = str(ex)
    # stats
    allq = [x for row in Q for x in row if x != 0]
    maxbits = max(max(abs(x.numerator).bit_length(), x.denominator.bit_length()) for x in allq) if allq else 0
    maxlen = max(len(str(x)) for x in allq) if allq else 0
    Qf = np.array([[float(x) for x in row] for row in Q])
    mineig = float(np.linalg.eigvalsh((Qf+Qf.T)/2).min())
    return proof, ok, err, lam, maxbits, maxlen, mineig, M

if __name__ == '__main__':
    out = {"proofs": []}
    for case in S.CASES:
        cval = USE[case]
        t0=time.time()
        proof, ok, err, lam, maxbits, maxlen, mineig, M = rationalize(case, cval, K)
        print(case, 'ok', ok, err, 'lam_sdp', round(lam,10), 'maxbits', maxbits, 'maxlen', maxlen, 'mineig_exact_float', round(mineig,12), 'time', round(time.time()-t0,1), flush=True)
        if ok: out['proofs'].append(proof)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)
    out_path = SUBMISSION_DIR / 'proof.json'
    json.dump(out, open(out_path, 'w'), indent=1)
    print('wrote', len(out['proofs']), 'proofs to', out_path)
