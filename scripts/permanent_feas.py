import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import TASK_DIR
import sos_target as S
import cvxpy as cp
import numpy as np
TARGETS = {"A4": S.F(3,2), "C5": S.F(6), "D5+": S.F(5), "D5-": S.F(7), "F20_0": S.F(6), "F20_2": S.F(4)}
for case in S.CASES:
    t0=time.time()
    G, basis = S.target(case, S.F(0))
    G1, _ = S.target(case, S.F(1))
    norm = {e: G.get(e, S.F(0)) - G1.get(e, S.F(0)) for e in set(G)|set(G1)}
    norm = {e:v for e,v in norm.items() if v}
    cval = float(TARGETS[case])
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
        rhs = float(G.get(e, 0)) - cval * float(norm.get(e, 0))
        cons.append(lhs == rhs)
    prob = cp.Problem(cp.Maximize(lam), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    Qv = np.array(Q.value)
    print(case, 'status', prob.status, 'target', cval, 'max lambda_min', round(float(lam.value),8), 'Q min eig', round(float(np.linalg.eigvalsh((Qv+Qv.T)/2).min()),8), 'time', round(time.time()-t0,1), flush=True)
