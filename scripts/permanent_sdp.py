import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import TASK_DIR
import sos_target as S
import cvxpy as cp
import numpy as np

for case in S.CASES:
    t0=time.time()
    G, basis = S.target(case, S.F(0))
    G1, _ = S.target(case, S.F(1))
    norm = {e: G.get(e, S.F(0)) - G1.get(e, S.F(0)) for e in set(G)|set(G1)}
    norm = {e:v for e,v in norm.items() if v}
    M = len(basis)
    Q = cp.Variable((M, M), symmetric=True)
    c = cp.Variable()
    exps = set(G) | set(norm)
    pairs = {}
    for i in range(M):
        for j in range(M):
            e = tuple(a+b for a,b in zip(basis[i], basis[j]))
            pairs.setdefault(e, []).append((i,j))
    cons = [Q >> 0]
    for e, lst in pairs.items():
        lhs = sum(Q[i,j] for i,j in lst)
        rhs = float(G.get(e, 0)) - c * float(norm.get(e, 0))
        cons.append(lhs == rhs)
    for e in exps:
        if e not in pairs:
            assert abs(float(G.get(e,0))) < 1e-12 and abs(float(norm.get(e,0))) < 1e-12, (case, e)
    prob = cp.Problem(cp.Maximize(c), cons)
    try:
        prob.solve(solver=cp.CLARABEL, verbose=False)
        print(case, 'status', prob.status, 'c=', None if c.value is None else round(float(c.value),8), 'time', round(time.time()-t0,1), flush=True)
    except Exception as ex:
        print(case, 'ERR', repr(ex)[:200], flush=True)
