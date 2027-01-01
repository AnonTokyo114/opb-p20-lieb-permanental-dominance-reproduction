import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import ROOT, TASK_DIR, SUBMISSION_DIR
import permanent_cert as P
import cvxpy as cp, numpy as np
from fractions import Fraction as F
case='A4'; cval=F(3,2)
G,norm,basis=P.build(case); M=len(basis)
exps={}
for i in range(M):
    for j in range(M):
        e=tuple(a+b for a,b in zip(basis[i],basis[j])); exps.setdefault(e,[]).append((i,j))
Q=cp.Variable((M,M), symmetric=True); lam=cp.Variable()
cons=[Q >> lam*np.eye(M)]
for e,lst in exps.items():
    cons.append(sum(Q[i,j] for i,j in lst) == float(G.get(e,0)) - float(cval)*float(norm.get(e,0)))
prob=cp.Problem(cp.Maximize(lam), cons)
prob.solve(solver=cp.SCS, verbose=False, eps=1e-11, max_iters=500000)
Qv=np.array(Q.value); Qv=(Qv+Qv.T)/2
w,V=np.linalg.eigh(Qv)
idx=np.argsort(w)[-3:]
Qr=V[:,idx]@np.diag(w[idx])@V[:,idx].T
np.set_printoptions(precision=6, suppress=True, linewidth=200)
print('basis',basis)
print('Q rank3:')
print(Qr)
print('fractional approx small denom:')
for i in range(M):
    print([str(F(float(Qr[i,j])).limit_denominator(1000)) for j in range(M)])
# factor B rows = sqrt(w)*V^T
print('sqrt w', np.sqrt(w[idx]))
B=(np.sqrt(w[idx])[:,None])*V[:,idx].T
print('B rows:')
print(B)
print('B via fraction limit 1000:')
for r in range(3):
    print([str(F(float(B[r,j])).limit_denominator(1000)) for j in range(M)])
