import sys, json, importlib.util
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import ROOT, TASK_DIR, SUBMISSION_DIR
import sos_target as S
# exact small-denominator A4 Gram matrix at c = 3/2
Q = [
 [F(45,2), 0, 0, F(3,2), 0, F(3,2), F(3,2), 0],
 [0, F(9,2), F(9,2), 0, F(9,2), 0, 0, F(9,2)],
 [0, F(9,2), F(9,2), 0, F(9,2), 0, 0, F(9,2)],
 [F(3,2), 0, 0, F(1,2), 0, F(1,2), F(1,2), 0],
 [0, F(9,2), F(9,2), 0, F(9,2), 0, 0, F(9,2)],
 [F(3,2), 0, 0, F(1,2), 0, F(1,2), F(1,2), 0],
 [F(3,2), 0, 0, F(1,2), 0, F(1,2), F(1,2), 0],
 [0, F(9,2), F(9,2), 0, F(9,2), 0, 0, F(9,2)],
]
proof = {"case":"A4","margin":"3/2","gram":[[str(x) for x in row] for row in Q]}
spec = importlib.util.spec_from_file_location('permcheck', str(TASK_DIR / 'check.py'))
ck = importlib.util.module_from_spec(spec); spec.loader.exec_module(ck)
try:
    print('verify A4 exact:', ck.verify(proof))
except Exception as ex:
    print('VERIFY FAILED:', ex)
# rebuild full proof file
path = SUBMISSION_DIR / 'proof.json'
data = json.load(open(path))
data['proofs'] = [p for p in data['proofs'] if p['case'] != 'A4'] + [proof]
json.dump(data, open(path, 'w'), indent=1)
print('proof cases:', [p['case'] for p in data['proofs']])
