import sys, time
sys.path.insert(0, '/home/claude/work/repo'); import os; os.chdir('/home/claude/work/repo')
import numpy as np
from core.xmon_model import XMONGridModel
from core.data_pipeline import _nominal_state
from core.grid_topology import get_ieee_case_data, build_ybus, compute_h_x
case = sys.argv[1]; T = int(sys.argv[2])
m = XMONGridModel(case_name=case); est = m.estimator
N = est.N; x0 = _nominal_state(case)
_, G, B = build_ybus(get_ieee_case_data(case))
rng = np.random.RandomState(7)
Lq = np.sqrt(np.diag(est.Q)); Lr = np.sqrt(np.diag(est.R))
x = x0.copy(); nis=[]; t0=time.perf_counter()
for k in range(T):
    x = x + rng.normal(0,1,size=x.size)*Lq
    z = compute_h_x(x,G,B) + rng.normal(0,1,size=3*N)*Lr
    r = est.step(z); nis.append(r['nis'])
dt=(time.perf_counter()-t0)/T
nis=np.array(nis); m_=3*N
blocks=[nis[i:i+25].mean()/m_ for i in range(0,T,25)]
print(case,'sec/step %.4f'%dt,'NIS/m per 25-cycle block:',np.round(blocks,2))
