"""Additional reproducible checks for the reconstructed experiment."""
from experiment import *
import json
checks={}
for dt in [.025,.0125]:
    c=enumerate_costs(2,'alternating',dt)+.2*SW
    i=np.argmin(c)
    checks[str(dt)]={'cost':float(c[i]),'path':PATHS[i].tolist()}
with (ROOT/'results/kpi_sweep.csv').open() as f: rows=list(csv.DictReader(f))
d={(r['scenario'],float(r['alpha']),float(r['lambda_']),r['strategy']):float(r['total_cost']) for r in rows}
diffs=[(d[s,a,l,'independent']-d[s,a,l,'joint'])/d[s,a,l,'independent'] for s in SCENARIOS for a in ALPHAS for l in LAMBDAS]
checks['independent_comparison']={'strict_improvements':sum(v>1e-10 for v in diffs),'mean_relative_improvement_pct':float(np.mean(diffs)*100)}
checks['fixed_mode_max_real_eigenvalue_by_alpha']={str(a):max(float(np.linalg.eigvals(plant(a)[0]-plant(a)[1]@feedback(m)).real.max()) for m in range(9)) for a in ALPHAS}
(ROOT/'results/additional_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))
