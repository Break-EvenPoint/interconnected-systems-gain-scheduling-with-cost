import unittest, csv
import numpy as np
from experiment import *

class Verification(unittest.TestCase):
    def test_paths(self):
        self.assertEqual(len(PATHS),59049)
        self.assertEqual(len(np.unique(PATHS,axis=0)),59049)
    def test_coupling_cancellation(self):
        a,_=plant(4); b,_=plant(0)
        np.testing.assert_allclose((a-b)@np.array([.5,.3,.5,.3]),0,atol=1e-12)
    def test_compressed_cost(self):
        p=PATHS[12345]; c=enumerate_costs(2,'alternating')[12345]
        k,_,_=trajectory(2,'alternating',p,.2)
        self.assertAlmostEqual(c,k['physical_cost'],places=10)
    def test_all_conditions(self):
        with (ROOT/'results/kpi_sweep.csv').open() as f: rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),648)
        d={(r['scenario'],float(r['alpha']),float(r['lambda_']),r['strategy']):r for r in rows}
        for s in SCENARIOS:
            for a in ALPHAS:
                last=11
                for l in LAMBDAS:
                    j=d[s,a,l,'joint']; n=int(j['switches']); self.assertLessEqual(n,last); last=n
                    for strategy in ['fixed','ignore_cost','independent']:
                        b=d[s,a,l,strategy]
                        self.assertLessEqual(float(j['total_cost']),float(b['total_cost'])+1e-10)
                        if a==0 and strategy=='independent': self.assertAlmostEqual(float(j['total_cost']),float(b['total_cost']),places=10)
    def test_zero_equilibrium(self):
        for a in ALPHAS:
            for mode in range(9):
                P,_,_,_=segment(a,[0,0],mode)
                np.testing.assert_allclose(P@np.array([0,0,0,0,1]),[0,0,0,0,1],atol=1e-12)
if __name__=='__main__': unittest.main()
