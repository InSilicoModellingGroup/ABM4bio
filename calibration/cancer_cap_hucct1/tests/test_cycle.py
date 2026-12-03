#!/usr/bin/env python3
"""Integration regressions against the compiled engine; temporary outputs auto-delete.
Run: python3 calibration/cancer_cap_egi1_15s/tests/test_cycle.py
"""
import csv
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parents[1]
ENGINE = Path(os.environ.get('ABM_BIN', REPO / 'build/ABM4bio')).resolve()

class CycleTests(unittest.TestCase):
    def simulate(self, growth=0, division=1, width=0, phase=1, age=0,
                 steps=60, timing=(20,50,70), fate=False):
        with tempfile.TemporaryDirectory(prefix='egi1_cycle_') as tmp:
            path=Path(tmp)
            changes={'number_of_time_steps':steps,'visualization_interval':0,'statistics_interval':1,
                'alive_CC/can_divide/doubling_time_h':2,
                'alive_CC/can_divide/doubling_time_relative_halfwidth':width,
                'alive_CC/can_grow/probability':growth,'alive_CC/can_grow/diameter_rate':0.001,
                'alive_CC/can_divide/probability':division,'alive_CC/can_divide/influence_ratio':0,
                'alive_CC/G1/duration':timing[0], 'alive_CC/G1_to_Sy/duration':timing[1],
                'alive_CC/G1_to_Di/duration':timing[2]}
            for ph in ['alive_CC','early_apopt_CC','late_apopt_CC']:
                changes[ph+'/can_migrate']='false'
                for chemical in ['H2O2','NO2_','spontaneous']:
                    changes[ph+'/can_transform/'+chemical+'/probability']=0
            if fate:
                changes.update({'alive_CC/can_transform/spontaneous/probability':1,
                    'alive_CC/can_transform/spontaneous/time_window_open':1,
                    'alive_CC/can_transform/spontaneous/time_window_close':720})
            lines=[]
            for line in (ROOT/'template.csv').read_text().splitlines():
                fields=line.split(',');key=fields[0].strip()
                if key in changes:fields[2]=' '+str(changes[key]);line=','.join(fields)
                lines.append(line)
            (path/'input.csv').write_text('\n'.join(lines)+'\n')
            (path/'cells.dat').write_text(f'1\n0 0 0 15 1 0 0 0 1 0 0 0 1 {phase} {age}\n')
            env=os.environ.copy()
            for k in ['OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS']:env[k]='1'
            cache=(ENGINE.parent/'CMakeCache.txt').read_text()
            bdm=Path(next(x.split('=',1)[1] for x in cache.splitlines() if x.startswith('BioDynaMo_DIR:PATH='))).parents[1]
            env.update(BDMSYS=str(bdm),ROOTSYS=str(bdm/'third_party/root'))
            env['LD_LIBRARY_PATH']=':'.join(map(str,[ENGINE.parent,bdm/'lib',bdm/'third_party/root/lib']))+':'+env.get('LD_LIBRARY_PATH','')
            result=subprocess.run([str(ENGINE),'input.csv','1234'],cwd=path,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=60)
            self.assertEqual(result.returncode,0,result.stdout[-5000:])
            with (path/'results/stats.csv').open() as f:
                rows=list(csv.DictReader(f,skipinitialspace=True))
            self.assertEqual(len(rows),steps+1)
            return [{k:float(v) for k,v in row.items()} for row in rows]

    def phases(self,row,pheno=1):
        return tuple(int(row[f'N_cells_pheno_{pheno}_{p}']) for p in ['G1','Sy','G2','Di'])

    def test_order_and_both_daughters_reset(self):
        r=self.simulate()
        for step,expected in [(0,(1,0,0,0)),(5,(1,0,0,0)),(6,(0,1,0,0)),
                              (14,(0,1,0,0)),(15,(0,0,1,0)),(19,(0,0,1,0)),
                              (20,(2,0,0,0)),(40,(4,0,0,0)),(60,(8,0,0,0))]:
            self.assertEqual(self.phases(r[step]),expected,(step,r[step]))
        self.assertTrue(all(x['N_cells']==sum(self.phases(x)) for x in r))

    def test_growth_cannot_reverse_or_stall_cycle(self):
        a=self.simulate(growth=0);b=self.simulate(growth=1)
        self.assertEqual([self.phases(x) for x in a],[self.phases(x) for x in b])

    def test_timing_scale_does_not_add_another_clock(self):
        a=self.simulate(timing=(20,50,70));b=self.simulate(timing=(40,100,140))
        self.assertEqual([self.phases(x) for x in a],[self.phases(x) for x in b])

    def test_division_block_waits_in_g2(self):
        r=self.simulate(division=0)
        self.assertTrue(all(self.phases(x)==(0,0,1,0) for x in r[15:]))
        self.assertTrue(all(x['N_cells']==1 for x in r))

    def test_initial_s_and_g2_are_predivision(self):
        for phase,age,first_division in [(2,35,10),(3,60,3)]:
            with self.subTest(phase=phase):
                r=self.simulate(phase=phase,age=age,steps=25)
                self.assertEqual(next(i for i,x in enumerate(r) if x['N_cells']==2),first_division)
                self.assertEqual(self.phases(r[first_division]),(2,0,0,0))

    def test_apoptotic_phase_is_preserved_and_frozen(self):
        r=self.simulate(phase=2,age=35,fate=True,steps=30)
        self.assertTrue(all(self.phases(x,2)==(0,1,0,0) for x in r[1:]))
        self.assertTrue(all(x['N_cells']==1 for x in r))

    def test_halfwidth_bounds_first_division(self):
        r=self.simulate(width=0.25,steps=30)
        t=next(x['current_time'] for x in r if x['N_cells']>=2)
        self.assertGreaterEqual(t,1.5)
        self.assertLessEqual(t,2.5+0.1) # discretization at fixed dt

if __name__=='__main__':unittest.main(verbosity=2)
