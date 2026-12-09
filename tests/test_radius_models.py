import csv, json, tempfile, unittest
from pathlib import Path
from types import SimpleNamespace
import pandas as pd
from pycasta2.radius_models import load_param, lookup_records, assign

class RadiusTests(unittest.TestCase):
    def temp(self,text):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup)
        p=Path(t.name)/'data';p.write_text(text);return p
    def test_param(self):
        table,duplicates=load_param(self.temp('resi atom chrg epsi sigm radi end\nASP CG 0 0 3.75 1.675 # note\nASP CG 0 0 3.75 1.675\n'))
        self.assertEqual(table[('ASP','CG')],1.675);self.assertEqual(len(duplicates),1)
    def test_conflict(self):
        with self.assertRaises(ValueError):load_param(self.temp('GLY N 0 0 0 1.6\nGLY N 0 0 0 1.7\n'))
    def test_order(self):
        rows=[dict(residue_name='GLY',atom_name=a) for a in ['O','N','O']]
        values,_=lookup_records(rows,{('GLY','N'):1.625,('GLY','O'):1.48})
        self.assertEqual(values,[1.48,1.625,1.48])
    def test_unknown(self):
        with self.assertRaises(ValueError):lookup_records([dict(residue_name='UNK',atom_name='X')],{})
    def test_zero(self):
        with self.assertRaises(ValueError):lookup_records([dict(residue_name='ASP',atom_name='HD')],{('ASP','HD'):0})
    def reference(self):
        f=json.loads(Path(__file__).with_name('vadar14_1fkf_reference.json').read_text())
        df=pd.DataFrame(f['coordinates'],columns=['x_coord','y_coord','z_coord'])
        return f,SimpleNamespace(df={'ATOM':df})
    def test_vadar15_reproduces_vadar14_1fkf_observations(self):
        f,_=self.reference()
        with Path(__file__).with_name('vadar14_1fkf_observed.csv').open(newline='',encoding='utf-8-sig') as h:
            rows=list(csv.DictReader(h))
        self.assertEqual(len(rows),832)
        df=pd.DataFrame(f['coordinates'],columns=['x_coord','y_coord','z_coord'])
        df['residue_name']=[x['res'] for x in rows];df['atom_name']=[x['atom'] for x in rows]
        values,meta=assign('vadar15_richards',SimpleNamespace(df={'ATOM':df}),f['coordinates'],'unused',[],probe=1.4)
        self.assertEqual(meta['base_atomic_radii'],f['atomic_radii'])
        self.assertEqual(values,[round(v+1.4,8) for v in f['atomic_radii']])
    def test_single_structure_model_removed(self):
        from pycasta2.radius_models import MODELS
        f,p=self.reference()
        self.assertNotIn('vadar14_richards',MODELS)
        with self.assertRaises(ValueError):assign('vadar14_richards',p,f['coordinates'],'unused',[])
    def test_legacy(self):
        f,p=self.reference()
        values,_=assign('legacy_element',p,f['coordinates'],'unused',[1.5]*832)
        self.assertEqual(values,[1.5]*832)
        inflated,_=assign('legacy_element',p,f['coordinates'],'unused',[1.5]*832,probe=1.4)
        self.assertEqual(inflated,[round(1.5+1.4,8)]*832)
    def test_alpha(self):
        df=pd.DataFrame([dict(x_coord=0.,y_coord=0.,z_coord=0.,chain_id='A',residue_number=1,residue_name='GLY',atom_name='N')])
        values,m=assign('alpha41_opls',SimpleNamespace(df={'ATOM':df}),[[0.,0.,0.]],'unused',[],param_file=self.temp('GLY N 0 0 0 1.625\n'),probe=1.4)
        self.assertEqual(values,[3.025]);self.assertEqual(m['base_atomic_radii'],[1.625])
    def test_explicit(self):
        f,p=self.reference()
        path=self.temp(json.dumps(dict(coordinates=f['coordinates'],atomic_radii=f['atomic_radii'])))
        values,_=assign('explicit',p,f['coordinates'],'unused',[],radii_file=path)
        self.assertEqual(values,f['atomic_radii'])

if __name__=='__main__':unittest.main()
