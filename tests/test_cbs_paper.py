"""Paper Q/estimated-5 correlation, without changing the legacy CBS option."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from watercorr import predict, read_xyz

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT/'tests/cbs_paper'
K = 627.5094740631


class PaperCBS(unittest.TestCase):
    def test_paper_reference(self):
        largest = 0.
        for case in json.loads((FIXTURES/'reference.json').read_text())['rows']:
            paths = []
            for basis in ('Q','5'):
                path = FIXTURES/case[basis]['file']
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),case[basis]['sha256'])
                paths.append(path)
            rows = predict(paths[0],'CCSD(T)','Q',cbs_cc_q5=True,five_xyz=paths[1],atm=True)
            result = rows[-1]
            self.assertTrue(result['estimated'])
            expected = case['correlation']
            difference = abs(result['total']-expected['binding_kcal_mol'])
            largest = max(largest,difference)
            self.assertLess(difference,2e-8,case['cluster'])
            self.assertAlmostEqual(result['total'],result['one_body']+result['two_body'],places=8)
            d = result['correlation_details']
            for key, value in [('cluster_Q_Eh',expected['cluster_inputs_Eh'][0]),
                               ('cluster_5_estimated_Eh',expected['cluster_inputs_Eh'][1]),
                               ('cluster_CBS_Eh',expected['cluster_CBS_Eh']),
                               ('monomer_CBS_Eh',expected['monomer_CBS_Eh'])]:
                self.assertAlmostEqual(d[key],value,places=10)
            self.assertAlmostEqual(result['atm'],float(case['ATM_Q']),places=8)
            self.assertAlmostEqual(result['total_with_atm'],expected['binding_kcal_mol']+float(case['ATM_Q']),places=8)
        print('Maximum paper CCSD(T) Q/5 CBS correlation difference (kcal/mol):',largest)

    def test_reconstruction(self):
        xyz=ROOT/'examples/cluster_102.xyz'
        r=predict(xyz,'CCSD(T)','Q',cbs_cc_q5=True)[-1]
        manifest=json.loads((ROOT/'models/manifest.json').read_text())['models']
        refs=json.loads((ROOT/'models/cbs_cc_q5_provenance.json').read_text())['correlation_references_Eh']
        n=len(read_xyz(xyz))//9
        binding=[]
        for method,tag,basis,cardinal in [('CCSD(T)','ccsd_t','avqz','4'),('MP2','mp2','avqz','4'),('MP2','mp2','av5z','5')]:
            raw=predict(xyz,method,basis)[0]['total']
            native=next(m['reference_monomer_correlation_hartree'] for m in manifest if m['method']==tag and m['basis']==basis)
            binding.append(raw/K+n*(native-refs[method][cardinal]))
        b5=binding[0]+binding[2]-binding[1]
        e5=b5+n*refs['CCSD(T)']['5']
        eq=binding[0]+n*refs['CCSD(T)']['4']
        ecbs=(125*e5-64*eq)/61
        mcbs=(125*refs['CCSD(T)']['5']-64*refs['CCSD(T)']['4'])/61
        self.assertAlmostEqual(r['total'],(ecbs-n*mcbs)*K,places=8)
        self.assertAlmostEqual(r['correlation_details']['cluster_5_estimated_Eh'],e5,places=11)

    def test_interfaces_and_threads(self):
        q,f=FIXTURES/'w2_Q.xyz',FIXTURES/'w2_5.xyz'
        p=predict(q,'CCSD(T)','Q',cbs_cc_q5=True,five_xyz=f,atm=True,threads=2)[-1]
        self.assertFalse(p['same_geometry'])
        args=[str(q),'--method','CCSD(T)','--basis','Q','--cbs-cc-q5','--five-xyz',str(f),'--atm','--json']
        c=json.loads(subprocess.check_output([str(ROOT/'build/m-1b2b'),*args]))['results'][-1]
        py=json.loads(subprocess.check_output([sys.executable,'-m','watercorr',*args],cwd=ROOT))['results'][-1]
        for other in (c,py,predict(q,'CCSD(T)','Q',cbs_cc_q5=True,five_xyz=f,atm=True)[-1]):
            self.assertEqual(p['basis'],other['basis'])
            self.assertEqual(p['same_geometry'],other['same_geometry'])
            for key in ('one_body','two_body','total','atm','total_with_atm'):
                self.assertAlmostEqual(p[key],other[key],places=8)
            for key,value in p['correlation_details'].items():
                self.assertAlmostEqual(value,other['correlation_details'][key],places=11)

    def test_defaults_and_selection(self):
        xyz=ROOT/'examples/ring_trimer.xyz'
        plain=predict(xyz)
        enhanced=predict(xyz,cbs_cc_q5=True)
        self.assertEqual(plain,enhanced[:-1])
        self.assertEqual(enhanced[-1]['method'],'CCSD(T)')
        self.assertTrue(enhanced[-1]['same_geometry'])
        legacy=predict(xyz,'CCSD(T)',cbs=True)
        self.assertEqual(legacy[-1]['basis'],'CBS(T/Q)')
        self.assertNotIn('estimated',legacy[-1])
        explicit=predict(xyz,'CCSD(T)','Q',cbs_cc_q5=True,five_xyz=xyz)
        implicit=predict(xyz,'CCSD(T)','Q',cbs_cc_q5=True)
        self.assertEqual(explicit,implicit)
        d=predict(xyz,'CCSD(T)','D',cbs_cc_q5=True,atm=True)[-1]
        self.assertEqual(d['atm_basis'],'aug-cc-pVQZ')

    def test_reference_provenance(self):
        meta=json.loads((ROOT/'models/cbs_cc_q5_provenance.json').read_text())
        path=ROOT/'models'/meta['reference_file']
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),meta['reference_file_sha256'])
        refs=meta['correlation_references_Eh']
        self.assertEqual([float(x) for x in path.read_text().split()[1:]],
                         [refs['MP2']['4'],refs['MP2']['5'],refs['CCSD(T)']['4'],refs['CCSD(T)']['5']])

    def test_invalid(self):
        xyz=ROOT/'examples/dimer.xyz'
        for kwargs in (dict(cbs=True,cbs_cc_q5=True),dict(method='MP2',cbs_cc_q5=True),
                       dict(five_xyz=xyz),dict(cbs_cc_q5=True,five_xyz=ROOT/'examples/ring_trimer.xyz')):
            with self.assertRaises(ValueError):predict(xyz,**kwargs)
        for extra in (['--cbs','--cbs-cc-q5'],['--method','MP2','--cbs-cc-q5'],
                      ['--five-xyz',str(xyz)],['--cbs-cc-q5','--five-xyz',str(ROOT/'examples/ring_trimer.xyz')]):
            run=subprocess.run([str(ROOT/'build/m-1b2b'),str(xyz),'--json',*extra],capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0)
            self.assertEqual(run.stdout,'')
        with tempfile.TemporaryDirectory() as temp:
            models=Path(temp)
            for name in ('ccsd_t_avqz.bin','mp2_avqz.bin','mp2_av5z.bin'):
                (models/name).symlink_to(ROOT/'models'/name)
            for content in ('','M1B2B_CC_Q5_REFS_V1\n0 0 0 0\n'):
                (models/'cbs_cc_q5_refs.dat').write_text(content)
                with self.assertRaisesRegex(ValueError,'reference'):
                    predict(xyz,'CCSD(T)','Q',cbs_cc_q5=True,models=models)


if __name__=='__main__':
    unittest.main()
