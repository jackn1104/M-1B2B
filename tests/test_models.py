"""Independent reference, interface, and failure-mode tests."""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from watercorr import predict, extrapolate

ROOT = Path(__file__).resolve().parents[1]
ALIASES = {'mp2':'MP2', 'ccsd':'CCSD', 't':'(T)', 'ccsd_t':'CCSD(T)'}

class Models(unittest.TestCase):
    def test_reference(self):
        differences=[]
        shifts=json.loads((ROOT/'tests/cutoff_shifts.json').read_text())
        for r in json.loads((ROOT/'tests/reference.json').read_text()):
            p=predict(ROOT/f'examples/{r["example"]}.xyz', ALIASES[r['method']], r['basis'])[0]
            for k in ('one_body','two_body'):
                shift=shifts.get(r['example']+'/'+r['method']+'/'+r['basis'],0.) if k=='two_body' else 0.
                d=abs(p[k]-r[k]-shift);differences.append(d)
                self.assertLess(d, 2e-6, (r['example'],r['method'],r['basis'],k,d))
        print('Maximum difference from research Python (kcal/mol):',max(differences))

    def test_checksums(self):
        rows=json.loads((ROOT/'models/manifest.json').read_text())['models']
        self.assertEqual(len(rows),13)
        for row in rows:
            self.assertEqual(hashlib.sha256((ROOT/'models'/row['file']).read_bytes()).hexdigest(),row['sha256'])

    def test_interfaces(self):
        xyz=ROOT/'examples/cluster_102.xyz'
        p=predict(xyz,cbs=True,threads=2)
        c=json.loads(subprocess.check_output([str(ROOT/'build/water-correlation'),str(xyz),'--cbs','--threads','2','--json']))['results']
        self.assertEqual(len(p),9)
        for a,b in zip(p,c):
            self.assertEqual((a['method'],a['basis']),(b['method'],b['basis']))
            for k in ('one_body','two_body','total'):self.assertAlmostEqual(a[k],b[k],places=8)
        serial=predict(xyz,cbs=True)
        for a,b in zip(p,serial):self.assertAlmostEqual(a['total'],b['total'],places=8)

    def test_cbs(self):
        self.assertAlmostEqual(extrapolate(-2+7/4**3,-2+7/5**3,4,5),-2)
        with self.assertRaises(ValueError):extrapolate(1,2,5,4)

    def test_invalid_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'bad.xyz'
            for text in ('', '6\nempty\n', '3\nx\nH 0 0 0\nO 1 0 0\nH 0 1 0\n',
                         '3\nx\nO 0 0 0\nH nan 0 0\nH 0 1 0\n',
                         '3\nx\nO 0 0 0\nH 4 0 0\nH 0 4 0\n'):
                f.write_text(text)
                with self.assertRaises(ValueError):predict(f)
            (Path(tmp)/'mp2_avdz.bin').write_bytes(b'BGFIT002')
            with self.assertRaisesRegex(ValueError,'Truncated'):
                predict(ROOT/'examples/dimer.xyz','MP2','D',models=tmp)
        with self.assertRaises(ValueError):predict(ROOT/'examples/dimer.xyz','CCSD','5')

    def test_monomer(self):
        lines=(ROOT/'examples/dimer.xyz').read_text().splitlines()
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'water.xyz';f.write_text('3\nMonomer\n'+'\n'.join(lines[2:5])+'\n')
            for row in predict(f):self.assertEqual(row['two_body'],0.)

    def test_hard_cutoff(self):
        from watercorr import read_xyz
        mon=read_xyz(ROOT/'examples/dimer.xyz')[:9]
        origin=mon[:3];mon=[v-origin[i%3] for i,v in enumerate(mon)]
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'pair.xyz'
            for r in (15.,15.000001):
                coords=mon+[v+(r if i%3==0 else 0) for i,v in enumerate(mon)]
                lines=['6','Boundary test']
                for i in range(6):
                    lines.append(('O' if i%3==0 else 'H')+' '+' '.join(str(v) for v in coords[3*i:3*i+3]))
                f.write_text('\n'.join(lines)+'\n')
                for row in predict(f):
                    if r>15:self.assertEqual(row['two_body'],0.)
                    else:self.assertNotEqual(row['two_body'],0.)

    def test_rigid_invariance(self):
        xyz=ROOT/'examples/ring_trimer.xyz'
        original=predict(xyz)
        lines=xyz.read_text().splitlines();rotated=lines[:2]
        for line in lines[2:]:
            el,x,y,z=line.split();x,y,z=map(float,(x,y,z))
            rotated.append(f'{el} {-y+3:.12f} {x-2:.12f} {z+1:.12f}')
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'rotated.xyz';f.write_text('\n'.join(rotated)+'\n')
            for a,b in zip(original,predict(f)):
                self.assertAlmostEqual(a['total'],b['total'],places=8)

if __name__=='__main__':unittest.main()
