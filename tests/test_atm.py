"""Optional ATM: independent references, analytic limits, and unchanged defaults."""
import ctypes as ct
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from watercorr import predict, read_xyz
from watercorr.api import _engine

ROOT = Path(__file__).resolve().parents[1]
KCAL = 627.5094740631
BOHR = 0.529177210903


def native(grid: Path, coords: list[float], threads: int = 1) -> float:
    lib = _engine()
    lib.watercorr_atm.argtypes = [ct.c_char_p, ct.POINTER(ct.c_double), ct.c_int,
                                ct.c_int, ct.POINTER(ct.c_double), ct.c_char_p, ct.c_int]
    lib.watercorr_atm.restype = ct.c_int
    data = (ct.c_double * len(coords))(*coords)
    value, error = ct.c_double(), ct.create_string_buffer(2048)
    status = lib.watercorr_atm(str(grid).encode(), data, len(coords)//3, threads,
                              ct.byref(value), error, len(error))
    if status:
        raise ValueError(error.value.decode())
    return value.value * KCAL


def waters(oxygens: list[tuple[float, float, float]]) -> list[float]:
    coords = []
    angle = math.radians(105)
    for x, y, z in oxygens:
        coords.extend([x,y,z, x+.96,y,z,
                       x+.96*math.cos(angle),y+.96*math.sin(angle),z])
    return coords


class ATM(unittest.TestCase):
    def test_reference_and_preserved_results(self):
        differences = []
        for r in json.loads((ROOT/'tests/atm_reference.json').read_text()):
            xyz = ROOT/f'examples/{r["example"]}.xyz'
            self.assertEqual(hashlib.sha256(xyz.read_bytes()).hexdigest(), r['xyz_sha256'])
            plain = predict(xyz, 'CCSD(T)', r['basis'])[0]
            actual = predict(xyz, 'CCSD(T)', r['basis'], atm=True)[0]
            for k, v in plain.items():
                self.assertEqual(v, actual[k])
            difference = abs(actual['atm']-r['atm'])
            differences.append(difference)
            self.assertLess(difference, 1e-10)
            self.assertAlmostEqual(actual['total_with_atm'],actual['total']+r['atm'],places=9)
        print('Maximum ATM difference from independent research implementation (kcal/mol):',max(differences))

    def test_checksums(self):
        manifest = json.loads((ROOT/'models/atm/manifest.json').read_text())
        self.assertEqual(len(manifest['grids']),3)
        for r in manifest['grids']:
            self.assertEqual(hashlib.sha256((ROOT/'models/atm'/r['file']).read_bytes()).hexdigest(),r['sha256'])

    def test_cli_cbs_and_threads(self):
        xyz = ROOT/'examples/cluster_102.xyz'
        rows = predict(xyz,cbs=True,atm=True,threads=2)
        serial = predict(xyz,cbs=True,atm=True)
        cpp = json.loads(subprocess.check_output([str(ROOT/'build/m-1b2b'),str(xyz),'--cbs','--atm','--threads','2','--json']))['results']
        python = json.loads(subprocess.check_output([sys.executable,'-m','watercorr',str(xyz),'--cbs','--atm','--json'],cwd=ROOT))['results']
        self.assertEqual(len(rows),len(cpp))
        self.assertEqual(len(rows),len(python))
        for a, b, c, d in zip(rows,serial,cpp,python):
            self.assertEqual(a['atm'],b['atm'])
            self.assertEqual(a['atm_basis'],c['atm_basis'])
            for key in ('atm','total','total_with_atm'):
                self.assertAlmostEqual(a[key],c[key],places=8)
                self.assertAlmostEqual(a[key],d[key],places=8)
            if a['basis'].startswith('CBS') or a['basis']=='aug-cc-pV5Z':
                self.assertEqual(a['atm_basis'],'aug-cc-pVQZ')
                self.assertAlmostEqual(a['atm'],14.69084062856477,places=10)

    def test_invariance(self):
        xyz = read_xyz(ROOT/'examples/ring_trimer.xyz')
        grid = ROOT/'models/atm/avqz.dat'
        value = native(grid,xyz)
        transformed = []
        for i in range(0,len(xyz),3):
            x,y,z=xyz[i:i+3]
            transformed.extend([-y+4,x-3,z+2])
        swapped=[]
        for i in range(len(xyz)-9,-1,-9):
            swapped.extend(xyz[i:i+3]+xyz[i+6:i+9]+xyz[i+3:i+6])
        self.assertAlmostEqual(value,native(grid,transformed),places=12)
        self.assertAlmostEqual(value,native(grid,swapped),places=12)

    def test_analytic_and_dissociation(self):
        # Constant alpha=1 and ten unit weights: C9=30/pi, independent of interpolation.
        with tempfile.TemporaryDirectory() as temp:
            grid=Path(temp)/'constant.dat'
            grid.write_text('M1B2B_ATM_V1\n'+'1 '*10+'\n'+('1 '*10+'\n')*(18*9*11))
            tri=[(0,0,0),(3,0,0),(1.5,1.5*math.sqrt(3),0)]
            value=native(grid,waters(tri))
            expected=30/math.pi*(11/8)/(3/BOHR)**9*KCAL
            self.assertAlmostEqual(value,expected,places=13)
            self.assertAlmostEqual(native(grid,waters([(2*x,2*y,2*z) for x,y,z in tri])),value/512,places=13)
            self.assertLess(native(grid,waters([(0,0,0),(3,0,0),(6,0,0)])),0)
            self.assertEqual(native(grid,waters(tri[:1])),0)
            self.assertEqual(native(grid,waters(tri[:2])),0)

    def test_invalid(self):
        grid=ROOT/'models/atm/avdz.dat'
        with self.assertRaisesRegex(ValueError,'Coincident'):
            native(grid,waters([(0,0,0),(0,0,0),(3,0,0)]))
        with self.assertRaisesRegex(ValueError,'outside ATM'):
            native(grid,[0,0,0,1.4,0,0,0,1.4,0])
        with self.assertRaisesRegex(ValueError,'Nonfinite'):
            native(grid,[math.nan]*9)
        with tempfile.TemporaryDirectory() as temp:
            broken=Path(temp)/'bad.dat'
            broken.write_text('M1B2B_ATM_V1\n1 2\n')
            with self.assertRaises(ValueError):native(broken,waters([(0,0,0)]))
        with self.assertRaisesRegex(ValueError,'separate CCSD'):
            predict(ROOT/'examples/dimer.xyz','CCSD',atm=True)


if __name__=='__main__':
    unittest.main()
