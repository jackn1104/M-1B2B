"""Integrity checks for distributed source grids and release contents."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ReleaseData(unittest.TestCase):
    def test_grids(self):
        manifest = json.loads((ROOT/'data/manifest.json').read_text())
        self.assertEqual(len(manifest['grids']), 39)
        self.assertEqual(len(manifest['model_inputs']), 13)
        for grid in manifest['grids']:
            packed = (ROOT/grid['file']).read_bytes()
            self.assertEqual(hashlib.sha256(packed).hexdigest(), grid['sha256'])
            raw = gzip.decompress(packed)
            self.assertEqual(hashlib.sha256(raw).hexdigest(), grid['original_sha256'])
            self.assertEqual(sum(1 for _ in csv.DictReader(io.StringIO(raw.decode()))), grid['rows'])

    def test_fitting_data_not_distributed(self):
        manifest = json.loads((ROOT/'data/manifest.json').read_text())
        self.assertNotIn('fitting_geometries', manifest)
        self.assertFalse(any(p.is_file() for p in (ROOT/'data/fitting_dimers').rglob('*')))
        for row in manifest['model_inputs']:
            self.assertNotIn('fit_xyz_directory', row)

    def test_named_executable(self):
        args = [str(ROOT/'examples/dimer.xyz'), '--json']
        old = subprocess.check_output([str(ROOT/'build/water-correlation'), *args])
        named = subprocess.check_output([str(ROOT/'build/m-1b2b'), *args])
        self.assertEqual(json.loads(old), json.loads(named))
