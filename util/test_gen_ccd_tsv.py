#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for gen_ccd_tsv.py, using a small synthetic components.cif
(no network, no full CCD download).

Run:  python3 util/test_gen_ccd_tsv.py -v
"""

import gzip
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_ccd_tsv as g  # noqa: E402

SYNTHETIC_CIF = """\
# synthetic components.cif used by the unit test
data_AAA
_chem_comp.id                AAA
_chem_comp.pdbx_type         HETAIN
_chem_comp.name              'ADENINE ARABINOSE'
_chem_comp.pdbx_synonyms     ?
#

data_BBB
_chem_comp.id BBB
_chem_comp.pdbx_type HETAI
_chem_comp.name "CALCIUM ION"
#

data_CCC
_chem_comp.id CCC
_chem_comp.pdbx_type ATOMN
_chem_comp.name 'SOME NUCLEOTIDE'
#

data_DDD
_chem_comp.id DDD
_chem_comp.pdbx_type ATOMP
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
DDD C1
DDD O1
DDD H1
#

data_EEE
_chem_comp.id EEE
_chem_comp.name
;ETHANOL
;
_chem_comp.pdbx_synonyms 'ETOH, ETHYL ALCOHOL'
#

data_HOH
_chem_comp.id HOH
_chem_comp.pdbx_type HETAD
_chem_comp.name WATER
#

data_ALA
_chem_comp.id ALA
_chem_comp.pdbx_type ATOMP
_chem_comp.name ALANINE
#

data_AAA_DUP
_chem_comp.id AAA
_chem_comp.pdbx_type HETAIN
_chem_comp.name 'DUPLICATE BLOCK'
#
"""

EXPECTED = [
    ("AAA", "HETAIN", "O"),
    ("BBB", "HETAI", "I"),
    ("CCC", "ATOMN", "N"),
    ("DDD", "ATOMP", "P"),
    ("EEE", "ETHANOL", "X"),  # no pdbx_type -> name fallback, cameo X
]


class GenCcdTsvTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="ccdtsv_")
        self.cif = os.path.join(self.tmp, "components.cif")
        with open(self.cif, "w") as fh:
            fh.write(SYNTHETIC_CIF)
        self.out = os.path.join(self.tmp, "ccd_override.tsv")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _rows(self):
        with open(self.out) as fh:
            return [tuple(line.rstrip("\n").split("\t")) for line in fh if line.strip()]

    def test_parse_and_write(self):
        rc = g.main(["--from-cif", self.cif, "--out", self.out])
        self.assertEqual(rc, 0)
        rows = self._rows()
        self.assertEqual(rows, EXPECTED)

    def test_exclusions_and_stats(self):
        blocks = g.parse_components(SYNTHETIC_CIF)
        rows, stats = g.build_table(blocks)
        ids = [r[0] for r in rows]
        self.assertNotIn("HOH", ids)
        self.assertNotIn("ALA", ids)
        self.assertEqual(stats["water"], 1)
        self.assertEqual(stats["standard_aa"], 1)
        self.assertEqual(stats["duplicate"], 1)
        self.assertEqual(stats["no_pdbx_type"], 1)

    def test_keep_excluded(self):
        blocks = g.parse_components(SYNTHETIC_CIF)
        rows, _ = g.build_table(blocks, keep_excluded=True)
        ids = [r[0] for r in rows]
        self.assertIn("HOH", ids)
        self.assertIn("ALA", ids)
        hoh = [r for r in rows if r[0] == "HOH"][0]
        self.assertEqual(hoh, ("HOH", "HETAD", "O"))

    def test_gzip_input(self):
        gz = os.path.join(self.tmp, "components.cif.gz")
        with gzip.open(gz, "wb") as fh:
            fh.write(SYNTHETIC_CIF.encode("utf-8"))
        rc = g.main(["--from-cif", gz, "--out", self.out])
        self.assertEqual(rc, 0)
        self.assertEqual(self._rows(), EXPECTED)

    def test_deterministic_output(self):
        g.main(["--from-cif", self.cif, "--out", self.out])
        with open(self.out, "rb") as fh:
            first = fh.read()
        g.main(["--from-cif", self.cif, "--out", self.out])
        with open(self.out, "rb") as fh:
            second = fh.read()
        self.assertEqual(first, second)
        self.assertTrue(first.endswith(b"\n"))

    def test_missing_input(self):
        rc = g.main(["--from-cif", os.path.join(self.tmp, "nope.cif"), "--out", self.out])
        self.assertEqual(rc, 2)
        self.assertFalse(os.path.exists(self.out))


if __name__ == "__main__":
    unittest.main()
