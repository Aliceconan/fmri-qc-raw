#!/usr/bin/env python3
"""qc_shim.py 第 [2b] 层（扫描框分组 × PE 极性）回归测试，合成数据，不读 DICOM。

出处：CHANGELOG §20——同 session 两套同规格 0.9mm 协议各自摆位、各带 reverse，
旧判据只看「同规格分成几组」，把两对各自正确的配对全报成 warn。
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import qc_shim as s  # noqa: E402

A, B = (-2.57, 4.02, 1.72), (3.59, 6.30, -0.16)       # 两处摆位，差 6.8mm


def row(sn, desc, centre, tilt, pol):
    t = np.radians(tilt)
    normal = np.array([0.0, -np.sin(t), np.cos(t)])
    box = {"center": np.array(centre, float), "normal": normal, "thick": 113.4,
           "ro": 180.0, "pe": 180.0, "rot": -5.5}
    return {"series": str(sn), "series_number": sn, "desc": desc, "nfiles": 3,
            "has_shim": True, "pe_pos": pol, "shim": [0] * 9, "f0": 297136894,
            "ref_ampl": 267.5, "man_ref": None, "flip_nom": 77.0,
            "scan": dict(box, n_slices=126), "shimbox": dict(box),
            "cmp": {"dist": 0.0, "along": 0.0, "inplane": 0.0, "angle": 0.0,
                    "d_ro": 0.0, "d_pe": 0.0, "d_th": 0.0}}


def scan_reasons(rows):
    s.judge(rows, 5.0, 3.0, 0.5)
    return {r["desc"]: [x for x in r["reason"] if "扫描框分成" in x] for r in rows}


class TestScanGroupPolarity(unittest.TestCase):
    def test_two_protocols_each_self_paired_no_warn(self):
        rows = [row(46, "0.9mm_TEST", A, 0, 1), row(51, "0.9mm_TEST_RE", A, 0, 0),
                row(56, "FALL_run_01", B, 13.2, 1), row(61, "reverse_PE_01", B, 13.2, 0)]
        self.assertTrue(all(not v for v in scan_reasons(rows).values()))
        self.assertTrue(all(r["scan_group_ok"] for r in rows))

    def test_func_and_reverse_in_different_placements_warn(self):
        rows = [row(46, "func", A, 0, 1), row(51, "reverse", B, 13.2, 0)]
        rs = scan_reasons(rows)
        self.assertTrue(rs["func"] and rs["reverse"])
        self.assertIn("不配对", rs["func"][0])

    def test_unknown_polarity_falls_back_to_warn(self):
        rows = [row(46, "a", A, 0, None), row(56, "b", B, 13.2, None)]
        rs = scan_reasons(rows)
        self.assertTrue(rs["a"] and "读不到 PE 极性" in rs["a"][0])

    def test_split_without_any_reverse_is_not_pairing_issue(self):
        rows = [row(46, "a", A, 0, 1), row(56, "b", B, 13.2, 1)]
        self.assertTrue(all(not v for v in scan_reasons(rows).values()))

    def test_single_placement_unchanged(self):
        rows = [row(46, "func", A, 0, 1), row(51, "reverse", A, 0, 0)]
        self.assertTrue(all(not v for v in scan_reasons(rows).values()))


if __name__ == "__main__":
    unittest.main()
