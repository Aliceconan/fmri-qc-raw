#!/usr/bin/env python3
"""qc_raw.py 纯逻辑回归测试（不需要 AFNI）。

每个用例对应一次真实踩过的问题，出处见 CHANGELOG.md 对应小节。
运行：python3 -m unittest discover -s tests
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import qc_raw as q  # noqa: E402


def rot_x(deg):
    t = np.radians(deg)
    return np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])


def item(name, centre=(0, 0, 0), tilt=0.0, dim="200x200x126", vox="0.90x0.90x0.90",
         acq="", run=None, t=None, dur=0.0, ifor=None, path=None):
    """构造 run / fmap 的最小字典。orient_cols 行 = 三个体素轴的单位方向。"""
    return {
        "name": name, "path": path or f"/x/{name}.nii.gz",
        "fov_centre": list(centre), "orient_cols": rot_x(tilt).T.tolist(),
        "dim_str": dim, "vox_str": vox, "acq": acq, "run": run,
        "scan_date": t, "duration_sec": dur, "intended_for": ifor,
    }


# 2026-09 某 session 的 0.9mm 部分：TEST 按被试摆位，FALL 沿用模板规划（差 6.8mm / 13.2°）
TEST_C, FALL_C = (-2.57, 4.02, 1.72), (3.59, 6.30, -0.16)


def session_fmaps():
    return [
        item("acq-12mm_run-01_epi", dim="150x150x124", vox="1.20x1.20x1.20",
             acq="12mm", run="01", t="12:15:00", dur=6),
        item("acq-test09_epi", TEST_C, 0.0, acq="test09", t="13:48:00.36", dur=9),
        item("acq-fall09_epi", FALL_C, 13.2, acq="fall09", t="13:57:47.72", dur=9),
    ]


def fall_run():
    return item("task-rest_acq-fall09_bold", FALL_C, 13.2, acq="fall09",
                t="13:52:20.30", dur=150)


class TestPrescription(unittest.TestCase):
    def test_diff(self):
        s, a = q.presc_diff(item("a", TEST_C, 0), item("b", FALL_C, 13.2))
        self.assertAlmostEqual(s, 6.83, places=1)
        self.assertAlmostEqual(a, 13.2, places=3)

    def test_cluster_splits_different_prescriptions(self):
        # CHANGELOG §5h：同矩阵不同规划必须分组，否则共用基准卷
        runs = [item("t", TEST_C, 0, t="13:44:03"), item("f", FALL_C, 13.2, t="13:52:20")]
        self.assertEqual(q.cluster_prescriptions(runs, 1.0, 1.0), [0, 1])

    def test_cluster_keeps_identical_copies(self):
        runs = [item(f"r{i}", TEST_C, 0, t=f"12:{i:02d}:00") for i in range(6)]
        self.assertEqual(set(q.cluster_prescriptions(runs, 1.0, 1.0)), {0})

    def test_missing_geometry_does_not_split(self):
        a, b = item("a"), item("b", (9, 9, 9))
        a["fov_centre"] = None
        self.assertEqual(q.cluster_prescriptions([a, b], 1.0, 1.0), [0, 0])


class TestTimeGap(unittest.TestCase):
    def test_gap_not_start_to_start(self):
        # CHANGELOG §5h：按开始时刻 FALL 离 TEST 的 reverse 更近（260s < 327s），按空档则相反
        r = fall_run()
        own, other = session_fmaps()[2], session_fmaps()[1]
        self.assertAlmostEqual(q.time_gap(r, own), 177.42, places=1)
        self.assertAlmostEqual(q.time_gap(r, other), 250.94, places=1)

    def test_overlap_is_zero(self):
        self.assertEqual(q.time_gap(item("r", t="10:00:00", dur=100),
                                    item("f", t="10:00:50", dur=10)), 0.0)

    def test_unpadded_seconds(self):
        # dcm2niix 的 AcquisitionTime 秒数不补零（'15:18:3.4475'）
        self.assertLess(q.scan_time_key("15:18:3.4475")[2], q.scan_time_key("15:18:25")[2])


class TestPairFmap(unittest.TestCase):
    def test_full_rules(self):
        fm, _ = q.pair_fmap(fall_run(), session_fmaps())
        self.assertEqual(fm["name"], "acq-fall09_epi")

    def test_each_layer_alone_prevents_mismatch(self):
        # 只剩时间空档：去掉 acq 与规划
        r, fms = fall_run(), session_fmaps()
        for x in [r] + fms:
            x["acq"], x["fov_centre"] = "", None
        self.assertEqual(q.pair_fmap(r, fms)[0]["name"], "acq-fall09_epi")
        # 只剩层面规划：去掉 acq 与时间
        r, fms = fall_run(), session_fmaps()
        for x in [r] + fms:
            x["acq"], x["scan_date"] = "", None
        fm, how = q.pair_fmap(r, fms)
        self.assertEqual(fm["name"], "acq-fall09_epi")
        self.assertEqual(how, "唯一同几何候选")
        # 只剩 acq：去掉规划与时间
        r, fms = fall_run(), session_fmaps()
        for x in [r] + fms:
            x["fov_centre"], x["scan_date"] = None, None
        self.assertEqual(q.pair_fmap(r, fms)[0]["name"], "acq-fall09_epi")

    def test_geometry_filter_excludes_other_resolution(self):
        r = item("task-main_run-01_bold", dim="150x150x124", vox="1.20x1.20x1.20",
                 acq="", run="01", t="12:00:00", dur=800)
        fm, how = q.pair_fmap(r, session_fmaps())
        self.assertEqual((fm["name"], how), ("acq-12mm_run-01_epi", "run 实体"))

    def test_intendedfor_first(self):
        r = fall_run()
        fms = session_fmaps()
        fms[2]["intended_for"] = ["bids::sub-01/func/task-rest_acq-fall09_bold.nii.gz"]
        self.assertEqual(q.pair_fmap(r, fms), (fms[2], "IntendedFor"))


class TestMotionConventions(unittest.TestCase):
    def test_afni_to_bids_signs(self):
        # CHANGELOG §2：roll pitch yaw dS dL dP → trans_x=+dL, trans_y=+dP, trans_z=-dS
        mp = np.array([[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])
        b = q.afni_to_bids_motion(mp)[0]
        np.testing.assert_allclose(b[:3], [5.0, 6.0, -4.0])
        np.testing.assert_allclose(np.degrees(b[3:]), [-2.0, -3.0, -1.0])

    def test_fd_power(self):
        mp = np.zeros((3, 6))
        mp[1, 0] = 0.3                 # 平移 0.3mm
        mp[2, 3] = np.radians(0.1)     # 再转 0.1°
        fd = q.fd_power(mp)
        self.assertTrue(np.isnan(fd[0]))
        self.assertAlmostEqual(fd[1], 0.3)
        self.assertAlmostEqual(fd[2], 0.3 + np.radians(0.1) * 50)


if __name__ == "__main__":
    unittest.main()
