import os
import sys
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../src")))

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from ESRF_ID10_SURF.GID.GID import GID
from ESRF_ID10_SURF.GIXS.GIXS import GIXS
from ESRF_ID10_SURF.XRR.XRR import XRR, rebin
from ESRF_ID10_SURF.utils import (
    decode_h5_string,
    parse_scans,
    safe_join,
    sanitize_filename_component,
)


def _create_xrr_h5(
    filename,
    scans=(1,),
    n_points=20,
    img_shape=(100, 120),
    sample_name=b"TestSample",
    alpha_i_name="chi",
    alpha_values=None,
    attenuator_values=None,
):
    rng = np.random.default_rng(123)
    with h5py.File(filename, "w") as f:
        for idx, scan_num in enumerate(scans):
            base = f"{scan_num}.1"
            meas = f"{base}/measurement/"
            inst = f"{base}/instrument/positioners/"
            f.create_group(meas)
            f.create_group(inst)
            f.create_group(f"{base}/sample")

            data = rng.integers(50, 500, size=(n_points, img_shape[0], img_shape[1])).astype(np.float64)
            # Boost ROI region so signal > background
            data[:, 45:55, 55:65] += 5000.0
            f.create_dataset(f"{meas}mpx_cdte_22_eh1", data=data)

            if alpha_values is None:
                alpha_i = np.linspace(0.05 + idx * 0.5, 0.55 + idx * 0.5, n_points)
            else:
                alpha_i = np.asarray(alpha_values, dtype=float)
            f.create_dataset(f"{meas}{alpha_i_name}", data=alpha_i)
            f.create_dataset(f"{meas}mon", data=np.full(n_points, 1000.0))
            f.create_dataset(f"{meas}autof_eh1_transm", data=np.ones(n_points))
            if attenuator_values is None:
                att = np.full(n_points, idx, dtype=float)
            else:
                att = np.asarray(attenuator_values, dtype=float)
            f.create_dataset(f"{meas}autof_eh1_curratt", data=att)
            f.create_dataset(f"{meas}sec", data=np.ones(n_points))
            f.create_dataset(f"{meas}fb_Pi", data=np.array([100.0]))
            f.create_dataset(f"{inst}monoe", data=np.array([12.398]))
            f.create_dataset(f"{base}/sample/name", data=sample_name)


def _create_gid_h5(filename, scans=(1,), n_points=10, n_pixels=2560, sample_name=b"GIDSample"):
    rng = np.random.default_rng(7)
    with h5py.File(filename, "w") as f:
        for scan_num in scans:
            base = f"{scan_num}.1"
            meas = f"{base}/measurement/"
            inst = f"{base}/instrument/positioners/"
            f.create_group(meas)
            f.create_group(inst)
            f.create_group(f"{base}/sample")

            data = rng.integers(10, 200, size=(n_points, n_pixels)).astype(np.float64)
            f.create_dataset(f"{meas}mythen2", data=data)
            f.create_dataset(f"{meas}delta", data=np.linspace(10.0, 20.0, n_points))
            f.create_dataset(f"{inst}chi", data=np.array(0.1))
            f.create_dataset(f"{meas}mon", data=np.full(n_points, 1000.0))
            f.create_dataset(f"{meas}autof_eh1_transm", data=np.ones(n_points))
            f.create_dataset(f"{meas}autof_eh1_curratt", data=np.zeros(n_points))
            f.create_dataset(f"{meas}sec", data=np.ones(n_points))
            f.create_dataset(f"{meas}fb_Pi", data=np.array([25.0]))
            f.create_dataset(f"{inst}monoe", data=np.array(12.398))
            f.create_dataset(f"{base}/sample/name", data=sample_name)


class TestUtilsSafety(unittest.TestCase):
    def test_decode_h5_string(self):
        self.assertEqual(decode_h5_string(b"DPPC_0PS"), "DPPC_0PS")
        self.assertEqual(decode_h5_string(np.bytes_(b"SampleA")), "SampleA")
        self.assertEqual(decode_h5_string("PlainStr"), "PlainStr")
        self.assertEqual(decode_h5_string(np.array(b"Scalar")), "Scalar")
        self.assertEqual(decode_h5_string(None), "")

    def test_sanitize_filename_component(self):
        self.assertEqual(sanitize_filename_component("../../etc/passwd"), "etc_passwd")
        self.assertEqual(sanitize_filename_component("DPPC/CHOL 1:1"), "DPPC_CHOL_1_1")
        self.assertEqual(sanitize_filename_component("..."), "unknown")
        self.assertEqual(sanitize_filename_component("", default="fallback"), "fallback")

    def test_safe_join_blocks_traversal(self):
        with tempfile.TemporaryDirectory() as tmp:
            ok = safe_join(tmp, "out.dat")
            self.assertTrue(ok.startswith(str(Path(tmp).resolve())))
            with self.assertRaises(ValueError):
                safe_join(tmp, "../escape.dat")
            with self.assertRaises(ValueError):
                safe_join(tmp, "/etc/passwd")

    def test_parse_scans_validation_and_bounds(self):
        self.assertEqual(parse_scans("1, 3-5, 8"), [1, 3, 4, 5, 8])
        self.assertEqual(parse_scans(""), [])
        with self.assertRaises(ValueError):
            parse_scans("1-1000000000")
        with self.assertRaises(ValueError):
            parse_scans("10-5")
        with self.assertRaises(ValueError):
            parse_scans("-3")
        with self.assertRaises(ValueError):
            parse_scans("1-2-3")
        with self.assertRaises(ValueError):
            parse_scans("1,,2")


class TestXRRSafetyAndPerformance(unittest.TestCase):
    def test_malicious_sample_name_cannot_escape_saving_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "evil.h5")
            out_dir = os.path.join(tmp, "out")
            _create_xrr_h5(h5_path, scans=(1,), sample_name=b"../../outside_evil")

            xrr = XRR(h5_path, [1], PX0=60, PY0=50, dPX=5, dPY=5, saving_dir=out_dir)
            xrr.save_reflectivity(format="dat")
            fig, _ = xrr.plot_reflectivity(save=True)
            plt.close(fig)

            # Ensure files landed inside out_dir and nothing escaped to tmp
            saved_files = list(Path(out_dir).iterdir())
            self.assertEqual(len(saved_files), 2)
            for p in saved_files:
                self.assertEqual(p.parent.resolve(), Path(out_dir).resolve())

    def test_roi_validation_rejects_negative_slice_wraparound(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "xrr.h5")
            _create_xrr_h5(h5_path, scans=(1,))
            with self.assertRaises(ValueError):
                XRR(h5_path, [1], PX0=60, PY0=5, dPX=5, dPY=5, bckg_gap=1)
            with self.assertRaises(ValueError):
                XRR(h5_path, [], PX0=60, PY0=50)

    def test_multiscan_load_no_warnings_and_apply_auto_corrections_avoids_disk_reload(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "multi.h5")
            # Two reflectivity scans with an overlapping qz point + one zgH scan
            _create_xrr_h5(
                h5_path,
                scans=(1, 2),
                n_points=10,
                alpha_values=None,
            )
            # Add overlapping angle and zgH scan 3
            with h5py.File(h5_path, "a") as f:
                # Make scan 2 point 1 overlap with scan 1 last point
                s1_last = f["1.1/measurement/chi"][-1]
                f["2.1/measurement/chi"][1] = s1_last

                base = "3.1"
                f.create_group(f"{base}/measurement")
                f.create_group(f"{base}/instrument/positioners")
                f.create_group(f"{base}/sample")
                z_data = np.full((10, 100, 120), 10.0)
                z_data[2:8, 45:55, 55:65] = 2000.0
                f.create_dataset(f"{base}/measurement/mpx_cdte_22_eh1", data=z_data)
                f.create_dataset(f"{base}/measurement/zgH", data=np.linspace(-1, 1, 10))
                f.create_dataset(f"{base}/measurement/mon", data=np.full(10, 1000.0))
                f.create_dataset(f"{base}/measurement/autof_eh1_transm", data=np.ones(10))
                f.create_dataset(f"{base}/measurement/autof_eh1_curratt", data=np.zeros(10))
                f.create_dataset(f"{base}/measurement/sec", data=np.ones(10))
                f.create_dataset(f"{base}/measurement/fb_Pi", data=np.array([100.0]))
                f.create_dataset(f"{base}/instrument/positioners/monoe", data=np.array([12.398]))
                f.create_dataset(f"{base}/sample/name", data=b"TestSample")

            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                xrr = XRR(h5_path, [1, 2], PX0=60, PY0=50, dPX=5, dPY=5)
                z_scan = XRR(h5_path, [3], alpha_i_name="zgH", PX0=60, PY0=50, dPX=5, dPY=5)
            uninit_warnings = [w for w in caught if "unitialized" in str(w.message).lower() or "uninitialized" in str(w.message).lower()]
            self.assertEqual(uninit_warnings, [])

            # Verify apply_auto_corrections does not reload HDF5 from disk
            with patch.object(xrr, "__load_data__", side_effect=AssertionError("Should not reload HDF5")):
                xrr.apply_auto_corrections(sample_size=1.0, beam_size=10.0, z_scan=z_scan)

            # Verify numerical equivalence with full reprocess()
            xrr_ref = XRR(h5_path, [1, 2], PX0=60, PY0=50, dPX=5, dPY=5)
            xrr_ref.correct_doubles()
            xrr_ref.assert_i0(z_scan)
            xrr_ref.reprocess()
            xrr_ref.correct_doubles()
            xrr_ref.footprint_correction(1.0, 10.0, correct_dir_beam=True)

            np.testing.assert_allclose(xrr.reflectivity, xrr_ref.reflectivity, rtol=1e-12, atol=1e-15)
            np.testing.assert_allclose(xrr.reflectivity_error, xrr_ref.reflectivity_error, rtol=1e-12, atol=1e-15)

    def test_footprint_erf_matches_scipy_norm_cdf(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "fp.h5")
            alpha_vals = np.linspace(0.0, 2.0, 20)
            _create_xrr_h5(h5_path, scans=(1,), n_points=20, alpha_values=alpha_vals)
            xrr = XRR(h5_path, [1], PX0=60, PY0=50, dPX=5, dPY=5)
            orig_R = xrr.reflectivity.copy()

            xrr.footprint_correction(sample_size=1.0, beam_size=9.6, correct_dir_beam=False)

            samplesize_microns = 1.0 * 10000
            alpha_rad = np.deg2rad(alpha_vals)
            eff = np.where(alpha_vals != 0, alpha_rad, np.deg2rad(1e-3))
            ftp = 0.5 * 9.6 / np.sin(eff)
            expected_frac = stats.norm.cdf(samplesize_microns / 2, 0, ftp) - stats.norm.cdf(
                -samplesize_microns / 2, 0, ftp
            )
            np.testing.assert_allclose(xrr.reflectivity, orig_R / expected_frac, rtol=1e-12)

    def test_rebin_and_find_double(self):
        q = np.array([0.01, 0.01, 0.02, 0.05])
        R = np.array([1.0, 1.0, 0.5, 0.1])
        Re = np.array([0.1, 0.1, 0.05, 0.01])
        cq, cR, cRe = rebin(q, R, Re, number_of_bins=10)
        self.assertEqual(len(cq), len(cR))
        self.assertEqual(len(cq), len(cRe))
        self.assertTrue(np.all(cR > 0))

        dups = XRR._find_double_(np.array([0.1, 0.2, 0.1, 0.3, 0.2, 0.1]))
        np.testing.assert_array_equal(dups[0.1], np.array([0, 2, 5]))
        np.testing.assert_array_equal(dups[0.2], np.array([1, 4]))
        self.assertNotIn(0.3, dups)


class TestGIDSafetyAndPerformance(unittest.TestCase):
    def test_gid_validation_and_safe_saving(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "gid.h5")
            out_dir = os.path.join(tmp, "out")
            _create_gid_h5(h5_path, scans=(1, 2), sample_name=b"../bad/sample")

            with self.assertRaises(ValueError):
                GID(h5_path, [1], mythen_gap=-5)
            with self.assertRaises(ValueError):
                GID(h5_path, [1], mythen_gap=10**8)

            gid = GID(h5_path, [1, 2], mythen_gap=90, saving_dir=out_dir)
            self.assertEqual(gid.data_gap.shape, (19, 2560 + 90))
            gid.save_image_h5()
            gid.save_image_dat()
            fig, _ = gid.plot_quick_analysis(save=True)
            plt.close(fig)

            # Verify files stay inside out_dir and HDF5 uses lzf compression
            h5_files = list(Path(out_dir).glob("*.h5"))
            self.assertEqual(len(h5_files), 1)
            with h5py.File(h5_files[0], "r") as f:
                ds = f[str(gid.scans)]["intensity"]
                self.assertEqual(ds.compression, "lzf")

    def test_line_step_vectorized(self):
        x = np.array([0.0, 1.0, 2.0, 3.0])
        y = GID.line_step(x, slope=-2.0, intercept=10.0, step_pos=1.5, step=5.0)
        np.testing.assert_allclose(y, [10.0, 8.0, 11.0, 9.0])


class TestCLICalibGIXS(unittest.TestCase):
    def test_cli_closes_figures_and_preserves_float_ppd(self):
        from ESRF_ID10_SURF import cli

        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "gid.h5")
            out_dir = os.path.join(tmp, "out")
            cfg_path = os.path.join(tmp, "cfg.yaml")
            _create_gid_h5(h5_path, scans=(1,))

            with open(cfg_path, "w") as f:
                f.write(
                    f"visit:\n  saving: '{out_dir}'\n"
                    f"setup_gid:\n  PX0: 50\n  PPD: 198.5\n  mythen_gap: 90\n  alpha_i_name: 'chi'\n  monitor_name: 'mon'\n"
                    f"gid:\n  - file: '{h5_path}'\n    scans: [1]\n"
                )

            plt.close("all")
            with patch.object(sys, "argv", ["id10-surf-process", cfg_path]):
                with patch("ESRF_ID10_SURF.cli.GID", wraps=GID) as spy_gid:
                    cli.main()
                    _, kwargs = spy_gid.call_args
                    self.assertAlmostEqual(kwargs["PPD"], 198.5)
            # No leaked open figures
            self.assertEqual(len(plt.get_fignums()), 0)

    def test_cli_rejects_empty_yaml(self):
        from ESRF_ID10_SURF import cli

        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = os.path.join(tmp, "empty.yaml")
            Path(cfg_path).write_text("")
            with patch.object(sys, "argv", ["id10-surf-process", cfg_path]):
                with self.assertRaises(SystemExit) as ctx:
                    cli.main()
                self.assertEqual(ctx.exception.code, 1)

    def test_calib_mythen_rejects_traversal_scan_number_and_missing_file(self):
        from ESRF_ID10_SURF import calib_mythen

        with patch.object(sys, "argv", ["id10-surf-calib-mythen2", "data.h5", "../../evil"]):
            with self.assertRaises(SystemExit) as ctx:
                calib_mythen.main()
            self.assertEqual(ctx.exception.code, 2)

        with patch.object(sys, "argv", ["id10-surf-calib-mythen2", "/nonexistent_file_12345.h5", "1"]):
            with self.assertRaises(SystemExit) as ctx:
                calib_mythen.main()
            self.assertEqual(ctx.exception.code, 1)

    def test_gixs_load_single_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "gixs.h5")
            _create_xrr_h5(h5_path, scans=(1,), sample_name=b"GIXSSample")
            g = GIXS(h5_path, [1], detector_name="mpx_cdte_22_eh1")
            g.__load_data__()
            self.assertEqual(g.sample_name, "GIXSSample")
            self.assertEqual(g.data.shape, (20, 100, 120))


if __name__ == "__main__":
    unittest.main()
