import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../src")))

import h5py
import matplotlib
matplotlib.use("Agg")
import numpy as np

from ESRF_ID10_SURF.GID.GID import GID


def _make_mythen_calib_h5(
    filepath,
    scanN=1,
    gam=None,
    true_ppd=198.5,
    true_gap=92,
    gam_at_px2559=30.0,
    beam_amp=10000.0,
    beam_sigma_px=1.2,
    bg_level=2.0,
    hot_pixel=None,
    cosmic_fraction=0.0,
    seed=0,
):
    """
    Generate a physically realistic 2-module Mythen2 calibration scan:
    - Module 1: raw pixels 1280..2559 (virtual positions 1280+gap .. 2559+gap)
    - Physical dead gap of ``true_gap`` pixels between module 1 and module 0
    - Module 0: raw pixels 0..1279 (virtual positions 0..1279)
    As ``gam`` increases, the beam sweeps downward from pixel 2559 toward pixel 0
    with slope = -true_ppd.
    """
    rng = np.random.default_rng(seed)
    n_pixels = 2560
    if gam is None:
        gam = np.linspace(gam_at_px2559 - 1.0, gam_at_px2559 + 14.5, 220)
    gam = np.asarray(gam, dtype=float)
    n_frames = len(gam)

    # Virtual coordinate (with gap included) decreases linearly with gam
    virtual_top = 2559.0 + true_gap
    v_pos = virtual_top - true_ppd * (gam - gam_at_px2559)

    # Photon-counting background
    if bg_level > 0:
        mythen = rng.poisson(bg_level, size=(n_frames, n_pixels)).astype(float)
    else:
        mythen = np.zeros((n_frames, n_pixels), dtype=float)

    pix = np.arange(n_pixels, dtype=float)
    for i, vp in enumerate(v_pos):
        if vp >= 1280.0 + true_gap and vp <= 2559.0 + true_gap:
            raw_px = vp - true_gap
            mythen[i] += beam_amp * np.exp(-0.5 * ((pix - raw_px) / beam_sigma_px) ** 2)
        elif 0.0 <= vp <= 1279.0:
            raw_px = vp
            mythen[i] += beam_amp * np.exp(-0.5 * ((pix - raw_px) / beam_sigma_px) ** 2)
        # Else beam is inside the physical gap or off the detector

    # Optional persistent hot pixel (e.g. (channel, intensity))
    if hot_pixel is not None:
        ch, val = hot_pixel
        mythen[:, ch] = np.maximum(mythen[:, ch], val)

    # Optional cosmic rays (random frames, random channels, huge intensity)
    if cosmic_fraction > 0:
        n_cosmic = int(round(cosmic_fraction * n_frames))
        cosmic_frames = rng.choice(n_frames, size=n_cosmic, replace=False)
        for fi in cosmic_frames:
            ch = int(rng.integers(0, n_pixels))
            mythen[fi, ch] = beam_amp * rng.uniform(5.0, 50.0)

    with h5py.File(filepath, "w") as f:
        meas = f.create_group(f"{scanN}.1/measurement")
        meas.create_dataset("mythen2", data=mythen)
        meas.create_dataset("gam", data=gam)


class TestCalibrateMythenRobust(unittest.TestCase):
    def test_clean_calibration_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_clean.h5")
            png_path = os.path.join(tmp, "calib_clean.png")
            _make_mythen_calib_h5(h5_path, true_ppd=198.5, true_gap=92)

            ppd, gap = GID.calibrate_mythen(h5_path, 1, plot=png_path)
            self.assertAlmostEqual(ppd, 198.5, delta=0.15)
            self.assertAlmostEqual(gap, 92, delta=1)
            self.assertTrue(os.path.exists(png_path))

    def test_heavy_cosmic_ray_outliers(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_cosmic.h5")
            _make_mythen_calib_h5(
                h5_path,
                true_ppd=198.5,
                true_gap=92,
                cosmic_fraction=0.25,
                seed=11,
            )

            ppd, gap = GID.calibrate_mythen(h5_path, 1, plot=False)
            self.assertAlmostEqual(ppd, 198.5, delta=0.2)
            self.assertAlmostEqual(gap, 92, delta=1)

    def test_persistent_hot_pixel_dominating_gap_and_edges(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_hotpx.h5")
            # Wide scan so >40% of frames are off-detector or in-gap and snap to hot pixel 400
            gam = np.linspace(25.0, 50.0, 300)
            _make_mythen_calib_h5(
                h5_path,
                gam=gam,
                true_ppd=175.2,
                true_gap=108,
                gam_at_px2559=31.0,
                hot_pixel=(400, 5000.0),
                cosmic_fraction=0.10,
                seed=22,
            )

            ppd, gap = GID.calibrate_mythen(h5_path, 1, plot=False)
            self.assertAlmostEqual(ppd, 175.2, delta=0.25)
            self.assertAlmostEqual(gap, 108, delta=1)

    def test_asymmetric_scan_and_low_angle_range(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_asym.h5")
            png_path = os.path.join(tmp, "calib_asym.png")
            # Gap is far from the midpoint of gam, and gam is near 2 deg (far from hardcoded 34 deg)
            gam = np.linspace(5.5, 15.0, 200)
            _make_mythen_calib_h5(
                h5_path,
                gam=gam,
                true_ppd=205.0,
                true_gap=85,
                gam_at_px2559=2.0,
                cosmic_fraction=0.15,
                seed=33,
            )

            ppd, gap = GID.calibrate_mythen(h5_path, 1, plot=png_path)
            self.assertAlmostEqual(ppd, 205.0, delta=0.25)
            self.assertAlmostEqual(gap, 85, delta=1)
            self.assertTrue(os.path.exists(png_path))

    def test_reversed_scan_direction_with_outliers(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_rev.h5")
            gam = np.linspace(45.0, 29.0, 220)  # descending gam
            _make_mythen_calib_h5(
                h5_path,
                gam=gam,
                true_ppd=198.5,
                true_gap=95,
                gam_at_px2559=30.0,
                cosmic_fraction=0.20,
                seed=44,
            )

            ppd, gap = GID.calibrate_mythen(h5_path, 1, plot=False)
            self.assertAlmostEqual(ppd, 198.5, delta=0.25)
            self.assertAlmostEqual(gap, 95, delta=1)

    def test_zero_background_photon_counting_with_stray_gap_photons(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_zerobg.h5")
            _make_mythen_calib_h5(
                h5_path,
                true_ppd=190.0,
                true_gap=100,
                bg_level=0.0,
                cosmic_fraction=0.15,
                seed=55,
            )
            # Inject 1-count stray photons in every frame so beam_int > 0 everywhere
            with h5py.File(h5_path, "a") as f:
                arr = f["1.1/measurement/mythen2"][()]
                rng = np.random.default_rng(56)
                for i in range(len(arr)):
                    arr[i, rng.integers(0, 2560)] += 1.0
                f["1.1/measurement/mythen2"][...] = arr

            ppd, gap = GID.calibrate_mythen(h5_path, 1, plot=False)
            self.assertAlmostEqual(ppd, 190.0, delta=0.25)
            self.assertAlmostEqual(gap, 100, delta=1)

    def test_fit_line_step_robust_40_percent_outliers(self):
        rng = np.random.default_rng(99)
        x_left = np.linspace(10.0, 15.0, 60)
        x_right = np.linspace(15.6, 22.0, 60)
        x = np.concatenate([x_left, x_right])
        true_slope = -195.4
        true_intercept = 4500.0
        true_step = 98.0
        true_step_pos = 15.3

        y = GID.line_step(x, true_slope, true_intercept, true_step_pos, true_step)
        y += rng.normal(0.0, 0.3, size=len(x))

        # Corrupt 40% of points with wild outliers (including crossing outliers)
        outlier_idx = rng.choice(len(x), size=int(0.40 * len(x)), replace=False)
        y[outlier_idx] = rng.uniform(0.0, 2560.0, size=len(outlier_idx))

        out, inlier_mask = GID._fit_line_step_robust(x, y, detector_pixels=2560)
        self.assertAlmostEqual(out.params["slope"].value, true_slope, delta=0.15)
        self.assertAlmostEqual(out.params["step"].value, true_step, delta=1.0)
        # Almost all injected outliers should be rejected
        injected_kept = np.sum(inlier_mask[outlier_idx])
        self.assertLessEqual(injected_kept, 2)

    def test_empty_dark_scan_raises_clean_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = os.path.join(tmp, "calib_dark.h5")
            with h5py.File(h5_path, "w") as f:
                meas = f.create_group("1.1/measurement")
                meas.create_dataset("mythen2", data=np.zeros((50, 2560)))
                meas.create_dataset("gam", data=np.linspace(30, 40, 50))
            with self.assertRaises(ValueError):
                GID.calibrate_mythen(h5_path, 1, plot=False)


if __name__ == "__main__":
    unittest.main()
