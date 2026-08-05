import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import astropy.units as u
from astropy.io import fits
from astropy.table import QTable
from omegaconf import OmegaConf

from deblend_sofia_detections.config.config import defaults
from deblend_sofia_detections.deblending.deblending import (
    deblend_on_peaks,
    peak_spectral_parameters,
)
from deblend_sofia_detections.support.errors import InputError


def velocity_cube_header(channel_width_kms):
    header = fits.Header()
    header["NAXIS"] = 3
    header["NAXIS1"] = 7
    header["NAXIS2"] = 7
    header["NAXIS3"] = 5
    header["CTYPE1"] = "RA---TAN"
    header["CTYPE2"] = "DEC--TAN"
    header["CTYPE3"] = "VRAD"
    header["CUNIT1"] = "deg"
    header["CUNIT2"] = "deg"
    header["CUNIT3"] = "m/s"
    header["CRPIX1"] = 4.0
    header["CRPIX2"] = 4.0
    header["CRPIX3"] = 1.0
    header["CRVAL1"] = 87.0
    header["CRVAL2"] = -25.0
    header["CRVAL3"] = 19000000.0
    header["CDELT1"] = -0.002
    header["CDELT2"] = 0.002
    header["CDELT3"] = channel_width_kms * 1000.0
    header["BMAJ"] = 0.01
    header["BMIN"] = 0.008
    return header


def frequency_cube_header(channel_width_hz, include_rest_frequency=True):
    header = velocity_cube_header(4.0)
    header["CTYPE3"] = "FREQ"
    header["CUNIT3"] = "Hz"
    header["CRVAL3"] = 1.4203e9
    header["CDELT3"] = channel_width_hz
    if include_rest_frequency:
        header["RESTFRQ"] = 1.420405751e9
    return header


class PeakSpectralConfigurationTests(unittest.TestCase):
    def setUp(self):
        self.cfg = OmegaConf.structured(defaults)
        self.cfg.general.verbose = False
        self.cfg.general.debug = False

    def test_wallaby_resolution_reproduces_physical_scales(self):
        parameters = peak_spectral_parameters(
            self.cfg, velocity_cube_header(4.0)
        )

        self.assertAlmostEqual(parameters["channel_width_kms"], 4.0)
        self.assertAlmostEqual(parameters["smoothing_sigma_channels"], 4.0)
        self.assertTrue(parameters["apply_smoothing"])
        self.assertAlmostEqual(parameters["separation_channels"], 12.5)
        self.assertEqual(parameters["requested_window_channels"], 13)
        self.assertEqual(parameters["spectral_window_channels"], 13)
        self.assertFalse(parameters["underresolved"])

    def test_coarse_resolution_uses_centred_three_channel_window(self):
        parameters = peak_spectral_parameters(
            self.cfg, velocity_cube_header(44.1)
        )

        self.assertAlmostEqual(parameters["channel_width_kms"], 44.1)
        self.assertAlmostEqual(
            parameters["smoothing_sigma_channels"], 16.0 / 44.1
        )
        self.assertFalse(parameters["apply_smoothing"])
        self.assertEqual(parameters["requested_window_channels"], 2)
        self.assertEqual(parameters["spectral_window_channels"], 3)
        self.assertTrue(parameters["underresolved"])
        self.assertEqual(parameters["policy"], "skip")

    def test_frequency_axis_uses_rest_frequency_for_channel_width(self):
        header = frequency_cube_header(-19000.0)
        parameters = peak_spectral_parameters(self.cfg, header)
        expected_width = abs(
            np.diff(
                (
                    np.asarray([header["CRVAL3"], header["CRVAL3"] - 19000.0])
                    * u.Hz
                ).to_value(
                    u.km / u.s,
                    equivalencies=u.doppler_radio(header["RESTFRQ"] * u.Hz),
                )
            )[0]
        )

        self.assertAlmostEqual(
            parameters["channel_width_kms"], expected_width
        )

    def test_frequency_axis_without_rest_frequency_is_rejected(self):
        header = frequency_cube_header(
            -19000.0, include_rest_frequency=False
        )

        with self.assertRaisesRegex(InputError, "RESTFRQ or RESTFREQ"):
            peak_spectral_parameters(self.cfg, header)

    def test_invalid_underresolved_policy_is_rejected(self):
        self.cfg.input.peak_underresolved_policy = "invent"

        with self.assertRaisesRegex(InputError, "must be 'skip' or 'coarse'"):
            peak_spectral_parameters(self.cfg, velocity_cube_header(4.0))

    def test_peak_deblending_skips_without_prior_optical_labels(self):
        data = np.ones((5, 7, 7), dtype=float)
        cube = fits.HDUList(
            [fits.PrimaryHDU(data=data, header=velocity_cube_header(4.0))]
        )
        source_mask = np.zeros_like(data)
        source_mask[:, 1:-1, 1:-1] = 1
        cube_mask = fits.HDUList([fits.PrimaryHDU(data=source_mask)])

        with tempfile.TemporaryDirectory() as directory:
            with patch(
                "deblend_sofia_detections.deblending.deblending.find_peaks"
            ) as find_peaks_mock:
                with self.assertWarnsRegex(
                    RuntimeWarning,
                    "not allowed to invent unconstrained child labels",
                ):
                    result = deblend_on_peaks(
                        self.cfg,
                        cube,
                        cube_mask=cube_mask,
                        previous_deblend=None,
                        outdir=f"{directory}/",
                        source_id="test",
                    )

        self.assertEqual(result, [False, 0])
        find_peaks_mock.assert_not_called()

    def test_skip_policy_retains_prior_when_coarse_cube_is_underresolved(self):
        data = np.ones((5, 7, 7), dtype=float)
        prior = np.ones_like(data, dtype=int)
        prior[:, :, 4:] = 2
        cube = fits.HDUList(
            [fits.PrimaryHDU(data=data, header=velocity_cube_header(44.1))]
        )
        cube_mask = fits.HDUList([fits.PrimaryHDU(data=np.ones_like(data))])

        with tempfile.TemporaryDirectory() as directory:
            with patch(
                "deblend_sofia_detections.deblending.deblending.find_peaks"
            ) as find_peaks_mock:
                with self.assertWarnsRegex(
                    RuntimeWarning, "spans only 1.13 native channels"
                ):
                    result = deblend_on_peaks(
                        self.cfg,
                        cube,
                        cube_mask=cube_mask,
                        previous_deblend=prior,
                        outdir=f"{directory}/",
                        source_id="test",
                    )

        self.assertEqual(result, [False, 0])
        find_peaks_mock.assert_not_called()

    def test_coarse_policy_runs_with_three_channel_box_without_smoothing(self):
        self.cfg.input.peak_underresolved_policy = "coarse"
        data = np.zeros((5, 7, 7), dtype=float)
        data[2, 2, 2] = 2.0
        data[2, 4, 4] = 1.0
        prior = np.ones_like(data, dtype=int)
        prior[:, :, 4:] = 2
        cube = fits.HDUList(
            [fits.PrimaryHDU(data=data, header=velocity_cube_header(44.1))]
        )
        source_mask = np.zeros_like(data)
        source_mask[:, 1:-1, 1:-1] = 1
        cube_mask = fits.HDUList([fits.PrimaryHDU(data=source_mask)])
        markers = np.zeros_like(data, dtype=np.int8)
        markers[2, 2, 2] = 1
        markers[2, 4, 4] = 2
        peak_table = QTable(
            [[2, 2], [2, 4], [2, 4], [2.0, 1.0], [1, 2]],
            names=[
                "z_peak",
                "y_peak",
                "x_peak",
                "peak_value",
                "mask_values",
            ],
        )

        with tempfile.TemporaryDirectory() as directory:
            with patch(
                "deblend_sofia_detections.deblending.deblending.freq_smooth"
            ) as smooth_mock:
                with patch(
                    "deblend_sofia_detections.deblending.deblending.find_peaks",
                    return_value=(peak_table, markers),
                ) as find_peaks_mock:
                    with self.assertWarnsRegex(
                        RuntimeWarning, "coarse centred 3-channel window"
                    ):
                        result = deblend_on_peaks(
                            self.cfg,
                            cube,
                            cube_mask=cube_mask,
                            previous_deblend=prior,
                            outdir=f"{directory}/",
                            source_id="test",
                        )

        smooth_mock.assert_not_called()
        self.assertEqual(find_peaks_mock.call_args.kwargs["box_size"][0], 3)
        self.assertTrue(result[0])
        self.assertEqual(result[1], 2)


if __name__ == "__main__":
    unittest.main()
