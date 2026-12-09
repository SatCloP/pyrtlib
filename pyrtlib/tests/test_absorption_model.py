import os

# from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose

from unittest import TestCase
from pyrtlib.absorption_model import H2OAbsModel, O2AbsModel, N2AbsModel, LiqAbsModel

THIS_DIR = os.path.dirname(os.path.abspath(__file__))


class Test(TestCase):
    def test_setter_model(self):
        h2o = H2OAbsModel()
        h2o.model = "R22SD"
        assert "R22" != h2o.model

        o2 = O2AbsModel()
        o2.model = "R22"
        assert "R20" != o2.model

    def test_lineshape(self):
        H2OAbsModel.model = "R22SD"
        H2OAbsModel.set_ll()
        assert H2OAbsModel.h2oll.reftline == 296.0

        H2OAbsModel.model = "R98"
        H2OAbsModel.set_ll()
        assert H2OAbsModel.h2oll.reftline != 296.0

        if hasattr(H2OAbsModel, "model"):
            assert H2OAbsModel.model != "PIPPO"

    def test_absn2(self):
        N2AbsModel.model = "R22SD"
        absn2 = N2AbsModel.n2_absorption(267.0, 800.0, 55.0034)
        assert absn2 == 0.000278315910216229

        N2AbsModel.model = "R98"
        absn2 = N2AbsModel.n2_absorption(267.0, 800.0, 55.0034)
        assert absn2 != 0.000278315910216229

    def test_absliq(self):
        LiqAbsModel.model = "R22SD"
        absliq = LiqAbsModel.liquid_water_absorption(0.05, 183.0034, 270.0)
        assert_allclose(absliq, np.array([0.09822164244021624]))

        LiqAbsModel.model = "R98"
        absliq = LiqAbsModel.liquid_water_absorption(0.05, 183.0034, 270.0)
        assert absliq != 0.09822164244021624

    def test_h20continum(self):
        H2OAbsModel.model = "R23SD"
        H2OAbsModel.set_ll()
        assert H2OAbsModel.h2oll.ctr[0] == 296.0

        cs = H2OAbsModel().h2o_continuum(183, 1.09, 1)
        assert_allclose(cs, np.array([3.724996e-08]))

    def test_h20continum_mwl24(self):
        H2OAbsModel.model = "MWL24"
        H2OAbsModel.set_ll()
        assert H2OAbsModel.h2oll.ctr[0] == 300.0

        cs = H2OAbsModel().h2o_continuum_mwl24(22, 1.09)
        assert_allclose(cs, np.array([4.370745e-05]))

    def test_h2o_continuum_interpolation_nodes(self):
        deltaf = 299.792458
        temp = 296.0
        vx = 300.0 / temp

        freq = deltaf * np.arange(5)

        selfcon = np.array(
            [2.877e-21, 2.855e-21, 2.731e-21, 2.49e-21, 2.178e-21, 1.863e-21]
        )

        selftexp = np.array([6.413, 6.414, 6.275, 6.049, 5.789, 5.557])

        expected = 6.532e12 * selfcon[:5] * (296.0 / temp) ** (selftexp[:5] + 3.0)

        obj = H2OAbsModel()
        result = obj.h2o_continuum(freq, vx, len(freq))

        np.testing.assert_allclose(result, expected, rtol=1e-6, atol=0)

    def test_h2o_continuum_temperature(self):
        obj = H2OAbsModel()
        freq = np.array([100.0, 300.0, 600.0, 900.0])

        vx1 = 300.0 / 250.0
        vx2 = 300.0 / 296.0
        vx3 = 300.0 / 320.0

        result1 = obj.h2o_continuum(freq, vx1, len(freq))
        result2 = obj.h2o_continuum(freq, vx2, len(freq))
        result3 = obj.h2o_continuum(freq, vx3, len(freq))

        assert np.all(np.isfinite(result1))
        assert np.all(np.isfinite(result2))
        assert np.all(np.isfinite(result3))

        assert not np.array_equal(result1, result2)
        assert not np.array_equal(result2, result3)

    def test_h2o_continuum_single_frequency(self):
        obj = H2OAbsModel()
        freq = np.array([500.0])
        vx = 300.0 / 296.0

        result = obj.h2o_continuum(freq, vx, 1)

        assert result.shape == (1,)
        assert np.isfinite(result[0])
        assert result[0] > 0
