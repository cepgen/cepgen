#!/usr/bin/env python3
"""Collection of tests for the pycepgen Python bindings."""

import math
import pycepgen as cg
import unittest


class TestPDG(unittest.TestCase):
    def test_mass(self):
        self.assertTrue(math.isclose(cg.PDG.mass(13), 0.1056583755, rel_tol=1.e-3))
    def test_charge(self):
        self.assertTrue(math.isclose(cg.PDG.charge(11), -1., rel_tol=1.e-6))
    def test_colours(self):
        self.assertEqual(cg.PDG.colours(13), 1.)


class TestParametersConversion(unittest.TestCase):
    def test_structure_functions_attributes(self):
        plain = cg.StructureFunctions.build('SuriYennie')
        reference = plain.F2(0.1, 10.)
        self.assertTrue(isinstance(plain.parameters, dict))
        self.assertEqual(plain.parameters['mod_name'], 'SuriYennie')
        # build from a parameters dictionary, with or without the explicit module name
        from_dict = cg.StructureFunctions.build({'mod_name': 'SuriYennie'})
        from_name_dict = cg.StructureFunctions.build('SuriYennie', {})
        self.assertEqual(from_dict.F2(0.1, 10.), reference)
        self.assertEqual(from_name_dict.F2(0.1, 10.), reference)
    def test_plain_parameters(self):
        # re-parse parameters
        plain = cg.StructureFunctions.build('SuriYennie')
        plain.parameters = {'mod_name': 'SuriYennie', 'testInt': 1, 'testRange': (0.5, 1.5), 'testList': [{'a': 1}]}
        self.assertEqual(plain.parameters['testInt'], 1)
        self.assertEqual(plain.parameters['testRange'], (0.5, 1.5))
    def test_invalid_arguments(self):
        with self.assertRaises(TypeError):
            cg.StructureFunctions.build([])


class TestBuilders(unittest.TestCase):
    _builders = (cg.StructureFunctions, cg.SigmaRatios, cg.FormFactors, cg.KTFluxes, cg.CollinearFluxes)
    def test_build_from_name(self):
        for builder, name in zip(self._builders, ('SuriYennie', 'E143', 'StandardDipole', 'BudnevElastic', 'EPAFlux')):
            with self.subTest(builder=builder.__name__):
                self.assertIn(name, builder.modules)
                self.assertEqual(builder.build(name).name, name)
                self.assertEqual(builder.build(name, {}).name, name)
    def test_build_with_parameters(self):
        name = 'StandardDipole'
        default = cg.FormFactors.build(name)
        self.assertNotEqual(default.parameters['scale'], 0.5)
        for module in (cg.FormFactors.build(name, {'scale': 0.5}),
                       cg.FormFactors.build(name=name, params={'scale': 0.5}),
                       cg.FormFactors.build({'mod_name': name, 'scale': 0.5})):
            self.assertEqual(module.name, name)
            self.assertEqual(module.parameters['scale'], 0.5)
            self.assertNotEqual(module(1.).GE, default(1.).GE)
    def test_describe(self):
        for builder in self._builders:
            for name in builder.modules:
                with self.subTest(builder=builder.__name__, name=name):
                    self.assertTrue(len(builder.describe(name)) > 0)
        self.assertEqual(cg.SigmaRatios.describe(1), cg.SigmaRatios.describe('E143'))
    def test_invalid_modules(self):  # an invalid module should not terminate the Python session
        for builder in self._builders:
            for module in ('invalid', '', -999, {}):
                with self.subTest(builder=builder.__name__, module=module), self.assertRaises(RuntimeError):
                    builder.build(module)


class TestStructureFunctions(unittest.TestCase):
    _sf_by_name = cg.StructureFunctions.build('SuriYennie')
    _sf_by_index = cg.StructureFunctions.build(11)
    def test_modules_content(self):
        self.assertTrue('SuriYennie' in cg.StructureFunctions.modules)
    def test_sfs_by_name(self):
        self._test_sfs(self._sf_by_name)
    def test_sfs_by_index(self):
        self._test_sfs(self._sf_by_index)
    def test_modules_usage(self):
        self.assertEqual(self._sf_by_name.F2(0.1, 10.), self._sf_by_index.F2(0.1, 10.))
    def _test_sfs(self, sfs):
        self.assertTrue(isinstance(sfs, cg._StructureFunctions))
        self.assertTrue(isinstance(sfs, cg._Steerable))
        self.assertEqual(sfs.name, 'SuriYennie')
        self.assertTrue(sfs.F2(0.1, 10.) > 0.)
        self.assertTrue(math.isfinite(sfs.FL(0.1, 10.)))
        self.assertTrue(math.isfinite(sfs.F1(0.1, 10.)))


class TestSigmaRatios(unittest.TestCase):
    def test_sigma_ratios(self):
        by_name, by_index = cg.SigmaRatios.build('E143'), cg.SigmaRatios.build(1)
        ratio, uncertainty = by_name(0.1, 10.)
        self.assertTrue(isinstance(by_name, cg._SigmaRatio))
        self.assertEqual(by_name.name, by_index.name)
        self.assertEqual((ratio, uncertainty), by_index(0.1, 10.))
        self.assertTrue(math.isfinite(ratio))
        self.assertTrue(math.isfinite(uncertainty))
        self.assertTrue(cg.SigmaRatios.modules)


class TestFormFactors(unittest.TestCase):
    def test_has_form_factors(self):
        self.assertTrue(len(cg.FormFactors.modules) > 0)
    def test_form_factors(self):
        form_factors = cg.FormFactors.build('StandardDipole')
        values = form_factors(1.)
        self.assertTrue(isinstance(values, cg.FormFactorsValues))
        self.assertTrue(math.isfinite(values.FE))
        self.assertTrue(values.GE > 0.)
        self.assertTrue(math.isfinite(values.FM))
        self.assertTrue(values.GM > 0.)


class TestPartonFluxes(unittest.TestCase):
    def test_has_kt_parton_fluxes(self):
        self.assertTrue(len(cg.KTFluxes.modules) > 0)
    def test_kt_parton_fluxes(self):
        kt = cg.KTFluxes.build('BudnevInelastic')
        self.assertTrue(isinstance(kt, cg._KTFlux))
        self.assertTrue(kt.ktFactorised)
        self.assertTrue(kt() is kt)
        self.assertTrue(math.isfinite(kt.fluxQ2(0.1, 1., 2.)))
        self.assertTrue(math.isfinite(kt.fluxMX2(0.1, 1., 2.)))
    def test_has_coll_parton_fluxes(self):
        self.assertTrue(len(cg.CollinearFluxes.modules) > 0)
    def test_coll_parton_fluxes(self):
        collinear = cg.CollinearFluxes.build('EPAFlux')
        self.assertTrue(isinstance(collinear, cg._CollinearFlux))
        self.assertFalse(collinear.ktFactorised)
        self.assertTrue(collinear() is collinear)
        self.assertTrue(math.isfinite(collinear.fluxMX2(0.1, 0.)))
        self.assertTrue(isinstance(collinear.partonPdgId, int))


class TestMomentum(unittest.TestCase):
    def test_kinematics(self):
        mom = cg.Momentum.fromPxPyPzM(3., 4., 12., 0.)
        self.assertTrue(math.isclose(mom.pt, 5., rel_tol=1.e-9))
        self.assertTrue(math.isclose(mom.p, 13., rel_tol=1.e-9))
        self.assertTrue(math.isclose(mom.energy, 13., rel_tol=1.e-9))
    def test_operators(self):
        mom1, mom2 = cg.Momentum(1., 2., 3., 10.), cg.Momentum(-1., -2., 3., 10.)
        total = mom1 + mom2
        self.assertEqual((total.px, total.py, total.pz, total.energy), (0., 0., 6., 20.))
        self.assertTrue(math.isclose(total.mass2, 20.**2 - 6.**2, rel_tol=1.e-9))
        self.assertTrue(math.isclose(mom1.fourProduct(mom2), 100. - (-1. - 4. + 9.), rel_tol=1.e-9))
        self.assertEqual((2. * mom1).energy, 20.)


class TestFactorisedProcess(unittest.TestCase):
    class Dummy(cg.FactorisedProcess):
        def __init__(self, params):
            super().__init__(params, [13, -13])
        def computeFactorisedMatrixElement(self):
            return 1.
    def test_definition(self):
        proc = self.Dummy({'pair': 13})
        self.assertEqual(proc.central, [13, -13])
        self.assertEqual(proc.parameters['pair'], 13)
        self.assertFalse(proc.attached)
        self.assertEqual(proc.computeFactorisedMatrixElement(), 1.)
    def test_detached_kinematics(self):
        # kinematics accessors are only valid once attached to a CepGen process
        with self.assertRaises(ValueError):
            self.Dummy({}).shat()
    def test_unimplemented_matrix_element(self):
        with self.assertRaises(TypeError):
            cg.FactorisedProcess({}, [13, -13]).computeFactorisedMatrixElement()


if __name__ == '__main__':
    unittest.main()
