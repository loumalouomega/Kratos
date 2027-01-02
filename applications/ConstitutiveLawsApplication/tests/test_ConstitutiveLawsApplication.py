# import Kratos
import KratosMultiphysics

# Import Kratos "wrapper" for unittests
import KratosMultiphysics.KratosUnittest as KratosUnittest

from test_perfect_plasticity_implementation_verification import TestPerfectPlasticityImplementationVerification
from test_material_identification import TestMaterialIdentification
from test_material_point_analysis import TestMaterialPointAnalysis, TestLawRobustnessSuite
from test_implicit_laws import TestImplicitLaws
from test_axisymmetric_finite_strain_elements import TestAxisymmetricFiniteStrainElements
from test_creep_laws import TestLemaitreCreep
from test_creep_damage_laws import TestCreepDamage
from test_uniaxial_laws import TestMenegottoPinto, TestKentParkConcrete, TestHistoryOfElements, TestPrestressingSteel
from test_nonlinear_fiber_sections import TestPlasticSections, TestReinforcedConcreteColumn, TestReinforcedConcreteFrame
from test_concrete_damage_laws import TestConcreteDamage
from test_concrete_creep_laws import TestConcreteCreep
from test_critical_state_laws import TestCriticalStateLaws
from test_norton_hoff_law import TestNortonHoffLaw
from test_concrete_swelling_law import TestConcreteSwellingLaw
from test_frictional_joint_law import TestFrictionalJointLaw, TestJointUplift
from test_ductile_damage_laws import TestDuctileDamageLaws
from test_metallurgical_phases import TestMetallurgicalKinetics, TestMultiphaseSteel
from test_principal_stress_laws import TestPrincipalStressLaws
from test_small_strain_soil_laws import TestSmallStrainSoilLaws
from test_reinforced_concrete_plate import TestReinforcedConcretePlate
from test_reinforcement_grids import TestReinforcementGrids
from test_footing_law import TestFootingLaw
from test_discrete_elements import TestDiscreteLaws as TTestDiscreteLaws
from test_discrete_elements import TestDiscreteElement as TTestDiscreteElement
from test_discrete_elements import TestDiscreteElementDynamics as TTestDiscreteElementDynamics
from test_distributed_cracking import TestDistributedCracking
from test_phase_field_laws import TestPhaseFieldLaws
from test_cohesive_laws import TestCohesiveLaws, TestPileInterfaceLaws
from test_cohesive_interfaces import TestCohesiveInterfaces
from test_path_following_laws import TestPathFollowingLaws
from test_plastic_damage_concrete import TestLeeFenvesPlasticDamage
from test_chaboche_laws import TestChabocheLaws
from test_automatic_steps import TestAutomaticSteps
from test_visco_hyperelastic_law import TestViscoHyperelasticLaw, TestLinearViscousLaws
from test_viscous_stabilisation import TestViscousStabilisation
from test_local_approach_fracture import TestLocalApproachFracture
from test_rainflow_fatigue_law import TestRainflowFatigueLaw
from test_user_material_laws import TestUmatLaw, TestMGISLaw
from test_hyperelastic_potentials import TestHyperelasticPotentials, TestHyperelasticFit
from test_wrapper_laws import TestLogarithmicStrainLaw, TestDimensionReductionLaw, TestStressStateReductionLaw, TestFiniteStrainPlasticity

from test_factory import SimpleSmallDeformationPlasticityMCTest
from test_factory import SimpleSmallDeformationPlasticityVMTest
from test_factory import SimpleSmallDeformationPlasticityDPTest
from test_factory import SimpleSmallDeformationPlasticityTTest
from test_factory import BigCubeSmallDeformationPlasticityMCTest
from test_factory import BigCubeSmallDeformationPlasticityVMTest
from test_factory import BigCubeSmallDeformationPlasticityDPTest
from test_factory import BigCubeSmallDeformationPlasticityTTest
from test_factory import SerialParallelRuleOfMixturesCubeDamageTest
from test_factory import PlasticDamageTest
from test_factory import AnisotropyTest
from test_factory import Anisotropy2DTest
from test_factory import InitialStateInelasticityTest
from test_factory import InitialStateInelasticity2Test
from test_factory import SmallDeformationPlasticityTest
from test_factory import SimpleJ2PlasticityTest
from test_factory import TensileTestStructuralTest
from test_factory import HighCycleFatigueTest
from test_factory import PlasticDamageTest
from test_factory import AutomatedInitialDamageTest
from test_factory import TractionSeparationLawTest
from test_factory import CurveByPointsPlasticityTest
from test_factory import ThicknessIntegratedShellConstitutiveLawTest
from test_factory import ThicknessIntegratedShellCompositeConstitutiveLawTest
from test_composite_shell_shear import TestCompositeShellShear
from test_material_stability import TestMaterialStability
from test_material_stability import TestMaterialStabilityInElements
from test_material_stability import TestEnergyOfMaterials
from test_factory import PlaneStressJ2Plasticity


def AssembleTestSuites():
    ''' Populates the test suites to run.

    Populates the test suites to run. At least, it should populate the suites:
    "small", "nightly" and "all"

    Return
    ------

    suites: A dictionary of suites
        The set of suites with its test_cases added.
    '''

    suites = KratosUnittest.KratosSuites

    # Create a test suit with the selected tests (Small tests):
    smallSuite = suites['small']

    smallSuite.addTest(SimpleSmallDeformationPlasticityVMTest('test_execution'))
    smallSuite.addTest(SimpleSmallDeformationPlasticityDPTest('test_execution'))
    smallSuite.addTest(SimpleSmallDeformationPlasticityTTest('test_execution'))
    smallSuite.addTest(BigCubeSmallDeformationPlasticityMCTest('test_execution'))
    smallSuite.addTest(BigCubeSmallDeformationPlasticityVMTest('test_execution'))
    smallSuite.addTest(BigCubeSmallDeformationPlasticityDPTest('test_execution'))
    smallSuite.addTest(BigCubeSmallDeformationPlasticityTTest('test_execution'))
    smallSuite.addTest(AnisotropyTest('test_execution'))
    smallSuite.addTest(Anisotropy2DTest('test_execution'))
    smallSuite.addTest(InitialStateInelasticityTest('test_execution'))
    smallSuite.addTest(InitialStateInelasticity2Test('test_execution'))
    smallSuite.addTest(SimpleJ2PlasticityTest('test_execution'))
    smallSuite.addTest(HighCycleFatigueTest('test_execution'))
    smallSuite.addTest(PlasticDamageTest('test_execution'))
    smallSuite.addTest(AutomatedInitialDamageTest('test_execution'))
    smallSuite.addTest(TractionSeparationLawTest('test_execution'))
    smallSuite.addTest(CurveByPointsPlasticityTest('test_execution'))
    smallSuite.addTest(ThicknessIntegratedShellConstitutiveLawTest('test_execution'))
    smallSuite.addTest(ThicknessIntegratedShellCompositeConstitutiveLawTest('test_execution'))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestCompositeShellShear, TestMaterialStability, TestMaterialStabilityInElements, TestEnergyOfMaterials]))
    smallSuite.addTest(PlaneStressJ2Plasticity('test_execution'))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestMaterialPointAnalysis]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestMaterialIdentification]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestUmatLaw, TestMGISLaw]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestHyperelasticPotentials, TestHyperelasticFit]))


    # Create a test suit with the selected tests (Nightly tests):
    nightSuite = suites['nightly']
    nightSuite.addTests(smallSuite)

    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestPerfectPlasticityImplementationVerification]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestLawRobustnessSuite]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestImplicitLaws]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestLemaitreCreep, TestCreepDamage]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestConcreteDamage, TestLeeFenvesPlasticDamage, TestConcreteCreep, TestConcreteSwellingLaw, TestCriticalStateLaws, TestNortonHoffLaw, TestDuctileDamageLaws, TestMetallurgicalKinetics, TestMultiphaseSteel, TestPrincipalStressLaws, TestSmallStrainSoilLaws, TestReinforcedConcretePlate, TestReinforcementGrids, TTestDiscreteLaws, TTestDiscreteElement, TTestDiscreteElementDynamics, TestFootingLaw, TestDistributedCracking, TestPhaseFieldLaws, TestCohesiveLaws, TestPileInterfaceLaws, TestFrictionalJointLaw, TestJointUplift, TestCohesiveInterfaces, TestPathFollowingLaws]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestViscoHyperelasticLaw, TestLinearViscousLaws, TestViscousStabilisation, TestAutomaticSteps, TestChabocheLaws]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestLocalApproachFracture]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestRainflowFatigueLaw]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestMenegottoPinto, TestKentParkConcrete, TestHistoryOfElements, TestPrestressingSteel]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestPlasticSections, TestReinforcedConcreteColumn, TestReinforcedConcreteFrame]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestAxisymmetricFiniteStrainElements]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestLogarithmicStrainLaw, TestDimensionReductionLaw, TestStressStateReductionLaw, TestFiniteStrainPlasticity]))
    nightSuite.addTest(SmallDeformationPlasticityTest('test_execution'))
    nightSuite.addTest(SimpleSmallDeformationPlasticityMCTest('test_execution'))
    nightSuite.addTest(SerialParallelRuleOfMixturesCubeDamageTest('test_execution'))
    nightSuite.addTest(PlasticDamageTest('test_execution'))

    ### Adding Validation Tests
    # For very long tests that should not be in nightly and you can use to validate
    validationSuite = suites['validation']
    validationSuite.addTest(TensileTestStructuralTest('test_execution'))

    # Create a test suit that contains all the tests from every testCase
    # in the list:
    allSuite = suites['all']
    allSuite.addTests(nightSuite) # Already contains the smallSuite
    validationSuite.addTests(allSuite) # Validation contains all

    return suites

if __name__ == '__main__':
    KratosUnittest.runTests(AssembleTestSuites())
