// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Alejandro Cornejo Velazquez
//                   Riccardo Rossi
//


// System includes


// External includes


// Project includes
#include "constitutive_laws_application.h"
#include "constitutive_laws_application_variables.h"


namespace Kratos {

KratosConstitutiveLawsApplication::KratosConstitutiveLawsApplication():
    KratosApplication("ConstitutiveLawsApplication")
    {}

namespace
{
    /// A name that will be removed. It gives the law registered with the new one
    class RenamedLaw : public ConstitutiveLaw
    {
    public:
        RenamedLaw(const std::string& rOldName, const std::string& rNewName) : mOldName(rOldName), mNewName(rNewName) {}

        ConstitutiveLaw::Pointer Clone() const override
        {
            KRATOS_WARNING("ConstitutiveLawsApplication") << "The name \"" << mOldName << "\" will be removed. Use \"" << mNewName << "\"." << std::endl;
            return KratosComponents<ConstitutiveLaw>::Get(mNewName).Clone();
        }

        ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override { return Clone(); }

        ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters, const Properties& rProperties) const override { return Clone(); }

        SizeType WorkingSpaceDimension() override { return 2; }

        SizeType GetStrainSize() const override { return 3; }

    private:
        std::string mOldName, mNewName;
    };
}

std::vector<std::pair<std::string, std::string>> KratosConstitutiveLawsApplication::GetReducedLawNames()
{
    std::vector<std::pair<std::string, std::string>> names;
    const std::vector<std::string> plastic_surfaces{"VonMises", "ModifiedMohrCoulomb", "DruckerPrager", "Tresca", "MohrCoulomb"};
    for (const std::string family : {"SmallStrainIsotropicPlasticity", "SmallStrainKinematicPlasticity"}) {
        for (const auto& r_surface : plastic_surfaces) {
            for (const auto& r_potential : plastic_surfaces) {
                const bool is_mixed_mohr_coulomb = (r_surface == "MohrCoulomb" && r_potential == "ModifiedMohrCoulomb")
                    || (r_surface == "ModifiedMohrCoulomb" && r_potential == "MohrCoulomb");
                if (!is_mixed_mohr_coulomb) names.emplace_back(family, r_surface + r_potential);
            }
        }
    }
    for (const std::string family : {"SmallStrainIsotropicDamage", "SmallStrainThermalIsotropicDamage"}) {
        for (const std::string surface : {"VonMises", "ModifiedMohrCoulomb", "DruckerPrager", "Tresca", "MohrCoulomb", "Rankine", "SimoJu"}) {
            names.emplace_back(family, surface);
        }
    }
    return names;
}

void KratosConstitutiveLawsApplication::RegisterReducedLaws()
{
    for (const auto& [r_family, r_surfaces] : GetReducedLawNames()) {
        const auto& r_law_3d = KratosComponents<ConstitutiveLaw>::Get(r_family + "3D" + r_surfaces);
        mPlaneStrainLaws.push_back(Kratos::make_shared<DimensionReductionLaw<3>>(r_law_3d.Clone()));
        mAxisymmetricLaws.push_back(Kratos::make_shared<DimensionReductionLaw<4>>(r_law_3d.Clone()));
        KRATOS_REGISTER_CONSTITUTIVE_LAW(r_family + "PlaneStrain" + r_surfaces, *mPlaneStrainLaws.back());
        KRATOS_REGISTER_CONSTITUTIVE_LAW(r_family + "Axisymmetric" + r_surfaces, *mAxisymmetricLaws.back());
    }

    // The finite strain laws of plasticity are the small strain ones in the logarithmic space
    for (const auto& [r_small_strain_family, r_surfaces] : GetReducedLawNames()) {
        if (r_small_strain_family.find("Plasticity") == std::string::npos) continue;
        const std::string family = "Finite" + r_small_strain_family.substr(std::string("Small").size());
        const auto& r_law_3d = KratosComponents<ConstitutiveLaw>::Get(r_small_strain_family + "3D" + r_surfaces);
        const auto register_law = [this, &family, &r_surfaces = r_surfaces](const std::string& rType, ConstitutiveLaw::Pointer pLaw) {
            mFiniteStrainLaws.push_back(pLaw);
            KRATOS_REGISTER_CONSTITUTIVE_LAW(family + rType + r_surfaces, *pLaw);
        };
        register_law("3D", Kratos::make_shared<LogarithmicStrainLaw<6>>(r_law_3d.Clone()));
        register_law("Axisymmetric", Kratos::make_shared<LogarithmicStrainLaw<4>>(r_law_3d.Clone()));
        register_law("PlaneStrain", Kratos::make_shared<LogarithmicStrainLaw<3>>(r_law_3d.Clone()));
        register_law("PlaneStress", Kratos::make_shared<LogarithmicStrainLaw<3>>(Kratos::make_shared<StressStateReductionLaw<3>>(r_law_3d.Clone())));
    }

    const std::string old_name = "SmallStrainKinematicPlasticitypePlaneStrainVonMisesVonMises";
    mRenamedLaws.push_back(Kratos::make_shared<RenamedLaw>(old_name, "SmallStrainKinematicPlasticityPlaneStrainVonMisesVonMises"));
    KratosComponents<ConstitutiveLaw>::Add(old_name, *mRenamedLaws.back());
    // The items of the registry are the ones removed from the components with the application
    if (!Registry::HasItem("components." + old_name)) {
        Registry::AddItem<RegistryItem>("constitutive_laws." + Registry::GetCurrentSource() + "." + old_name);
        Registry::AddItem<RegistryItem>("components." + old_name);
    }
}

void KratosConstitutiveLawsApplication::Register()
{
    KRATOS_INFO("") << "Initializing KratosConstitutiveLawsApplication..." << std::endl;

    // Damage and plasticity
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearElasticOrthotropic2DLaw", mLinearElasticOrthotropic2DLaw);
    // Register hyper elastic laws
    KRATOS_REGISTER_CONSTITUTIVE_LAW("KirchhoffSaintVenant3DLaw", mHyperElasticIsotropicKirchhoff3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("KirchhoffSaintVenantPlaneStress2DLaw", mHyperElasticIsotropicKirchhoffPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("KirchhoffSaintVenantPlaneStrain2DLaw", mHyperElasticIsotropicKirchhoffPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElastic3DLaw", mHyperElasticIsotropicNeoHookean3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D", mHyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticPlaneStrain2DLaw", mHyperElasticIsotropicNeoHookeanPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticSimoTaylorNeoHookean3DLaw", mHyperElasticSimoTaylorNeoHookean3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticSimoTaylorNeoHookeanPlaneStrain2DLaw", mHyperElasticSimoTaylorNeoHookeanPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticMooneyRivlin3DLaw", mHyperElasticMooneyRivlin3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticMooneyRivlinPlaneStrain2DLaw", mHyperElasticMooneyRivlinPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticMooneyRivlinPlaneStress2DLaw", mHyperElasticMooneyRivlinPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticMooneyRivlinAxisymmetric2DLaw", mHyperElasticMooneyRivlinAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticYeoh3DLaw", mHyperElasticYeoh3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticYeohPlaneStrain2DLaw", mHyperElasticYeohPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticYeohPlaneStress2DLaw", mHyperElasticYeohPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticYeohAxisymmetric2DLaw", mHyperElasticYeohAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticOgden3DLaw", mHyperElasticOgden3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticOgdenPlaneStrain2DLaw", mHyperElasticOgdenPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticOgdenPlaneStress2DLaw", mHyperElasticOgdenPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticOgdenAxisymmetric2DLaw", mHyperElasticOgdenAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticFoam3DLaw", mHyperElasticFoam3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticFoamPlaneStrain2DLaw", mHyperElasticFoamPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticFoamPlaneStress2DLaw", mHyperElasticFoamPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticFoamAxisymmetric2DLaw", mHyperElasticFoamAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscoHyperelastic3DLaw", mViscoHyperelastic3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscoHyperelasticPlaneStrain2DLaw", mViscoHyperelasticPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscoHyperelasticPlaneStress2DLaw", mViscoHyperelasticPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscoHyperelasticAxisymmetric2DLaw", mViscoHyperelasticAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainJ2PlasticityPlaneStrain2DLaw", mSmallStrainJ2PlasticityPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainJ2Plasticity3DLaw", mSmallStrainJ2Plasticity3D);

    // Laws that use a 3D law
    KRATOS_REGISTER_CONSTITUTIVE_LAW("Umat3DLaw", mUmat3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UmatPlaneStrain2DLaw", mUmatPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UmatPlaneStress2DLaw", mUmatPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UmatAxisymmetric2DLaw", mUmatAxisymmetric2D);
#ifdef KRATOS_USE_MGIS
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MGIS3DLaw", mMGIS3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MGISPlaneStrain2DLaw", mMGISPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MGISPlaneStress2DLaw", mMGISPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MGISAxisymmetric2DLaw", mMGISAxisymmetric2D);
#endif
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LogarithmicStrain3DLaw", mLogarithmicStrain3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LogarithmicStrainAxisymmetric2DLaw", mLogarithmicStrainAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LogarithmicStrainPlaneStrain2DLaw", mLogarithmicStrainPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LogarithmicStrainPlaneStress2DLaw", mLogarithmicStrainPlaneStress2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("AxisymmetricReduction2DLaw", mAxisymmetricReduction2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PlaneStrainReduction2DLaw", mPlaneStrainReduction2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscousStabilisation3DLaw", mViscousStabilisation3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscousStabilisationAxisymmetric2DLaw", mViscousStabilisationAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscousStabilisation2DLaw", mViscousStabilisation2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscousStabilisation1DLaw", mViscousStabilisation1D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ConcreteSwelling3DLaw", mConcreteSwelling3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PlaneStressReduction2DLaw", mPlaneStressReduction2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialReduction1DLaw", mUniaxialReduction1D);

    // Laws with the implicit integrator
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainMazarsDamage3DLaw", mSmallStrainMazarsDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainMazarsDamageAxisymmetric2DLaw", mSmallStrainMazarsDamageAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainMazarsDamagePlaneStrain2DLaw", mSmallStrainMazarsDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialMazarsDamageLaw", mUniaxialMazarsDamage);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKelvinChainCreep3DLaw", mSmallStrainKelvinChainCreep3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKelvinChainCreepAxisymmetric2DLaw", mSmallStrainKelvinChainCreepAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKelvinChainCreepPlaneStrain2DLaw", mSmallStrainKelvinChainCreepPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainBurgersCreep3DLaw", mSmallStrainBurgersCreep3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainBurgersCreepAxisymmetric2DLaw", mSmallStrainBurgersCreepAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainBurgersCreepPlaneStrain2DLaw", mSmallStrainBurgersCreepPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKelvinChainCreepMuDamage3DLaw", mSmallStrainKelvinChainCreepMuDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKelvinChainCreepMuDamageAxisymmetric2DLaw", mSmallStrainKelvinChainCreepMuDamageAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKelvinChainCreepMuDamagePlaneStrain2DLaw", mSmallStrainKelvinChainCreepMuDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainBurgersCreepMuDamage3DLaw", mSmallStrainBurgersCreepMuDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainBurgersCreepMuDamageAxisymmetric2DLaw", mSmallStrainBurgersCreepMuDamageAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainBurgersCreepMuDamagePlaneStrain2DLaw", mSmallStrainBurgersCreepMuDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainNortonHoff3DLaw", mSmallStrainNortonHoff3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainNortonHoffAxisymmetric2DLaw", mSmallStrainNortonHoffAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainNortonHoffPlaneStrain2DLaw", mSmallStrainNortonHoffPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainSwellingClay3DLaw", mSmallStrainSwellingClay3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainSwellingClayAxisymmetric2DLaw", mSmallStrainSwellingClayAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainSwellingClayPlaneStrain2DLaw", mSmallStrainSwellingClayPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainMuDamage3DLaw", mSmallStrainMuDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainMuDamageAxisymmetric2DLaw", mSmallStrainMuDamageAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainMuDamagePlaneStrain2DLaw", mSmallStrainMuDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainPhaseField3DLaw", mSmallStrainPhaseField3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainPhaseFieldAxisymmetric2DLaw", mSmallStrainPhaseFieldAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainPhaseFieldPlaneStrain2DLaw", mSmallStrainPhaseFieldPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialMuDamageLaw", mUniaxialMuDamage);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialChabocheLaw", mUniaxialChaboche);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialKentParkConcreteLaw", mUniaxialKentParkConcrete);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialPrestressingSteelLaw", mUniaxialPrestressingSteel);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UniaxialMenegottoPintoLaw", mUniaxialMenegottoPinto);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitVonMises3DLaw", mSmallStrainImplicitVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitVonMisesAxisymmetric2DLaw", mSmallStrainImplicitVonMisesAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitVonMisesPlaneStrain2DLaw", mSmallStrainImplicitVonMisesPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitMultiphaseSteel3DLaw", mSmallStrainImplicitMultiphaseSteel3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitMultiphaseSteelAxisymmetric2DLaw", mSmallStrainImplicitMultiphaseSteelAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitMultiphaseSteelPlaneStrain2DLaw", mSmallStrainImplicitMultiphaseSteelPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitRousselier3DLaw", mSmallStrainImplicitRousselier3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitRousselierAxisymmetric2DLaw", mSmallStrainImplicitRousselierAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitRousselierPlaneStrain2DLaw", mSmallStrainImplicitRousselierPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitGTN3DLaw", mSmallStrainImplicitGTN3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitGTNAxisymmetric2DLaw", mSmallStrainImplicitGTNAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitGTNPlaneStrain2DLaw", mSmallStrainImplicitGTNPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHayhurstCreepDamage3DLaw", mSmallStrainImplicitHayhurstCreepDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHayhurstCreepDamageAxisymmetric2DLaw", mSmallStrainImplicitHayhurstCreepDamageAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHayhurstCreepDamagePlaneStrain2DLaw", mSmallStrainImplicitHayhurstCreepDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitKachanovCreepDamage3DLaw", mSmallStrainImplicitKachanovCreepDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitKachanovCreepDamageAxisymmetric2DLaw", mSmallStrainImplicitKachanovCreepDamageAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitKachanovCreepDamagePlaneStrain2DLaw", mSmallStrainImplicitKachanovCreepDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearCohesive2DLaw", mLinearCohesive2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearCohesive3DLaw", mLinearCohesive3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MixedModeBilinearCohesive2DLaw", mMixedModeBilinearCohesive2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MixedModeBilinearCohesive3DLaw", mMixedModeBilinearCohesive3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("FrictionalJoint2DLaw", mFrictionalJoint2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("FrictionalJoint3DLaw", mFrictionalJoint3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ParkPaulinoRoeslerCohesive2DLaw", mParkPaulinoRoeslerCohesive2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ParkPaulinoRoeslerCohesive3DLaw", mParkPaulinoRoeslerCohesive3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PileShaftInterface2DLaw", mPileShaftInterface2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PileShaftInterface3DLaw", mPileShaftInterface3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PileTipInterface2DLaw", mPileTipInterface2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PileTipInterface3DLaw", mPileTipInterface3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitDistributedCracking3DLaw", mSmallStrainImplicitDistributedCracking3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitDistributedCrackingAxisymmetric2DLaw", mSmallStrainImplicitDistributedCrackingAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitDistributedCrackingPlaneStrain2DLaw", mSmallStrainImplicitDistributedCrackingPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHardeningSoilSmall3DLaw", mSmallStrainImplicitHardeningSoilSmall3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHardeningSoilSmallAxisymmetric2DLaw", mSmallStrainImplicitHardeningSoilSmallAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHardeningSoilSmallPlaneStrain2DLaw", mSmallStrainImplicitHardeningSoilSmallPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitCamClayIwan3DLaw", mSmallStrainImplicitCamClayIwan3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitCamClayIwanAxisymmetric2DLaw", mSmallStrainImplicitCamClayIwanAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitCamClayIwanPlaneStrain2DLaw", mSmallStrainImplicitCamClayIwanPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitIwan3DLaw", mSmallStrainImplicitIwan3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitIwanAxisymmetric2DLaw", mSmallStrainImplicitIwanAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitIwanPlaneStrain2DLaw", mSmallStrainImplicitIwanPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitSmoothMohrCoulomb3DLaw", mSmallStrainImplicitSmoothMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitSmoothMohrCoulombAxisymmetric2DLaw", mSmallStrainImplicitSmoothMohrCoulombAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitSmoothMohrCoulombPlaneStrain2DLaw", mSmallStrainImplicitSmoothMohrCoulombPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitMohrCoulomb3DLaw", mSmallStrainImplicitMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitMohrCoulombAxisymmetric2DLaw", mSmallStrainImplicitMohrCoulombAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitMohrCoulombPlaneStrain2DLaw", mSmallStrainImplicitMohrCoulombPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHoekBrown3DLaw", mSmallStrainImplicitHoekBrown3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHoekBrownAxisymmetric2DLaw", mSmallStrainImplicitHoekBrownAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitHoekBrownPlaneStrain2DLaw", mSmallStrainImplicitHoekBrownPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitBarcelonaBasic3DLaw", mSmallStrainImplicitBarcelonaBasic3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitBarcelonaBasicAxisymmetric2DLaw", mSmallStrainImplicitBarcelonaBasicAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitBarcelonaBasicPlaneStrain2DLaw", mSmallStrainImplicitBarcelonaBasicPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitModifiedCamClay3DLaw", mSmallStrainImplicitModifiedCamClay3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitModifiedCamClayAxisymmetric2DLaw", mSmallStrainImplicitModifiedCamClayAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitModifiedCamClayPlaneStrain2DLaw", mSmallStrainImplicitModifiedCamClayPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitLeeFenves3DLaw", mSmallStrainImplicitLeeFenves3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitLeeFenvesAxisymmetric2DLaw", mSmallStrainImplicitLeeFenvesAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitLeeFenvesPlaneStrain2DLaw", mSmallStrainImplicitLeeFenvesPlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitChaboche3DLaw", mSmallStrainImplicitChaboche3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitChabocheAxisymmetric2DLaw", mSmallStrainImplicitChabocheAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitChabochePlaneStrain2DLaw", mSmallStrainImplicitChabochePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitLemaitreCreep3DLaw", mSmallStrainImplicitLemaitreCreep3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitLemaitreCreepAxisymmetric2DLaw", mSmallStrainImplicitLemaitreCreepAxisymmetric2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainImplicitLemaitreCreepPlaneStrain2DLaw", mSmallStrainImplicitLemaitreCreepPlaneStrain2D);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStrain2DLaw", mSmallStrainIsotropicDamagePlaneStrain2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DLaw", mSmallStrainIsotropicDamage3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamageImplex3DLaw", mSmallStrainIsotropicDamageImplex3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamageTractionOnly3DLaw", mSmallStrainIsotropicDamageTractionOnly3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamageTractionOnlyImplex3DLaw", mSmallStrainIsotropicDamageTractionOnlyImplex3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("TrussPlasticityConstitutiveLaw", mTrussPlasticityConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticIsotropicOgden1D", mHyperElasticIsotropicOgden1D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HyperElasticIsotropicHenky1D", mHyperElasticIsotropicHenky1D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ElasticPlaneStressUncoupledShear2DLaw", mElasticIsotropicPlaneStressUncoupledShear);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticityFactory", mSmallStrainIsotropicPlasticityFactory);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticityFactory", mSmallStrainKinematicPlasticityFactory);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamageFactory", mSmallStrainIsotropicDamageFactory);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscousGeneralizedKelvin3D", mViscousGeneralizedKelvin3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ViscousGeneralizedMaxwell3D", mViscousGeneralizedMaxwell3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("GenericSmallStrainViscoplasticity3D", mGenericSmallStrainViscoplasticity3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("PlasticityIsotropicKinematicJ2Law", mPlasticityIsotropicKinematicJ2);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("WrinklingLinear2DLaw", mWrinklingLinear2DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MultiLinearElastic1DLaw", mMultiLinearElastic1DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("MultiLinearIsotropicPlaneStress2D", mMultiLinearIsotropicPlaneStress2D);

    // Custom Constitutive laws
    // Serial-Parallel Rule Of Mixtures
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SerialParallelRuleOfMixturesLaw3D", mSerialParallelRuleOfMixturesLaw3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SerialParallelRuleOfMixturesLaw2D", mSerialParallelRuleOfMixturesLaw2D);

    // Anisotropic law
    KRATOS_REGISTER_CONSTITUTIVE_LAW("GenericAnisotropicPlaneStrain2DLaw", mGenericAnisotropicPlaneStrain2DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("GenericAnisotropic3DLaw", mGenericAnisotropic3DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("GenericAnisotropicPlaneStress2DLaw", mGenericAnisotropicPlaneStress2DLaw);

    /// Plasticity

    /* Small strain */
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DVonMisesVonMises", mSmallStrainIsotropicPlasticity3DVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DVonMisesModifiedMohrCoulomb", mSmallStrainIsotropicPlasticity3DVonMisesModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DVonMisesDruckerPrager", mSmallStrainIsotropicPlasticity3DVonMisesDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DVonMisesTresca", mSmallStrainIsotropicPlasticity3DVonMisesTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DModifiedMohrCoulombVonMises", mSmallStrainIsotropicPlasticity3DModifiedMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb", mSmallStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DModifiedMohrCoulombDruckerPrager", mSmallStrainIsotropicPlasticity3DModifiedMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DModifiedMohrCoulombTresca", mSmallStrainIsotropicPlasticity3DModifiedMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DTrescaVonMises", mSmallStrainIsotropicPlasticity3DTrescaVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DTrescaModifiedMohrCoulomb", mSmallStrainIsotropicPlasticity3DTrescaModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DTrescaDruckerPrager", mSmallStrainIsotropicPlasticity3DTrescaDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DTrescaTresca", mSmallStrainIsotropicPlasticity3DTrescaTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DDruckerPragerVonMises", mSmallStrainIsotropicPlasticity3DDruckerPragerVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DDruckerPragerModifiedMohrCoulomb", mSmallStrainIsotropicPlasticity3DDruckerPragerModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DDruckerPragerDruckerPrager", mSmallStrainIsotropicPlasticity3DDruckerPragerDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DDruckerPragerTresca", mSmallStrainIsotropicPlasticity3DDruckerPragerTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DVonMisesMohrCoulomb", mSmallStrainIsotropicPlasticity3DVonMisesMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DMohrCoulombVonMises", mSmallStrainIsotropicPlasticity3DMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DMohrCoulombMohrCoulomb", mSmallStrainIsotropicPlasticity3DMohrCoulombMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DMohrCoulombDruckerPrager", mSmallStrainIsotropicPlasticity3DMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DMohrCoulombTresca", mSmallStrainIsotropicPlasticity3DMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DTrescaMohrCoulomb", mSmallStrainIsotropicPlasticity3DTrescaMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticity3DDruckerPragerMohrCoulomb", mSmallStrainIsotropicPlasticity3DDruckerPragerMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises", mSmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainVonMisesVonMises", mSmallStrainIsotropicPlasticityPlaneStrainVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainVonMisesModifiedMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainVonMisesModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainVonMisesDruckerPrager", mSmallStrainIsotropicPlasticityPlaneStrainVonMisesDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainVonMisesTresca", mSmallStrainIsotropicPlasticityPlaneStrainVonMisesTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombVonMises", mSmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombModifiedMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombDruckerPrager", mSmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombTresca", mSmallStrainIsotropicPlasticityPlaneStrainModifiedMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainTrescaVonMises", mSmallStrainIsotropicPlasticityPlaneStrainTrescaVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainTrescaModifiedMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainTrescaModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainTrescaDruckerPrager", mSmallStrainIsotropicPlasticityPlaneStrainTrescaDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainTrescaTresca", mSmallStrainIsotropicPlasticityPlaneStrainTrescaTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainDruckerPragerVonMises", mSmallStrainIsotropicPlasticityPlaneStrainDruckerPragerVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainDruckerPragerModifiedMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainDruckerPragerModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainDruckerPragerDruckerPrager", mSmallStrainIsotropicPlasticityPlaneStrainDruckerPragerDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainDruckerPragerTresca", mSmallStrainIsotropicPlasticityPlaneStrainDruckerPragerTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainVonMisesMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainVonMisesMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainMohrCoulombVonMises", mSmallStrainIsotropicPlasticityPlaneStrainMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainMohrCoulombMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainMohrCoulombMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainMohrCoulombDruckerPrager", mSmallStrainIsotropicPlasticityPlaneStrainMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainMohrCoulombTresca", mSmallStrainIsotropicPlasticityPlaneStrainMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainTrescaMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainTrescaMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicPlasticityPlaneStrainDruckerPragerMohrCoulomb", mSmallStrainIsotropicPlasticityPlaneStrainDruckerPragerMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DVonMisesVonMises", mSmallStrainKinematicPlasticity3DVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DVonMisesModifiedMohrCoulomb", mSmallStrainKinematicPlasticity3DVonMisesModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DVonMisesDruckerPrager", mSmallStrainKinematicPlasticity3DVonMisesDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DVonMisesTresca", mSmallStrainKinematicPlasticity3DVonMisesTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DModifiedMohrCoulombVonMises", mSmallStrainKinematicPlasticity3DModifiedMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb", mSmallStrainKinematicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DModifiedMohrCoulombDruckerPrager", mSmallStrainKinematicPlasticity3DModifiedMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DModifiedMohrCoulombTresca", mSmallStrainKinematicPlasticity3DModifiedMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DTrescaVonMises", mSmallStrainKinematicPlasticity3DTrescaVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DTrescaModifiedMohrCoulomb", mSmallStrainKinematicPlasticity3DTrescaModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DTrescaDruckerPrager", mSmallStrainKinematicPlasticity3DTrescaDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DTrescaTresca", mSmallStrainKinematicPlasticity3DTrescaTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DDruckerPragerVonMises", mSmallStrainKinematicPlasticity3DDruckerPragerVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DDruckerPragerModifiedMohrCoulomb", mSmallStrainKinematicPlasticity3DDruckerPragerModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DDruckerPragerDruckerPrager", mSmallStrainKinematicPlasticity3DDruckerPragerDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DDruckerPragerTresca", mSmallStrainKinematicPlasticity3DDruckerPragerTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DVonMisesMohrCoulomb", mSmallStrainKinematicPlasticity3DVonMisesMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DMohrCoulombVonMises", mSmallStrainKinematicPlasticity3DMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DMohrCoulombMohrCoulomb", mSmallStrainKinematicPlasticity3DMohrCoulombMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DMohrCoulombDruckerPrager", mSmallStrainKinematicPlasticity3DMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DMohrCoulombTresca", mSmallStrainKinematicPlasticity3DMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DTrescaMohrCoulomb", mSmallStrainKinematicPlasticity3DTrescaMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticity3DDruckerPragerMohrCoulomb", mSmallStrainKinematicPlasticity3DDruckerPragerMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainKinematicPlasticityPlaneStressVonMisesVonMises", mSmallStrainKinematicPlasticityPlaneStressVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainVonMisesVonMises", mSmallStrainKinematicPlasticityPlaneStrainVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainVonMisesModifiedMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainVonMisesModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainVonMisesDruckerPrager", mSmallStrainKinematicPlasticityPlaneStrainVonMisesDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainVonMisesTresca", mSmallStrainKinematicPlasticityPlaneStrainVonMisesTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombVonMises", mSmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombModifiedMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombDruckerPrager", mSmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombTresca", mSmallStrainKinematicPlasticityPlaneStrainModifiedMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainTrescaVonMises", mSmallStrainKinematicPlasticityPlaneStrainTrescaVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainTrescaModifiedMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainTrescaModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainTrescaDruckerPrager", mSmallStrainKinematicPlasticityPlaneStrainTrescaDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainTrescaTresca", mSmallStrainKinematicPlasticityPlaneStrainTrescaTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainDruckerPragerVonMises", mSmallStrainKinematicPlasticityPlaneStrainDruckerPragerVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainDruckerPragerModifiedMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainDruckerPragerModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainDruckerPragerDruckerPrager", mSmallStrainKinematicPlasticityPlaneStrainDruckerPragerDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainDruckerPragerTresca", mSmallStrainKinematicPlasticityPlaneStrainDruckerPragerTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainVonMisesMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainVonMisesMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainMohrCoulombVonMises", mSmallStrainKinematicPlasticityPlaneStrainMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainMohrCoulombMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainMohrCoulombMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainMohrCoulombDruckerPrager", mSmallStrainKinematicPlasticityPlaneStrainMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainMohrCoulombTresca", mSmallStrainKinematicPlasticityPlaneStrainMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainTrescaMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainTrescaMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainKinematicPlasticityPlaneStrainDruckerPragerMohrCoulomb", mSmallStrainKinematicPlasticityPlaneStrainDruckerPragerMohrCoulomb);

    //Plastic Damage Model
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainPlasticDamageModel3DVonMisesVonMisesVonMises", mSmallStrainPlasticDamageModel3DVonMisesVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainPlasticDamageModel3DVonMisesVonMisesDruckerPrager", mSmallStrainPlasticDamageModel3DVonMisesVonMisesDruckerPrager);


    /* Finite strain */
    // Isotropic plasticity
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticityPlaneStressVonMisesVonMises", mFiniteStrainIsotropicPlasticityPlaneStressVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DVonMisesVonMises", mFiniteStrainIsotropicPlasticity3DVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DVonMisesModifiedMohrCoulomb", mFiniteStrainIsotropicPlasticity3DVonMisesModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DVonMisesDruckerPrager", mFiniteStrainIsotropicPlasticity3DVonMisesDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DVonMisesTresca", mFiniteStrainIsotropicPlasticity3DVonMisesTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombVonMises", mFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb", mFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombDruckerPrager", mFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombTresca", mFiniteStrainIsotropicPlasticity3DModifiedMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DTrescaVonMises", mFiniteStrainIsotropicPlasticity3DTrescaVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DTrescaModifiedMohrCoulomb", mFiniteStrainIsotropicPlasticity3DTrescaModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DTrescaDruckerPrager", mFiniteStrainIsotropicPlasticity3DTrescaDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DTrescaTresca", mFiniteStrainIsotropicPlasticity3DTrescaTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DDruckerPragerVonMises", mFiniteStrainIsotropicPlasticity3DDruckerPragerVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DDruckerPragerModifiedMohrCoulomb", mFiniteStrainIsotropicPlasticity3DDruckerPragerModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DDruckerPragerDruckerPrager", mFiniteStrainIsotropicPlasticity3DDruckerPragerDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DDruckerPragerTresca", mFiniteStrainIsotropicPlasticity3DDruckerPragerTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DVonMisesMohrCoulomb", mFiniteStrainIsotropicPlasticity3DVonMisesMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DMohrCoulombVonMises", mFiniteStrainIsotropicPlasticity3DMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DMohrCoulombMohrCoulomb", mFiniteStrainIsotropicPlasticity3DMohrCoulombMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DMohrCoulombDruckerPrager", mFiniteStrainIsotropicPlasticity3DMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DMohrCoulombTresca", mFiniteStrainIsotropicPlasticity3DMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DTrescaMohrCoulomb", mFiniteStrainIsotropicPlasticity3DTrescaMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainIsotropicPlasticity3DDruckerPragerMohrCoulomb", mFiniteStrainIsotropicPlasticity3DDruckerPragerMohrCoulomb);
    // Kinematic plasticity
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticityPlaneStressVonMisesVonMises", mFiniteStrainKinematicPlasticityPlaneStressVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DVonMisesVonMises", mFiniteStrainKinematicPlasticity3DVonMisesVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DVonMisesModifiedMohrCoulomb", mFiniteStrainKinematicPlasticity3DVonMisesModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DVonMisesDruckerPrager", mFiniteStrainKinematicPlasticity3DVonMisesDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DVonMisesTresca", mFiniteStrainKinematicPlasticity3DVonMisesTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DModifiedMohrCoulombVonMises", mFiniteStrainKinematicPlasticity3DModifiedMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb", mFiniteStrainKinematicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DModifiedMohrCoulombDruckerPrager", mFiniteStrainKinematicPlasticity3DModifiedMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DModifiedMohrCoulombTresca", mFiniteStrainKinematicPlasticity3DModifiedMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DTrescaVonMises", mFiniteStrainKinematicPlasticity3DTrescaVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DTrescaModifiedMohrCoulomb", mFiniteStrainKinematicPlasticity3DTrescaModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DTrescaDruckerPrager", mFiniteStrainKinematicPlasticity3DTrescaDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DTrescaTresca", mFiniteStrainKinematicPlasticity3DTrescaTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DDruckerPragerVonMises", mFiniteStrainKinematicPlasticity3DDruckerPragerVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DDruckerPragerModifiedMohrCoulomb", mFiniteStrainKinematicPlasticity3DDruckerPragerModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DDruckerPragerDruckerPrager", mFiniteStrainKinematicPlasticity3DDruckerPragerDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DDruckerPragerTresca", mFiniteStrainKinematicPlasticity3DDruckerPragerTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DVonMisesMohrCoulomb", mFiniteStrainKinematicPlasticity3DVonMisesMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DMohrCoulombVonMises", mFiniteStrainKinematicPlasticity3DMohrCoulombVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DMohrCoulombMohrCoulomb", mFiniteStrainKinematicPlasticity3DMohrCoulombMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DMohrCoulombDruckerPrager", mFiniteStrainKinematicPlasticity3DMohrCoulombDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DMohrCoulombTresca", mFiniteStrainKinematicPlasticity3DMohrCoulombTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DTrescaMohrCoulomb", mFiniteStrainKinematicPlasticity3DTrescaMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacyFiniteStrainKinematicPlasticity3DDruckerPragerMohrCoulomb", mFiniteStrainKinematicPlasticity3DDruckerPragerMohrCoulomb);


    /// Damage
    /* Small strain */
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DVonMises", mSmallStrainIsotropicDamage3DVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DModifiedMohrCoulomb", mSmallStrainIsotropicDamage3DModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DTresca", mSmallStrainIsotropicDamage3DTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DDruckerPrager", mSmallStrainIsotropicDamage3DDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DRankine", mSmallStrainIsotropicDamage3DRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DSimoJu", mSmallStrainIsotropicDamage3DSimoJu);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamage3DMohrCoulomb", mSmallStrainIsotropicDamage3DMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainVonMises", mSmallStrainIsotropicDamagePlaneStrainVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainModifiedMohrCoulomb", mSmallStrainIsotropicDamagePlaneStrainModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainTresca", mSmallStrainIsotropicDamagePlaneStrainTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainDruckerPrager", mSmallStrainIsotropicDamagePlaneStrainDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainRankine", mSmallStrainIsotropicDamagePlaneStrainRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainSimoJu", mSmallStrainIsotropicDamagePlaneStrainSimoJu);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainIsotropicDamagePlaneStrainMohrCoulomb", mSmallStrainIsotropicDamagePlaneStrainMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressVonMises", mSmallStrainIsotropicDamagePlaneStressVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressModifiedMohrCoulomb", mSmallStrainIsotropicDamagePlaneStressModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressTresca", mSmallStrainIsotropicDamagePlaneStressTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressDruckerPrager", mSmallStrainIsotropicDamagePlaneStressDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressRankine", mSmallStrainIsotropicDamagePlaneStressRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressSimoJu", mSmallStrainIsotropicDamagePlaneStressSimoJu);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainIsotropicDamagePlaneStressMohrCoulomb", mSmallStrainIsotropicDamagePlaneStressMohrCoulomb);

    // HCF (High Cycle Fatigue)
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawVonMises", mSmallStrainHighCycleFatigue3DLawVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawModifiedMohrCoulomb", mSmallStrainHighCycleFatigue3DLawModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawTresca", mSmallStrainHighCycleFatigue3DLawTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawDruckerPrager", mSmallStrainHighCycleFatigue3DLawDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawRankine", mSmallStrainHighCycleFatigue3DLawRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawSimoJu", mSmallStrainHighCycleFatigue3DLawSimoJu);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainHighCycleFatigue3DLawMohrCoulomb", mSmallStrainHighCycleFatigue3DLawMohrCoulomb);


    // d+d- laws (3D)
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombModifiedMohrCoulomb3D", mSmallStrainDplusDminusDamageModifiedMohrCoulombModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombRankine3D", mSmallStrainDplusDminusDamageModifiedMohrCoulombRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombSimoJu3D", mSmallStrainDplusDminusDamageModifiedMohrCoulombSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombVonMises3D", mSmallStrainDplusDminusDamageModifiedMohrCoulombVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombTresca3D", mSmallStrainDplusDminusDamageModifiedMohrCoulombTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombDruckerPrager3D", mSmallStrainDplusDminusDamageModifiedMohrCoulombDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineModifiedMohrCoulomb3D", mSmallStrainDplusDminusDamageRankineModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineRankine3D", mSmallStrainDplusDminusDamageRankineRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineSimoJu3D", mSmallStrainDplusDminusDamageRankineSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineVonMises3D", mSmallStrainDplusDminusDamageRankineVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineTresca3D", mSmallStrainDplusDminusDamageRankineTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineDruckerPrager3D", mSmallStrainDplusDminusDamageRankineDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuModifiedMohrCoulomb3D", mSmallStrainDplusDminusDamageSimoJuModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuRankine3D", mSmallStrainDplusDminusDamageSimoJuRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuSimoJu3D", mSmallStrainDplusDminusDamageSimoJuSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuVonMises3D", mSmallStrainDplusDminusDamageSimoJuVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuTresca3D", mSmallStrainDplusDminusDamageSimoJuTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuDruckerPrager3D", mSmallStrainDplusDminusDamageSimoJuDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesModifiedMohrCoulomb3D", mSmallStrainDplusDminusDamageVonMisesModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesRankine3D", mSmallStrainDplusDminusDamageVonMisesRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesSimoJu3D", mSmallStrainDplusDminusDamageVonMisesSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesVonMises3D", mSmallStrainDplusDminusDamageVonMisesVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesTresca3D", mSmallStrainDplusDminusDamageVonMisesTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesDruckerPrager3D", mSmallStrainDplusDminusDamageVonMisesDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaModifiedMohrCoulomb3D", mSmallStrainDplusDminusDamageTrescaModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaRankine3D", mSmallStrainDplusDminusDamageTrescaRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaSimoJu3D", mSmallStrainDplusDminusDamageTrescaSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaVonMises3D", mSmallStrainDplusDminusDamageTrescaVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaTresca3D", mSmallStrainDplusDminusDamageTrescaTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaDruckerPrager3D", mSmallStrainDplusDminusDamageTrescaDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerModifiedMohrCoulomb3D", mSmallStrainDplusDminusDamageDruckerPragerModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerRankine3D", mSmallStrainDplusDminusDamageDruckerPragerRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerSimoJu3D", mSmallStrainDplusDminusDamageDruckerPragerSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerVonMises3D", mSmallStrainDplusDminusDamageDruckerPragerVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerTresca3D", mSmallStrainDplusDminusDamageDruckerPragerTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerDruckerPrager3D", mSmallStrainDplusDminusDamageDruckerPragerDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombMohrCoulomb3D", mSmallStrainDplusDminusDamageMohrCoulombMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombRankine3D", mSmallStrainDplusDminusDamageMohrCoulombRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombSimoJu3D", mSmallStrainDplusDminusDamageMohrCoulombSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombVonMises3D", mSmallStrainDplusDminusDamageMohrCoulombVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombTresca3D", mSmallStrainDplusDminusDamageMohrCoulombTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombDruckerPrager3D", mSmallStrainDplusDminusDamageMohrCoulombDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineMohrCoulomb3D", mSmallStrainDplusDminusDamageRankineMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuMohrCoulomb3D", mSmallStrainDplusDminusDamageSimoJuMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesMohrCoulomb3D", mSmallStrainDplusDminusDamageVonMisesMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaMohrCoulomb3D", mSmallStrainDplusDminusDamageTrescaMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerMohrCoulomb3D", mSmallStrainDplusDminusDamageDruckerPragerMohrCoulomb3D);

    // d+d- laws (2D)
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombModifiedMohrCoulomb2D", mSmallStrainDplusDminusDamageModifiedMohrCoulombModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombRankine2D", mSmallStrainDplusDminusDamageModifiedMohrCoulombRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombSimoJu2D", mSmallStrainDplusDminusDamageModifiedMohrCoulombSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombVonMises2D", mSmallStrainDplusDminusDamageModifiedMohrCoulombVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombTresca2D", mSmallStrainDplusDminusDamageModifiedMohrCoulombTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageModifiedMohrCoulombDruckerPrager2D", mSmallStrainDplusDminusDamageModifiedMohrCoulombDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineModifiedMohrCoulomb2D", mSmallStrainDplusDminusDamageRankineModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineRankine2D", mSmallStrainDplusDminusDamageRankineRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineSimoJu2D", mSmallStrainDplusDminusDamageRankineSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineVonMises2D", mSmallStrainDplusDminusDamageRankineVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineTresca2D", mSmallStrainDplusDminusDamageRankineTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineDruckerPrager2D", mSmallStrainDplusDminusDamageRankineDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuModifiedMohrCoulomb2D", mSmallStrainDplusDminusDamageSimoJuModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuRankine2D", mSmallStrainDplusDminusDamageSimoJuRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuSimoJu2D", mSmallStrainDplusDminusDamageSimoJuSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuVonMises2D", mSmallStrainDplusDminusDamageSimoJuVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuTresca2D", mSmallStrainDplusDminusDamageSimoJuTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuDruckerPrager2D", mSmallStrainDplusDminusDamageSimoJuDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesModifiedMohrCoulomb2D", mSmallStrainDplusDminusDamageVonMisesModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesRankine2D", mSmallStrainDplusDminusDamageVonMisesRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesSimoJu2D", mSmallStrainDplusDminusDamageVonMisesSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesVonMises2D", mSmallStrainDplusDminusDamageVonMisesVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesTresca2D", mSmallStrainDplusDminusDamageVonMisesTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesDruckerPrager2D", mSmallStrainDplusDminusDamageVonMisesDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaModifiedMohrCoulomb2D", mSmallStrainDplusDminusDamageTrescaModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaRankine2D", mSmallStrainDplusDminusDamageTrescaRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaSimoJu2D", mSmallStrainDplusDminusDamageTrescaSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaVonMises2D", mSmallStrainDplusDminusDamageTrescaVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaTresca2D", mSmallStrainDplusDminusDamageTrescaTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaDruckerPrager2D", mSmallStrainDplusDminusDamageTrescaDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerModifiedMohrCoulomb2D", mSmallStrainDplusDminusDamageDruckerPragerModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerRankine2D", mSmallStrainDplusDminusDamageDruckerPragerRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerSimoJu2D", mSmallStrainDplusDminusDamageDruckerPragerSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerVonMises2D", mSmallStrainDplusDminusDamageDruckerPragerVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerTresca2D", mSmallStrainDplusDminusDamageDruckerPragerTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerDruckerPrager2D", mSmallStrainDplusDminusDamageDruckerPragerDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombMohrCoulomb2D", mSmallStrainDplusDminusDamageMohrCoulombMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombRankine2D", mSmallStrainDplusDminusDamageMohrCoulombRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombSimoJu2D", mSmallStrainDplusDminusDamageMohrCoulombSimoJu2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombVonMises2D", mSmallStrainDplusDminusDamageMohrCoulombVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombTresca2D", mSmallStrainDplusDminusDamageMohrCoulombTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageMohrCoulombDruckerPrager2D", mSmallStrainDplusDminusDamageMohrCoulombDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageRankineMohrCoulomb2D", mSmallStrainDplusDminusDamageRankineMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageSimoJuMohrCoulomb2D", mSmallStrainDplusDminusDamageSimoJuMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageVonMisesMohrCoulomb2D", mSmallStrainDplusDminusDamageVonMisesMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageTrescaMohrCoulomb2D", mSmallStrainDplusDminusDamageTrescaMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainDplusDminusDamageDruckerPragerMohrCoulomb2D", mSmallStrainDplusDminusDamageDruckerPragerMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("DamageDPlusDMinusPlaneStressMasonry2DLaw", mDamageDPlusDMinusPlaneStressMasonry2DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("DamageDPlusDMinusMasonry3DLaw", mDamageDPlusDMinusMasonry3DLaw);

    // Orthotropic Damage
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageRankine3D", mSmallStrainOrthotropicDamageRankine3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageVonMises3D", mSmallStrainOrthotropicDamageVonMises3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageDruckerPrager3D", mSmallStrainOrthotropicDamageDruckerPrager3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageTresca3D", mSmallStrainOrthotropicDamageTresca3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageMohrCoulomb3D", mSmallStrainOrthotropicDamageMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageModifiedMohrCoulomb3D", mSmallStrainOrthotropicDamageModifiedMohrCoulomb3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageSimoJu3D", mSmallStrainOrthotropicDamageSimoJu3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageRankine2D", mSmallStrainOrthotropicDamageRankine2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageVonMises2D", mSmallStrainOrthotropicDamageVonMises2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageDruckerPrager2D", mSmallStrainOrthotropicDamageDruckerPrager2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageTresca2D", mSmallStrainOrthotropicDamageTresca2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageMohrCoulomb2D", mSmallStrainOrthotropicDamageMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageModifiedMohrCoulomb2D", mSmallStrainOrthotropicDamageModifiedMohrCoulomb2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainOrthotropicDamageSimoJu2D", mSmallStrainOrthotropicDamageSimoJu2D);

    // Rules of mixtures
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ParallelRuleOfMixturesLaw2D", mParallelRuleOfMixturesLaw2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ParallelRuleOfMixturesLaw3D", mParallelRuleOfMixturesLaw3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("TractionSeparationLaw3D", mTractionSeparationLaw3D);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("AssociativePlasticDamageModel3DVonMises", mAssociativePlasticDamageModel3DVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("AssociativePlasticDamageModel3DDruckerPrager", mAssociativePlasticDamageModel3DDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("AssociativePlasticDamageModel3DModifiedMohrCoulomb", mAssociativePlasticDamageModel3DModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("AssociativePlasticDamageModel3DRankine", mAssociativePlasticDamageModel3DRankine);

    // Thermal CL
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ThermalElasticIsotropic3D", mThermalElasticIsotropic3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ThermalLinearPlaneStrain", mThermalLinearPlaneStrain);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ThermalLinearPlaneStress", mThermalLinearPlaneStress);

   /// Damage
    /* Small strain */
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DVonMises", mSmallStrainThermalIsotropicDamage3DVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DModifiedMohrCoulomb", mSmallStrainThermalIsotropicDamage3DModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DTresca", mSmallStrainThermalIsotropicDamage3DTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DDruckerPrager", mSmallStrainThermalIsotropicDamage3DDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DRankine", mSmallStrainThermalIsotropicDamage3DRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DSimoJu", mSmallStrainThermalIsotropicDamage3DSimoJu);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamage3DMohrCoulomb", mSmallStrainThermalIsotropicDamage3DMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainVonMises", mSmallStrainThermalIsotropicDamagePlaneStrainVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainModifiedMohrCoulomb", mSmallStrainThermalIsotropicDamagePlaneStrainModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainTresca", mSmallStrainThermalIsotropicDamagePlaneStrainTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainDruckerPrager", mSmallStrainThermalIsotropicDamagePlaneStrainDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainRankine", mSmallStrainThermalIsotropicDamagePlaneStrainRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainSimoJu", mSmallStrainThermalIsotropicDamagePlaneStrainSimoJu);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LegacySmallStrainThermalIsotropicDamagePlaneStrainMohrCoulomb", mSmallStrainThermalIsotropicDamagePlaneStrainMohrCoulomb);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressVonMises", mSmallStrainThermalIsotropicDamagePlaneStressVonMises);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressRankine", mSmallStrainThermalIsotropicDamagePlaneStressRankine);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressTresca", mSmallStrainThermalIsotropicDamagePlaneStressTresca);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressMohrCoulomb", mSmallStrainThermalIsotropicDamagePlaneStressMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressModifiedMohrCoulomb", mSmallStrainThermalIsotropicDamagePlaneStressModifiedMohrCoulomb);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressDruckerPrager", mSmallStrainThermalIsotropicDamagePlaneStressDruckerPrager);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("SmallStrainThermalIsotropicDamagePlaneStressSimoJu", mSmallStrainThermalIsotropicDamagePlaneStressSimoJu);

    KRATOS_REGISTER_CONSTITUTIVE_LAW("ThicknessIntegratedIsotropicConstitutiveLaw", mThicknessIntegratedIsotropicConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ReinforcedConcretePlateConstitutiveLaw", mReinforcedConcretePlateConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ReinforcementMembraneLaw", mReinforcementMembraneLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ReinforcedShellSectionLaw", mReinforcedShellSectionLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("DiscreteLaw", mDiscreteLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ThicknessIntegratedCompositeConstitutiveLaw", mThicknessIntegratedCompositeConstitutiveLaw);

    // The plane strain and axisymmetric laws that use the 3D ones, which must be already registered
    RegisterReducedLaws();

    //Fatigue variables
    KRATOS_REGISTER_VARIABLE(HIGH_CYCLE_FATIGUE_COEFFICIENTS)
    KRATOS_REGISTER_VARIABLE(FATIGUE_REDUCTION_FACTOR)
    KRATOS_REGISTER_VARIABLE(LOCAL_NUMBER_OF_CYCLES)
    KRATOS_REGISTER_VARIABLE(WOHLER_STRESS)
    KRATOS_REGISTER_VARIABLE(REVERSION_FACTOR_RELATIVE_ERROR)
    KRATOS_REGISTER_VARIABLE(MAX_STRESS_RELATIVE_ERROR)
    KRATOS_REGISTER_VARIABLE(MAX_STRESS)
    KRATOS_REGISTER_VARIABLE(THRESHOLD_STRESS)
    KRATOS_REGISTER_VARIABLE(CYCLE_INDICATOR)
    KRATOS_REGISTER_VARIABLE(CYCLES_TO_FAILURE)
    KRATOS_REGISTER_VARIABLE(TIME_INCREMENT)
    KRATOS_REGISTER_VARIABLE(DAMAGE_ACTIVATION)
    KRATOS_REGISTER_VARIABLE(PREVIOUS_CYCLE);
    KRATOS_REGISTER_VARIABLE(CYCLE_PERIOD)
    KRATOS_REGISTER_VARIABLE(MINIMUM_FATIGUE_REDUCTION_FACTOR)
    KRATOS_REGISTER_VARIABLE(ADVANCE_STRATEGY_APPLIED)


    KRATOS_REGISTER_VARIABLE(NO_LINEARITY_ACTIVATION)
    KRATOS_REGISTER_VARIABLE(PREVIOUS_CYCLE_DAMAGE)
    KRATOS_REGISTER_VARIABLE(PREVIOUS_CYCLE_PLASTIC_DISSIPATION)
    KRATOS_REGISTER_VARIABLE(CURRENT_LOAD_TYPE)
    KRATOS_REGISTER_VARIABLE(NEW_MODEL_PART)

    // Constitutive laws variables
    KRATOS_REGISTER_VARIABLE(TOTAL_OR_PLASTIC_STRAIN_SPACE)
    KRATOS_REGISTER_VARIABLE(TOTAL_STRAIN_VECTOR_PLASTICITY_POINT_CURVE)
    KRATOS_REGISTER_VARIABLE(IS_PRESTRESSED)
    KRATOS_REGISTER_VARIABLE(STRESS_LIMITS)
    KRATOS_REGISTER_VARIABLE(HARDENING_PARAMETERS)
    KRATOS_REGISTER_VARIABLE(SYMMETRIZE_TANGENT_OPERATOR)
    KRATOS_REGISTER_VARIABLE(FIBER_VOLUMETRIC_PARTICIPATION)
    KRATOS_REGISTER_VARIABLE(SERIAL_PARALLEL_IMPOSED_STRAIN)
    KRATOS_REGISTER_VARIABLE(DELAMINATION_DAMAGE_VECTOR_MODE_ONE)
    KRATOS_REGISTER_VARIABLE(DELAMINATION_DAMAGE_VECTOR_MODE_TWO)
    KRATOS_REGISTER_VARIABLE(INTERFACIAL_NORMAL_STRENGTH_VECTOR)
    KRATOS_REGISTER_VARIABLE(INTERFACIAL_SHEAR_STRENGTH_VECTOR)
    KRATOS_REGISTER_VARIABLE(MODE_ONE_FRACTURE_ENERGY_VECTOR)
    KRATOS_REGISTER_VARIABLE(MODE_TWO_FRACTURE_ENERGY_VECTOR)
    KRATOS_REGISTER_VARIABLE(TENSILE_INTERFACE_MODULUS_VECTOR)
    KRATOS_REGISTER_VARIABLE(SHEAR_INTERFACE_MODULUS_VECTOR)
    KRATOS_REGISTER_VARIABLE(CRACK_RECLOSING)
    KRATOS_REGISTER_VARIABLE(LAYER_EULER_ANGLES)
    KRATOS_REGISTER_VARIABLE(INELASTIC_FLAG)
    KRATOS_REGISTER_VARIABLE(INFINITY_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(YIELD_STRESS_TENSION)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_VECTOR)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_VECTOR_TOP_SURFACE)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_VECTOR_MIDDLE_SURFACE)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE)
    KRATOS_REGISTER_VARIABLE(YIELD_STRESS_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(DILATANCY_ANGLE)
    KRATOS_REGISTER_VARIABLE(SOFTENING_TYPE)
    KRATOS_REGISTER_VARIABLE(SOFTENING_TYPE_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(HARDENING_CURVE)
    KRATOS_REGISTER_VARIABLE(MAX_NUMBER_NL_CL_ITERATIONS)
    KRATOS_REGISTER_VARIABLE(VISCOUS_PARAMETER)
    KRATOS_REGISTER_VARIABLE(DELAY_TIME)
    KRATOS_REGISTER_VARIABLE(MAXIMUM_STRESS)
    KRATOS_REGISTER_VARIABLE(MAXIMUM_STRESS_POSITION)
    KRATOS_REGISTER_VARIABLE(PLASTIC_DISSIPATION_LIMIT_LINEAR_SOFTENING)
    KRATOS_REGISTER_VARIABLE(UNIAXIAL_STRESS)
    KRATOS_REGISTER_VARIABLE(FRICTION_ANGLE)
    KRATOS_REGISTER_VARIABLE(COHESION)
    KRATOS_REGISTER_VARIABLE(DISSIPATION)
    KRATOS_REGISTER_VARIABLE(DAMAGE)
    KRATOS_REGISTER_VARIABLE(DAMAGE_MATRIX)
    KRATOS_REGISTER_VARIABLE(DAMAGE_FIBER)
    KRATOS_REGISTER_VARIABLE(THRESHOLD)
    KRATOS_REGISTER_VARIABLE(INTEGRATED_STRESS_TENSOR)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_TENSOR)
    KRATOS_REGISTER_VARIABLE(CURVE_FITTING_PARAMETERS)
    KRATOS_REGISTER_VARIABLE(TANGENCY_REGION2)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_INDICATORS)
    KRATOS_REGISTER_VARIABLE(EQUIVALENT_PLASTIC_STRAIN)
    KRATOS_REGISTER_VARIABLE(KINEMATIC_PLASTICITY_PARAMETERS)
    KRATOS_REGISTER_VARIABLE(KINEMATIC_HARDENING_TYPE)
    KRATOS_REGISTER_VARIABLE(CONSIDER_PERTURBATION_THRESHOLD)
    KRATOS_REGISTER_VARIABLE(TANGENT_OPERATOR_ESTIMATION)
    KRATOS_REGISTER_VARIABLE(LOCAL_INTEGRATION_FAILURE_ALLOWED)
    KRATOS_REGISTER_VARIABLE(LOCAL_INTEGRATION_FAILED)
    KRATOS_REGISTER_VARIABLE(OUT_OF_PLANE_STRESS)
    KRATOS_REGISTER_VARIABLE(OUT_OF_PLANE_STRAIN)
    KRATOS_REGISTER_VARIABLE(JOINT_SLIP)
    KRATOS_REGISTER_VARIABLE(JOINT_GROUTED)
    KRATOS_REGISTER_VARIABLE(JOINT_CONTACT_OPENING)
    KRATOS_REGISTER_VARIABLE(JOINT_SAWING_WIDTH)
    KRATOS_REGISTER_VARIABLE(JOINT_SAWING_TIME)
    KRATOS_REGISTER_VARIABLE(JOINT_GROUTING_TIME)
    KRATOS_REGISTER_VARIABLE(JOINT_UPLIFT_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(INITIAL_JOINT_DAMAGE)
    KRATOS_REGISTER_VARIABLE(CRITICAL_JOINT_SLIP)
    KRATOS_REGISTER_VARIABLE(CRITICAL_JOINT_OPENING)
    KRATOS_REGISTER_VARIABLE(MAXIMUM_JOINT_CLOSURE)
    KRATOS_REGISTER_VARIABLE(SWELLING_STRAIN)
    KRATOS_REGISTER_VARIABLE(GEL_PRESSURE)
    KRATOS_REGISTER_VARIABLE(GEL_FILLING_DEGREE)
    KRATOS_REGISTER_VARIABLE(GEL_BIOT_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(GEL_VOLUME)
    KRATOS_REGISTER_VARIABLE(GEL_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(SWELLING_STRENGTH_RATIO)
    KRATOS_REGISTER_VARIABLE(SWELLING_STIFFNESS_RATIO)
    KRATOS_REGISTER_VARIABLE(SWELLING_TENSION_RESIDUAL)
    KRATOS_REGISTER_VARIABLE(SWELLING_TENSION_LIMIT)
    KRATOS_REGISTER_VARIABLE(SWELLING_LATENCY_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(SWELLING_COMPRESSION_EXPONENT)
    KRATOS_REGISTER_VARIABLE(SWELLING_COMPRESSIVE_STRENGTH)
    KRATOS_REGISTER_VARIABLE(SWELLING_BLOCKING_STRESS)
    KRATOS_REGISTER_VARIABLE(DEF_POTENTIAL)
    KRATOS_REGISTER_VARIABLE(DEF_REACTION_DEGREE)
    KRATOS_REGISTER_VARIABLE(DEF_DISSOLUTION_TIME)
    KRATOS_REGISTER_VARIABLE(DEF_THRESHOLD_TEMPERATURE)
    KRATOS_REGISTER_VARIABLE(DEF_LATENCY_ACTIVATION)
    KRATOS_REGISTER_VARIABLE(DEF_CHARACTERISTIC_ACTIVATION)
    KRATOS_REGISTER_VARIABLE(DEF_LATENCY_TIME)
    KRATOS_REGISTER_VARIABLE(DEF_CHARACTERISTIC_TIME)
    KRATOS_REGISTER_VARIABLE(DEF_EXPANSION)
    KRATOS_REGISTER_VARIABLE(AAR_REACTION_DEGREE)
    KRATOS_REGISTER_VARIABLE(AAR_HUMIDITY_EXPONENT)
    KRATOS_REGISTER_VARIABLE(AAR_LATENCY_ACTIVATION)
    KRATOS_REGISTER_VARIABLE(AAR_CHARACTERISTIC_ACTIVATION)
    KRATOS_REGISTER_VARIABLE(AAR_LATENCY_TIME)
    KRATOS_REGISTER_VARIABLE(AAR_CHARACTERISTIC_TIME)
    KRATOS_REGISTER_VARIABLE(AAR_EXPANSION)
    KRATOS_REGISTER_VARIABLE(NORTON_HOFF_VOLUMETRIC_PENALTY)
    KRATOS_REGISTER_VARIABLE(DRUCKER_PRAGER_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(NORTON_HOFF_REFERENCE_RATE)
    KRATOS_REGISTER_VARIABLE(NORTON_HOFF_EXPONENT)
    KRATOS_REGISTER_VARIABLE(AUSTENITE_COMPACTNESS_STRAIN)
    KRATOS_REGISTER_VARIABLE(AUSTENITE_THERMAL_EXPANSION)
    KRATOS_REGISTER_VARIABLE(ANNEALING_RESIDUAL_HARDENING)
    KRATOS_REGISTER_VARIABLE(ANNEALING_TIME)
    KRATOS_REGISTER_VARIABLE(HARDENING_TRANSMISSION)
    KRATOS_REGISTER_VARIABLE(PHASE_MIXTURE_EXPONENT)
    KRATOS_REGISTER_VARIABLE(MARTENSITE_TRANSFORMATION_PLASTICITY)
    KRATOS_REGISTER_VARIABLE(BAINITE_TRANSFORMATION_PLASTICITY)
    KRATOS_REGISTER_VARIABLE(PEARLITE_TRANSFORMATION_PLASTICITY)
    KRATOS_REGISTER_VARIABLE(FERRITE_TRANSFORMATION_PLASTICITY)
    KRATOS_REGISTER_VARIABLE(AUSTENITE_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(MARTENSITE_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(BAINITE_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(PEARLITE_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(FERRITE_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(TEMPERED_MARTENSITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(TEMPERED_BAINITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(AUSTENITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(MARTENSITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(BAINITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(PEARLITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(FERRITE_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(LOWEST_AUSTENITE_TEMPERATURE)
    KRATOS_REGISTER_VARIABLE(AUSTENITE_GRAIN_SIZE)
    KRATOS_REGISTER_VARIABLE(TEMPERED_MARTENSITE_SHARE)
    KRATOS_REGISTER_VARIABLE(TEMPERED_BAINITE_SHARE)
    KRATOS_REGISTER_VARIABLE(MARTENSITE_FRACTION)
    KRATOS_REGISTER_VARIABLE(BAINITE_FRACTION)
    KRATOS_REGISTER_VARIABLE(PEARLITE_FRACTION)
    KRATOS_REGISTER_VARIABLE(FERRITE_FRACTION)
    KRATOS_REGISTER_VARIABLE(ROUSSELIER_STRESS)
    KRATOS_REGISTER_VARIABLE(ROUSSELIER_D)
    KRATOS_REGISTER_VARIABLE(TVERGAARD_Q2)
    KRATOS_REGISTER_VARIABLE(TVERGAARD_Q1)
    KRATOS_REGISTER_VARIABLE(POROSITY_ACCELERATION)
    KRATOS_REGISTER_VARIABLE(POROSITY_EXTRAPOLATION)
    KRATOS_REGISTER_VARIABLE(NUCLEATION_STRAIN_DEVIATION)
    KRATOS_REGISTER_VARIABLE(NUCLEATION_STRAIN)
    KRATOS_REGISTER_VARIABLE(NUCLEATION_POROSITY)
    KRATOS_REGISTER_VARIABLE(FAILURE_POROSITY)
    KRATOS_REGISTER_VARIABLE(COALESCENCE_POROSITY)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_STRAINS)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_STRESSES)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_CORROSION)
    KRATOS_REGISTER_VARIABLE(DAMAGE_INCREMENT)
    KRATOS_REGISTER_VARIABLE(HAYHURST_COARSENING)
    KRATOS_REGISTER_VARIABLE(HAYHURST_HARDENING_STATE)
    KRATOS_REGISTER_VARIABLE(HAYHURST_TRIAXIALITY_EXPONENT)
    KRATOS_REGISTER_VARIABLE(HAYHURST_CAVITATION)
    KRATOS_REGISTER_VARIABLE(HAYHURST_COARSENING_RATE)
    KRATOS_REGISTER_VARIABLE(HAYHURST_HARDENING_LIMIT)
    KRATOS_REGISTER_VARIABLE(HAYHURST_HARDENING)
    KRATOS_REGISTER_VARIABLE(HAYHURST_STRAIN_RATE)
    KRATOS_REGISTER_VARIABLE(CREEP_DAMAGE_BETA)
    KRATOS_REGISTER_VARIABLE(CREEP_DAMAGE_ALPHA)
    KRATOS_REGISTER_VARIABLE(CREEP_DAMAGE_K)
    KRATOS_REGISTER_VARIABLE(CREEP_DAMAGE_R)
    KRATOS_REGISTER_VARIABLE(CREEP_DAMAGE_RESISTANCE)
    KRATOS_REGISTER_VARIABLE(MULLINS_DAMAGE)
    KRATOS_REGISTER_VARIABLE(MULLINS_BETA)
    KRATOS_REGISTER_VARIABLE(MULLINS_M)
    KRATOS_REGISTER_VARIABLE(MULLINS_R)
    KRATOS_REGISTER_VARIABLE(WLF_C2)
    KRATOS_REGISTER_VARIABLE(WLF_C1)
    KRATOS_REGISTER_VARIABLE(VISCO_HYPERELASTIC_TIMES)
    KRATOS_REGISTER_VARIABLE(VISCO_HYPERELASTIC_RATIOS)
    KRATOS_REGISTER_VARIABLE(PILE_TIP_STRENGTH)
    KRATOS_REGISTER_VARIABLE(PILE_TIP_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(PILE_SHAFT_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(PILE_SHAFT_LATERAL_STRENGTH)
    KRATOS_REGISTER_VARIABLE(PILE_SHAFT_AXIAL_STRENGTH)
    KRATOS_REGISTER_VARIABLE(PILE_SHAFT_LATERAL_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(PILE_SHAFT_AXIAL_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(RELAXATION_CLASS)
    KRATOS_REGISTER_VARIABLE(PRESTRESS_RELAXATION_LOSS)
    KRATOS_REGISTER_VARIABLE(RELAXATION_REFERENCE_TIME)
    KRATOS_REGISTER_VARIABLE(RELAXATION_LOSS_1000H)
    KRATOS_REGISTER_VARIABLE(PRESTRESSING_STEEL_STRENGTH)
    KRATOS_REGISTER_VARIABLE(IMPLEX_ERROR)
    KRATOS_REGISTER_VARIABLE(IMPLEX_INCREMENT)
    KRATOS_REGISTER_VARIABLE(IMPLEX_INTEGRATION)
    KRATOS_REGISTER_VARIABLE(PARIS_CRACK_GROWTH_RATE)
    KRATOS_REGISTER_VARIABLE(FATIGUE_PROCESS_ZONE_LENGTH)
    KRATOS_REGISTER_VARIABLE(QUADRATIC_COHESIVE_ONSET)
    KRATOS_REGISTER_VARIABLE(PPR_SHEAR_INITIAL_SLOPE)
    KRATOS_REGISTER_VARIABLE(PPR_NORMAL_INITIAL_SLOPE)
    KRATOS_REGISTER_VARIABLE(PPR_SHEAR_EXPONENT)
    KRATOS_REGISTER_VARIABLE(PPR_NORMAL_EXPONENT)
    KRATOS_REGISTER_VARIABLE(FATIGUE_START_TIME)
    KRATOS_REGISTER_VARIABLE(CYCLES_PER_UNIT_TIME)
    KRATOS_REGISTER_VARIABLE(FATIGUE_LOAD_RATIO)
    KRATOS_REGISTER_VARIABLE(FATIGUE_THRESHOLD_ENERGY)
    KRATOS_REGISTER_VARIABLE(PARIS_EXPONENT)
    KRATOS_REGISTER_VARIABLE(PARIS_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(BENZEGGAGH_KENANE_EXPONENT)
    KRATOS_REGISTER_VARIABLE(FRACTURE_ENERGY_MODE_II)
    KRATOS_REGISTER_VARIABLE(FRACTURE_ENERGY_MODE_I)
    KRATOS_REGISTER_VARIABLE(COHESIVE_SHEAR_STRENGTH)
    KRATOS_REGISTER_VARIABLE(COHESIVE_NORMAL_STRENGTH)
    KRATOS_REGISTER_VARIABLE(COHESIVE_SHEAR_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(COHESIVE_NORMAL_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(DAMAGE_RELAXATION_TIME)
    KRATOS_REGISTER_VARIABLE(SOFTENING_SHAPE_PARAMETER)
    KRATOS_REGISTER_VARIABLE(CRACK_SPACING)
    KRATOS_REGISTER_VARIABLE(DAMAGE_BOTTOM_FACE)
    KRATOS_REGISTER_VARIABLE(DAMAGE_TOP_FACE)
    KRATOS_REGISTER_VARIABLE(STEEL_HARDENING_MODULUS)
    KRATOS_REGISTER_VARIABLE(STEEL_LEVER_ARM)
    KRATOS_REGISTER_VARIABLE(STEEL_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(BENDING_YOUNG_MODULUS)
    KRATOS_REGISTER_VARIABLE(COMPRESSION_DAMAGE_FORCE)
    KRATOS_REGISTER_VARIABLE(CRACKED_COMPRESSION_RATIO)
    KRATOS_REGISTER_VARIABLE(CRACKED_BENDING_RATIO)
    KRATOS_REGISTER_VARIABLE(CRACKED_TENSION_RATIO)
    KRATOS_REGISTER_VARIABLE(CRACKING_MOMENT)
    KRATOS_REGISTER_VARIABLE(CRACKING_FORCE)
    KRATOS_REGISTER_VARIABLE(BACKBONE_MODULUS_RATIOS)
    KRATOS_REGISTER_VARIABLE(BACKBONE_SHEAR_STRAINS)
    KRATOS_REGISTER_VARIABLE(NUMBER_OF_YIELD_SURFACES)
    KRATOS_REGISTER_VARIABLE(SMALL_STRAIN_SHEAR_MODULUS)
    KRATOS_REGISTER_VARIABLE(FAILURE_RATIO)
    KRATOS_REGISTER_VARIABLE(NORMAL_EARTH_PRESSURE_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(OEDOMETER_MODULUS)
    KRATOS_REGISTER_VARIABLE(UNLOADING_MODULUS)
    KRATOS_REGISTER_VARIABLE(SECANT_MODULUS_50)
    KRATOS_REGISTER_VARIABLE(CRITICAL_STATE_SHEAR_RATIO)
    KRATOS_REGISTER_VARIABLE(MAXIMUM_SURFACE_STRAIN)
    KRATOS_REGISTER_VARIABLE(MINIMUM_SURFACE_STRAIN)
    KRATOS_REGISTER_VARIABLE(BACKBONE_EXPONENT)
    KRATOS_REGISTER_VARIABLE(REFERENCE_SHEAR_STRAIN)
    KRATOS_REGISTER_VARIABLE(REFERENCE_STRAIN_EXPONENT)
    KRATOS_REGISTER_VARIABLE(REFERENCE_PRESSURE)
    KRATOS_REGISTER_VARIABLE(PRESSURE_EXPONENT)
    KRATOS_REGISTER_VARIABLE(LODE_ROUNDING_ANGLE)
    KRATOS_REGISTER_VARIABLE(APEX_ROUNDING)
    KRATOS_REGISTER_VARIABLE(SOFTENING_REFERENCE_LENGTH)
    KRATOS_REGISTER_VARIABLE(SOFTENING_PLASTIC_STRAIN)
    KRATOS_REGISTER_VARIABLE(RESIDUAL_FRICTION_ANGLE)
    KRATOS_REGISTER_VARIABLE(RESIDUAL_COHESION)
    KRATOS_REGISTER_VARIABLE(STRENGTH_REDUCTION_FACTOR)
    KRATOS_REGISTER_VARIABLE(HOEK_BROWN_DILATION_RATIO)
    KRATOS_REGISTER_VARIABLE(HOEK_BROWN_A)
    KRATOS_REGISTER_VARIABLE(HOEK_BROWN_S)
    KRATOS_REGISTER_VARIABLE(HOEK_BROWN_MB)
    KRATOS_REGISTER_VARIABLE(DISTURBANCE_FACTOR)
    KRATOS_REGISTER_VARIABLE(RESIDUAL_GEOLOGICAL_STRENGTH_INDEX)
    KRATOS_REGISTER_VARIABLE(GEOLOGICAL_STRENGTH_INDEX)
    KRATOS_REGISTER_VARIABLE(HOEK_BROWN_MI)
    KRATOS_REGISTER_VARIABLE(UNIAXIAL_COMPRESSIVE_STRENGTH)
    KRATOS_REGISTER_VARIABLE(PLASTIC_VOLUMETRIC_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(SWELLING_EXPONENT)
    KRATOS_REGISTER_VARIABLE(SWELLING_REFERENCE_SUCTION)
    KRATOS_REGISTER_VARIABLE(SWELLING_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(SUCTION_REFERENCE_PRESSURE)
    KRATOS_REGISTER_VARIABLE(FLOW_NON_ASSOCIATIVITY)
    KRATOS_REGISTER_VARIABLE(COLLAPSE_REFERENCE_PRESSURE)
    KRATOS_REGISTER_VARIABLE(SUCTION_COHESION_SLOPE)
    KRATOS_REGISTER_VARIABLE(SUCTION_STIFFENING_RATE)
    KRATOS_REGISTER_VARIABLE(COMPRESSION_SLOPE_RATIO)
    KRATOS_REGISTER_VARIABLE(SUCTION_SWELLING_SLOPE)
    KRATOS_REGISTER_VARIABLE(SUCTION_COMPRESSION_SLOPE)
    KRATOS_REGISTER_VARIABLE(SUCTION_YIELD_LIMIT)
    KRATOS_REGISTER_VARIABLE(INITIAL_SUCTION)
    KRATOS_REGISTER_VARIABLE(SUCTION)
    KRATOS_REGISTER_VARIABLE(TENSILE_PRESSURE_OFFSET)
    KRATOS_REGISTER_VARIABLE(INITIAL_VOID_RATIO)
    KRATOS_REGISTER_VARIABLE(BURGERS_CONSOLIDATION_STRAIN)
    KRATOS_REGISTER_VARIABLE(BURGERS_DEVIATORIC_PERMANENT_VISCOSITY)
    KRATOS_REGISTER_VARIABLE(BURGERS_DEVIATORIC_VISCOSITY)
    KRATOS_REGISTER_VARIABLE(BURGERS_DEVIATORIC_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(BURGERS_SPHERICAL_PERMANENT_VISCOSITY)
    KRATOS_REGISTER_VARIABLE(BURGERS_SPHERICAL_VISCOSITY)
    KRATOS_REGISTER_VARIABLE(BURGERS_SPHERICAL_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(HYDRATION_DEGREE)
    KRATOS_REGISTER_VARIABLE(CREEP_DAMAGE_COUPLING)
    KRATOS_REGISTER_VARIABLE(ACTIVATION_TEMPERATURE)
    KRATOS_REGISTER_VARIABLE(INITIAL_RELATIVE_HUMIDITY)
    KRATOS_REGISTER_VARIABLE(AUTOGENOUS_SHRINKAGE_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(DRYING_SHRINKAGE_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(DRYING_CREEP_VISCOSITY)
    KRATOS_REGISTER_VARIABLE(CONCRETE_AGE)
    KRATOS_REGISTER_VARIABLE(CREEP_REFERENCE_AGE)
    KRATOS_REGISTER_VARIABLE(CREEP_AGE_CONSTANT)
    KRATOS_REGISTER_VARIABLE(CREEP_AGE_EXPONENT)
    KRATOS_REGISTER_VARIABLE(CREEP_POISSON_RATIO)
    KRATOS_REGISTER_VARIABLE(KELVIN_TIMES)
    KRATOS_REGISTER_VARIABLE(KELVIN_COMPLIANCES)
    KRATOS_REGISTER_VARIABLE(EQUIVALENT_PLASTIC_STRAIN_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(EQUIVALENT_PLASTIC_STRAIN_TENSION)
    KRATOS_REGISTER_VARIABLE(MERIDIAN_RATIO)
    KRATOS_REGISTER_VARIABLE(FLOW_POTENTIAL_ECCENTRICITY)
    KRATOS_REGISTER_VARIABLE(DAMAGE_AT_COMPRESSIVE_STRENGTH)
    KRATOS_REGISTER_VARIABLE(DAMAGE_AT_HALF_TENSILE_STRENGTH)
    KRATOS_REGISTER_VARIABLE(STIFFNESS_RECOVERY_FACTOR)
    KRATOS_REGISTER_VARIABLE(OGDEN_POISSON_RATIOS)
    KRATOS_REGISTER_VARIABLE(OGDEN_EXPONENTS)
    KRATOS_REGISTER_VARIABLE(OGDEN_SHEAR_MODULI)
    KRATOS_REGISTER_VARIABLE(HYPERELASTIC_C30)
    KRATOS_REGISTER_VARIABLE(HYPERELASTIC_C20)
    KRATOS_REGISTER_VARIABLE(HYPERELASTIC_C01)
    KRATOS_REGISTER_VARIABLE(HYPERELASTIC_C10)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_TEMPERATURE_TABLE)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_RECOVERY_EXPONENT)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_RECOVERY_STRESS)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_RECOVERY_TIME)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_DELTA)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_GAMMA)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_C)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_MEMORY)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_MEMORY_ETA)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_MEMORY_MU)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_MEMORY_QM)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_MEMORY_Q0)
    KRATOS_REGISTER_VARIABLE(HARDENING_RESTORATION_RATE)
    KRATOS_REGISTER_VARIABLE(LUDERS_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(POWER_HARDENING_EXPONENT)
    KRATOS_REGISTER_VARIABLE(POWER_HARDENING_STRAIN)
    KRATOS_REGISTER_VARIABLE(POWER_HARDENING_STRESS)
    KRATOS_REGISTER_VARIABLE(SECOND_HARDENING_EXPONENT)
    KRATOS_REGISTER_VARIABLE(SECOND_HARDENING_STRESS)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_GAMMA_RATIO)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_C_EXPONENT)
    KRATOS_REGISTER_VARIABLE(CHABOCHE_C_RATIO)
    KRATOS_REGISTER_VARIABLE(NORTON_N)
    KRATOS_REGISTER_VARIABLE(NORTON_K)
    KRATOS_REGISTER_VARIABLE(ISOTROPIC_HARDENING_EXPONENT)
    KRATOS_REGISTER_VARIABLE(YIELD_STRESS_INFINITY)
    KRATOS_REGISTER_VARIABLE(INELASTIC_STRAIN_RATIO)
    KRATOS_REGISTER_VARIABLE(INELASTIC_STRAIN_INCREMENT)
    KRATOS_REGISTER_VARIABLE(STRESS_PATH_INDICATOR)
    KRATOS_REGISTER_VARIABLE(LOCALIZATION_INDICATOR)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(LOCALIZATION_DIRECTION)
    KRATOS_REGISTER_VARIABLE(RAINFLOW_COUNTING)
    KRATOS_REGISTER_VARIABLE(STRESS_WORK)
    KRATOS_REGISTER_VARIABLE(VISCOUS_STABILISATION_DISSIPATION)
    KRATOS_REGISTER_VARIABLE(VISCOUS_STABILISATION_ENERGY)
    KRATOS_REGISTER_VARIABLE(VISCOUS_STABILISATION_TIME)
    KRATOS_REGISTER_VARIABLE(VISCOUS_STABILISATION_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(MAZARS_K)
    KRATOS_REGISTER_VARIABLE(MAZARS_BETA)
    KRATOS_REGISTER_VARIABLE(MAZARS_B_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(MAZARS_B_TENSION)
    KRATOS_REGISTER_VARIABLE(MAZARS_A_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(MAZARS_A_TENSION)
    KRATOS_REGISTER_VARIABLE(MAZARS_THRESHOLD_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(MAZARS_THRESHOLD_TENSION)
    KRATOS_REGISTER_VARIABLE(REGULARIZATION_LENGTH)
    KRATOS_REGISTER_VARIABLE(CRUSHING_STRAIN)
    KRATOS_REGISTER_VARIABLE(ULTIMATE_STRAIN)
    KRATOS_REGISTER_VARIABLE(BAR_SLENDERNESS)
    KRATOS_REGISTER_VARIABLE(MENEGOTTO_PINTO_A4)
    KRATOS_REGISTER_VARIABLE(MENEGOTTO_PINTO_A3)
    KRATOS_REGISTER_VARIABLE(MENEGOTTO_PINTO_A2)
    KRATOS_REGISTER_VARIABLE(MENEGOTTO_PINTO_A1)
    KRATOS_REGISTER_VARIABLE(MENEGOTTO_PINTO_R0)
    KRATOS_REGISTER_VARIABLE(STRAIN_HARDENING_RATIO)
    KRATOS_REGISTER_VARIABLE(CREEP_THETA)
    KRATOS_REGISTER_VARIABLE(CREEP_M_INVERSE)
    KRATOS_REGISTER_VARIABLE(CREEP_N)
    KRATOS_REGISTER_VARIABLE(CREEP_K)
    KRATOS_REGISTER_VARIABLE(TENSION_STRESS_TENSOR)
    KRATOS_REGISTER_VARIABLE(COMPRESSION_STRESS_TENSOR)
    KRATOS_REGISTER_VARIABLE(TENSION_STRESS_VECTOR)
    KRATOS_REGISTER_VARIABLE(COMPRESSION_STRESS_VECTOR)
    KRATOS_REGISTER_VARIABLE(EFFECTIVE_TENSION_STRESS_VECTOR)
    KRATOS_REGISTER_VARIABLE(EFFECTIVE_COMPRESSION_STRESS_VECTOR)
    KRATOS_REGISTER_VARIABLE(CAUCHY_STRESS_TENSOR_FIBER)
    KRATOS_REGISTER_VARIABLE(CAUCHY_STRESS_VECTOR_FIBER)
    KRATOS_REGISTER_VARIABLE(CAUCHY_STRESS_TENSOR_MATRIX)
    KRATOS_REGISTER_VARIABLE(CAUCHY_STRESS_VECTOR_MATRIX)
    KRATOS_REGISTER_VARIABLE(GREEN_LAGRANGE_STRAIN_TENSOR_MATRIX)
    KRATOS_REGISTER_VARIABLE(GREEN_LAGRANGE_STRAIN_VECTOR_MATRIX)
    KRATOS_REGISTER_VARIABLE(GREEN_LAGRANGE_STRAIN_TENSOR_FIBER)
    KRATOS_REGISTER_VARIABLE(GREEN_LAGRANGE_STRAIN_VECTOR_FIBER)
    KRATOS_REGISTER_VARIABLE(EXPONENTIAL_SATURATION_YIELD_STRESS)
    KRATOS_REGISTER_VARIABLE(ACCUMULATED_PLASTIC_STRAIN)
    KRATOS_REGISTER_VARIABLE(BACK_STRESS_VECTOR)
    KRATOS_REGISTER_VARIABLE(BACK_STRESS_TENSOR)
    KRATOS_REGISTER_VARIABLE(MULTI_LINEAR_ELASTICITY_MODULI)
    KRATOS_REGISTER_VARIABLE(MULTI_LINEAR_ELASTICITY_STRAINS)
    KRATOS_REGISTER_VARIABLE(STRAIN_DAMAGE_CURVE)
    KRATOS_REGISTER_VARIABLE(STRESS_DAMAGE_CURVE)
    KRATOS_REGISTER_VARIABLE(EQUIVALENT_STRESS_VECTOR_PLASTICITY_POINT_CURVE)
    KRATOS_REGISTER_VARIABLE(PLASTIC_STRAIN_VECTOR_PLASTICITY_POINT_CURVE)
    KRATOS_REGISTER_VARIABLE(UNIAXIAL_STRESS_FIBER)
    KRATOS_REGISTER_VARIABLE(UNIAXIAL_STRESS_MATRIX)
    KRATOS_REGISTER_VARIABLE(INTERFACIAL_NORMAL_STRENGTH)
    KRATOS_REGISTER_VARIABLE(INTERFACIAL_SHEAR_STRENGTH)
    KRATOS_REGISTER_VARIABLE(MODE_ONE_FRACTURE_ENERGY)
    KRATOS_REGISTER_VARIABLE(MODE_TWO_FRACTURE_ENERGY)
    KRATOS_REGISTER_VARIABLE(TENSILE_INTERFACE_MODULUS)
    KRATOS_REGISTER_VARIABLE(SHEAR_INTERFACE_MODULUS)

    // Some variables related with SP
    KRATOS_REGISTER_VARIABLE(SERIAL_PARALLEL_EQUILIBRIUM_TOLERANCE)

    // D+D- Damage Constitutive laws variables
    KRATOS_REGISTER_VARIABLE(DAMAGE_TENSION)
    KRATOS_REGISTER_VARIABLE(DAMAGE_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(THRESHOLD_TENSION)
    KRATOS_REGISTER_VARIABLE(THRESHOLD_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(UNIAXIAL_STRESS_TENSION)
    KRATOS_REGISTER_VARIABLE(UNIAXIAL_STRESS_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(FRACTURE_ENERGY_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(FRACTURE_ENERGY_DAMAGE_PROCESS)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(EULER_ANGLES)
    KRATOS_REGISTER_VARIABLE(OGDEN_BETA_1)
    KRATOS_REGISTER_VARIABLE(OGDEN_BETA_2)

    // D+D- Damage Constitutive laws variables, additional Masonry 2D & 3D
    KRATOS_REGISTER_VARIABLE(DAMAGE_ONSET_STRESS_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(BIAXIAL_COMPRESSION_MULTIPLIER)
    KRATOS_REGISTER_VARIABLE(FRACTURE_ENERGY_TENSION)
    KRATOS_REGISTER_VARIABLE(RESIDUAL_STRESS_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(BEZIER_CONTROLLER_C1)
    KRATOS_REGISTER_VARIABLE(BEZIER_CONTROLLER_C2)
    KRATOS_REGISTER_VARIABLE(BEZIER_CONTROLLER_C3)
    KRATOS_REGISTER_VARIABLE(YIELD_STRAIN_COMPRESSION)
    KRATOS_REGISTER_VARIABLE(SHEAR_COMPRESSION_REDUCTOR)
    KRATOS_REGISTER_VARIABLE(TRIAXIAL_COMPRESSION_COEFFICIENT)
	KRATOS_REGISTER_VARIABLE(INTEGRATION_IMPLEX)
    KRATOS_REGISTER_VARIABLE(TENSION_YIELD_MODEL)
    KRATOS_REGISTER_VARIABLE(PLASTIC_DAMAGE_PROPORTION)

    // For anisotropy + orthotrophy
    // The ratios between the yield strength in the isotropic space and the anisotropic space
    // at each direction in local coordinates ratio
    KRATOS_REGISTER_SYMMETRIC_3D_TENSOR_VARIABLE_WITH_COMPONENTS(ISOTROPIC_ANISOTROPIC_YIELD_RATIO);
    KRATOS_REGISTER_SYMMETRIC_3D_TENSOR_VARIABLE_WITH_COMPONENTS(ORTHOTROPIC_ELASTIC_CONSTANTS);

}
}  // namespace Kratos.
