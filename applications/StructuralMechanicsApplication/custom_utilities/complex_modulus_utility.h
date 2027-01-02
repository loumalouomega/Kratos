//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <complex>
#include <vector>

// Project includes
#include "containers/model.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class ComplexModulusUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Parts of a structure whose elastic modulus is complex in the frequency domain: E*(w) = E'(w) (1 + i eta(w))
 * @details A part has all the elements of one Properties with any of these data:
 *  - LOSS_FACTOR: eta, constant (hysteretic damping)
 *  - a table of LOSS_FACTOR with FREQUENCY (Hz)
 *  - a table of YOUNG_MODULUS with FREQUENCY: the storage modulus E'. The stiffness of the elements is the one of YOUNG_MODULUS, so their factor is E'(w) / YOUNG_MODULUS. The Poisson ratio is constant
 * Outside the tables, the value is the one of their nearest end.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ComplexModulusUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComplexModulusUtility);

    using IndexType = std::size_t;

    explicit ComplexModulusUtility(ModelPart& rModelPart);

    ComplexModulusUtility(const ComplexModulusUtility&) = delete;

    ComplexModulusUtility& operator=(const ComplexModulusUtility&) = delete;

    static bool HasComplexModulus(const Properties& rProperties);

    /// E*(w) / YOUNG_MODULUS, for an angular frequency
    static std::complex<double> CalculateFactor(
        const Properties& rProperties,
        const double AngularFrequency);

    IndexType NumberOfParts() const { return mParts.size(); }

    /// Model part with the elements of a part only. Its nodes are not in it
    ModelPart& GetPart(const IndexType Index) const { return *mParts.at(Index); }

    Properties& GetProperties(const IndexType Index) const { return *mProperties.at(Index); }

    std::complex<double> CalculateFactor(
        const IndexType Index,
        const double AngularFrequency) const
    {
        return CalculateFactor(*mProperties.at(Index), AngularFrequency);
    }

private:
    Model mModel;   /// Apart from the one of the structure, so that its model parts do not change
    std::vector<ModelPart*> mParts;
    std::vector<Properties::Pointer> mProperties;
};

} // namespace Kratos
