// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

// Subroutines with the UMAT convention for the tests of UmatConstitutiveLaw. The names have the underscore of the Fortran compilers.

// System includes
#include <algorithm>
#include <cmath>
#include <cstring>

#ifdef _WIN32
#define TEST_UMAT_EXPORT extern "C" __declspec(dllexport)
#else
#define TEST_UMAT_EXPORT extern "C" __attribute__((visibility("default")))
#endif

#define UMAT_ARGUMENTS double* STRESS, double* STATEV, double* DDSDDE, double* SSE, double* SPD, double* SCD, \
    double* RPL, double* DDSDDT, double* DRPLDE, double* DRPLDT, \
    const double* STRAN, const double* DSTRAN, const double* TIME, const double* DTIME, \
    const double* TEMP, const double* DTEMP, const double* PREDEF, const double* DPRED, const char* CMNAME, \
    const int* NDI, const int* NSHR, const int* NTENS, const int* NSTATV, const double* PROPS, const int* NPROPS, \
    const double* COORDS, const double* DROT, double* PNEWDT, const double* CELENT, const double* DFGRD0, const double* DFGRD1, \
    const int* NOEL, const int* NPT, const int* LAYER, const int* KSPT, const int* KSTEP, const int* KINC, std::size_t CMNAME_LENGTH

namespace
{

/// Arguments of the last call to umat_record
struct Record
{
    double Doubles[64];
    int Integers[16];
    char Name[81];
};

Record g_record;

/// Elastic matrix, by columns. In plane stress, the condensed one
void CalculateElasticMatrix(const double E, const double Nu, const int NDI, const int NTENS, double* pMatrix)
{
    std::fill(pMatrix, pMatrix + NTENS * NTENS, 0.0);
    const double mu = 0.5 * E / (1.0 + Nu);
    const double lambda = NDI == 2 ? E * Nu / (1.0 - Nu * Nu) : E * Nu / ((1.0 + Nu) * (1.0 - 2.0 * Nu));
    for (int i = 0; i < NDI; ++i) {
        for (int j = 0; j < NDI; ++j) pMatrix[i + NTENS * j] = lambda;
        pMatrix[i + NTENS * i] += 2.0 * mu;
    }
    for (int i = NDI; i < NTENS; ++i) pMatrix[i + NTENS * i] = mu;
}

void AddElasticStress(UMAT_ARGUMENTS)
{
    CalculateElasticMatrix(PROPS[0], PROPS[1], *NDI, *NTENS, DDSDDE);
    for (int i = 0; i < *NTENS; ++i) {
        const double previous_stress = STRESS[i];
        for (int j = 0; j < *NTENS; ++j) STRESS[i] += DDSDDE[i + *NTENS * j] * DSTRAN[j];
        *SSE += 0.5 * (previous_stress + STRESS[i]) * DSTRAN[i];
    }
}

} // namespace

#define UMAT_VALUES STRESS, STATEV, DDSDDE, SSE, SPD, SCD, RPL, DDSDDT, DRPLDE, DRPLDT, STRAN, DSTRAN, TIME, DTIME, TEMP, DTEMP, PREDEF, DPRED, \
    CMNAME, NDI, NSHR, NTENS, NSTATV, PROPS, NPROPS, COORDS, DROT, PNEWDT, CELENT, DFGRD0, DFGRD1, NOEL, NPT, LAYER, KSPT, KSTEP, KINC, CMNAME_LENGTH

TEST_UMAT_EXPORT const double* get_record_doubles() { return g_record.Doubles; }
TEST_UMAT_EXPORT const int* get_record_integers() { return g_record.Integers; }
TEST_UMAT_EXPORT const char* get_record_name() { return g_record.Name; }

/// Elastic law that saves its arguments. In finite strain, it is the hypoelastic law with the Jaumann rate of the Cauchy stress
TEST_UMAT_EXPORT void umat_record_(UMAT_ARGUMENTS)
{
    double* p = g_record.Doubles;
    std::fill(p, p + 64, 0.0);
    std::copy(STRESS, STRESS + *NTENS, p);
    std::copy(STRAN, STRAN + *NTENS, p + 6);
    std::copy(DSTRAN, DSTRAN + *NTENS, p + 12);
    p[18] = TIME[0];
    p[19] = TIME[1];
    p[20] = *DTIME;
    p[21] = *TEMP;
    p[22] = *DTEMP;
    p[23] = PREDEF[0];
    p[24] = DPRED[0];
    std::copy(COORDS, COORDS + 3, p + 25);
    p[28] = *PNEWDT;
    p[29] = *CELENT;
    std::copy(DROT, DROT + 9, p + 30);
    std::copy(DFGRD0, DFGRD0 + 9, p + 39);
    std::copy(DFGRD1, DFGRD1 + 9, p + 48);
    const int* const integers[] = {NDI, NSHR, NTENS, NSTATV, NPROPS, NOEL, NPT, LAYER, KSPT, KSTEP, KINC};
    for (int i = 0; i < 11; ++i) g_record.Integers[i] = *integers[i];
    g_record.Integers[11] = static_cast<int>(CMNAME_LENGTH);
    std::memcpy(g_record.Name, CMNAME, 80);
    g_record.Name[80] = '\0';

    AddElasticStress(UMAT_VALUES);
    if (*NSTATV > 0) STATEV[0] += 1.0; // Steps

    // The matrix belongs to the Kirchhoff stress divided by the Jacobian, and the law of this subroutine to the Cauchy stress
    bool is_identity = true;
    for (int i = 0; i < 9; ++i) is_identity = is_identity && DFGRD1[i] == (i % 4 == 0 ? 1.0 : 0.0);
    for (int i = 0; i < *NTENS && !is_identity; ++i) {
        for (int j = 0; j < *NDI; ++j) DDSDDE[i + *NTENS * j] += STRESS[i];
    }
}

/// Von Mises plasticity with linear isotropic hardening. PROPS: E, nu, yield stress, hardening modulus and largest time increment (optional)
/// STATEV: equivalent plastic strain. J.C. Simo, T.J.R. Hughes, Computational Inelasticity, 1998, box 3.2. It needs NDI = 3
TEST_UMAT_EXPORT void umat_von_mises_(UMAT_ARGUMENTS)
{
    if (*NPROPS > 4 && *DTIME > PROPS[4]) {
        *PNEWDT = 0.5;
        return;
    }
    double previous_stress[6];
    std::copy(STRESS, STRESS + *NTENS, previous_stress);
    const double previous_energy = *SSE;
    AddElasticStress(UMAT_VALUES);
    *SSE = previous_energy;

    const double mu = 0.5 * PROPS[0] / (1.0 + PROPS[1]), yield = PROPS[2], hardening = PROPS[3];
    const double pressure = (STRESS[0] + STRESS[1] + STRESS[2]) / 3.0;
    double deviator[6], norm = 0.0;
    for (int i = 0; i < *NTENS; ++i) {
        deviator[i] = STRESS[i] - (i < 3 ? pressure : 0.0);
        norm += (i < 3 ? 1.0 : 2.0) * deviator[i] * deviator[i];
    }
    norm = std::sqrt(norm);
    const double equivalent = std::sqrt(1.5) * norm, excess = equivalent - yield - hardening * STATEV[0];
    if (excess > 0.0) {
        const double increment = excess / (3.0 * mu + hardening);
        STATEV[0] += increment;
        const double factor = 1.0 - 3.0 * mu * increment / equivalent;
        const double a = 2.0 * mu * (1.0 - factor), b = 2.0 * mu * (3.0 * mu / (3.0 * mu + hardening) - (1.0 - factor));
        for (int i = 0; i < *NTENS; ++i) {
            for (int j = 0; j < *NTENS; ++j) {
                const double projection = (i == j ? (i < 3 ? 1.0 : 0.5) : 0.0) - (i < 3 && j < 3 ? 1.0 / 3.0 : 0.0);
                DDSDDE[i + *NTENS * j] -= a * projection + b * deviator[i] * deviator[j] / (norm * norm);
            }
        }
        for (int i = 0; i < *NTENS; ++i) STRESS[i] = factor * deviator[i] + (i < 3 ? pressure : 0.0);
        *SPD += increment * factor * equivalent;
    }
}
