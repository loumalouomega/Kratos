"""Generates the C++ strain energy potentials used by the GenericHyperElastic constitutive laws.

Each potential is written once, in SymPy, as an entry of POTENTIALS. This script checks it symbolically and
writes one C++ header per potential with the strain energy and its first and second derivatives with respect
to the invariants. The tensor algebra is not generated: it is in custom_utilities/hyperelastic_invariants_utilities.h

Usage (only SymPy is required, not a Kratos build):
    python3 generate_hyperelastic_potentials.py            # Regenerates all the headers
    python3 generate_hyperelastic_potentials.py --check    # Checks that the committed headers are up to date
"""

import argparse
import difflib
import pathlib
import re
import sys
import tempfile

import sympy
from sympy.printing.cxx import CXX17CodePrinter

SCRIPT_DIRECTORY = pathlib.Path(__file__).resolve().parent
OUTPUT_DIRECTORY = SCRIPT_DIRECTORY.parents[2] / "custom_constitutive" / "finite_strains" / "hyperelasticity" / "generated"
INCLUDE_PREFIX = "custom_constitutive/finite_strains/hyperelasticity/generated/"
LIST_HEADER = "generated_hyper_elastic_potentials.h"

# ---------------------------------------------------------------------------------------------------------------------
# Symbols
# ---------------------------------------------------------------------------------------------------------------------

I1, I2, J = sympy.symbols("I1 I2 J", positive=True)     # Invariants of C = F^T F and J = det(F)
Ibar1 = J**sympy.Rational(-2, 3) * I1                   # Isochoric invariants
Ibar2 = J**sympy.Rational(-4, 3) * I2
I_FIBRE = sympy.Symbol("I_fibre", positive=True)        # Any of I4 = a0 C a0 and I6 = g0 C g0

E, nu, K = sympy.symbols("young_modulus poisson_ratio bulk_modulus", positive=True)
mu, lmbda = sympy.symbols("lame_mu lame_lambda", positive=True)
C10, C01, C20, C30 = sympy.symbols("c10 c01 c20 c30", real=True)
shear_modulus, Jm, lm = sympy.symbols("shear_modulus jm locking_stretch", positive=True)
k1, k2 = sympy.symbols("k1 k2", positive=True)

# Volumetric energies U(J). The potential selects one of them, "simo_taylor" is the usual choice
VOLUMETRIC_ENERGIES = {
    "quadratic": K / 2 * (J - 1)**2,
    "logarithmic": K / 2 * sympy.log(J)**2,
    "simo_taylor": K / 4 * (J**2 - 1 - 2 * sympy.log(J)),
}

# Material parameters shared by the potentials written in terms of the Young modulus and the Poisson ratio
YOUNG_POISSON = {
    "variables": {E: "YOUNG_MODULUS", nu: "POISSON_RATIO"},
    "derived": {mu: E / (2 * (1 + nu)), lmbda: E * nu / ((1 + nu) * (1 - 2 * nu))},
    "checks": [(E, ">", 0.0), (nu, ">", -1.0), (nu, "<", 0.5)],
}

# ---------------------------------------------------------------------------------------------------------------------
# Potentials
# ---------------------------------------------------------------------------------------------------------------------
# To add an isotropic potential add an entry here, run this script and add the name to the list in
# custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h
#   brief       One line description
#   energy      Strain energy as a function of I1, I2 and J
#   fibres      Optional, strain energy of each one of the two fibre families as a function of I_FIBRE. It is only
#               added when the fibre is stretched (I_FIBRE > 1)
#   volumetric  Optional, key of VOLUMETRIC_ENERGIES to be added to the energy. It adds the BULK_MODULUS parameter
#   variables   Parameter symbol -> Kratos variable (type double)
#   derived     Optional, auxiliary parameter -> expression of the previous ones
#   checks      Optional, list of (parameter, comparison, bound) that must hold. The variables are always required and the initial moduli
#               are always checked to be positive
#   admissible  Optional, list of (expression of the invariants, message). The expression must be positive
#   shear, bulk Initial moduli, "bulk" is only needed if there is no volumetric energy

def arruda_boyce(first_invariant):
    """Five terms expansion of the inverse Langevin function of the eight-chain model"""
    coefficients = [sympy.Rational(*c) for c in ((1, 2), (1, 20), (11, 1050), (19, 7000), (519, 673750))]
    return sum(c / lm**(2 * i - 2) * (first_invariant**i - 3**i) for i, c in enumerate(coefficients, 1))


POTENTIALS = {
    "SaintVenantKirchhoff": {
        "brief": "Saint Venant-Kirchhoff potential, quadratic in the Green-Lagrange strain",
        "energy": lmbda / 2 * ((I1 - 3) / 2)**2 + mu * (I1**2 - 2 * I2 - 2 * I1 + 3) / 4,
        "shear": mu,
        "bulk": lmbda + 2 * mu / 3,
        **YOUNG_POISSON,
    },
    "NeoHookean": {
        "brief": "Compressible Neo-Hookean potential, same as HyperElastic3DLaw",
        "energy": mu / 2 * (I1 - 3) - mu * sympy.log(J) + lmbda / 2 * sympy.log(J)**2,
        "shear": mu,
        "bulk": lmbda + 2 * mu / 3,
        **YOUNG_POISSON,
    },
    "NeoHookeanDecoupled": {
        "brief": "Neo-Hookean potential with isochoric-volumetric split",
        "energy": C10 * (Ibar1 - 3),
        "volumetric": "simo_taylor",
        "variables": {C10: "C10"},
        "shear": 2 * C10,
    },
    "MooneyRivlin": {
        "brief": "Two parameters Mooney-Rivlin potential with isochoric-volumetric split",
        "energy": C10 * (Ibar1 - 3) + C01 * (Ibar2 - 3),
        "volumetric": "simo_taylor",
        "variables": {C10: "C10", C01: "C01"},
        "shear": 2 * (C10 + C01),
    },
    "Yeoh": {
        "brief": "Three parameters Yeoh potential with isochoric-volumetric split",
        "energy": C10 * (Ibar1 - 3) + C20 * (Ibar1 - 3)**2 + C30 * (Ibar1 - 3)**3,
        "volumetric": "simo_taylor",
        "variables": {C10: "C10", C20: "C20", C30: "C30"},
        "shear": 2 * C10,
    },
    "Gent": {
        "brief": "Gent potential, with limited chain extensibility and isochoric-volumetric split",
        "energy": -shear_modulus * Jm / 2 * sympy.log(1 - (Ibar1 - 3) / Jm),
        "volumetric": "simo_taylor",
        "variables": {shear_modulus: "SHEAR_MODULUS", Jm: "GENT_JM"},
        "checks": [(Jm, ">", 0.0)],
        "admissible": [(1 - (Ibar1 - 3) / Jm, "The stretch is beyond the locking limit of the Gent potential (GENT_JM)")],
        "shear": shear_modulus,
    },
    "ArrudaBoyce": {
        "brief": "Arruda-Boyce (eight-chain) potential, five terms expansion with isochoric-volumetric split",
        "energy": shear_modulus * arruda_boyce(Ibar1),
        "volumetric": "simo_taylor",
        "variables": {shear_modulus: "SHEAR_MODULUS", lm: "ARRUDA_BOYCE_LOCKING_STRETCH"},
        "checks": [(lm, ">", 0.0)],
        # SHEAR_MODULUS is a parameter of the model, it is the initial shear modulus only when lm tends to infinity
        "shear": 2 * shear_modulus * sympy.diff(arruda_boyce(I1), I1).subs(I1, 3),
    },
    "HGO": {
        "brief": "Holzapfel-Gasser-Ogden potential, with two families of fibres in a Neo-Hookean matrix",
        "energy": C10 * (Ibar1 - 3),
        "fibres": k1 / (2 * k2) * (sympy.exp(k2 * (I_FIBRE - 1)**2) - 1),
        "volumetric": "simo_taylor",
        "variables": {C10: "C10", k1: "HGO_K1", k2: "HGO_K2"},
        "checks": [(k1, ">", 0.0), (k2, ">", 0.0)],
        "shear": 2 * C10,
    },
}

# Potentials that are a sum of terms written in terms of the principal stretches. The number of terms is the size of the
# variables, so one term is generated and the sum is done in C++
#   term        Strain energy of one term as a function of the isochoric principal stretches STRETCHES_BAR
#   variables   Parameter symbol of the term -> Kratos variable (type Vector)
#   non_zero    Parameters that cannot be zero
#   shear       Contribution of one term to the initial shear modulus

STRETCHES_BAR = sympy.symbols("stretch_1_bar stretch_2_bar stretch_3_bar", positive=True)
mu_p, alpha_p = sympy.symbols("mu alpha", real=True)

SPECTRAL_POTENTIALS = {
    "Ogden": {
        "brief": "Ogden potential with any number of terms and isochoric-volumetric split",
        "term": 2 * mu_p / alpha_p**2 * (sum(stretch**alpha_p for stretch in STRETCHES_BAR) - 3),
        "volumetric": "simo_taylor",
        "variables": {mu_p: "OGDEN_MU", alpha_p: "OGDEN_ALPHA"},
        "non_zero": [alpha_p],
        "shear": mu_p,
    },
}

# ---------------------------------------------------------------------------------------------------------------------
# Symbolic checks
# ---------------------------------------------------------------------------------------------------------------------

def is_zero(expression):
    """Robust check of an expression that must be identically zero"""
    return sympy.simplify(expression) == 0


def check_potential(name, energy, invariants, shear, bulk):
    """Checks that the undeformed configuration is stress free, that the linearised tangent is the one of
    isotropic elasticity with the declared initial moduli and that the Hessian is symmetric"""
    strain = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            strain[i][j] = strain[j][i] = sympy.Symbol(f"E{i}{j}", real=True)
    independent = [strain[0][0], strain[1][1], strain[2][2], strain[0][1], strain[1][2], strain[0][2]]
    at_rest = {s: 0 for s in independent}

    # The invariants as functions of the Green-Lagrange strain
    right_cauchy_green = sympy.eye(3) + 2 * sympy.Matrix(strain)
    trace = right_cauchy_green.trace()
    functions = {
        I1: trace,
        I2: (trace**2 - (right_cauchy_green * right_cauchy_green).trace()) / 2,
        J: sympy.sqrt(right_cauchy_green.det()),
    }
    undeformed = {I1: 3, I2: 3, J: 1}

    gradient = [sympy.diff(energy, a).subs(undeformed) for a in invariants]
    hessian = [[sympy.diff(energy, a, b).subs(undeformed) for b in invariants] for a in invariants]
    d_invariants = [[sympy.diff(functions[a], s).subs(at_rest) for s in independent] for a in invariants]
    n = range(len(invariants))

    if not is_zero(energy.subs(undeformed)):
        raise RuntimeError(f"{name}: the strain energy is not zero in the undeformed configuration")

    for a in n:
        for b in range(a):
            if not is_zero(sympy.diff(energy, invariants[a], invariants[b]) - sympy.diff(energy, invariants[b], invariants[a])):
                raise RuntimeError(f"{name}: the Hessian is not symmetric")

    for i, s in enumerate(independent):
        if not is_zero(sum(gradient[a] * d_invariants[a][i] for a in n)):
            raise RuntimeError(f"{name}: the undeformed configuration is not stress free (component {s})")

    lame = bulk - 2 * shear / 3
    for i, s in enumerate(independent):
        for j, t in enumerate(independent[i:], i):
            tangent = sum(hessian[a][b] * d_invariants[a][i] * d_invariants[b][j] for a in n for b in n)
            tangent += sum(gradient[a] * sympy.diff(functions[invariants[a]], s, t).subs(at_rest) for a in n)
            # W = lambda/2 tr(E)^2 + mu E:E, each off-diagonal component of E appears twice in E:E
            expected = lame if i < 3 and j < 3 else 0
            if i == j:
                expected += 2 * shear if i < 3 else 4 * shear
            if not is_zero(tangent - expected):
                raise RuntimeError(f"{name}: the linearised tangent does not match the initial moduli "
                                   f"(component {s}, {t}): {sympy.simplify(tangent)} instead of {expected}")


def check_fibres(name, fibres):
    """Checks that the energy and the stress of the fibres are zero, and therefore continuous, when they start to work"""
    if not is_zero(fibres.subs(I_FIBRE, 1)):
        raise RuntimeError(f"{name}: the strain energy of the fibres is not zero in the undeformed configuration")
    if not is_zero(sympy.diff(fibres, I_FIBRE).subs(I_FIBRE, 1)):
        raise RuntimeError(f"{name}: the undeformed configuration is not stress free (fibres)")

# ---------------------------------------------------------------------------------------------------------------------
# C++ output
# ---------------------------------------------------------------------------------------------------------------------

class Printer(CXX17CodePrinter):
    """C++ printer that writes the small integer powers as products"""

    def _print_Pow(self, expr):
        base, exponent = expr.as_base_exp()
        if exponent.is_Integer and 1 < abs(exponent) <= 4:
            product = " * ".join([self.parenthesize(base, 60)] * abs(int(exponent)))
            return f"({product})" if exponent > 0 else f"(1.0 / ({product}))"
        return super()._print_Pow(expr)


# Quantities computed before the generated expressions, only when they are needed
I1_M3, I2_M3, J_M1, FIBRE_M1 = sympy.symbols("i1_minus_3 i2_minus_3 j_minus_1 fibre_minus_1", real=True)
J_VALUE, INV_J, LOG_J, J_M23 = sympy.symbols("j inv_j log_j j_pow_minus_2_3", positive=True)
PRELUDE = [
    (I1_M3, "rInvariants[0]", []),
    (I2_M3, "rInvariants[1]", []),
    (J_M1, "rInvariants[2]", []),
    (FIBRE_M1, "rInvariants[i]", []),
    (J_VALUE, "1.0 + j_minus_1", [J_M1]),
    (INV_J, "1.0 / j", [J_VALUE]),
    (LOG_J, "std::log1p(j_minus_1)", [J_M1]),
    (J_M23, "1.0 / std::cbrt(j * j)", [J_VALUE]),
]


def to_shifted_invariants(expression):
    """Writes the expression in terms of the quantities of PRELUDE"""
    expression = expression.subs({I1: I1_M3 + 3, I2: I2_M3 + 3, I_FIBRE: FIBRE_M1 + 1})
    expression = expression.replace(sympy.log(J), LOG_J)

    def replace_power(_, exponent):
        # j^(m/3) = (j^(-2/3))^a * j^b
        thirds = 3 * exponent
        if not thirds.is_Integer:
            raise RuntimeError(f"Unexpected power of J: {exponent}")
        a = int(thirds) % 3
        b = (int(thirds) + 2 * a) // 3
        return J_M23**a * (J_VALUE**b if b >= 0 else INV_J**(-b))

    expression = expression.replace(lambda e: e.is_Pow and e.base == J, lambda e: replace_power(e.base, e.exp))
    return expression.subs(J, J_VALUE)


def generate_code(outputs, parameters, admissible=(), indentation=" " * 8, prefix="c"):
    """Writes the C++ code of a list of (left hand side, expression in terms of the invariants). The admissible
    expressions are checked before the outputs, but after the subexpressions"""
    outputs = [("KRATOS_ERROR_IF_NOT(", expression, f' > 0.0) << "{message}" << std::endl;') for expression, message in admissible] + \
              [(lhs + " ", expression, ";") for lhs, expression in outputs]
    expressions = [to_shifted_invariants(expression) for _, expression, _ in outputs]

    # The expanded version is better for the polynomials, the original one for everything else
    def eliminate(candidates):
        subexpressions, reduced = sympy.cse(candidates, symbols=sympy.numbered_symbols(prefix), order="canonical")
        return subexpressions, reduced, sympy.count_ops([e for _, e in subexpressions] + reduced)

    subexpressions, reduced, _ = min((eliminate(expressions), eliminate([sympy.expand(e) for e in expressions])), key=lambda r: r[2])

    # Only the required auxiliary quantities are computed
    used = set().union(*(e.free_symbols for e in reduced), *(e.free_symbols for _, e in subexpressions))
    for symbol, _, dependencies in reversed(PRELUDE):
        if symbol in used:
            used.update(dependencies)

    printer = Printer({"user_functions": {}})
    as_members = {p: sympy.Symbol("rParameters." + member_name(p)) for p in parameters}
    lines = [f"const double {symbol} = {code};" for symbol, code, _ in PRELUDE if symbol in used]
    lines += [f"const double {symbol} = {printer.doprint(e.subs(as_members))};" for symbol, e in subexpressions]
    lines += [f"{before}{printer.doprint(e.subs(as_members))}{after}" for (before, _, after), e in zip(outputs, reduced)]
    return "\n".join(indentation + line for line in lines)


# The contribution of the fibres, which do not work in compression
FIBRES_LOOP = """
        for (std::size_t i = 3; i < NumberOfInvariants; ++i) {{{before}
            if (rInvariants[i] > 0.0) {{
{active}
            }}
        }}"""
FIBRES_INITIALIZATION = """
            rdW[i] = 0.0;
            for (std::size_t k = 0; k < NumberOfInvariants; ++k) {
                rd2W(i, k) = 0.0;
                rd2W(k, i) = 0.0;
            }"""


def member_name(symbol):
    """young_modulus -> YoungModulus"""
    return "".join(word[0].upper() + word[1:] for word in symbol.name.split("_"))


def snake_case(name):
    """NeoHookean -> neo_hookean"""
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def generate_potential(name, data, template):
    """Checks one potential and returns the content of its header"""
    variables = dict(data["variables"])
    energy = data["energy"]
    bulk = data.get("bulk", K)
    if "volumetric" in data:
        energy += VOLUMETRIC_ENERGIES[data["volumetric"]]
        variables[K] = "BULK_MODULUS"
    derived = data.get("derived", {})
    invariants = [I1, I2, J]
    fibres = data.get("fibres", sympy.S.Zero)
    unknown = (energy.free_symbols | fibres.free_symbols) - {*invariants, I_FIBRE, *variables, *derived}
    if unknown:
        raise RuntimeError(f"{name}: symbols without a Kratos variable: {sorted(map(str, unknown))}")

    check_potential(name, energy, invariants, data["shear"], bulk)
    check_fibres(name, fibres)

    # Only the parameters that appear in the strain energy or in the moduli are stored
    expressions = (energy, fibres, data["shear"], bulk)
    parameters = [p for p in [*variables, *derived] if any(p in e.free_symbols for e in expressions)]
    printer = Printer()

    get_parameters = [f"const double {p} = rMaterialProperties[{v}];" for p, v in variables.items()]
    get_parameters += ["ParametersType parameters;"]
    get_parameters += [f"parameters.{member_name(p)} = {printer.doprint(derived.get(p, p))};" for p in parameters]
    get_parameters += ["return parameters;"]

    check = [f'KRATOS_ERROR_IF_NOT(rMaterialProperties.Has({v})) << "{v} is not defined for the {name} potential" << std::endl;'
             for v in variables.values()]
    checks = data.get("checks", [])
    used_in_checks = {parameter for parameter, _, _ in checks}
    check += [f"const double {p} = rMaterialProperties[{v}];" for p, v in variables.items() if p in used_in_checks]
    check += [f'KRATOS_ERROR_IF_NOT({p} {comparison} {bound}) << "{variables[p]} must be {comparison} {bound}, it is " << {p} << std::endl;'
              for p, comparison, bound in checks]
    check += [
        "const auto parameters = GetParameters(rMaterialProperties);",
        f'KRATOS_ERROR_IF_NOT(InitialShearModulus(parameters) > 0.0) << "The initial shear modulus of the {name} potential must be positive" << std::endl;',
        f'KRATOS_ERROR_IF_NOT(InitialBulkModulus(parameters) > 0.0) << "The initial bulk modulus of the {name} potential must be positive" << std::endl;']

    n = len(invariants)
    outputs = [(f"rdW[{a}] =", sympy.diff(energy, invariants[a])) for a in range(n)]
    outputs += [(f"rd2W({a}, {b}) =", sympy.diff(energy, invariants[a], invariants[b])) for a in range(n) for b in range(a, n)]
    admissible = data.get("admissible", ())
    derivatives = generate_code(outputs, parameters, admissible)
    derivatives += "".join(f"\n{' ' * 8}rd2W({b}, {a}) = rd2W({a}, {b});" for a in range(n) for b in range(a + 1, n))

    strain_energy = generate_code([("return", energy)], parameters, admissible)
    if fibres != 0:
        strain_energy = strain_energy.replace("return ", "double strain_energy = ") + FIBRES_LOOP.format(
            before="", active=generate_code([("strain_energy +=", fibres)], parameters, indentation=" " * 16, prefix="f")) + "\n        return strain_energy;"
        fibre_outputs = [("rdW[i] =", sympy.diff(fibres, I_FIBRE)), ("rd2W(i, i) =", sympy.diff(fibres, I_FIBRE, 2))]
        derivatives += FIBRES_LOOP.format(before=FIBRES_INITIALIZATION, active=generate_code(fibre_outputs, parameters, indentation=" " * 16, prefix="f"))

    def indent(lines, spaces=8):
        return "\n".join(" " * spaces + line for line in lines)

    replacements = {
        "SYMPY_VERSION": sympy.__version__,
        "NAME": name,
        "BRIEF": data["brief"],
        "FORMULA": f"W = {energy}" + (f" + {fibres}, the last term for each one of the stretched fibres" if fibres != 0 else ""),
        "INVARIANTS": "I1 - 3, I2 - 3, J - 1, I4 - 1 and I6 - 1" if fibres != 0 else "I1 - 3, I2 - 3 and J - 1",
        "N": str(n + 2 if fibres != 0 else n),
        "REQUIRES_FIBRES": "true" if fibres != 0 else "false",
        "PARAMETERS_STRUCT": indent([f"double {member_name(p)} = 0.0;" for p in parameters]),
        "GET_PARAMETERS": indent(get_parameters),
        "CHECK": indent(check),
        "INITIAL_SHEAR_MODULUS": generate_code([("return", data["shear"])], parameters),
        "INITIAL_BULK_MODULUS": generate_code([("return", bulk)], parameters),
        "STRAIN_ENERGY": strain_energy,
        "DERIVATIVES": derivatives,
    }
    return re.sub(r"@([A-Z0-9_]+)@", lambda match: replacements[match.group(1)], template)


LOG_STRETCHES = sympy.symbols("x1 x2 x3", real=True)
POWERS = sympy.symbols("power_1 power_2 power_3", positive=True)
INV_STRETCHES = sympy.symbols("inv_stretch_1 inv_stretch_2 inv_stretch_3", positive=True)


def stretch_derivatives(energy):
    """First and second derivatives with respect to the stretches of an energy that depends on their logarithms"""
    first = [sympy.diff(energy, x) for x in LOG_STRETCHES]
    gradient = [first[a] * INV_STRETCHES[a] for a in range(3)]
    hessian = {(a, b): (sympy.diff(first[a], LOG_STRETCHES[b]) - (first[a] if a == b else 0)) * INV_STRETCHES[a] * INV_STRETCHES[b]
               for a in range(3) for b in range(a, 3)}
    return gradient, hessian


def generate_spectral_potential(name, data, template):
    """Checks one potential written in terms of the principal stretches and returns the content of its header"""
    log_j = sum(LOG_STRETCHES)
    variables = data["variables"]
    exponentials = {bar: sympy.exp(x - log_j / 3) for bar, x in zip(STRETCHES_BAR, LOG_STRETCHES)}
    term = sympy.powsimp(data["term"].subs(exponentials), force=True)
    volumetric = VOLUMETRIC_ENERGIES[data["volumetric"]].subs(J, sympy.exp(log_j))

    # The Hessian with respect to the logarithmic strain must be lambda + 2 mu delta_ab in the undeformed configuration
    undeformed = {x: 0 for x in LOG_STRETCHES}
    for a, x in enumerate(LOG_STRETCHES):
        if not is_zero(sympy.diff(term, x).subs(undeformed)) or not is_zero(sympy.diff(volumetric, x).subs(undeformed)):
            raise RuntimeError(f"{name}: the undeformed configuration is not stress free")
        for b, y in enumerate(LOG_STRETCHES):
            expected = K - 2 * data["shear"] / 3 + (2 * data["shear"] if a == b else 0)
            if not is_zero(sympy.diff(term + volumetric, x, y).subs(undeformed) - expected):
                raise RuntimeError(f"{name}: the linearised tangent does not match the initial moduli")
    if not is_zero((term + volumetric).subs(undeformed)):
        raise RuntimeError(f"{name}: the strain energy is not zero in the undeformed configuration")

    # The exponentials are written in terms of precomputed quantities
    def write(expression):
        for a, x in enumerate(LOG_STRETCHES):
            power = sympy.powsimp((STRETCHES_BAR[a]**alpha_p).subs(exponentials), force=True)
            expression = expression.subs(power, POWERS[a])
        expression = expression.replace(sympy.exp, lambda argument: J**sympy.simplify(argument / log_j))
        expression = sympy.expand(expression.subs(LOG_STRETCHES[0], LOG_J - LOG_STRETCHES[1] - LOG_STRETCHES[2]))
        if expression.free_symbols & set(LOG_STRETCHES):
            raise RuntimeError(f"{name}: the energy must be a function of the powers of the isochoric stretches")
        return expression.replace(lambda e: e.is_Pow and e.base == J, lambda e: J_VALUE**e.exp if e.exp > 0 else INV_J**-e.exp).subs(J, J_VALUE)

    def assignments(expressions, operator, prefix, indentation):
        subexpressions, reduced = sympy.cse([sympy.factor_terms(write(e)) for e in expressions.values()],
                                            symbols=sympy.numbered_symbols(prefix), order="canonical")
        printer = Printer()
        lines = [f"const double {symbol} = {printer.doprint(e)};" for symbol, e in subexpressions]
        lines += [f"{lhs} {operator} {printer.doprint(e)};" for lhs, e in zip(expressions, reduced)]
        return "\n".join(" " * indentation + line for line in lines)

    def named_derivatives(energy):
        gradient, hessian = stretch_derivatives(energy)
        return {**{f"rdW[{a}]": e for a, e in enumerate(gradient)}, **{f"rd2W({a}, {b})": e for (a, b), e in hessian.items()}}

    def indent(lines, spaces=8):
        return "\n".join(" " * spaces + line for line in lines)

    def remove_unused(code):
        """Removes the constants that are not used"""
        lines = code.split("\n")
        for line in reversed(code.split("\n")):
            constant = re.match(r" *const double (\w+) = ", line)
            if constant and len(re.findall(rf"\b{constant.group(1)}\b", "\n".join(lines))) == 1:
                lines.remove(line)
        return "\n".join(lines)

    first_variable = next(iter(variables))
    n_terms = f"rParameters.r{member_name(first_variable)}.size()"
    loop = [f"for (std::size_t p = 0; p < {n_terms}; ++p) {{"]
    loop += [f"    const double {p} = rParameters.r{member_name(p)}[p];" for p in variables]
    powers = [f"    const double {POWERS[a]} = std::pow(rStretches[{a}] * j_pow_minus_1_3, {alpha_p});" for a in range(3)]
    j_value = ["const double j = 1.0 + JMinusOne;", "const double j_pow_minus_1_3 = 1.0 / std::cbrt(j);"]
    bulk = f"const double {K} = rParameters.BulkModulus;"

    strain_energy = j_value + ["const double log_j = std::log1p(JMinusOne);", bulk]
    derivatives = j_value + ["const double inv_j = 1.0 / j;"]
    derivatives += [f"const double {INV_STRETCHES[a]} = 1.0 / rStretches[{a}];" for a in range(3)] + [bulk]
    mirror = "".join(f"\n        rd2W({b}, {a}) = rd2W({a}, {b});" for a in range(3) for b in range(a + 1, 3))

    get_parameters = [*(f"rMaterialProperties[{v}]" for v in variables.values()), "rMaterialProperties[BULK_MODULUS]"]
    names = [*variables.values(), "BULK_MODULUS"]
    check = [f'KRATOS_ERROR_IF_NOT(rMaterialProperties.Has({v})) << "{v} is not defined for the {name} potential" << std::endl;' for v in names]
    check += ["const auto parameters = GetParameters(rMaterialProperties);"]
    first_size = n_terms.replace("rParameters", "parameters")
    check += [f'KRATOS_ERROR_IF({first_size} == 0) << "{variables[first_variable]} is empty" << std::endl;']
    for p, v in variables.items():
        if p != first_variable:
            check += [f'KRATOS_ERROR_IF_NOT(parameters.r{member_name(p)}.size() == {first_size}) << "{v} must have the same size as {variables[first_variable]}" << std::endl;']
    for p in data["non_zero"]:
        check += [f"for (const double value : parameters.r{member_name(p)}) {{",
                  f'    KRATOS_ERROR_IF(std::abs(value) < std::numeric_limits<double>::epsilon()) << "The components of {variables[p]} cannot be zero" << std::endl;', "}"]
    check += [f'KRATOS_ERROR_IF_NOT(Initial{m}Modulus(parameters) > 0.0) << "The initial {m.lower()} modulus of the {name} potential must be positive" << std::endl;'
              for m in ("Shear", "Bulk")]

    replacements = {
        "SYMPY_VERSION": sympy.__version__,
        "NAME": name,
        "BRIEF": data["brief"],
        "FORMULA": f"W = sum_p {data['term']} + {VOLUMETRIC_ENERGIES[data['volumetric']]}",
        "PARAMETERS_STRUCT": indent([f"const Vector& r{member_name(p)};" for p in variables] + ["double BulkModulus;"]),
        "GET_PARAMETERS": indent([f"return {{{', '.join(get_parameters)}}};"]),
        "CHECK": indent(check),
        "INITIAL_SHEAR_MODULUS": remove_unused(indent(["double shear_modulus = 0.0;", *loop, f"    shear_modulus += {Printer().doprint(data['shear'])};", "}", "return shear_modulus;"])),
        "INITIAL_BULK_MODULUS": indent(["return rParameters.BulkModulus;"]),
        "STRAIN_ENERGY": remove_unused("\n".join([indent(strain_energy), assignments({"double strain_energy": volumetric}, "=", "c", 8), indent(loop + powers),
                                    assignments({"strain_energy": term}, "+=", "t", 12), indent(["}", "return strain_energy;"])])),
        "DERIVATIVES": remove_unused("\n".join([indent(derivatives), assignments(named_derivatives(volumetric), "=", "c", 8), indent(loop + powers),
                                  assignments(named_derivatives(term), "+=", "t", 12), indent(["}"])])) + mirror,
    }
    return re.sub(r"@([A-Z0-9_]+)@", lambda match: replacements[match.group(1)], template)


def generate(output_directory):
    """Writes all the headers and returns their names"""
    template = (SCRIPT_DIRECTORY / "hyperelastic_potential_template.h").read_text(encoding="utf-8")
    spectral_template = (SCRIPT_DIRECTORY / "hyperelastic_spectral_potential_template.h").read_text(encoding="utf-8")
    output_directory.mkdir(parents=True, exist_ok=True)
    names = []
    for name in sorted([*POTENTIALS, *SPECTRAL_POTENTIALS]):
        names.append(snake_case(name) + "_potential.h")
        if name in POTENTIALS:
            code = generate_potential(name, POTENTIALS[name], template)
        else:
            code = generate_spectral_potential(name, SPECTRAL_POTENTIALS[name], spectral_template)
        (output_directory / names[-1]).write_text(code, encoding="utf-8")

    # A header that includes all of them
    banner = template[:template.index("#pragma once")].replace("@SYMPY_VERSION@", sympy.__version__)
    includes = "\n".join(f'#include "{INCLUDE_PREFIX}{file_name}"' for file_name in names)
    names.append(LIST_HEADER)
    (output_directory / LIST_HEADER).write_text(f"{banner}#pragma once\n\n// Project includes\n{includes}\n", encoding="utf-8")
    return names


def check(committed_directory=OUTPUT_DIRECTORY):
    """Regenerates the headers in a temporary folder and returns the differences with the committed ones"""
    differences = []
    with tempfile.TemporaryDirectory() as folder:
        names = generate(pathlib.Path(folder))
        for name in sorted(set(names) | {path.name for path in committed_directory.glob("*.h")}):
            texts = [(directory / name).read_text(encoding="utf-8").splitlines() if (directory / name).exists() else []
                     for directory in (committed_directory, pathlib.Path(folder))]
            differences += difflib.unified_diff(*texts, f"committed/{name}", f"generated/{name}", lineterm="")
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="Check that the committed headers are up to date")
    if parser.parse_args().check:
        differences = check()
        print("\n".join(differences) if differences else "The generated potentials are up to date")
        sys.exit(1 if differences else 0)
    print("\n".join(generate(OUTPUT_DIRECTORY)))


if __name__ == "__main__":
    main()
