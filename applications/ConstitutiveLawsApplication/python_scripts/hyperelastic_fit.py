# Importing the Kratos Library
import KratosMultiphysics as KM

import itertools
import numpy as np


def _PrincipalStretches(test, value):
    """Stretches of an incompressible material. The stress of the third axis is zero, except in simple shear, where only the difference of the first two is used."""
    if test == "uniaxial":    return np.array([value, value**-0.5, value**-0.5])
    if test == "equibiaxial": return np.array([value, value, value**-2])
    if test == "planar":      return np.array([value, 1.0, 1.0 / value])
    if test == "simple_shear":
        stretch = 0.5 * value + np.sqrt(1.0 + 0.25 * value**2)
        return np.array([stretch, 1.0 / stretch, 1.0])
    raise Exception('Unknown test "{}". The options are "uniaxial", "equibiaxial", "planar" and "simple_shear".'.format(test))


def _MeasuredStress(test, value, tau):
    """Nominal stress of the first axis, or shear stress, from the principal Kirchhoff stresses without the pressure."""
    if test == "simple_shear":
        if value == 0.0: return 0.0
        stretches = _PrincipalStretches(test, value)
        return (tau[0] - tau[1]) / (stretches[0]**2 - stretches[1]**2) * value
    return (tau[0] - tau[2]) / value


class _PowerTerm:
    """2 / a^2 (l_1^a + l_2^a + l_3^a - 3). Mooney-Rivlin has the exponents 2 and -2."""
    def __init__(self, exponent):
        self.exponent = exponent

    def Stress(self, stretches):
        return 2.0 / self.exponent * stretches**self.exponent

    def Tangent(self, stretches):
        return np.diag(2.0 * stretches**self.exponent)


class _InvariantTerm:
    """(I1 - 3)^n"""
    def __init__(self, power):
        self.power = power

    def Stress(self, stretches):
        x = np.sum(stretches**2) - 3.0
        return 2.0 * self.power * x**(self.power - 1) * stretches**2

    def Tangent(self, stretches):
        x, n = np.sum(stretches**2) - 3.0, self.power
        tangent = np.diag(4.0 * n * x**(n - 1) * stretches**2)
        if n > 1:
            tangent += 4.0 * n * (n - 1) * x**(n - 2) * np.outer(stretches**2, stretches**2)
        return tangent


class HyperelasticFit:
    """Fits the parameters of the incompressible hyperelastic laws to tests, with least squares.

    The coefficients of the three models are factors of their potentials, so they come from a linear problem. The exponents of Ogden are
    searched with the method of Levenberg and Marquardt, and the coefficients are eliminated in each iteration (variable projection,
    G.H. Golub, V. Pereyra, SIAM J. Numer. Anal. 10, 1973).

    The material is stable if the work of an increment of the stress in the increment of the logarithmic strain is positive (Drucker),
    for any isochoric increment. This is checked for the uniaxial, equibiaxial and planar loads in the range of stretches
    of the data, even if there is only one kind of test: a fit of uniaxial data can be unstable in other load.

    With "non_negative" : true all the coefficients are positive or zero. The three models are then stable for any strain.

    "tests" is a list of objects with
        "type"   : "uniaxial", "equibiaxial", "planar" (pure shear) or "simple_shear"
        "strain" : stretches, or the shear strains of the simple shear
        "stress" : nominal stresses, in the undeformed area
        "weight" : 1.0 by default
    """

    def __init__(self, settings):
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model = settings["model"].GetString()
        if self.model not in ("mooney_rivlin", "yeoh", "ogden"):
            raise Exception('Unknown "model" "{}". The options are "mooney_rivlin", "yeoh" and "ogden".'.format(self.model))
        if settings["error"].GetString() not in ("absolute", "relative"):
            raise Exception('"error" must be "absolute" or "relative".')
        self.rows = [] # Test, strain, stress and weight of each measure
        for test in settings["tests"].values():
            test.ValidateAndAssignDefaults(KM.Parameters("""{"type" : "", "strain" : [], "stress" : [], "weight" : 1.0}"""))
            strains, stresses = test["strain"].GetVector(), test["stress"].GetVector()
            if strains.Size() != stresses.Size():
                raise Exception('The "strain" and "stress" of a test must have the same size.')
            for strain, stress in zip(strains, stresses):
                if strain <= 0.0 and test["type"].GetString() != "simple_shear":
                    raise Exception("The stretches of the tests must be positive.")
                if settings["error"].GetString() == "relative":
                    if stress == 0.0: continue
                    self.rows.append((test["type"].GetString(), strain, stress, test["weight"].GetDouble() / abs(stress)))
                else:
                    self.rows.append((test["type"].GetString(), strain, stress, test["weight"].GetDouble()))
        if len(self.rows) == 0:
            raise Exception("There are no measures in the tests.")
        self.weights = np.array([row[3] for row in self.rows])
        self.stresses = np.array([row[2] for row in self.rows])

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "model"             : "mooney_rivlin",
            "tests"             : [],
            "error"             : "absolute",
            "non_negative"      : false,
            "initial_exponents" : [2.0, -2.0],
            "max_iterations"    : 200,
            "stability_points"  : 100
        }""")

    def Run(self):
        """Returns the Parameters with the "material_parameters", "root_mean_square_error", "largest_relative_error", "is_stable" and "unstable_loads"."""
        if self.model == "ogden":
            exponents = self._FitExponents(np.array(self.settings["initial_exponents"].GetVector()))
            terms = [_PowerTerm(exponent) for exponent in exponents]
        elif self.model == "yeoh":
            terms = [_InvariantTerm(1), _InvariantTerm(2), _InvariantTerm(3)]
        else:
            terms = [_PowerTerm(2.0), _PowerTerm(-2.0)]
        coefficients, _ = self._FitCoefficients(terms)
        self.terms, self.coefficients = terms, coefficients

        results = KM.Parameters("""{"material_parameters" : {}, "unstable_loads" : []}""")
        material = results["material_parameters"]
        if self.model == "ogden":
            material.AddVector("OGDEN_SHEAR_MODULI", KM.Vector(coefficients.tolist()))
            material.AddVector("OGDEN_EXPONENTS", KM.Vector(exponents.tolist()))
        elif self.model == "yeoh":
            for name, value in zip(("HYPERELASTIC_C10", "HYPERELASTIC_C20", "HYPERELASTIC_C30"), coefficients):
                material.AddDouble(name, value)
        else: # 2 mu / a^2 = mu / 2
            material.AddDouble("HYPERELASTIC_C10", 0.5 * coefficients[0])
            material.AddDouble("HYPERELASTIC_C01", 0.5 * coefficients[1])

        differences = np.array([self.CalculateStress(row[0], row[1]) for row in self.rows]) - self.stresses
        not_zero = self.stresses != 0.0
        results.AddDouble("root_mean_square_error", float(np.sqrt(np.mean(differences**2))))
        results.AddDouble("largest_relative_error", float(np.max(np.abs(differences[not_zero] / self.stresses[not_zero]), initial=0.0)))
        unstable_loads = self._FindUnstableLoads()
        results.AddBool("is_stable", len(unstable_loads) == 0)
        for load, stretch in unstable_loads:
            item = KM.Parameters("""{"type" : "", "stretch" : 0.0}""")
            item["type"].SetString(load)
            item["stretch"].SetDouble(stretch)
            results["unstable_loads"].Append(item)
            KM.Logger.PrintWarning("HyperelasticFit", "The material is not stable in {} load from the stretch {:.4g}. Use other model, or \"non_negative\" : true.".format(load, stretch))
        return results

    def CalculateStress(self, test, strain):
        """Nominal (or shear) stress of the fitted model."""
        tau = sum(c * term.Stress(_PrincipalStretches(test, strain)) for c, term in zip(self.coefficients, self.terms))
        return _MeasuredStress(test, strain, tau)

    def _FitCoefficients(self, terms):
        """Coefficients of the terms and weighted residual."""
        matrix = np.array([[_MeasuredStress(test, strain, term.Stress(_PrincipalStretches(test, strain))) for term in terms] for test, strain, _, _ in self.rows])
        matrix = matrix * self.weights[:, None]
        target = self.weights * self.stresses
        scale = np.linalg.norm(matrix, axis=0)
        scale[scale == 0.0] = 1.0
        matrix = matrix / scale

        def Solve(columns):
            x = np.zeros(len(terms))
            x[columns] = np.linalg.lstsq(matrix[:, columns], target, rcond=1.0e-12)[0]
            return x, matrix @ x - target
        solution, residual = Solve(list(range(len(terms))))
        if self.settings["non_negative"].GetBool() and np.min(solution) < 0.0:
            # There are few terms, so all the combinations of active ones are compared
            best = np.inf
            for size in range(1, len(terms)):
                for columns in itertools.combinations(range(len(terms)), size):
                    x, r = Solve(list(columns))
                    if np.min(x) >= 0.0 and np.linalg.norm(r) < best:
                        solution, residual, best = x, r, np.linalg.norm(r)
            if best == np.inf:
                raise Exception("There is no fit with positive coefficients. Check the signs of the data.")
        return solution / scale, residual

    def _FitExponents(self, exponents):
        if len(exponents) == 0 or np.any(exponents == 0.0):
            raise Exception('"initial_exponents" must have at least one value, and they can not be zero.')
        Residual = lambda x: self._FitCoefficients([_PowerTerm(a) for a in x])[1]
        residual = Residual(exponents)
        damping = 1.0e-3
        for _ in range(self.settings["max_iterations"].GetInt()):
            jacobian = np.empty((len(residual), len(exponents)))
            for i, exponent in enumerate(exponents):
                h = 1.0e-5 * max(1.0, abs(exponent))
                plus, minus = exponents.copy(), exponents.copy()
                plus[i] += h
                minus[i] -= h
                jacobian[:, i] = (Residual(plus) - Residual(minus)) / (2.0 * h)
            normal_matrix, gradient = jacobian.T @ jacobian, jacobian.T @ residual
            improved = False
            while damping < 1.0e12:
                matrix = normal_matrix + damping * np.diag(np.diag(normal_matrix) + 1.0e-14 * np.trace(normal_matrix) + 1.0e-300)
                increment = -np.linalg.solve(matrix, gradient)
                trial = exponents + increment
                # The exponents are not zero nor equal to other one, because the coefficients would not have a solution
                valid = np.all(np.abs(trial) > 1.0e-3) and np.all(np.abs(trial) < 50.0) and all(abs(a - b) > 1.0e-3 for a, b in itertools.combinations(trial, 2))
                trial_residual = Residual(trial) if valid else None
                if valid and np.linalg.norm(trial_residual) < np.linalg.norm(residual):
                    exponents, residual, improved = trial, trial_residual, True
                    damping = max(damping / 10.0, 1.0e-12)
                    break
                damping *= 10.0
            if not improved or np.max(np.abs(increment)) < 1.0e-10 * np.max(np.abs(exponents)):
                break
        return exponents

    def _FindUnstableLoads(self):
        stretches = [_PrincipalStretches(test, strain)[0] for test, strain, _, _ in self.rows]
        # A compression in one direction is an equibiaxial tension
        low, high = min(1.0, *stretches), max(1.0, *stretches)
        values = np.exp(np.linspace(np.log(low), np.log(high), self.settings["stability_points"].GetInt()))
        values = sorted(values, key=lambda x: abs(np.log(x)))
        basis = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
        basis /= np.linalg.norm(basis, axis=1)[:, None]
        unstable_loads = []
        for load in ("uniaxial", "equibiaxial", "planar"):
            for value in values:
                tangent = sum(c * term.Tangent(_PrincipalStretches(load, value)) for c, term in zip(self.coefficients, self.terms))
                eigenvalues = np.linalg.eigvalsh(basis @ tangent @ basis.T)
                if eigenvalues[0] <= 0.0:
                    unstable_loads.append((load, value))
                    break
        return unstable_loads
