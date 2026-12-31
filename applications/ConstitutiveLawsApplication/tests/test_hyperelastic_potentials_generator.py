import math
import pathlib
import re
import sys
import tempfile

import KratosMultiphysics.KratosUnittest as KratosUnittest

try:
    import sympy
    sympy_available = True
except ImportError:
    sympy_available = False

# The tests may be links in the installation folder
APPLICATION_DIRECTORY = pathlib.Path(__file__).resolve().parents[1]
GENERATOR_DIRECTORY = APPLICATION_DIRECTORY / "python_scripts" / "symbolic_generation" / "hyperelastic_potentials"


@KratosUnittest.skipUnless(sympy_available, "sympy is not available")
class TestHyperelasticPotentialsGenerator(KratosUnittest.TestCase):
    """The committed headers of the hyperelastic potentials must be the output of the generator"""

    def setUp(self):
        sys.path.insert(0, str(GENERATOR_DIRECTORY))
        self.addCleanup(sys.path.remove, str(GENERATOR_DIRECTORY))
        import generate_hyperelastic_potentials
        self.generator = generate_hyperelastic_potentials

    def test_committed_headers_are_up_to_date(self):
        list_header = (self.generator.OUTPUT_DIRECTORY / self.generator.LIST_HEADER).read_text(encoding="utf-8")
        committed_version = re.search(r"with SymPy (\S+),", list_header).group(1)
        if committed_version == sympy.__version__:
            # Same as generate_hyperelastic_potentials.py --check
            self.assertEqual(self.generator.check(), [])
        else:
            # Other versions may write the same expressions in a different way
            self._check_numerical_equivalence()

    def test_numerical_equivalence(self):
        self._check_numerical_equivalence()

    def test_wrong_potentials_are_rejected(self):
        generator = self.generator
        template = (GENERATOR_DIRECTORY / "hyperelastic_potential_template.h").read_text(encoding="utf-8")
        neo_hookean = generator.POTENTIALS["NeoHookean"]
        with self.assertRaisesRegex(RuntimeError, "not stress free"):
            generator.generate_potential("Wrong", {**neo_hookean, "energy": neo_hookean["energy"] + generator.mu * (generator.I1 - 3)}, template)
        with self.assertRaisesRegex(RuntimeError, "initial moduli"):
            generator.generate_potential("Wrong", {**neo_hookean, "shear": 2 * generator.mu}, template)
        with self.assertRaisesRegex(RuntimeError, "is not zero in the undeformed"):
            generator.generate_potential("Wrong", {**neo_hookean, "energy": neo_hookean["energy"] + generator.mu}, template)
        with self.assertRaisesRegex(RuntimeError, "not stress free"):
            generator.generate_potential("Wrong", {**neo_hookean, "fibres": generator.mu * (generator.I_FIBRE - 1)}, template)
        with self.assertRaisesRegex(RuntimeError, "without a Kratos variable"):
            generator.generate_potential("Wrong", {**neo_hookean, "energy": neo_hookean["energy"] * sympy.Symbol("unknown")}, template)

    def _check_numerical_equivalence(self):
        """The committed and the regenerated code must return the same values"""
        with tempfile.TemporaryDirectory() as folder:
            names = self.generator.generate(pathlib.Path(folder))
            self.assertEqual(sorted(names), sorted(path.name for path in self.generator.OUTPUT_DIRECTORY.glob("*.h")))
            for name in names:
                if name == self.generator.LIST_HEADER:
                    continue
                committed, generated = [self._evaluate((directory / name).read_text(encoding="utf-8"))
                                        for directory in (self.generator.OUTPUT_DIRECTORY, pathlib.Path(folder))]
                self.assertEqual(committed.keys(), generated.keys())
                self.assertGreater(len(committed), 0)
                for key, value in committed.items():
                    self.assertAlmostEqual(value, generated[key], delta=1.0e-12 * max(1.0, abs(value)), msg=f"{name}: {key}")

    @staticmethod
    def _evaluate(code):
        """Runs the assignments of the functions of a generated header, which are also valid Python"""
        members = sorted(set(re.findall(r"rParameters\.(\w+)", code)))
        results = {}
        for sample, invariants in enumerate(([0.2, 0.3, 0.05], [0.4, 0.5, -0.1])):
            for function, body in re.findall(r"static \w+ (StrainEnergy|Derivatives)\(.*?\)\n    \{\n(.*?)\n    \}", code, re.DOTALL):
                variables = {"math": math, "rInvariants": invariants + [0.1, -0.1], "i": 3}
                # The spectral potentials are evaluated with one term, their parameters are vectors
                variables.update({"rStretches": [1.1, 1.2, 0.9], "JMinusOne": invariants[2], "p": 0})
                variables.update({f"p_{member}": [1.5 + 0.1 * i] if member.startswith("r") else 1.5 + 0.1 * i for i, member in enumerate(members)})
                for statement in body.splitlines():
                    statement = statement.strip().rstrip(";")
                    # The loops over the fibres are evaluated for the first one, which is stretched
                    if not statement or statement.startswith(("KRATOS_ERROR", "for ", "if ", "}", "rd2W(i, k)", "rd2W(k, i)")):
                        continue
                    statement = statement.replace("rParameters.", "p_").replace("std::", "math.").replace("const double ", "").replace("double ", "")
                    if statement.startswith("return "):
                        statement = "energy = " + statement[len("return "):]
                    elif statement.startswith("rd"):
                        # rd2W(0, 1) = ... and rdW[0] = ... are stored in independent variables
                        statement = re.sub(r"rd2W\((\w), (\w)\)", r"d2w_\1\2", re.sub(r"rdW\[(\w)\]", r"dw_\1", statement))
                    exec(statement, variables)
                results.update({(sample, function, k): v for k, v in variables.items() if re.match(r"energy|dw_|d2w_", k)})
        return results


if __name__ == "__main__":
    KratosUnittest.main()
