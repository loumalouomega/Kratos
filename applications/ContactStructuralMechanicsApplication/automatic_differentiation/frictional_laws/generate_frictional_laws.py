"""Symbolic definition of the frictional laws, and verification of their C++ implementation.

The mortar condition generators (``mortar_condition_generator.py``) do not know the frictional
law: the threshold and its derivatives are inputs of the generated code. The laws are defined here,
one sympy expression ``s(p, slip, parameters)`` per law, with ``p`` the normal pressure (negative in
compression) and ``slip`` the norm of the weighted slip.

The C++ implementation (``custom_frictional_laws/<law>.cpp``) is short and hand-written. This script

* differentiates the symbolic definition and prints the C++ statements it corresponds to;
* reads the statements of ``CalculateThreshold`` from the C++ file and checks, on random samples, that
  the threshold and both derivatives are the ones of the symbolic definition.

Run ``python3 generate_frictional_laws.py [--laws CoulombFrictionalLaw ...]``. It only needs sympy, the
exit code is not zero if any law does not match. The documented version is the notebook
``frictional_laws.ipynb`` in this folder.

To add a law, add its class to ``custom_frictional_laws/`` and a ``LawDefinition`` to ``LAWS``.
"""
import argparse
import math
import os
import random
import re
import sys
from dataclasses import dataclass, field
from typing import Callable

import sympy

SOURCE_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "custom_frictional_laws"))

NormalPressure = sympy.Symbol("NormalPressure", real=True)
SlipNorm = sympy.Symbol("SlipNorm", nonnegative=True)

# Outputs of FrictionalLaw::Values, in the order returned by Differentiate
OUTPUTS = ("Threshold", "DThresholdDNormalPressure", "DThresholdDSlipNorm")


@dataclass
class LawDefinition:
    """Symbolic definition of a law.

    Attributes:
    source_file -- C++ file, inside ``custom_frictional_laws/``.
    parameters -- Kratos variables read by the law (all of them not negative).
    threshold -- ``threshold(p, slip, parameters)``, being ``parameters`` a dictionary of symbols.
    maximums -- Maximum value of the parameters which are bounded.
    """
    source_file: str
    parameters: tuple
    threshold: Callable
    maximums: dict = field(default_factory=dict)

    def Symbols(self):
        return {name: sympy.Symbol(name, nonnegative=True) for name in self.parameters}


def _Minimum(a, b):
    """Minimum of two expressions. The derivative of ``sympy.Min`` contains Heaviside functions, the one of this does not"""
    return sympy.Piecewise((a, a < b), (b, True))


def _PowerThreshold(p, parameters):
    """Power of the pressure, linear below the reference pressure"""
    coefficient, exponent, reference = (parameters[name] for name in ("FRICTION_POWER_COEFFICIENT", "FRICTION_POWER_EXPONENT", "FRICTION_REFERENCE_PRESSURE"))
    return sympy.Piecewise((coefficient * (-p)**exponent, -p > reference), (- coefficient * reference**(exponent - 1) * p, True))


def _WanheimBayThreshold(p, parameters):
    """Proportional to the pressure up to the limit (p1, s1), and then exponential up to m * k"""
    m, k = parameters["FRICTION_FACTOR"], parameters["FRICTION_SHEAR_YIELD_STRESS"]
    p1 = k * (1 + sympy.pi / 2 + sympy.acos(m) + sympy.sqrt(1 - m**2)) / (1 + sympy.sqrt(1 - m))
    s1 = k * (1 - sympy.sqrt(1 - m))
    return sympy.Piecewise((- s1 / p1 * p, -p < p1), (s1 + (m * k - s1) * (1 - sympy.exp((p1 + p) * s1 / (p1 * (m * k - s1)))), True))


LAWS = {
    # s = - mu * p, linear in the pressure (p < 0 in compression)
    "CoulombFrictionalLaw": LawDefinition(
        source_file="coulomb_frictional_law.cpp",
        parameters=("FRICTION_COEFFICIENT",),
        threshold=lambda p, slip, parameters: - parameters["FRICTION_COEFFICIENT"] * p),
    # s = constant
    "TrescaFrictionalLaw": LawDefinition(
        source_file="tresca_frictional_law.cpp",
        parameters=("TRESCA_FRICTION_THRESHOLD",),
        threshold=lambda p, slip, parameters: parameters["TRESCA_FRICTION_THRESHOLD"]),
    # s = min(c - mu * p, maximum threshold)
    "CappedCoulombFrictionalLaw": LawDefinition(
        source_file="capped_coulomb_frictional_law.cpp",
        parameters=("FRICTION_COEFFICIENT", "FRICTION_COHESION", "TRESCA_FRICTION_THRESHOLD"),
        threshold=lambda p, slip, parameters: _Minimum(parameters["FRICTION_COHESION"] - parameters["FRICTION_COEFFICIENT"] * p, parameters["TRESCA_FRICTION_THRESHOLD"])),
    # s = maximum threshold * tanh((c - mu * p)/maximum threshold)
    "SmoothCappedCoulombFrictionalLaw": LawDefinition(
        source_file="smooth_capped_coulomb_frictional_law.cpp",
        parameters=("FRICTION_COEFFICIENT", "FRICTION_COHESION", "TRESCA_FRICTION_THRESHOLD"),
        threshold=lambda p, slip, parameters: parameters["TRESCA_FRICTION_THRESHOLD"] * sympy.tanh((parameters["FRICTION_COHESION"] - parameters["FRICTION_COEFFICIENT"] * p) / parameters["TRESCA_FRICTION_THRESHOLD"])),
    # s = k * (-p)^n
    "PowerLawFrictionalLaw": LawDefinition(
        source_file="power_law_frictional_law.cpp",
        parameters=("FRICTION_POWER_COEFFICIENT", "FRICTION_POWER_EXPONENT", "FRICTION_REFERENCE_PRESSURE"),
        threshold=lambda p, slip, parameters: _PowerThreshold(p, parameters)),
    # General friction model of Wanheim and Bay
    "WanheimBayFrictionalLaw": LawDefinition(
        source_file="wanheim_bay_frictional_law.cpp",
        parameters=("FRICTION_FACTOR", "FRICTION_SHEAR_YIELD_STRESS"),
        threshold=lambda p, slip, parameters: _WanheimBayThreshold(p, parameters),
        maximums={"FRICTION_FACTOR": 0.99}),
}


def Differentiate(law):
    """Threshold and its derivatives, in the order of ``OUTPUTS``."""
    threshold = sympy.sympify(law.threshold(NormalPressure, SlipNorm, law.Symbols()))
    return threshold, sympy.diff(threshold, NormalPressure), sympy.diff(threshold, SlipNorm)


def GenerateStatements(law):
    """C++ statements of ``CalculateThreshold`` corresponding to the symbolic definition."""
    names = {symbol: sympy.Symbol("rValues." + symbol.name) for symbol in (NormalPressure, SlipNorm)}
    lines = ["const double {0} = GetParameter({1}, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);".format(name.lower(), name) for name in law.parameters]
    names.update({symbol: sympy.Symbol(name.lower()) for name, symbol in law.Symbols().items()})
    for output, expression in zip(OUTPUTS, Differentiate(law)):
        lines.append("rValues.{} = {};".format(output, sympy.cxxcode(expression.xreplace(names))))
    return "\n".join(lines)


def ReadImplementation(source, class_name):
    """Read ``class_name::CalculateThreshold`` and return ``evaluate(parameters, p, slip)``, that runs
    its statements. Only declarations of ``const double`` and assignments of the outputs are supported
    (the value can be a single ``condition ? a : b``),
    anything else raises an error (so nothing is silently ignored)."""
    match = re.search(r"void " + class_name + r"::CalculateThreshold\(Values& rValues\) const\n\{\n(.*?)\n\}", source, re.S)
    if match is None:
        raise RuntimeError("{}::CalculateThreshold not found".format(class_name))
    body = re.sub(r"//.*", "", match.group(1))

    statements = []
    for statement in filter(None, (text.strip() for text in body.split(";"))):
        assignment = re.fullmatch(r"(?:const double (\w+)|rValues\.(\w+)) = (.*)", statement, re.S)
        if assignment is None or (assignment.group(2) and assignment.group(2) not in OUTPUTS):
            raise RuntimeError("{}: unsupported statement '{}'".format(class_name, statement))
        expression = re.sub(r"GetParameter\((\w+), rValues\.mrNode, rValues\.mpProperties, rValues\.mrCurrentProcessInfo\)", r"\1", assignment.group(3))
        expression = expression.replace("rValues.", "").replace("std::", "").replace("Globals::", "")
        expression = re.sub(r"^([^?:]+)\?([^?:]+):([^?:]+)$", r"(\2) if (\1) else (\3)", expression)
        statements.append((assignment.group(1) or assignment.group(2), compile(expression, class_name, "eval")))

    functions = {name: getattr(math, name) for name in ("exp", "log", "sqrt", "tanh", "acos", "pow")}
    functions.update({"__builtins__": {}, "abs": abs, "min": min, "max": max, "ZeroTolerance": sys.float_info.epsilon, "Pi": math.pi})

    def Evaluate(parameters, pressure, slip):
        values = dict(parameters, NormalPressure=pressure, SlipNorm=slip)
        for name, code in statements:
            values[name] = eval(code, functions, values)
        return tuple(float(values[name]) for name in OUTPUTS)

    return Evaluate


def Verify(name, source=None, samples=20, seed=0):
    """Worst relative error between the C++ implementation and the symbolic definition of a law."""
    law = LAWS[name]
    if source is None:
        with open(os.path.join(SOURCE_DIR, law.source_file)) as source_file:
            source = source_file.read()
    evaluate = ReadImplementation(source, name)

    symbols = law.Symbols()
    expected = sympy.lambdify([NormalPressure, SlipNorm, *symbols.values()], Differentiate(law), "math")
    rng = random.Random(seed)
    worst = 0.0
    for _ in range(samples):
        pressure = rng.choice((-1.0, 1.0)) * 10.0**rng.uniform(-3.0, 9.0)
        slip = 10.0**rng.uniform(-6.0, 1.0)
        parameters = {parameter: min(10.0**rng.uniform(-2.0, 1.0), law.maximums.get(parameter, math.inf)) for parameter in symbols}
        references = expected(pressure, slip, *parameters.values())
        for value, reference, variable in zip(evaluate(parameters, pressure, slip), references, (1.0, pressure, slip)):
            scale = max(abs(reference), abs(references[0] / variable)) # A derivative may be negligible, so it is compared with the secant too
            worst = max(worst, abs(value - reference) / (scale or 1.0))
    return worst


def Main(argv=None, tolerance=1.0e-14, log=print):
    """Print the generated statements and verify the implementation of the laws. Returns True if all match."""
    parser = argparse.ArgumentParser(description="Verify the C++ frictional laws against their symbolic definition.")
    parser.add_argument("--laws", nargs="*", default=sorted(LAWS), choices=sorted(LAWS))
    args = parser.parse_args(argv)
    success = True
    for name in args.laws:
        error = Verify(name)
        success = success and error <= tolerance
        log("{} ({})\n{}".format(name, LAWS[name].source_file, GenerateStatements(LAWS[name])))
        log("worst relative error of the implementation: {:.2e} [{}]\n".format(error, "OK" if error <= tolerance else "FAILED"))
    return success


if __name__ == "__main__":
    sys.exit(0 if Main() else 1)
