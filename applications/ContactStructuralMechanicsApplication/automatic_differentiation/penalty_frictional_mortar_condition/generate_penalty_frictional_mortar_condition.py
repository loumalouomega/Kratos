"""Generator of ``PenaltyMethodFrictionalMortarContactCondition`` (thesis section 4.3.4, penalty variant).

Run ``python3 generate_penalty_frictional_mortar_condition.py [--combinations 2,2,2 ...] [--normal-variation false|true|both]``.
The documented version of this generator is the notebook ``penalty_frictional_mortar_condition.ipynb`` in this folder.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mortar_condition_generator as generator


def penalty_frictional_functional(s, node, branch):
    """Galerkin functional of the normal traction of one slave node (thesis eqs. 4.57-4.58, 4.71).

    ``branch`` is ``inactive`` or ``active``. The friction is not generated: the stick/slip state is a return mapping of the
    tangent traction, which is computed in ``AddAdditionalLocalContributions`` (in the template).
    """
    rv_galerkin = 0
    if branch == "active":
        augmented_normal_contact_pressure = s.PenaltyParameter[node] * s.NormalGap[node]
        rv_galerkin += s.DynamicFactor[node] * (augmented_normal_contact_pressure * s.NormalSlave.row(node)).dot(s.Dw1Mw2.row(node))

    return rv_galerkin


if __name__ == "__main__":
    generator.Main(generator.PENALTY_FRICTIONAL, penalty_frictional_functional, os.path.dirname(os.path.abspath(__file__)))
