import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return StructuralJunctionProcess(model, settings["Parameters"])


class StructuralJunctionProcess(KM.Process):
    """Joins beams to solids or shells, and shells to solids, with constraints that do not add local stresses. See JunctionUtility.

    "type" is one of these:

    - "beam": the only node of "slave_model_part_name" has the mean motion of the section. "section_model_part_name" has the nodes of the section, and "host_model_part_name" the elements, which can be solids (the section is a face) or
      shells (the section is made of edges, as the web and the flanges of a profile, or it is an area, as the part of a slab over a column).
    - "shell_to_solid": "slave_model_part_name" has the nodes of the edge of the shell, "shell_model_part_name" its elements, and "host_model_part_name" the solids, which must contain the section of the shell. The meshes do not have to match.

    With "large_rotations" the constraints are calculated again in each step. The error of the rotation is of the third order in the one of each step.

    The nodes of the beam and of the edge of the shell follow the other ones, so they cannot be fixed nor take part in other constraints. The constraints need a block builder and solver, or the elimination one with constraints.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model, self.settings = model, settings
        if settings["type"].GetString() not in ("beam", "shell_to_solid"): raise Exception('The type of the junction is "beam" or "shell_to_solid", not "{}".'.format(settings["type"].GetString()))
        self.utility = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                    : "Joins beams to solids or shells, and shells to solids, without local stresses.",
            "type"                    : "beam",
            "slave_model_part_name"   : "",
            "section_model_part_name" : "",
            "shell_model_part_name"   : "",
            "host_model_part_name"    : "",
            "number_of_divisions"     : 4,
            "tolerance"               : 1.0e-4,
            "large_rotations"         : false
        }""")

    def ExecuteInitialize(self):
        slave, host = (self.model[self.settings[name].GetString()] for name in ("slave_model_part_name", "host_model_part_name"))
        self.utility = SMA.JunctionUtility(slave)
        if self.settings["type"].GetString() == "beam":
            if slave.NumberOfNodes() != 1: raise Exception("The model part {} must have only the node of the beam, and it has {} nodes.".format(slave.FullName(), slave.NumberOfNodes()))
            result = self.utility.JoinBeam(next(iter(slave.Nodes)), self.model[self.settings["section_model_part_name"].GetString()], host)
            KM.Logger.PrintInfo("StructuralJunctionProcess", "Section of {} with the area {:.6g} and the centroid ({:.6g}, {:.6g}, {:.6g})".format(slave.FullName(), *result))
        else:
            self.utility.JoinShellToSolid(slave, self.model[self.settings["shell_model_part_name"].GetString()], host, self.settings["number_of_divisions"].GetInt(), self.settings["tolerance"].GetDouble())

    def ExecuteInitializeSolutionStep(self):
        if self.settings["large_rotations"].GetBool(): self.utility.Update()
