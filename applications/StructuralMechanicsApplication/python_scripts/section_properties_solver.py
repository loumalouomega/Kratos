import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


class SectionPropertiesSolver:
    """Constants of a beam section from a mesh of it, where the coordinates X and Y are the second and the third local axes of the beam.

    With reference moduli the section can have several materials, from YOUNG_MODULUS and POISSON_RATIO of the properties of the elements.

    "results" is a dictionary with the constants, see SectionPropertiesUtility. The centroid and the shear centre are in the coordinates of the mesh.
    """

    def __init__(self, model_part, reference_young_modulus=0.0, reference_poisson_ratio=0.0):
        self.utility = SMA.SectionPropertiesUtility(model_part, reference_young_modulus, reference_poisson_ratio)
        self.results = self.utility.GetResults()

    def AssignToProperties(self, properties):
        """Writes the variables that the beam elements need. The axis of the beam must be in the centroid."""
        for variable, name in ((SMA.CROSS_AREA, "area"), (SMA.I22, "I22"), (SMA.I33, "I33"), (SMA.IT, "torsion_constant"), (SMA.AREA_EFFECTIVE_Y, "shear_area_y"),
                               (SMA.AREA_EFFECTIVE_Z, "shear_area_z")):
            properties.SetValue(variable, self.results[name])

    def AssignWarpingToProperties(self, properties):
        """Also the ones of the beams with warping. They use the local axes of the section, which must be the principal ones in the elastic law."""
        self.AssignToProperties(properties)
        for variable, name in ((SMA.WARPING_CONSTANT, "warping_constant"), (SMA.WAGNER_COEFFICIENT_Y, "wagner_coefficient_y"), (SMA.WAGNER_COEFFICIENT_Z, "wagner_coefficient_z")):
            properties.SetValue(variable, self.results[name])
        for variable, center, centroid in zip((SMA.SHEAR_CENTER_Y, SMA.SHEAR_CENTER_Z), self.results["shear_center"], self.results["centroid"]): properties.SetValue(variable, center - centroid)

    def CreateFiberSectionSettings(self, order=1, with_warping=False):
        """Settings of "constitutive_law" for a beam with the FiberSectionConstitutiveLaw, where each element of the mesh has order points of Gauss in each direction. The identifiers of the sub
        properties are the ones of the properties of the mesh. With with_warping it is the law of the beams with warping."""
        settings = KM.Parameters("""{"name" : "FiberSectionConstitutiveLaw", "section" : {}, "shear" : {"model" : "elastic"}}""")
        settings["section"].AddMatrix("fibers", self.utility.GetFibers(order, with_warping))
        if with_warping: settings["name"].SetString("FiberSectionWithWarpingConstitutiveLaw")
        for name, value in (("area_y", "shear_area_y"), ("area_z", "shear_area_z"), ("torsion_constant", "torsion_constant")):
            settings["shear"].AddDouble(name, self.results[value])
        return settings
