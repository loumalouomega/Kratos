# Importing the Kratos Library
import KratosMultiphysics as KM

# Import applications
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

def CreateFrictionalLaws(contact_settings):
    """ Creates the friction laws of the contact pairs

    The setting "frictional_laws" is a list with one entry per pair that does not follow the Coulomb law with the
    coefficient given in "friction_coefficients". Each entry has the key of the pair and the settings of the law:

        {"pair" : "1", "name" : "CappedCoulomb", "friction_coefficient" : 0.3, "friction_threshold" : 5.0e7}

    Keyword arguments:
    contact_settings -- The settings of the contact process, already validated

    Returns a dictionary with the law of each pair
    """
    name = contact_settings["frictional_law"].GetString()
    if name != "Coulomb":
        raise Exception("\"frictional_law\" only accepts \"Coulomb\", with the coefficients of \"friction_coefficients\". The parameters of a law \"" + name + "\" must be given for each pair in \"frictional_laws\"")

    laws = {}
    for entry in contact_settings["frictional_laws"].values():
        if not entry.Has("pair"):
            raise Exception("Each entry of \"frictional_laws\" needs the key of its \"pair\": " + entry.PrettyPrintJsonString())
        pair = entry["pair"].GetString()
        if pair in laws:
            raise Exception("The pair \"" + pair + "\" has two frictional laws")
        settings = entry.Clone()
        settings.RemoveValue("pair")
        laws[pair] = CSMA.GeneralFrictionalLaw(settings)
    return laws

def AssignFrictionProperties(contact_process, settings, contact_settings, laws):
    """ Stores the friction coefficient and the law of each pair in the properties of its conditions

    Keyword arguments:
    contact_process -- The contact process
    settings -- The settings of the search, with the active pairs
    contact_settings -- The settings of the contact process
    laws -- The dictionary given by CreateFrictionalLaws
    """
    contact_model_part = contact_process._get_process_model_part()
    for key in settings["search_model_part"].keys():
        if settings["search_model_part"][key].size() > 0:
            name = "ContactSub" + key
            sub_model_part = contact_model_part.GetSubModelPart(name) if contact_model_part.HasSubModelPart(name) else contact_model_part.CreateSubModelPart(name)
            for prop in sub_model_part.GetProperties():
                if key in laws:
                    laws[key].AssignToProperties(prop)
                elif not prop.Has(KM.FRICTION_COEFFICIENT):
                    prop[KM.FRICTION_COEFFICIENT] = contact_settings["friction_coefficients"][key].GetDouble()
                else:
                    KM.Logger.PrintWarning("FRICTION_COEFFICIENT: ", "{:.2e}".format(prop[KM.FRICTION_COEFFICIENT]), " already defined in Properties, please define it as a condition pair property")
