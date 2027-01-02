import json
import math

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.fatigue_usage import CalculateRange, CalculateRatchetLimit, FatigueUsageCalculator
from KratosMultiphysics.StructuralMechanicsApplication.stress_linearization import CalculateTresca, StressLine, StressLinearization


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters): raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return StressCategorizationProcess(model, settings["Parameters"])


class StressCategorizationProcess(KM.Process):
    """Stresses of some lines through the walls, divided in membrane, bending and peak, with the limits of the pressure vessels and the usage of fatigue

    Each item of "lines" has "name", "start_point" and "end_point", and optionally "design_stress" and "yield_stress" for its material.

    "primary_load_cases" are intervals of time in which the loads are primary (pressure, weight). Nobody but the user knows which ones they are. There, in all the steps, P_m <= S_m and P_m + P_b <= 1.5 S_m ("design_stress"). The factors are in
    "primary_limits".

    "events" are intervals of time with a number of cycles. In them S_n <= 3 S_m is checked, and the usage of fatigue is calculated in the two faces if there is "fatigue_curve" (see FatigueUsageCalculator).

    "thermal_ratchet" compares the range of the linear part in the events of a list, which must be only thermal, with the limit of Bree for the largest membrane stress of the primary cases. It needs "yield_stress".

    The line is part of the result: the values change with its place and direction near the corners. The results are in "results" and, at the end, in the JSON file "output_file_name".
    """
    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model_part = settings, model[settings["model_part_name"].GetString()]
        self.lines = []
        for item in settings["lines"].values():
            item.ValidateAndAssignDefaults(KM.Parameters("""{"name" : "", "start_point" : [], "end_point" : [], "design_stress" : 0.0, "yield_stress" : 0.0}"""))
            name = item["name"].GetString()
            if name in [line["name"] for line in self.lines]: raise Exception("The line \"{}\" is repeated".format(name))
            line = {"name" : name, "start_point" : list(item["start_point"].GetVector()), "end_point" : list(item["end_point"].GetVector())}
            if len(line["start_point"]) != 3 or len(line["end_point"]) != 3: raise Exception("The points of the line \"{}\" must have three coordinates".format(name))
            for key in ("design_stress", "yield_stress"): line[key] = item[key].GetDouble() or settings[key].GetDouble()
            self.lines.append(line)
        if not self.lines: raise Exception("StressCategorizationProcess needs \"lines\"")
        self.cases = self._ReadIntervals("primary_load_cases", """{"name" : "", "interval" : [0.0, "End"]}""")
        self.events = self._ReadIntervals("events", """{"name" : "", "interval" : [0.0, "End"], "cycles" : 0}""")
        self.has_curve = len(list(settings["fatigue_curve"].keys())) > 0
        self.ratchet_events = settings["thermal_ratchet"]["events"].GetStringArray() if settings["thermal_ratchet"].Has("events") else []
        for name in self.ratchet_events:
            if name not in [event["name"] for event in self.events]: raise Exception("The event \"{}\" of \"thermal_ratchet\" does not exist".format(name))
        if self.ratchet_events and min(line["yield_stress"] for line in self.lines) <= 0.0: raise Exception("\"thermal_ratchet\" needs \"yield_stress\"")
        if min(line["design_stress"] for line in self.lines) <= 0.0: raise Exception("\"design_stress\" must be positive in all the lines")
        self.results = {}

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                : "Membrane, bending and peak stresses in lines through the walls, with the limits of the pressure vessels and the usage of fatigue.",
            "model_part_name"     : "",
            "lines"               : [],
            "sampling_points"     : 21,
            "plane_state"         : "",
            "stress_variable"     : "CAUCHY_STRESS_VECTOR",
            "design_stress"       : 0.0,
            "yield_stress"        : 0.0,
            "primary_load_cases"  : [],
            "primary_limits"      : {"membrane" : 1.0, "membrane_and_bending" : 1.5},
            "events"              : [],
            "range_limit"         : 3.0,
            "thermal_ratchet"     : {},
            "fatigue_curve"       : {},
            "curve_modulus"       : 0.0,
            "young_modulus"       : 0.0,
            "m"                   : 3.0,
            "n"                   : 0.2,
            "output_file_name"    : ""
        }""")

    def _ReadIntervals(self, name, defaults):
        result = []
        for item in self.settings[name].values():
            item.ValidateAndAssignDefaults(KM.Parameters(defaults))
            entry = {"name" : item["name"].GetString(), "utility" : KM.IntervalUtility(item), "history" : [[] for _ in self.lines]}
            if entry["name"] in [other["name"] for other in result]: raise Exception("The name \"{}\" of \"{}\" is repeated".format(entry["name"], name))
            if item.Has("cycles"): entry["cycles"] = item["cycles"].GetInt()
            result.append(entry)
        return result

    def ExecuteBeforeSolutionLoop(self):
        self.samples = [StressLine(self.model_part, line["start_point"], line["end_point"], self.settings["sampling_points"].GetInt(), self.settings["plane_state"].GetString(), self.settings["stress_variable"].GetString()) for line in self.lines]

    def ExecuteFinalizeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        active = [entry for entry in self.cases + self.events if entry["utility"].IsInInterval(time)]
        if not active: return
        for i, sample in enumerate(self.samples):
            stresses = sample.GetStresses()
            for entry in active: entry["history"][i].append(stresses)

    def ExecuteFinalize(self):
        for entry in self.cases + self.events:
            if not entry["history"][0]: raise Exception("The interval of \"{}\" does not have any step".format(entry["name"]))
        self.results = {line["name"] : self._CalculateLine(i, line) for i, line in enumerate(self.lines)}
        for name, result in self.results.items(): KM.Logger.PrintInfo("StressCategorizationProcess", self._GetSummary(name, result))
        file_name = self.settings["output_file_name"].GetString()
        if file_name and self.model_part.GetCommunicator().MyPID() == 0:
            with open(file_name, "w") as file: json.dump(_ReplaceInfinite(self.results), file, indent=4)

    def _CalculateLine(self, index, line):
        parts = {id(entry) : StressLinearization(self.samples[index].positions, np.array(entry["history"][index])) for entry in self.cases + self.events}
        design, limits = line["design_stress"], self.settings["primary_limits"]
        result = {key : line[key] for key in ("start_point", "end_point", "design_stress")}
        def check(value, limit): return {"value" : float(value), "limit" : float(limit), "ratio" : float(value / limit) if limit > 0.0 else math.inf, "is_satisfied" : bool(value <= limit)}

        result["primary"], membrane = {}, 0.0
        for case in self.cases:
            part = parts[id(case)]
            largest = CalculateTresca(part.membrane).max()
            membrane = max(membrane, largest)
            result["primary"][case["name"]] = {"membrane" : check(largest, limits["membrane"].GetDouble() * design), "membrane_and_bending" : check(CalculateTresca(part.linear).max(), limits["membrane_and_bending"].GetDouble() * design)}

        if self.events:
            histories = [[parts[id(event)].linear[:, face] for event in self.events] for face in range(2)]
            result["range"] = check(max(CalculateRange(np.concatenate(history)) for history in histories), self.settings["range_limit"].GetDouble() * design)
        if self.ratchet_events:
            thermal = max(CalculateRange(np.concatenate([parts[id(event)].linear[:, face] for event in self.events if event["name"] in self.ratchet_events])) for face in range(2))
            result["thermal_ratchet"] = check(thermal, CalculateRatchetLimit(membrane / line["yield_stress"]) * line["yield_stress"])
        if self.events and self.has_curve:
            result["fatigue"] = {}
            for face, name in enumerate(("start", "end")):
                young, curve = self.settings["young_modulus"].GetDouble(), self.settings["curve_modulus"].GetDouble()
                if curve > 0.0 and young <= 0.0: raise Exception("\"curve_modulus\" needs \"young_modulus\"")
                calculator = FatigueUsageCalculator(design, self.settings["m"].GetDouble(), self.settings["n"].GetDouble(), young or 1.0, self.settings["fatigue_curve"], curve or None)
                for event in self.events: calculator.AddEvent(event["name"], event["cycles"], histories[face][self.events.index(event)], parts[id(event)].total[:, face])
                usage, pairs = calculator.Calculate()
                result["fatigue"][name] = dict(check(usage, 1.0), pairs=pairs)
        return result

    @staticmethod
    def _GetSummary(name, result):
        def write(text, item): return "\n    {:<40} {:12.5g} / {:<12.5g} {}".format(text, item["value"], item["limit"], "" if item["is_satisfied"] else "NOT SATISFIED")
        text = "Line \"{}\", from {} to {}".format(name, result["start_point"], result["end_point"])
        for case, items in result["primary"].items():
            for key, item in items.items(): text += write(case + ", " + key.replace("_", " "), item)
        for key in ("range", "thermal_ratchet"):
            if key in result: text += write(key.replace("_", " "), result[key])
        for face, item in result.get("fatigue", {}).items(): text += write("usage of fatigue, " + face, item)
        return text


def _ReplaceInfinite(data):
    """JSON does not have infinite numbers"""
    if isinstance(data, dict): return {key : _ReplaceInfinite(value) for key, value in data.items()}
    if isinstance(data, (list, tuple)): return [_ReplaceInfinite(value) for value in data]
    return "infinite" if isinstance(data, float) and math.isinf(data) else data
