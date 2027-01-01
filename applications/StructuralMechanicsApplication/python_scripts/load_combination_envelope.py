import numpy as np


class LoadCombinationEnvelope:
    """Worst value of each element in many combinations of load cases.

    Only the results of the cases are stored, and each combination is formed in memory when it is evaluated. All the components of a result belong to the same combination: the largest values of the
    components in different combinations are never mixed.

    owners: position of the element of each one of the points, from 0 to number_of_elements - 1.
    """

    def __init__(self, owners, number_of_elements):
        self.owners = np.asarray(owners, dtype=int)
        self.number_of_elements = number_of_elements
        self.cases = []

    def AddCase(self, results):
        """One row for each point, with the components."""
        results = np.array(results, dtype=float, ndmin=2)
        if results.shape[0] != len(self.owners):
            raise Exception("The case has {} rows, and there are {} points.".format(results.shape[0], len(self.owners)))
        if self.cases and self.cases[0].shape != results.shape:
            raise Exception("The cases have different numbers of components.")
        self.cases.append(results)

    def Combine(self, factors):
        if len(factors) != len(self.cases):
            raise Exception("The combination has {} factors, and there are {} load cases.".format(len(factors), len(self.cases)))
        return sum(factor * case for factor, case in zip(factors, self.cases))

    def Calculate(self, combinations, function):
        """Largest value of the function of the results, which gives one number for each point. The points with NaN are not used.

        Returns the values, the combinations and the points of each element. Without any value they are -infinity, -1 and -1.
        """
        values = np.full(self.number_of_elements, -np.inf)
        worst_combinations = np.full(self.number_of_elements, -1)
        worst_points = np.full(self.number_of_elements, -1)
        for i, factors in enumerate(combinations):
            result = np.asarray(function(self.Combine(factors)), dtype=float)
            result = np.where(np.isnan(result), -np.inf, result)
            # The last one in the order of the values is the largest one of each element
            order = np.argsort(result, kind="stable")
            points = np.full(self.number_of_elements, -1)
            points[self.owners[order]] = order
            new_values = np.where(points >= 0, result[points], -np.inf)
            is_worse = new_values > values
            values[is_worse] = new_values[is_worse]
            worst_points[is_worse] = points[is_worse]
            worst_combinations[is_worse] = i
        return values, worst_combinations, worst_points
