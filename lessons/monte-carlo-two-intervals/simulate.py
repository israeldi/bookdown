"""Compare spread among simulated returns with uncertainty in the simulation's mean."""
import json
from math import sqrt
from random import Random
from statistics import NormalDist, mean, quantiles

seed = 506
sigma = 8.0  # percentage points, fixed by this fictional model
z = NormalDist().inv_cdf(0.975)
generator = Random(seed)
outcomes = [generator.gauss(0.0, sigma) for _ in range(10_000)]

cases = {}
for n in (100, 1_000, 10_000):
    sample = outcomes[:n]
    percentiles = quantiles(sample, n=40, method="inclusive")
    outcome_low, outcome_high = percentiles[0], percentiles[-1]
    average = mean(sample)
    margin = z * sigma / sqrt(n)
    cases[n] = {
        "outcome_low": outcome_low,
        "outcome_high": outcome_high,
        "mean_low": average - margin,
        "mean_high": average + margin,
    }

if __name__ == "__main__":
    print(json.dumps(cases, indent=2))
