"""
search.py: search algorithms (hill climbing and GA) for the Hohmann project.
Both use the same interface as random_search in run_experiments.py.
"""
import math
import random

INFEASIBLE_BASE = 1.0   # km/s, worse than any feasible delta-v
PENALTY_WEIGHT = 1e-3   # km/s of penalty per km of violation (to be tuned)


def score(genome, fitness, violation, constraint):
    """
    Score a genome (lower is better), handling constraints.
    clamp:   infeasible genomes get inf
    penalty: infeasible genomes get INFEASIBLE_BASE + PENALTY_WEIGHT * violation
    """
    v = violation(genome)
    if v == 0:
        return fitness(genome)
    if constraint == "clamp" or math.isinf(v):
        return math.inf
    return INFEASIBLE_BASE + PENALTY_WEIGHT * v


def clip(genome, bounds):
    """Clip each gene into its (low, high) range."""
    return [min(max(g, low), high) for g, (low, high) in zip(genome, bounds)]


def hill_climb(fitness, violation, bounds, constraint, budget, seed):
    """Random-restart hill climbing. TODO: implement"""
    rng = random.Random(seed)
    raise NotImplementedError


def run_ga(fitness, violation, bounds, constraint, budget, seed):
    """GA: tournament selection, blend crossover, Gaussian mutation. TODO: implement"""
    rng = random.Random(seed)
    raise NotImplementedError
