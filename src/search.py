"""
search.py: search algorithms (hill climbing and GA) for the Hohmann project.
Both use the same interface as random_search in run_experiments.py.
"""
import math
import random

INFEASIBLE_BASE = 10   # km/s, worse than any feasible delta-v
PENALTY_WEIGHT = 1e-3  # km/s of penalty per km of violation (to be tuned)

# Hill Climing
HC_START_STEP = 0.10   
HC_MIN_STEP = 1e-5      
HC_PATIENCE = 20 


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


def is_feasible(s):
    """A score below INFEASIBLE_BASE can only come from a legal genome."""
    return s < INFEASIBLE_BASE


def clip(genome, bounds):
    """Clip each gene into its (low, high) range."""
    return [min(max(g, low), high) for g, (low, high) in zip(genome, bounds)]


def random_genome(bounds, rng):
    """A uniformly random genome inside the bounds."""
    return [rng.uniform(low, high) for low, high in bounds]


def hill_climb(fitness, violation, bounds, constraint, budget, seed):
    """Random-restart hill climbing. TODO: implement"""
    rng = random.Random(seed)
    widths = [high - low for low, high in bounds]

    best_genome, best_fitness = None, math.inf
    history = []
    evaluations = 0


    def evaluate(genome):
            """Score a genome, count it, and update the overall best."""
            nonlocal evaluations, best_genome, best_fitness
            evaluations += 1
            s = score(genome, fitness, violation, constraint)
            if is_feasible(s) and s < best_fitness:
                best_genome, best_fitness = list(genome), s
                history.append((evaluations, best_fitness))
            return s

    while evaluations < budget: # restart at a random point
        current = random_genome(bounds, rng)
        current_score = evaluate(current)
        if math.isinf(current_score):  
            continue
        step = HC_START_STEP
        failures = 0

        while evaluations < budget and step >= HC_MIN_STEP:
            neighbor = [g + rng.gauss(0, step * w) for g, w in zip(current, widths)]
            if constraint == "clamp":
                neighbor = clip(neighbor, bounds)
            neighbor_score = evaluate(neighbor)

            if neighbor_score < current_score:  
                current, current_score = neighbor, neighbor_score
                failures = 0
            else:                               
                failures += 1
                if failures >= HC_PATIENCE: 
                    step /= 2
                    failures = 0

    return best_genome, best_fitness, history


def run_ga(fitness, violation, bounds, constraint, budget, seed):
    """GA: tournament selection, blend crossover, Gaussian mutation."""
    rng = random.Random(seed)
    raise NotImplementedError
