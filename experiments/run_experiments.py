"""
run_experiments.py: run the full experiment grid for the Hohmann GA project.

Grid: 2 methods (GA, hill climbing) x 2 encodings (geometric, burn-based)
      x 2 constraint methods (clamp, penalty) x 30 seeds = 240 runs.

Each run gets the same fitness-evaluation budget and saves one CSV log.
"""

import os
import sys
import math
import random
import csv
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))  # find files in src/

from orbits import (R_EARTH, R_MIN, hohmann_dv, hohmann_burns, transfer_dv, burn_transfer_dv,
                    geometric_violation, burn_violation)
from search import hill_climb, run_ga

# The textbook problem: 400 km to 800 km (Bate et al., p. 135)
R1 = R_EARTH + 400  # start orbit radius (km)
R2 = R_EARTH + 800  # target orbit radius (km)
HOHMANN_DV = hohmann_dv(R1, R2) # the answer key, 0.2167 km/s

# Experiment settings (from the project plan)
BUDGET = 1500   # fitness evaluations per run, same for every method
SEEDS = range(30)   # seeds 0 to 29
SUCCESS_TOLERANCE = 1e-4    # a run "succeeds" if it ends within 0.0001 km/s of Hohmann

METHODS = ["ga", "hill_climb"]
ENCODINGS = ["geometric", "burn"]
CONSTRAINTS = ["clamp", "penalty"]

# Where the logs go: results/runs/
RESULTS_DIR = os.path.join(os.path.dirname(__file__), "..", "results", "runs")

# Where the GA's per-generation populations go: results/populations/
POPULATIONS_DIR = os.path.join(os.path.dirname(__file__), "..", "results", "populations")

def geometric_genome_fitness(genome):
    """
    Total change in velocity (km/s) for a geometric genome with tuple r_p, r_a

    Parameters
    ----------
    genome: tuple
        the periapsis and apoapsis of the transfer ellipse in km
    
    Returns
    -------
    total delta-v of both burns (km/s) if there's no geometric violation,
    else infinity
    """
    r_p, r_a = genome

    # ellipse misses an orbit or hits the atmosphere
    if geometric_violation(r_p, r_a, R1, R2) > 0:
        return math.inf
    return transfer_dv(r_p,r_a, R1, R2)

def geometric_genome_violation(genome):
    """
    How far (km) a geometric genome [r_p, r_a] is from legal

    Parameters
    ----------
    genome: tuple
        the periapsis and apoapsis of the transfer ellipse in km
    
    Returns
    -------
    total violation in km: 0 if the ellipse reaches both orbits and stays
    above R_MIN, otherwise the sum of how far each rule is missed
    """
    r_p, r_a = genome
    return geometric_violation(r_p, r_a, R1, R2)

def burn_genome_fitness(genome):
    """
    Total delta-v (km/s) for a burn genome [dv_t, dv_r]

    Parameters
    ----------
    genome: tuple
        the periapsis and apoapsis of the transfer ellipse in km
    
    Returns
    -------
    total change in velocity of both burns in km/s, or infinity if new
    orbit never reaches r2 (not feasible transfer)

    """
    
    dv_t, dv_r = genome
    return burn_transfer_dv(dv_t, dv_r, R1, R2)

def burn_genome_violation(genome):
    """
    How far (km) a burn genome [dv_t, dv_r] is from legal
    
    Parameters
    ----------
    genome: tuple
        the periapsis and apoapsis of the transfer ellipse in km
    
    Returns
    -------
    total violation in km: 0 if the new orbit reaches r2 and stays above
    R_MIN, infinity if the burn escapes Earth
    """
    
    dv_t, dv_r = genome
    return burn_violation(dv_t, dv_r, R1, R2)

# Allowed range for each gene: (lowest, highest)
GEOMETRIC_BOUNDS = [(R_MIN, R1), (R2, R2 + 400)] # r_p (km), r_a (km)
BURN_BOUNDS = [(-0.2, 0.5), (-0.3, 0.3)] # dv_t (km/s), dv_r (km/s)

def random_search(fitness, violation, bounds, constraint, budget, seed):
    """
    Try random genomes inside the bounds and keep the best one found.
    Stand-in for Madeline's GA, with the same inputs and outputs.

    Parameters
    ----------
        fitness: function
            takes a genome, returns total delta-v in km/s (inf if illegal)
        violation: function
            takes a genome, returns km from legal (not used by random search)
        bounds: list of (low, high)
            allowed range for each gene
        constraint: str
            "clamp" or "penalty" (not used by random search)
        budget: int
            number of fitness evaluations allowed
        seed: int
            seed for the random number generator, so runs are repeatable
    Returns
    -------
    best_genome: list
        the best genome found
    best_fitness: float
        its total delta-v in km/s
    history: list of (int, float)
        (evaluations so far, best fitness so far), each time the best improves
    """

    random.seed(seed) # same seed = same "random" numbers every time

    low_1, high_1 = bounds[0] # range for gene 1
    low_2, high_2 = bounds[1] # range for gene 2

    best_genome = None
    best_fitness = math.inf # anything real beats infinity
    history = [] # (evaluation, best so far) each time the best improves

    for evaluation in range(1, budget + 1):
        genome = [random.uniform(low_1, high_1), random.uniform(low_2, high_2)]
        score = fitness(genome)

        if score < best_fitness: # new best: remember it
            best_fitness = score
            best_genome = genome
            history.append((evaluation, best_fitness))

    return best_genome, best_fitness, history

def save_log(method, encoding, constraint, seed, history):
    """
    Save one run's history to a CSV file in results/runs/.

    Parameters
    ----------
        method: str
            "ga" or "hill_climb"
        encoding: str
            "geometric" or "burn"
        constraint: str
            "clamp" or "penalty"
        seed: int
            the run's random seed
        history: list of (int, float)
            (evaluations so far, best fitness so far), from the search
    Returns
    -------
    path: str
        where the file was saved
    """
    os.makedirs(RESULTS_DIR, exist_ok=True) # create results/runs/ if it doesn't exist yet

    filename = f"{method}_{encoding}_{constraint}_seed{seed}.csv"
    path = os.path.join(RESULTS_DIR, filename)

    with open(path, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["evaluations", "best_fitness"]) # header row
        for evaluation, best_fitness in history:
            writer.writerow([evaluation, best_fitness]) # one row per improvement

    return path


def save_populations(encoding, constraint, seed, populations):
    """
    Save every generation of one GA run to a CSV file in results/populations/.

    Parameters
    ----------
        encoding: str
            "geometric" or "burn"
        constraint: str
            "clamp" or "penalty"
        seed: int
            the run's random seed
        populations: list of lists of genomes
            every generation's individuals, from run_ga
    Returns
    -------
    path: str
        where the file was saved
    """
    os.makedirs(POPULATIONS_DIR, exist_ok=True)

    filename = f"ga_{encoding}_{constraint}_seed{seed}.csv"
    path = os.path.join(POPULATIONS_DIR, filename)

    with open(path, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["generation", "gene_1", "gene_2"])  # header row
        for generation, population in enumerate(populations):
            for genome in population:
                writer.writerow([generation, genome[0], genome[1]])  # one row per individual

    return path


def get_encoding(encoding):
    """
    Get the fitness function, violation function and bounds for an encoding

    Parameters
    ----------
        encoding: str
            "geometric" or "burn"
    Returns
    -------
    fitness, violation, bounds for that encoding
    """

    if encoding == "geometric":
        return geometric_genome_fitness, geometric_genome_violation, GEOMETRIC_BOUNDS
    else: 
        return burn_genome_fitness, burn_genome_violation, BURN_BOUNDS

def main_experiment():
    """
    Run every combo of method, encoding. constraint, and seed, then write one summary
    row per run to results/summary.csv

    Parameters
    ----------
        none
    
    Returns
    -------
        Saves a log per run and the summary file
    """

    os.makedirs(RESULTS_DIR, exist_ok=True) # add results here before added in path
    summary_path = os.path.join(RESULTS_DIR, "..", "summary.csv")

    with open(summary_path, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["method", "encoding", "constraint", "seed", "best_fitness", "success"])

        for method in METHODS:
            for encoding in ENCODINGS:
                for constraint in CONSTRAINTS:
                    for seed in SEEDS:
                        fitness, violation, bounds = get_encoding(encoding)

                        if method == "hill_climb":
                            best_genome, best_fitness, history = hill_climb(
                                fitness, violation, bounds, constraint, BUDGET, seed)
                        else:
                            best_genome, best_fitness, history, populations = run_ga(
                                fitness, violation, bounds, constraint, BUDGET, seed)
                            save_populations(encoding, constraint, seed, populations)
                        
                        save_log(method, encoding, constraint, seed, history)
                        success = abs(best_fitness - HOHMANN_DV) < SUCCESS_TOLERANCE
                        writer.writerow([method, encoding, constraint, seed, best_fitness, success])
                        print(method, encoding, constraint, seed, round(best_fitness, 4))


if __name__ == "__main__":
    main_experiment()