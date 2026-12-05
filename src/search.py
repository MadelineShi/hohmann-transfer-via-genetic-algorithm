"""
search.py: search algorithms (hill climbing and GA) for the Hohmann project.
Both use the same interface as random_search in run_experiments.py.
"""
import math
import random

INFEASIBLE_BASE = 10   # km/s, worse than any feasible delta-v
PENALTY_WEIGHT = 1e-3  # km/s of penalty per km of violation (to be tuned)

# Hill Climbing
HC_START_STEP = 0.10   
HC_MIN_STEP = 1e-5      
HC_PATIENCE = 20 

# Genetic algorithm settings
GA_POP_SIZE = 30        
GA_ELITES = 2          
GA_TOURNAMENT = 3       
GA_ALPHA = 0.5          # how far a child may land outside its parents
GA_START_SIGMA = 0.10   # first random nudge is about 10% of each gene's range
GA_SIGMA_DECAY = 0.9    # nudges shrink to 90% of their size every generation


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
    """Random-restart hill climbing."""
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


def tournament(population, scores, rng):
    """
    Pick GA_TOURNAMENT random individuals and return the best one (lowest score).
    """
    picks = rng.sample(range(len(population)), GA_TOURNAMENT)
    winner = min(picks, key=lambda i: scores[i])
    return population[winner]


def blend_crossover(parent1, parent2, rng):
    """
    BLX-alpha crossover: each child gene is drawn uniformly from the parents'
    interval, widened by GA_ALPHA times its length on both sides.
    """
    child = []
    for g1, g2 in zip(parent1, parent2):
        low, high = min(g1, g2), max(g1, g2)
        extra = GA_ALPHA * (high - low)
        child.append(rng.uniform(low - extra, high + extra))
    return child


def mutate(genome, sigma, widths, rng):
    """Add Gaussian noise (sigma times each gene's range) to every gene."""
    return [g + rng.gauss(0, sigma * w) for g, w in zip(genome, widths)]


def run_ga(fitness, violation, bounds, constraint, budget, seed):
    """
    Genetic algorithm with elitism, tournament selection, BLX-alpha crossover,
    and Gaussian mutation whose size shrinks every generation.

    Each generation keeps the GA_ELITES best individuals, then fills the rest
    with children: two tournament winners are blended into a child, which is
    mutated, clipped to the bounds in clamp mode, and scored. Every score()
    call counts as one fitness evaluation; the run stops when the budget is
    used up, even in the middle of a generation.

    Parameters
    ----------
        fitness, violation, bounds, constraint, budget, seed:
            same as random_search in run_experiments.py
    Returns
    -------
    best_genome: list
        the best legal genome found (None if none was found)
    best_fitness: float
        its total delta-v in km/s (inf if no legal genome was found)
    history: list of (int, float)
        (evaluations so far, best fitness so far), each time the best improves
    populations: list of lists of genomes
        every generation's individuals, starting with the random first generation
    """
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

    population = []
    scores = []
    while len(population) < GA_POP_SIZE and evaluations < budget:
        genome = random_genome(bounds, rng)
        population.append(genome)
        scores.append(evaluate(genome))
    populations = [[list(g) for g in population]]

    sigma = GA_START_SIGMA
    while evaluations < budget: # elite
        ranked = sorted(range(len(population)), key = lambda i: scores[i])
        new_population = [population[i] for i in ranked[:GA_ELITES]]
        new_scores = [scores[i] for i in ranked[:GA_ELITES]]

        # the rest will be children
        while len(new_population) < GA_POP_SIZE and evaluations < budget:
            parent1 = tournament(population, scores, rng)
            parent2 = tournament(population, scores, rng)
            child = mutate(blend_crossover(parent1, parent2, rng), sigma, widths, rng)
            if constraint == "clamp":
                child = clip(child, bounds)
            new_population.append(child)
            new_scores.append(evaluate(child))

        population, scores = new_population, new_scores
        populations.append([list(g) for g in population])
        sigma *= GA_SIGMA_DECAY

    return best_genome, best_fitness, history, populations

