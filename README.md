# Rediscovering Hohmann

**How much does the encoding help a genetic algorithm?**

Final project for CSC 370 (Fall 2026) by Madeline Shi and Kara Niewoehner.

## Overview

Every orbit change costs a spacecraft fuel, measured as total velocity change (Δv). In 1925, Walter Hohmann showed that the cheapest two-burn transfer between two circular, coplanar orbits is an ellipse tangent to both. Because this optimum is known in closed form, it gives us an answer key for testing search algorithms.

We pose the textbook problem from Bate, Mueller, White and Saylor, *Fundamentals of Astrodynamics* (Section 3.4.2): raise a satellite from a 400 km to an 800 km orbit. The minimum Δv is **0.2167 km/s**. We then ask a genetic algorithm (GA) and a hill climber to find it without being told the answer.

## Research questions

1. In what fraction of runs does the GA reach the optimum (within 10⁻⁴ km/s), and how many fitness evaluations does it take?
2. Does the GA outperform random-restart hill climbing on the same evaluation budget?
3. How does constraint handling (clamping vs. a penalty) affect performance when the optimum lies on the boundary of the feasible region?
4. How does performance change when the encoding builds in fewer physics assumptions?

## Approach

### Two encodings

Each candidate transfer is described by two numbers (a genome):

| Encoding | Genome | What it assumes |
|---|---|---|
| Geometric | `[r_p, r_a]`: the transfer ellipse's closest and farthest distances from Earth's center (km) | The transfer is a two-burn ellipse; the search only chooses its size |
| Burn-based | `[dv_t, dv_r]`: the forward and outward parts of the first burn (km/s) | Only that the first burn happens on the starting orbit; the search must discover that a purely forward burn is best |

The fitness of a genome is its total Δv, computed in closed form from the vis-viva equation and the flight-path angle at each burn. Lower is better.

### Two search methods

- **Random-restart hill climbing**: nudges both genes with Gaussian noise and keeps improvements. It halves its step size after repeated failures and restarts from a random point once the step is tiny.
- **Genetic algorithm**: a population of 30 with elitism, tournament selection, BLX-α crossover, and Gaussian mutation that shrinks every generation.

### Two ways to handle illegal transfers

A transfer is illegal if it never reaches one of the orbits or dips into the atmosphere.

- **Clamp**: genes are clipped back into their allowed ranges, and anything still illegal scores infinity.
- **Penalty**: illegal genomes score `10 + 0.001 × violation`. This is always worse than any legal transfer, but closer to legal still scores better.

### Experiment grid

2 methods × 2 encodings × 2 constraint methods × 30 seeds = **240 runs**. Every run gets the same budget of 1,500 fitness evaluations. A run succeeds if its best Δv is within 10⁻⁴ km/s of 0.2167 km/s.

## Repository structure

```
├── src/
│   ├── orbits.py            # orbit math: Δv (fitness) and violation for both encodings
│   ├── search.py            # hill climbing and the genetic algorithm
│   └── plotting.py          # helper for drawing orbits and transfer ellipses
├── experiments/
│   ├── run_experiments.py   # runs all 240 combinations and saves the logs
│   ├── analyze_results.py   # success-rate table and convergence plot
│   └── plot_example.py      # draws the Hohmann transfer
├── tests/
│   └── check_orbits.py      # checks orbits.py against the textbook values
├── results/                 # outputs (run logs are not tracked by git)
├── requirements.txt
└── pytest.ini
```

## Getting started

Requires Python 3. Install the dependencies:

```bash
pip3 install -r requirements.txt
```

All commands below are run from the repository's root folder.

**1. Check the orbit math against the textbook**

```bash
python3 tests/check_orbits.py
```

Each line should end in `MATCH` or `COSTS MORE (correct)`.

**2. Run the experiments** (about a minute or two)

```bash
python3 experiments/run_experiments.py
```

This writes one log per run to `results/runs/`, every GA generation to `results/populations/`, and a one-line-per-run summary to `results/summary.csv`.

**3. Analyze the results**

```bash
python3 experiments/analyze_results.py
```

This prints the success table and saves `results/success_table.csv` and `results/convergence.png`.

## Results

| Encoding | Constraint | GA successes | Hill climbing successes |
|---|---|---|---|
| Geometric | Clamp | 30/30 | 30/30 |
| Geometric | Penalty | 6/30 | 30/30 |
| Burn-based | Clamp | 13/30 | 6/30 |
| Burn-based | Penalty | 16/30 | 6/30 |

On the geometric encoding, hill climbing matches or beats the GA. On the burn-based encoding, which builds in fewer assumptions, the GA succeeds two to three times as often and ends much closer to the optimum. See `results/convergence.png` for how each method improves over the 1,500 evaluations.

## References

- Bate, R. R., Mueller, D. D., White, J. E., and Saylor, W. W. *Fundamentals of Astrodynamics*, 2nd ed. Dover, 2020.
- Kim, Y. H., and Spencer, D. B. "Optimal Spacecraft Rendezvous Using Genetic Algorithms." *Journal of Spacecraft and Rockets* 39(6), 2002, pp. 859–865.
- Eshelman, L. J., and Schaffer, J. D. "Real-Coded Genetic Algorithms and Interval-Schemata." *Foundations of Genetic Algorithms 2*, 1993.
