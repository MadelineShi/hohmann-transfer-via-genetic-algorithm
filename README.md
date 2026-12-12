# Rediscovering Hohmann with a genetic algorithm

Final project for CSC 370 (Fall 2026) by Madeline Shi and Kara Niewoehner.

We ask a genetic algorithm (GA) and a hill climber to find the cheapest way to
raise a satellite from a 400 km to an 800 km circular orbit, without telling
them the answer. The answer is known: the **Hohmann transfer**, at a total cost
of **0.2167 km/s** (Bate et al., *Fundamentals of Astrodynamics*, pp. 133–135).
That gives every run an exact answer key.
 
The headline result depends on how a solution is encoded. When the genome
describes the transfer ellipse directly, both methods find Hohmann in
**30/30** runs and hill climbing is faster. When the genome describes only the
first rocket burn, the GA succeeds in **13–16/30** runs against hill climbing's
**6/30**, and its runs end more than ten times closer to the optimum (median gap).

## Running the project

Install the dependencies and run everything from the repository root:

```bash
pip3 install -r requirements.txt
python3 tests/check_orbits.py              # check the orbit math against the textbook
python3 experiments/run_experiments.py     # all 240 runs (a few seconds)
python3 experiments/analyze_results.py     # success table and convergence plot
python3 experiments/plot_example.py        # Hohmann transfer plot
python3 experiments/plot_landscape.py      # fuel-cost heatmaps for both encodings
python3 experiments/plot_ga_evolution.py   # GA population and evolved orbits
```

Every run uses a fixed seed, so rerunning reproduces the results below exactly.
`run_experiments.py` writes one log per run to `results/runs/`, every GA
generation to `results/populations/`, and one line per run to
`results/summary.csv`. Those three are not tracked by git; the figures and
`results/success_table.csv` are. Run `run_experiments.py` before
`analyze_results.py` and `plot_ga_evolution.py`, which read its output.

## Research questions

1. In what fraction of runs does the GA reach the optimum (within 10⁻⁴ km/s), and how many fitness evaluations does it take?
2. Does the GA outperform random-restart hill climbing on the same evaluation budget?
3. How does constraint handling (clamping vs. a penalty) affect performance when the optimum lies on the boundary of the feasible region?
4. How does performance change when the encoding builds in fewer physics assumptions?

## The problem and the answer key
 
Orbit changes are measured by total velocity change, Δv. The textbook problem
starts on a circular orbit of radius r₁ = 6,778.137 km (400 km altitude) and
ends on r₂ = 7,178.137 km (800 km), with μ = 398,600.4418 km³/s².
 
The Hohmann transfer is the ellipse tangent to both orbits, with two burns:
 
```text
circular speed:   v_c = sqrt(mu / r)
vis-viva:         v   = sqrt(mu * (2/r - 1/a))
transfer ellipse: a_t = (r1 + r2) / 2 = 6,978.137 km
burn 1 at r1:     dv1 = v(r1) - v_c(r1) = 7.7777 - 7.6686 = 0.1091 km/s
burn 2 at r2:     dv2 = v_c(r2) - v(r2) = 7.4518 - 7.3443 = 0.1076 km/s
total:            0.2167 km/s, about 48 minutes of coasting
```

### Encodings, fitness, and illegal transfers

Each candidate transfer is described by two numbers (a genome):

| Encoding | Genome | Search range | Assumes | Hohmann is at |
|---|---|---|---|---|
| Geometric | `[r_p, r_a]`, the transfer ellipse's closest and farthest distances (km) | r_p in [6,478.1, 6,778.1], r_a in [7,178.1, 7,578.1] | The transfer is a two-burn ellipse | [6,778.1, 7,178.1] |
| Burn-based | `[dv_t, dv_r]`, the forward and outward parts of the first burn (km/s) | dv_t in [−0.2, 0.5], dv_r in [−0.3, 0.3] | Only that the first burn is on the start orbit | [0.1091, 0] |
 
Fitness is total Δv, and lower is better. Where a transfer ellipse crosses a
circle at flight-path angle γ, the burn must change both speed and direction,
so `src/orbits.py` uses the law of cosines:
 
```text
cos_gamma = h / (r * v)
dv = sqrt(v**2 + v_c**2 - 2 * v * v_c * cos_gamma)
```

For a tangent ellipse γ = 0 and this reduces to the textbook formula.
 
A transfer is **illegal** if it never reaches one of the orbits or dips below
100 km altitude (`R_MIN`). Its violation is how far, in km, it misses those
rules. Two ways of handling illegal genomes are compared:
 
```text
clamp:    genes are clipped into their ranges; anything still illegal scores inf
penalty:  illegal genomes score 10 + 0.001 * violation
```
 
The penalty base of 10 km/s is above every legal cost (at most 1.12 km/s
geometric, 1.5 km/s burn), so an illegal genome never beats a legal one, but a
nearly legal genome still scores better than a badly illegal one.
 
The optimum sits exactly on the edge of the legal region. The textbook's
rounded first burn, 0.1091 km/s, falls 67 m short of 800 km and is illegal;
the exact burn is 0.109118 km/s. See `results/landscape_geometric.png` and
`results/landscape_burn.png`. In the burn heatmap, about 40% of the search
range never reaches 800 km, and Hohmann sits at the tip of that boundary.

### Two search methods

**Settings shared by every run:** budget of 1,500 fitness evaluations; seeds
0–29; success means the best legal Δv is within 10⁻⁴ km/s of 0.2167 km/s.

**Random-restart hill climbing** (`hill_climb` in `src/search.py`): start at a
random genome; propose a neighbor by adding Gaussian noise of 0.10 × each
gene's range; keep it if it scores better. After 20 failures in a row, halve the
step. Once the step drops below 10⁻⁵ of the range, restart at a random genome.
 
**Genetic algorithm** (`run_ga`): population 30; the 2 best survive unchanged
(elitism); parents are chosen by tournaments of 3; children come from BLX-α
crossover with α = 0.5 (Eshelman and Schaffer, 1993) and Gaussian mutation of
0.10 × each gene's range, shrinking by 0.9 every generation. With a budget of
1,500 evaluations a run lasts 54 generations (0–53); the budget runs out partway
through generation 53.

### Two ways to handle illegal transfers

A transfer is illegal if it never reaches one of the orbits or dips into the atmosphere.

- **Clamp**: genes are clipped back into their allowed ranges, and anything still illegal scores infinity.
- **Penalty**: illegal genomes score `10 + 0.001 × violation`. This is always worse than any legal transfer, but closer to legal still scores better.

### Experiment grid

2 methods × 2 encodings × 2 constraint methods × 30 seeds = **240 runs**. Every run gets the same budget of 1,500 fitness evaluations. A run succeeds if its best Δv is within 10⁻⁴ km/s of 0.2167 km/s.

## Results
 
**Result files:** `results/success_table.csv` and `results/convergence.png`.
Median gap is the median final distance from 0.2167 km/s over all 30 runs.
Median evaluations counts only the successful runs.
 
| Encoding | Constraint | Method | Successes | Median gap (km/s) | Median evaluations to success |
|---|---|---|---:|---:|---:|
| Geometric | Clamp | GA | 30/30 | 3.4 × 10⁻¹⁵ | 69.5 |
| Geometric | Clamp | Hill climbing | 30/30 | 3.4 × 10⁻¹⁵ | 27 |
| Geometric | Penalty | GA | 6/30 | 1.5 × 10⁻⁴ | 1,394 |
| Geometric | Penalty | Hill climbing | 30/30 | 3.0 × 10⁻⁶ | 336 |
| Burn | Clamp | GA | **13/30** | 1.1 × 10⁻⁴ | 1,312 |
| Burn | Clamp | Hill climbing | 6/30 | 1.4 × 10⁻³ | 921.5 |
| Burn | Penalty | GA | **16/30** | 9.0 × 10⁻⁵ | 1,267.5 |
| Burn | Penalty | Hill climbing | 6/30 | 1.5 × 10⁻³ | 997.5 |

### Case 1: geometric encoding
 
With clamping, both methods succeed every time, and hill climbing needs fewer
evaluations (27 vs. 69.5). Hohmann is the corner r_p = r₁, r_a = r₂ of the
search box, and clipping a step that overshoots lands exactly on that corner.
 
With the penalty, the GA drops to 6/30, but its median gap is 1.5 × 10⁻⁴ km/s,
just above the 10⁻⁴ cutoff. These are near-misses, not failures to find the
right transfer: the GA reaches the Hohmann region but runs out of budget before
closing the last small gap.
 
**Interpretation:** when the encoding already says "the answer is an ellipse",
the problem is easy, and the simpler method is the better choice.
 
### Case 2: burn encoding
 
Here the GA succeeds two to three times as often as hill climbing, with either
constraint method, and its median gap is about 14 times smaller.
 
`results/ga_path_burn.png` plots one successful GA run (burn, penalty, seed 0)
on the burn heatmap. Generation 0 is scattered across the range, many genomes
in the illegal region. By generation 10 the population has gathered along the
legal boundary, and by generation 53 it has collapsed onto Hohmann.
`results/evolved_orbits.png` shows the same run as orbits (altitude vs. angle
from the first burn): by the final generation every genome flies the Hohmann
path, arriving at 800 km tangent to the orbit after 180°.
 
**Interpretation:** Hohmann is the tip of a curved boundary. We believe a single
climber stalls against that boundary, while a population spreads along it and
moves toward the tip. We saved only the GA's populations, not hill climbing's
paths, so this explanation is our reading of the results rather than something
we plotted directly.
 
### Changes during development
 
| Change | Result | Kept? |
|---|---|---|
| Penalty base 1.0 → 10 km/s | At 1.0, some illegal genomes beat legal transfers costing up to 1.5 km/s | Yes |
| 10⁻⁶ km rounding tolerance (`TOLERANCE`) | Floating-point error left the exact Hohmann burn 3 × 10⁻¹² km short of 800 km, wrongly marking it illegal | Yes |
| Random search as a stand-in method | Reached about 0.22–0.24 km/s but never within 10⁻⁴ | Baseline only |
 
## Checking the orbit math
 
`tests/check_orbits.py` compares `src/orbits.py` with the textbook. Each line
ends in `MATCH` (equal to the book to 4 decimals) or `COSTS MORE (correct)`
(an off-optimal transfer costs more than Hohmann, as it should). The line
`rounded 0.1091 burn: inf` is expected: that burn is illegal. The checks cover:
 
- every speed and burn in the textbook example, and the 0.2167 km/s total;
- off-tangent ellipses (0.2189 to 1.1208 km/s) and a tilted burn (0.3428 km/s),
  all costlier than Hohmann;
- the bi-elliptic transfer (below).
 
## Beyond Hohmann: bi-elliptic transfers
 
Hohmann is only the cheapest **two-burn** transfer. For large orbit changes, a
three-burn **bi-elliptic** transfer, which climbs past the target to r_b and
comes back down, can cost less. `bielliptic_burns` and `bielliptic_dv` in
`src/orbits.py` compute it, and `check_orbits.py` confirms:
 
| Orbit ratio r₂/r₁ | Check | Hohmann (km/s) | Bi-elliptic (km/s) |
|---|---|---:|---:|
| 1.06 (the textbook case) | r_b = r₂ reduces to Hohmann | 0.2167 | 0.2167 |
| 5 | Hohmann wins (r_b = 3·r₂) | 3.6810 | 4.3028 |
| 11 | Hohmann wins even with r_b = 1,000·r₂ | 4.0829 | 4.1343 |
| 12 | Bi-elliptic wins only with a far r_b (100·r₂) | 4.0964 | 4.0954 |
| 16 | Bi-elliptic wins even with r_b = 2·r₂ | 4.1122 | 4.0806 |
| 20 | Bi-elliptic wins (r_b = 5·r₂) | 4.1006 | 3.9564 |
 
These match the known switch points at ratios of 11.94 and 15.58. A GA encoding
that can choose between two and three burns, as Kim and Spencer (2002) did, was
our stretch goal and is not implemented.
 
## Limitations
 
Results cover one transfer (400 → 800 km), with instantaneous burns, circular
coplanar orbits, one success cutoff (10⁻⁴ km/s), one evaluation budget, and 30
seeds per setting. Several runs miss the cutoff by very little, so the median
gaps should be read alongside the success counts. The GA settings were chosen,
not tuned systematically.

## Repository structure

```
├── src/
│   ├── orbits.py            # orbit math: Δv (fitness) and violation for both encodings
│   ├── search.py            # hill climbing and the genetic algorithm
│   └── plotting.py          # helper for drawing orbits and transfer ellipses
├── experiments/
│   ├── run_experiments.py   # runs all 240 combinations and saves the logs
│   ├── analyze_results.py   # success-rate table and convergence plot
│   ├── plot_example.py      # draws the Hohmann transfer
│   ├── plot_landscape.py    # fuel-cost heatmaps for both
│   └── plot_ga_evolution.py # GA population and evolved orbits
├── tests/
│   └── check_orbits.py      # checks orbits.py against the textbook values
├── results/                 # outputs (run logs are not tracked by git)
├── requirements.txt
└── pytest.ini
```

## References

- Bate, R. R., Mueller, D. D., White, J. E., and Saylor, W. W. *Fundamentals of Astrodynamics*, 2nd ed. Dover, 2020.
- Kim, Y. H., and Spencer, D. B. "Optimal Spacecraft Rendezvous Using Genetic Algorithms." *Journal of Spacecraft and Rockets* 39(6), 2002, pp. 859–865.
- Eshelman, L. J., and Schaffer, J. D. "Real-Coded Genetic Algorithms and Interval-Schemata." *Foundations of Genetic Algorithms 2*, 1993.
