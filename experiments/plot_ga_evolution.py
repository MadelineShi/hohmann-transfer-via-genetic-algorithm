"""
plot_ga_evolution.py: show how one GA run on the burn encoding finds Hohmann.

Makes two figures from a saved GA run in results/populations/:
  results/ga_path_burn.png       the population at generations 0, 10 and final,
                                 drawn on top of the burn fuel-cost heatmap (slide 18)
  results/evolved_orbits.png     the orbits those genomes fly, at the same three
                                 generations (slide 19)

Run experiments/run_experiments.py first, so the populations exist.
"""

import os
import sys
import csv
import math
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt
from orbits import MU_EARTH, R_EARTH, circular_speed, burn_transfer_dv, hohmann_burns

R1 = R_EARTH + 400  # start orbit radius (km)
R2 = R_EARTH + 800  # target orbit radius (km)
DV1, DV2 = hohmann_burns(R1, R2)    # exact Hohmann burns (km/s)

RESULTS_DIR = os.path.join(os.path.dirname(__file__), "..", "results")

# Which saved run to draw: GA, burn encoding, penalty, seed 0 (a successful run)
RUN_FILE = os.path.join(RESULTS_DIR, "populations", "ga_burn_penalty_seed0.csv")
GENERATION_COLORS = ["#E24B4A", "#EF9F27", "#FFFFFF"]   # generation 0, 10, final


def load_populations(path):
    """
    Read a saved GA run back into a list of generations.

    Parameters
    ----------
    path: str
        CSV file written by save_populations in run_experiments.py

    Returns
    -------
    populations: list of lists of [gene_1, gene_2]
        populations[g] is every genome in generation g
    """
    populations = []
    with open(path) as file:
        reader = csv.DictReader(file)
        for row in reader:
            generation = int(row["generation"])
            if generation == len(populations):  # first genome of a new generation
                populations.append([])
            populations[generation].append([float(row["gene_1"]), float(row["gene_2"])])
    return populations


def burn_orbit(dv_t, dv_r, angles):
    """
    Distance from Earth's center along the orbit made by the first burn [dv_t, dv_r],
    with the burn at angle 0.

    Parameters
    ----------
    dv_t: float
        forward (tangential) part of the first burn in km/s
    dv_r: float
        outward (radial) part of the first burn in km/s
    angles: array of float
        angles around the orbit, measured from the burn point (radians)

    Returns
    -------
    array of distances (km), or None if the burn escapes Earth
    """
    v_t = circular_speed(R1) + dv_t     # forward speed after the burn
    v_r = dv_r                          # outward speed after the burn
    if v_t ** 2 + v_r ** 2 >= 2 * MU_EARTH / R1:    # escapes: not an ellipse
        return None

    h = R1 * v_t                        # angular momentum
    p = h ** 2 / MU_EARTH               # semi-latus rectum
    # orbit equation r = p / (1 + e cos(angle - w)), written with two parts of e
    e_cos = p / R1 - 1                  # e * cos(w), from r = R1 at the burn
    e_sin = -v_r * h / MU_EARTH         # e * sin(w), from the outward speed
    return p / (1 + e_cos * np.cos(angles) + e_sin * np.sin(angles))


def plot_ga_path(populations, filename):
    """
    Draw generations 0, 10 and final on top of the burn encoding's fuel-cost heatmap.

    Parameters
    ----------
    populations: list of lists of [dv_t, dv_r]
        every generation of one GA run
    filename: str
        name of the image saved in results/

    Returns
    -------
    nothing; saves the plot to results/filename
    """
    # fuel cost of every burn in the search range (same grid as plot_landscape.py)
    dv_t_values = np.linspace(-0.2, 0.5, 200)
    dv_r_values = np.linspace(-0.3, 0.3, 200)
    grid = np.zeros((len(dv_r_values), len(dv_t_values)))
    for row, dv_r in enumerate(dv_r_values):
        for col, dv_t in enumerate(dv_t_values):
            cost = burn_transfer_dv(dv_t, dv_r, R1, R2)
            grid[row, col] = np.nan if math.isinf(cost) else cost   # nan shows as gray

    fig, ax = plt.subplots(figsize=(7, 6.3))
    ax.set_facecolor("lightgray")
    image = ax.pcolormesh(dv_t_values, dv_r_values, grid, cmap="viridis", shading="auto")
    fig.colorbar(image, ax=ax, label="Total Δv (km/s)")

    final = len(populations) - 1
    for generation, color in zip([0, 10, final], GENERATION_COLORS):
        genes = np.array(populations[generation])
        ax.scatter(genes[:, 0], genes[:, 1], s=28, color=color, edgecolor="black",
                   linewidth=0.6, zorder=5, label=f"Generation {generation}")

    ax.plot(DV1, 0.0, "r*", markersize=22, markeredgecolor="black", zorder=4,
            label="Hohmann (0.2167 km/s)")
    ax.annotate(f"generation {final} (final)\nclusters on Hohmann",
                xy=(DV1, 0.0), xytext=(0.22, -0.2), fontsize=10, color="white",
                arrowprops=dict(arrowstyle="->", color="white"))
    ax.set_xlim(-0.2, 0.5)
    ax.set_ylim(-0.3, 0.3)
    ax.set_xlabel("Δv_t, forward part of the burn (km/s)")
    ax.set_ylabel("Δv_r, outward part of the burn (km/s)")
    ax.set_title("GA population on the burn landscape\n(gray = never reaches 800 km)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=9)

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, filename), dpi=200)
    plt.show()


def plot_evolved_orbits(populations, filename):
    """
    Draw the orbit flown by every genome at generations 0, 10 and final, as
    altitude vs. angle around Earth, next to the Hohmann transfer.

    Parameters
    ----------
    populations: list of lists of [dv_t, dv_r]
        every generation of one GA run
    filename: str
        name of the image saved in results/

    Returns
    -------
    nothing; saves the plot to results/filename
    """
    angles = np.linspace(0, math.pi, 300)       # half an orbit, burn 1 to burn 2
    degrees = np.degrees(angles)
    hohmann = burn_orbit(DV1, 0.0, angles)      # the answer key

    final = len(populations) - 1
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)

    for ax, generation in zip(axes, [0, 10, final]):
        for dv_t, dv_r in populations[generation]:
            r = burn_orbit(dv_t, dv_r, angles)
            if r is not None:
                ax.plot(degrees, r - R_EARTH, color="#D85A30", alpha=0.35, linewidth=1)

        ax.plot(degrees, hohmann - R_EARTH, color="black", linestyle="--", linewidth=2,
                label="Hohmann")
        ax.axhline(400, color="#1D9E75", linewidth=2, label="Start orbit (400 km)")
        ax.axhline(800, color="#7F77DD", linewidth=2, label="Target orbit (800 km)")
        ax.set_title(f"Generation {generation}")
        ax.set_xlabel("Angle from the first burn (degrees)")
        ax.set_xticks([0, 45, 90, 135, 180])
        ax.set_xlim(0, 180)
        ax.set_ylim(150, 1150)

    axes[0].set_ylabel("Altitude (km)")
    axes[0].legend(loc="upper left", fontsize=8)
    fig.suptitle("Orbits flown by the GA population (one orange line per genome)")
    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, filename), dpi=200)
    plt.show()


populations = load_populations(RUN_FILE)
plot_ga_path(populations, "ga_path_burn.png")
plot_evolved_orbits(populations, "evolved_orbits.png")