"""
plot_landscape.py: draw the fuel-cost landscape (total delta-v) for both
encodings, to show where the cheapest transfers are and where Hohmann sits.
"""

import os
import sys
import math
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src")) 

import numpy as np
import matplotlib.pyplot as plt
from orbits import R_EARTH, R_MIN, transfer_dv, burn_transfer_dv, hohmann_burns

R1 = R_EARTH + 400 # start orbit radius (km)
R2 = R_EARTH + 800 # target orbit radius (km)
DV1, DV2 = hohmann_burns(R1, R2) # exact Hohmann burns (km/s), for marking the answer

RESULTS_DIR = os.path.join(os.path.dirname(__file__), "..", "results")

def geometric_cost(r_p, r_a):
    """
    Total delta-v (km/s) for the transfer ellipse [r_p, r_a].
    
    Parameters
    ----------
    r_p: float
        Periapsis value
    r_a: float
        Apoapsis value
    
    Returns
    -------
    total delta-v of both burns (km/s)
    """
    return transfer_dv(r_p, r_a, R1, R2)


def burn_cost(dv_t, dv_r):
    """
    Total delta-v (km/s) for the first burn [dv_t, dv_r]; inf if it never reaches R2.
    
    Parameters
    ----------
    dv_t: float
        forward (tangential) part of the first burn [gene 1] in km/s
    dv_r: float
        outward (radial) part of the second burn [gene 2] in km/s

    Returns
    -------
    total change in velocity of both burns in km/s, or infinity if new
    orbit never reaches r2 (not feasible transfer)
    
    """
    return burn_transfer_dv(dv_t, dv_r, R1, R2)

def compute_grid(cost_function, x_values, y_values):
    """
    Compute the cost at every (x, y) pair, for drawing a heatmap.

    Parameters
    ----------
    cost_function: function
        takes (x, y), returns total delta-v in km/s (inf if illegal)
    x_values: array of float
        values of gene 1, along the x-axis
    y_values: array of float
        values of gene 2, along the y-axis
    
    Returns
    -------
    grid: 2D array of float
        grid[i][j] is the cost at x_values[j], y_values[i];
        nan where the transfer is illegal
    """
    grid = np.zeros((len(y_values), len(x_values)))   # table full of zeros: one row per y, one column per x

    for i in range(len(y_values)): # each row
        for j in range(len(x_values)): # each column
            cost = cost_function(x_values[j], y_values[i])
            if math.isinf(cost):            # illegal transfer
                grid[i][j] = np.nan         # leave the cell blank
            else:
                grid[i][j] = cost

    return grid

def plot_heatmap(grid, x_values, y_values, best_x, best_y, x_label, y_label, title, filename):
    """
    Draw a grid of delta-v values as a colored heatmap and mark Hohmann with a star.

    Parameters
    ----------
    grid: 2D array of float
         delta-v at every (x, y) pair, from compute_grid (nan = illegal)
    x_values: array of float
         values of gene 1, along the x-axis
    y_values: array of float
        values of gene 2, along the y-axis
    best_x: float
           gene 1 of the Hohmann answer, where the star goes
    best_y: float
        gene 2 of the Hohmann answer, where the star goes
    x_label: str
        label for the x-axis
    y_label: str
        label for the y-axis
    title: str
        title at the top of the plot
    filename: str
        name of the image saved in results/
    
    Returns
    -------
    nothing; shows the plot and saves it to results/filename
    """
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.set_facecolor("lightgray") # illegal cells show up gray

    image = ax.pcolormesh(x_values, y_values, grid, cmap="viridis", shading="auto")
    fig.colorbar(image, ax=ax, label="Total Δv (km/s)")

    ax.plot(best_x, best_y, "r*", markersize=15, clip_on=False, zorder=5,
            label="Hohmann (0.2167 km/s)")

    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.set_title(title)
    ax.legend(loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, filename), dpi=150)
    plt.show()

# Geometric encoding: every transfer ellipse [r_p, r_a] in the GA's search range
r_p_values = np.linspace(R_MIN, R1, 200)
r_a_values = np.linspace(R2, R2 + 400, 200)
geometric_grid = compute_grid(geometric_cost, r_p_values, r_a_values)

plot_heatmap(geometric_grid, r_p_values, r_a_values,
             best_x=R1, best_y=R2,
             x_label="r_p, closest point (km)",
             y_label="r_a, farthest point (km)",
             title="Geometric encoding: fuel cost of every transfer ellipse",
             filename="landscape_geometric.png")

# Burn-based encoding: every first burn [dv_t, dv_r] in the GA's search range
dv_t_values = np.linspace(-0.2, 0.5, 200)
dv_r_values = np.linspace(-0.3, 0.3, 200)
burn_grid = compute_grid(burn_cost, dv_t_values, dv_r_values)

plot_heatmap(burn_grid, dv_t_values, dv_r_values,
             best_x=DV1, best_y=0.0,
             x_label="Δv_t, forward part of the burn (km/s)",
             y_label="Δv_r, outward part of the burn (km/s)",
             title="Burn-based encoding: fuel cost of every first burn\n(gray = never reaches 800 km)",
             filename="landscape_burn.png")