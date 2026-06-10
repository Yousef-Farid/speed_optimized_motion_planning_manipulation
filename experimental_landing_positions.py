import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D  # for custom legend handles

# ---------------- Data ---------------- #
objects = {
    "Little Box": {
        "x": [100.75, 99.3, 97, 97.1, 96.7, 93.9, 94.5, 91.6, 90.7, 82.9],
        "y": [22, 26.5, 20.5, 29.5, 30.9, 30.64, 42.1, 31.15, 30, 29.1]
    },
    "Tennis Ball": {
        "x": [83.3, 86.1, 85.1, 85.5, 87.4, 86.5, 84.7, 84.2, 84.5, 85.8],
        "y": [40.3, 39.2, 39.2, 38, 37, 36.4, 35.7, 34.4, 33.2, 31.1]
    },
    "Green Glass": {
        "x": [80.5, 80.8, 93.3, 87, 86.7, 86.7, 84.5, 82, 79.1, 84],
        "y": [30.6, 31, 42.8, 39.2, 40.8, 42.8, 43.3, 42.2, 42.9, 38.2]
    },
    "Tube": {
        "x": [75.5, 94.5, 91.3, 90.3, 85.6, 86.1, 83.5, 88.5, 88.8, 83],
        "y": [5, 32.1, 28.7, 31.1, 33.2, 34.3, 31, 28.2, 29, 29.7]
    },
    "Pen": {
        "x": [100, 95.8, 96.85, 91.5, 90, 88.7, 89.5, 87, 87.8, 88.5],
        "y": [11.3, 13.2, 22.1, 21.7, 23.5, 23.25, 27.1, 29, 32, 35.5]
    },
    "Potato": {
        "x": [72.5, 72.5, 98, 101.5, 87.7, 76.8, 89.7, 86.7, 85.75, 73.5],
        "y": [0, 3.4, 9.5, 29, 17.3, 20, 25.2, 33.4, 42.4, 39.9]
    },
    "Cylinder": {
        "x": [80.5, 81.75, 81.1, 83.2, 82.3, 83.1, 85.15, 87.5, 87.8, 89.8],
        "y": [17.7, 17.9, 19, 20, 21.2, 25.3, 30, 30.4, 29.6, 33]
    },
    "Heavy Ball": {
        "x": [102.85, 105.1, 102, 100.5, 98.8, 97.2, 92.5, 94.8, 98.7, 96.7],
        "y": [14.4, 17.7, 23, 20, 25.4, 25.7, 34.3, 38, 28.8, 30.3]
    }
}

# Convert cm → m
for obj in objects.values():
    obj["x"] = np.array(obj["x"]) / 100
    obj["y"] = np.array(obj["y"]) / 100

# ---------------- Plot Settings ---------------- #
goal_pos = np.array([1.0, 0.15])  # [m]
rho = 0.2  # [m]
plt.rcParams["font.family"] = "Times New Roman"

fig, ax = plt.subplots(figsize=(10, 8))

# Scatter all object data and plot cluster means
for name, data in objects.items():
    sc = ax.scatter(data["x"], data["y"], label=name, s=80, alpha=0.7)
    color = sc.get_facecolors()[0]  # extract color for the cluster
    mean_x, mean_y = np.mean(data["x"]), np.mean(data["y"])
    ax.scatter(mean_x, mean_y, color=color, marker='*', s=300, edgecolor='black', linewidth=1.2)

# Draw goal zone (square)
square = Rectangle(
    (goal_pos[0] - rho, goal_pos[1] - rho),
    2 * rho, 2 * rho,
    edgecolor='black', facecolor='none', linewidth=2, linestyle='--'
)
ax.add_patch(square)

# Mark goal center
ax.scatter(goal_pos[0], goal_pos[1], color='red', marker='x', s=120)

# Labels and title
ax.set_xlabel("x (m)", fontsize=28)
ax.set_ylabel("y (m)", fontsize=28)
ax.grid(True, linestyle='--', alpha=0.6)

# Automatically fit to data range
all_x = np.concatenate([data["x"] for data in objects.values()])
all_y = np.concatenate([data["y"] for data in objects.values()])

ax.set_xlim(0.7, 1.21)
ax.set_ylim(-0.06, 0.5)

# Custom legend handles
goal_handle = Line2D([0], [0], color='red', marker='x', linestyle='None', markersize=10, label='Goal Center')
square_handle = Line2D([0], [0], color='black', linestyle='--', linewidth=2, label='Goal Zone')
mean_handle = Line2D([0], [0], color='gray', marker='*', linestyle='None', markersize=12, label='Cluster Mean')

handles, labels = ax.get_legend_handles_labels()
handles.extend([goal_handle, square_handle, mean_handle])
labels.extend(['Goal Center', 'Goal Zone', 'Cluster Mean'])

ax.legend(handles=handles, labels=labels, loc='upper right', bbox_to_anchor=(0.98, 0.98), fontsize=17, frameon=True)

ax.tick_params(axis='both', which='major', labelsize=22)
plt.tight_layout()
plt.savefig("exp_landing_distribution_means.jpeg", dpi=300, bbox_inches="tight")
plt.show()
