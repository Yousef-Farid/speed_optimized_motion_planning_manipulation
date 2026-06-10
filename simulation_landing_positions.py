import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle, Ellipse
from matplotlib.lines import Line2D  # for custom legend handles

# --- Function to draw confidence ellipse ---
def confidence_ellipse(x, y, ax, n_std=1.0, **kwargs):
    if len(x) != len(y):
        raise ValueError("x and y must be the same length")
    
    cov = np.cov(x, y)
    mean_x, mean_y = np.mean(x), np.mean(y)

    eigvals, eigvecs = np.linalg.eigh(cov)
    order = eigvals.argsort()[::-1]
    eigvals, eigvecs = eigvals[order], eigvecs[:, order]

    angle = np.degrees(np.arctan2(*eigvecs[:, 0][::-1]))
    width, height = 2 * n_std * np.sqrt(eigvals)

    ellipse = Ellipse((mean_x, mean_y), width, height, angle=angle, **kwargs)
    ax.add_patch(ellipse)
    return ellipse

# --- Data ---
objects = {
    "Cyl. 26gr": {
        "x": [1.102488, 1.106834, 1.105654, 1.110107, 1.117619, 1.106458, 1.096747, 1.103128, 1.100825, 1.105654, 1.101361],
        "y": [0.048638, 0.045353, 0.046246, 0.042880, 0.043202, 0.045637, 0.052978, 0.048263, 0.049896, 0.046246, 0.049490]
    },
    "Cyl. 94gr": {
        "x": [1.063742, 1.051932, 1.053010, 1.053918, 1.051495, 1.055263, 1.052170, 1.052873, 1.050319, 1.048872, 1.051058],
        "y": [-0.024069, -0.019973, -0.021330, -0.022474, -0.019422, -0.024171, -0.020269, -0.021162, -0.017938, -0.016115, -0.018871]
    },
    "Rec. 16gr": {
        "x": [1.029936, 0.964080, 0.964080, 0.964080, 0.964080, 0.970641, 1.034547, 1.036271, 0.964080, 0.964080],
        "y": [-0.005013, -0.043004, -0.043003, -0.043000, -0.043000, -0.045302, 0.033165, 0.033420, -0.043004, -0.043004]
    },
    "Rec. 128gr": {
        "x": [1.033793, 1.033783, 1.033782, 1.036161, 1.033782, 1.033787, 1.033787, 1.033768, 1.031345, 1.033790],
        "y": [0.043066, 0.043055, 0.043055, 0.041826, 0.043058, 0.043053, 0.043052, 0.043052, 0.046320, 0.043060]
    },
    "Rec. 500gr": {
        "x": [1.002194, 1.003323, 1.003623, 1.013286, 1.003284, 0.964806, 1.002263, 1.003564, 0.962129, 1.003548],
        "y": [0.160623, 0.158305, 0.157936, 0.164145, 0.158393, 0.158529, 0.157106, 0.158010, 0.168476, 0.158034]
    }
}

# --- Parameters for goal square ---
goal_pos = np.array([1.0, 0.15])
rho = 0.2

# --- Font settings ---
plt.rcParams["font.family"] = "Times New Roman"

# --- Create plot ---
fig, ax = plt.subplots(figsize=(10, 8))

# Scatter all object data
for name, data in objects.items():
    ax.scatter(data["x"], data["y"], label=name, s=80, alpha=0.7)

# Draw square centered at goal_pos
square = Rectangle(
    (goal_pos[0] - rho, goal_pos[1] - rho),
    2 * rho, 2 * rho,
    edgecolor='black', facecolor='none', linewidth=2, linestyle='--'
)
ax.add_patch(square)

# Mark center of square
ax.scatter(goal_pos[0], goal_pos[1], color='red', marker='x', s=120)

# --- Labels and title ---
ax.grid(True, linestyle='--', alpha=0.6)

# --- Axis limits ---
ax.set_xlim(0.79, goal_pos[0] + rho + 0.005)
ax.set_ylim(-0.06, goal_pos[1] + rho + 0.01)

# --- Custom legend handles for goal and square ---
goal_handle = Line2D([0], [0], color='red', marker='x', linestyle='None', markersize=10, label='Goal Center')
square_handle = Line2D([0], [0], color='black', linestyle='--', linewidth=2, label='Goal Zone')

# --- Legend (outside of box but still inside figure) ---
handles, labels = ax.get_legend_handles_labels()
handles.extend([goal_handle, square_handle])
labels.extend(['Goal Center', 'Goal Zone'])

# --- Axis labels ---
ax.set_xlabel("x (m)", fontsize=30, fontname='Times New Roman')
ax.set_ylabel("y (m)", fontsize=30, fontname='Times New Roman')

# --- Legend ---
ax.legend(
    handles=handles,
    labels=labels,
    loc='upper right',
    bbox_to_anchor=(0.98, 0.98),
    fontsize=20,  # Increased legend font
    frameon=True
)

# --- Tick label sizes ---
ax.tick_params(axis='both', which='major', labelsize=20)

# --- Save and show ---
plt.tight_layout()
plt.savefig("sim_landing_distribution.jpeg", dpi=300, bbox_inches="tight")
plt.show()

