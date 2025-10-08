import numpy as np
import pandas as pd
import cvxpy as cp
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import mean_squared_error, r2_score

# ============================================================
# 1. Load and preprocess data
# ============================================================

y_pred_df = pd.read_csv('CiberSortx_Results_4cells.txt', sep='\t', index_col=0)
y_pred = y_pred_df.iloc[:, :-3].values  # predicted proportions
timepoints = y_pred_df.index.tolist()
numeric_timepoints = [int(tp.split(' ')[1]) for tp in timepoints]

# ------------------------------------------------------------
# Ground truth interpolation
# ------------------------------------------------------------
stages = {
    "Day_1": [0.3, 0.4, 0.1, 0.05],
    "Day_3": [0.4, 0.3, 0.15, 0.1],
    "Day_7": [0.5, 0.1, 0.3, 0.2],
    "Day_15": [0.1, 0.05, 0.2, 0.35]
}
cell_types = ["Macrophages", "Neutrophils", "Epithelial", "Fibroblasts"]

time_indices = [1, 3, 7, 15]
proportions = np.array(list(stages.values()))

# Interpolate proportions for all timepoints
interpolated_proportions = np.zeros((len(numeric_timepoints), len(cell_types)))
for i in range(len(cell_types)):
    interpolated_proportions[:, i] = np.interp(numeric_timepoints, time_indices, proportions[:, i])

# Normalize so each row sums to 1
y_true = interpolated_proportions / interpolated_proportions.sum(axis=1, keepdims=True)

# ============================================================
# 2. Optimization using CVXPY
# ============================================================

weights = cp.Variable((y_pred.shape[1], y_true.shape[1]))  # (features x cell types)
n_samples = y_true.shape[0]

# Objective: minimize MSE between true and weighted predictions
cost = cp.sum_squares(y_true - (y_pred @ weights)) / n_samples

# Constraints: non-negative weights and columns sum to 1
constraints = [weights >= 0, cp.sum(weights, axis=0) == 1]

# Solve
problem = cp.Problem(cp.Minimize(cost), constraints)
problem.solve(verbose=False)

optimized_weights = weights.value
predicted_proportions = y_pred @ optimized_weights

# ============================================================
# 3. Evaluation
# ============================================================

# Mean Squared Error
mse = mean_squared_error(y_true, predicted_proportions)
print(f"\nOverall Mean Squared Error (MSE): {mse:.4f}\n")

# Per-cell-type metrics
for i, cell_type in enumerate(cell_types):
    mse_i = mean_squared_error(y_true[:, i], predicted_proportions[:, i])
    r2_i = r2_score(y_true[:, i], predicted_proportions[:, i])
    print(f"{cell_type:12s} | MSE = {mse_i:.4f} | R² = {r2_i:.4f}")

# ============================================================
# 4. Visualization
# ============================================================

# --- Heatmap of weights ---
plt.figure(figsize=(8, 6))
sns.heatmap(optimized_weights, annot=True, cmap='coolwarm',
            xticklabels=cell_types,
            yticklabels=[f"Feature {i+1}" for i in range(y_pred.shape[1])],
            fmt='.2f')
plt.title("Optimized Weight Matrix")
plt.xlabel("Cell Types")
plt.ylabel("Predicted Features")
plt.tight_layout()
plt.show()

# --- Time-series plots (True vs Predicted) ---
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
axes = axes.flatten()
for i, cell_type in enumerate(cell_types):
    axes[i].plot(numeric_timepoints, y_true[:, i], label="True", linewidth=2)
    axes[i].plot(numeric_timepoints, predicted_proportions[:, i], '--', label="Predicted", linewidth=2)
    axes[i].set_title(cell_type)
    axes[i].set_xlabel("Time (Days)")
    axes[i].set_ylabel("Proportion")
    axes[i].legend()
    axes[i].grid(True)
plt.suptitle("True vs. Predicted Cell Type Proportions", fontsize=16)
plt.tight_layout(rect=[0, 0, 1, 0.97])
plt.show()

# --- Stacked area plots ---
plt.figure(figsize=(10, 6))
plt.stackplot(numeric_timepoints, y_true.T, labels=cell_types, alpha=0.7)
plt.title("Ground Truth Cell Type Dynamics")
plt.xlabel("Time (Days)")
plt.ylabel("Proportion")
plt.legend()
plt.grid(True, linestyle='--', alpha=0.6)
plt.show()

plt.figure(figsize=(10, 6))
plt.stackplot(numeric_timepoints, predicted_proportions.T, labels=cell_types, alpha=0.7)
plt.title("Predicted Cell Type Dynamics (Optimized)")
plt.xlabel("Time (Days)")
plt.ylabel("Proportion")
plt.legend()
plt.grid(True, linestyle='--', alpha=0.6)
plt.show()
