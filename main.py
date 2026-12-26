import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")            # save graphs to files
import matplotlib.pyplot as plt

# Project folders
project_path = os.path.dirname(os.path.abspath(__file__))
for folder in ["data", "figures", "results"]:
    os.makedirs(os.path.join(project_path, folder), exist_ok=True)

# Step 3: Parameters (assumed values for simulation)
thickness_cm = 0.2          # scaffold thickness (2 mm)
D = 2e-8                    # diffusion coefficient (cm^2/s)
drug_loaded_mg = 10.0       # drug loaded in the scaffold
total_time_h = 72           # study duration (hours)
time_step_h = 2             # one reading every 2 hours
D_values = [5e-9, 1e-8, 2e-8, 5e-8]
thickness_values = [0.1, 0.2, 0.3, 0.4]


# Step 4: Simulated drug release data (Fick's law, flat scaffold, two faces)
def release_fraction(t_hours, D, L):
    t = t_hours * 3600
    total = np.zeros_like(t, dtype=float)
    for n in range(200):
        m = 2 * n + 1
        total += (8 / (m**2 * np.pi**2)) * np.exp(-D * m**2 * np.pi**2 * t / L**2)
    fraction = 1 - total
    fraction[t == 0] = 0
    return fraction


time_h = np.arange(0, total_time_h + time_step_h, time_step_h)

rng = np.random.default_rng(42)          # same noise every run
noise = rng.normal(0, 0.1, len(time_h))  # measurement error, about 0.1 mg

released_mg = drug_loaded_mg * release_fraction(time_h, D, thickness_cm) + noise
released_mg[0] = 0
released_mg = np.clip(released_mg, 0, drug_loaded_mg)
released_mg = np.maximum.accumulate(released_mg)

# Save the dataset
data_file = os.path.join(project_path, "data", "drug_release_data.csv")
with open(data_file, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_h", "released_mg"])
    for t, m in zip(time_h, released_mg):
        writer.writerow([int(t), round(float(m), 3)])

print("Time (h)   Released (mg)")
for t, m in zip(time_h[:8], released_mg[:8]):
    print(f"{t:5d}      {m:6.2f}")
print("Final amount:", round(float(released_mg[-1]), 2), "mg")
print("Dataset saved in the data folder")


# Step 5: Cumulative drug release percentage
cumulative_percent = released_mg / drug_loaded_mg * 100

results_file = os.path.join(project_path, "data", "cumulative_release.csv")
with open(results_file, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["time_h", "released_mg", "cumulative_percent"])
    for t, m, p in zip(time_h, released_mg, cumulative_percent):
        writer.writerow([int(t), round(float(m), 3), round(float(p), 2)])

print("\nTime (h)   Cumulative release (%)")
for t, p in zip(time_h[::12], cumulative_percent[::12]):
    print(f"{t:5d}      {p:6.1f}")
print("Cumulative release saved in the data folder")


# Steps 6-9: Kinetic models (Q = percent released, t = hours)
def fit_slope(x, y):
    """Best straight line through the origin: y = k * x."""
    return np.sum(x * y) / np.sum(x * x)


def fit_models(t, Q):
    """Fit all four models (Step 10). Returns name: (parameters, function)."""
    models = {}

    k0 = fit_slope(t, Q)
    models["Zero-Order"] = ({"k0": k0}, lambda x, k=k0: k * x)

    k1 = fit_slope(t, -np.log(1 - Q / 100))
    models["First-Order"] = ({"k1": k1}, lambda x, k=k1: 100 * (1 - np.exp(-k * x)))

    kH = fit_slope(np.sqrt(t), Q)
    models["Higuchi"] = ({"kH": kH}, lambda x, k=kH: k * np.sqrt(x))

    n, log_k = np.polyfit(np.log(t), np.log(Q / 100), 1)
    kKP = np.exp(log_k)
    models["Korsmeyer-Peppas"] = ({"k": kKP, "n": n},
                                  lambda x, k=kKP, p=n: 100 * k * x**p)
    return models


# Step 11: R squared and RMSE
def r_squared(actual, predicted):
    return 1 - np.sum((actual - predicted)**2) / np.sum((actual - actual.mean())**2)


def rmse(actual, predicted):
    return np.sqrt(np.mean((actual - predicted)**2))


# Fit on the first 60% of release (the usual limit for Korsmeyer-Peppas)
used = (time_h > 0) & (cumulative_percent > 0) & (cumulative_percent <= 60)
t_fit = time_h[used].astype(float)
Q_fit = cumulative_percent[used]
models = fit_models(t_fit, Q_fit)

# Step 12: Compare the models
comparison = []
for name, (params, f) in models.items():
    predicted = f(t_fit)
    text = ", ".join(f"{key}={value:.4f}" for key, value in params.items())
    comparison.append((name, text, r_squared(Q_fit, predicted), rmse(Q_fit, predicted)))
comparison.sort(key=lambda row: row[3])

print(f"\nModels fitted on {len(t_fit)} points (release up to 60%)")
print(f"{'Model':18s}{'R2':>8s}{'RMSE':>8s}   Parameters")
for name, text, r2, error in comparison:
    print(f"{name:18s}{r2:8.4f}{error:8.2f}   {text}")

with open(os.path.join(project_path, "results", "model_comparison.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["model", "parameters", "R2", "RMSE_percent"])
    for name, text, r2, error in comparison:
        writer.writerow([name, text, round(float(r2), 4), round(float(error), 3)])


def save_graph(filename):
    plt.xlabel("Time (h)")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(project_path, "figures", filename), dpi=150)
    plt.close()


# Steps 13 and 14: Influence of D and thickness (theoretical curves)
smooth_t = np.linspace(0, total_time_h, 300)
influence = []
for d in D_values:
    curve = 100 * release_fraction(smooth_t, d, thickness_cm)
    plt.plot(smooth_t, curve, label=f"D = {d:.0e} cm2/s")
    influence.append(("diffusion_coefficient_cm2_s", d, curve[-1]))
plt.title("Effect of diffusion coefficient")
plt.ylabel("Cumulative release (%)")
plt.legend()
save_graph("effect_of_diffusion_coefficient.png")

for L in thickness_values:
    curve = 100 * release_fraction(smooth_t, D, L)
    plt.plot(smooth_t, curve, label=f"Thickness = {L * 10:.0f} mm")
    influence.append(("thickness_cm", L, curve[-1]))
plt.title("Effect of scaffold thickness")
plt.ylabel("Cumulative release (%)")
plt.legend()
save_graph("effect_of_thickness.png")

with open(os.path.join(project_path, "results", "influence_of_parameters.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["parameter", "value", "release_at_72h_percent"])
    for name, value, final in influence:
        writer.writerow([name, value, round(float(final), 1)])

print("\nRelease after 72 hours")
for name, value, final in influence:
    print(f"{name:30s}{value:<10g}{final:6.1f} %")

# Step 15: Release profile
plt.plot(time_h, cumulative_percent, "o-")
plt.title("Simulated drug release profile")
plt.ylabel("Cumulative release (%)")
save_graph("release_profile.png")

# Step 16: Model comparison graphs
plt.plot(time_h, cumulative_percent, "ko", label="Simulated data")
for name, (params, f) in models.items():
    plt.plot(smooth_t, f(smooth_t), label=name)
plt.axhline(60, color="gray", linestyle=":", label="60% fitting limit")
plt.ylim(0, 110)
plt.title("Kinetic models compared with the data")
plt.ylabel("Cumulative release (%)")
plt.legend()
save_graph("model_comparison.png")

names = [row[0] for row in comparison]
plt.bar(names, [row[3] for row in comparison])
plt.title("Model error (lower is better)")
plt.ylabel("RMSE (% release)")
plt.tight_layout()
plt.savefig(os.path.join(project_path, "figures", "model_rmse.png"), dpi=150)
plt.close()

# Steps 17 and 18: Best model and saved files
print("\nBest-fitting model (lowest RMSE):", comparison[0][0])
print("All files are saved in the data, results and figures folders")
