"""
Penalized linear programming model for pollutant (BOD) load allocation
in the upper Bogotá River basin, Colombia.

max  Z = sum_j b_j x_j - M sum_j d_j
s.t. WQI0_j - alpha_j x_j + d_j >= WQI_min      for all j   (2)
     x_j <= C_j                                  for all j   (3)
     x_j >= L_j                                  for all j   (4)
     sum_j x_j <= C_total = 0.80 * sum_j C_j                 (5)
     x_j >= 0, d_j >= 0                                      (6)

Usage:  python model.py
Outputs are written to results/ and figures/.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pulp

ROOT = Path(__file__).resolve().parent
WQI_MIN = 0.51          # acceptable WQI threshold
M_BASE = 1_000_000      # penalty per unit of WQI deficit (COP)
TOTAL_FACTOR = 0.80     # C_total = 0.80 * sum(C_j)


def load_parameters(path=ROOT / "data" / "parameters.csv"):
    return pd.read_csv(path)


def solve(p, alpha_factor=1.0, b_factor=1.0, M=M_BASE):
    """Solve the penalized model. Returns (problem, x, d)."""
    J = list(p.index)
    alpha = p["alpha_dWQI_per_t"] * alpha_factor
    b = p["b_COP_per_t"] * b_factor
    c_total = TOTAL_FACTOR * p["C_t_per_year"].sum()

    prob = pulp.LpProblem("Penalized_load_allocation", pulp.LpMaximize)
    x = {j: pulp.LpVariable(f"x_{p.at[j, 'j']}", lowBound=0) for j in J}
    d = {j: pulp.LpVariable(f"d_{p.at[j, 'j']}", lowBound=0) for j in J}

    prob += pulp.lpSum(b[j] * x[j] for j in J) - M * pulp.lpSum(d[j] for j in J)
    for j in J:
        k = p.at[j, "j"]
        prob += p.at[j, "WQI0"] - alpha[j] * x[j] + d[j] >= WQI_MIN, f"R1_WQI_with_deficit_{k}"
        prob += x[j] <= p.at[j, "C_t_per_year"], f"R2_capacity_reach_{k}"
        prob += x[j] >= p.at[j, "L_t_per_year"], f"R4_min_viable_reach_{k}"
    prob += pulp.lpSum(x[j] for j in J) <= c_total, "R3_total_basin_load"

    prob.solve(pulp.PULP_CBC_CMD(msg=False))
    return prob, x, d, alpha, b


def results_by_reach(p, x, d, alpha, b, M=M_BASE):
    rows = []
    for j in p.index:
        load = x[j].value()
        rows.append({
            "reach": p.at[j, "reach"],
            "allocated_load_t_per_year": round(load, 2),
            "final_WQI": round(p.at[j, "WQI0"] - alpha[j] * load, 3),
            "WQI_deficit": round(d[j].value(), 4),
            "benefit_COP": round(b[j] * load, 2),
            "penalty_COP": round(M * d[j].value(), 2),
        })
    df = pd.DataFrame(rows)
    df["net_COP"] = df["benefit_COP"] - df["penalty_COP"]
    return df


def sensitivity(prob):
    rows = [{"constraint": name, "shadow_price": c.pi, "slack": c.slack}
            for name, c in prob.constraints.items()]
    return pd.DataFrame(rows)


def design_of_experiments(p, levels=(0.8, 1.0, 1.2), M_levels=(1e5, 1e6, 1e7)):
    """Full 3^3 factorial design: alpha factor (outer), b factor, M (inner)."""
    rows, final_wqi = [], []
    n = 0
    for fa in levels:
        for fb in levels:
            for M in M_levels:
                n += 1
                prob, x, d, alpha, b = solve(p, fa, fb, M)
                res = results_by_reach(p, x, d, alpha, b, M)
                final_wqi.append(res["final_WQI"].tolist())
                rows.append({"experiment": n, "alpha_factor": fa, "b_factor": fb, "M": M,
                             "status": pulp.LpStatus[prob.status],
                             "objective": round(pulp.value(prob.objective), 2),
                             "total_load": round(res["allocated_load_t_per_year"].sum(), 2),
                             "total_WQI_deficit": round(res["WQI_deficit"].sum(), 3),
                             "min_final_WQI": res["final_WQI"].min()})
    return pd.DataFrame(rows), final_wqi


def figures(base, final_wqi):
    plt.rcParams.update({"font.family": "Arial", "font.size": 10})
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    ax.bar(base["reach"], base["final_WQI"], color="#4C72B0")
    ax.axhline(WQI_MIN, ls="--", color="k", lw=1, label=f"Minimum WQI = {WQI_MIN}")
    ax.set_xlabel("Reach"); ax.set_ylabel("Final WQI"); ax.legend(frameon=False)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.tight_layout(); fig.savefig(ROOT / "figures" / "Figure_1.png", dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.7, 3.6))
    ax.boxplot(final_wqi)
    ax.axhline(WQI_MIN, ls="--", color="k", lw=1, label=f"Minimum WQI = {WQI_MIN}")
    ax.set_xlabel("Experiment"); ax.set_ylabel("Final WQI")
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1, 0.93))
    ax.tick_params(axis="x", labelsize=8)
    fig.tight_layout(); fig.savefig(ROOT / "figures" / "Figure_2.png", dpi=300); plt.close(fig)


def main():
    (ROOT / "results").mkdir(exist_ok=True); (ROOT / "figures").mkdir(exist_ok=True)
    p = load_parameters()
    prob, x, d, alpha, b = solve(p)
    base = results_by_reach(p, x, d, alpha, b)
    sens = sensitivity(prob)
    doe, final_wqi = design_of_experiments(p)

    base.to_csv(ROOT / "results" / "base_solution.csv", index=False)
    sens.to_csv(ROOT / "results" / "sensitivity.csv", index=False)
    doe.to_csv(ROOT / "results" / "design_of_experiments.csv", index=False)
    figures(base, final_wqi)

    print("Status:", pulp.LpStatus[prob.status])
    print("Penalized objective (COP):", round(pulp.value(prob.objective), 2))
    print(base.to_string(index=False))
    print(sens.to_string(index=False))
    print(doe.sort_values("objective", ascending=False).head(5).to_string(index=False))


if __name__ == "__main__":
    main()
