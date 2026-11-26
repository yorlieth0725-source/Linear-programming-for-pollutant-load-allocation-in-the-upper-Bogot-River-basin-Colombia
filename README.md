# Linear programming for pollutant load allocation in the upper Bogotá River basin, Colombia

Code and data for the manuscript *"Penalized linear programming for pollutant load allocation in the upper Bogotá River basin, Colombia"* (Gonzalez, Blanco & Montes, Universidad de La Sabana; in preparation).

The model allocates biochemical oxygen demand (BOD) loads among five reaches of the upper Bogotá River (Villapinzón, Chocontá, Saucío, Tocancipá and Puente La Virgen). It maximizes the economic benefit of the activities that discharge into each reach and prices the Water Quality Index (WQI) deficit below the acceptable threshold of 0.51.

## Model

$$\max Z = \sum_{j} b_j x_j - M \sum_{j} d_j$$

subject to

| No. | Constraint | Meaning |
|---|---|---|
| (2) | $WQI^0_j - \alpha_j x_j + d_j \geq WQI_{min}$ | WQI target with penalized deficit |
| (3) | $x_j \leq C_j$ | self-purification capacity |
| (4) | $x_j \geq L_j$ | minimum discharge for economic viability |
| (5) | $\sum_j x_j \leq C_{total} = 0.80 \sum_j C_j$ | basin load cap |
| (6) | $x_j \geq 0,\ d_j \geq 0$ | domain |

- $x_j$: allowed BOD load in reach $j$ (t/year); $d_j$: WQI deficit in reach $j$.
- $b_j$: unit economic benefit (COP/t); $\alpha_j$: WQI reduction per tonne of BOD; $M$: penalty per unit of WQI deficit (base value 1,000,000 COP).

## Repository structure

```
data/parameters.csv                 input parameters by reach (Table 3 of the manuscript)
model.py                            model, sensitivity analysis and 3^3 factorial design
results/base_solution.csv           optimal allocation by reach
results/sensitivity.csv             shadow prices and slacks of all constraints
results/design_of_experiments.csv   27 scenarios of the factorial design
figures/Figure_1.png, Figure_2.png  figures of the manuscript
```

## How to run

Requires Python 3.9 or later.

```bash
pip install -r requirements.txt
python model.py
```

The script solves the base model with the CBC solver (bundled with PuLP), prints the results and rewrites the files in `results/` and `figures/`.

## Design of experiments

Full 3³ factorial design: $\alpha_j$ and $b_j$ scaled by 0.8, 1.0 and 1.2, and $M \in \{10^5, 10^6, 10^7\}$. Experiments are numbered with $\alpha$ as the outer factor, $b$ as the middle factor and $M$ as the inner factor.

## Data sources

- Baseline WQI: CAR (2025), *Boletín semestral del Índice de Calidad del Agua – ICA 2024-II*.
- Self-purification capacity and current BOD load: CAR (2020), *Metas de carga contaminante para la cuenca del río Bogotá – quinquenio 2020-2024*.
- Economic benefit: municipal value added (DANE, 2025) and share of economic activities (DNP TerriData, 2023).

Parameters in `data/parameters.csv` are rounded as reported in the manuscript, so the objective value differs slightly (less than 0.01 %) from the value reported in the paper; allocations, deficits and shadow prices are reproduced.

## Software and data availability

- Developer: Yorlieth Daniela Gonzalez (yorliethgoga@unisabana.edu.co)
- Year first available: 2026
- Hardware: standard personal computer
- Software: Python 3, PuLP (CBC solver), pandas, matplotlib
- Cost: free
