# Drug Release Kinetics from Biomaterial Scaffolds

A Python simulation of drug release from a flat scaffold, fitted with the
Zero-Order, First-Order, Higuchi and Korsmeyer-Peppas models.

**The data are simulated, not experimental.**

![Model comparison](figures/model_comparison.png)

## How to run
1. Install the libraries: `py -m pip install numpy matplotlib`
2. Run `main.py` (in IDLE, press F5).

## Contents
| Item | Description |
|---|---|
| `main.py` | Simulation, model fitting and graphs |
| `data/` | Simulated dataset and cumulative release |
| `results/` | Model comparison and parameter study |
| `figures/` | Graphs |
| `report.md` | Short research report |

## Main result
Higuchi (R2 = 0.996) and Korsmeyer-Peppas (R2 = 0.996, n = 0.51) fit best.

## Note
Built with help from an AI assistant as a learning project.
