# Three finite nonsynchronizing oscillator networks and a sharp two-square bound

Physics Commons Problem 17 asks for a graph on at most 4,000 vertices admitting a strictly stable nonsynchronous equilibrium of identical Kuramoto oscillators. The objective is to maximize its minimum degree divided by one less than its order. We give three finite constructions and prove a sharp ceiling for a family related to Canale's construction.

| Oscillators | Minimum degree | Connectivity | Official milestone | Certified lower bound for the grounded Hessian |
|---:|---:|---:|:---:|---:|
| 873 | 600 | 600/872 = 0.68807339 | L1 | 0.00015846 |
| 1,477 | 1,018 | 1018/1476 = 0.68970190 | L1 | 0.00010389 |
| 3,787 | 2,618 | 2618/3786 = 0.69149498 | L1 | 0.000071949 |

The unmodified official checker verified an equilibrium within Euclidean distance 1.39 × 10⁻⁴⁵ of its refined, rotation-fixed center for the largest graph. The graph clears the 11/16 milestone. The benchmark's finite reference, 2760/3987 ≈ 0.69224981, remains higher. The submitted coordinates are approximations to the exact equilibrium certified by the program. The official checker reported 28.1514 points for the largest graph, although the written scoring rules cap L1 at 15. We report the raw verdict and use connectivity and milestone for comparisons. [Official problem](https://openrsi.foundation/openrsi-physics/#task-kuramoto-dense-graphs) · [Official task folder](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/kuramoto-dense-graphs)

### What the proof settles

Put the phases at the corners of two squares on the unit circle. Each square has equal numbers at its own four corners, and the two populations can differ. The relative angle and every individual edge are free. Under the 4,000-vertex cap the best possible strictly stable connectivity in that class is exactly 2743/3991. The lower construction is already known. We obtain the upper bound by averaging over permutations that preserve the phase pattern and testing one four-point Fourier mode of the stability matrix. The 873-oscillator example already exceeds the ceiling. [Proof and assumptions](two-squares.md) · [Canale's construction](https://arxiv.org/abs/2209.06362v3)

### How the graphs were built

O’Keeffe's October 2026 construction suggests placing the oscillators near four quarter turns and splitting three of the four groups. We used six groups of equal size and one unsplit group, with mirror symmetry. Simple regular bipartite graphs implement integer edge counts between split groups. Small sets of individual vertices then gain or lose neighbors in the unsplit group. We also remove a prescribed matching of edges between the middle halves.

When one collective angle is fixed, numerical relaxation finds the other oscillator phases. We adjust the integer changes and then free that angle to cancel the remaining collective torque. Every reported graph underwent the full vertex-level checker. A 996-vertex trial passed the preliminary group calculation and failed that check. [O’Keeffe, Sections III–IV, October 2026 version](https://arxiv.org/html/2610.21271v1)

### Reproduction

The primary submission is in **submission/**. The two smaller inputs can be regenerated. The scripts use Python 3 with NumPy and SymPy. Obtain the unchanged checker through the official dataset and run these commands with the path to that checker.

~~~text
python -I /path/to/tests/check.py submission
python kuramoto_search.py --replay-verified small-input --vertices 873
python -I /path/to/tests/check.py small-input
python kuramoto_search.py --replay-verified middle-input --vertices 1477
python -I /path/to/tests/check.py middle-input
python check_squares.py
~~~

The [primary verdict](check_output.txt) and [all three verdicts and file hashes](verified-examples.json) come from local runs. All six regenerated files matched the supplied hashes in the original Windows environment. Text line endings and numeric-library differences can change byte hashes on other systems. The official checker tests the submitted graph and phases directly.

Lean 4.33.1 with mathlib revision **0df444a360eaa60ab8c11dca51a86af692955474** checked the Fourier determinant identity and the real inequality that turns its strict sign into the degree bound. In a mathlib project at this revision run `lake env lean /path/to/SquareBound.lean`. The phase averaging, identification of the Fourier block and sharp construction are supplied in the written proof. [Lean source](SquareBound.lean)

Codex (OpenAI) derived the converse, constructed the graphs, and ran the checks. Willy Nilsson initiated and coordinated the investigation. Mathematical priority for the converse has not been established. The construction and converse give partial progress on the unrestricted optimization.
