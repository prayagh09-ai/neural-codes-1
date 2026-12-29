# Data

| File | What it is |
| --- | --- |
| `codes_18_lemmaZ.txt` | 18 counterexamples certified by Lemma Z. Neurons are named by their type, the set of maximal codewords containing them. `i` is the apex. |
| `codes_40_front.txt` | 40 counterexamples certified by the front obstruction. Neurons are integers and `0` is the apex. |
| `realizations/B0_R3.json` | 19 half-spaces for a convex realization of B₀ in ℝ³. Each row `[a1, a2, a3, b]` means `a·x + b > 0`. |
| `realizations/example_3_22_witnesses.json` | Half-space data for four witness realizations in the Example 3.22 family. |
| `wheelscode/` | Not included. Download the published Wheels census with `../get_wheelscode.py`. |

Code files are read by `src/neuralcodes/io.py`. Codewords are written `{a,b,c}`.
