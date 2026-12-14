# Epigenetic memory by nucleosome modification (Dodd et al., 2007)

Exact calculations and simulations for **Part 3** of our presentation of

> I. B. Dodd, M. A. Micheelsen, K. Sneppen, G. Thon,
> *Theoretical analysis of epigenetic cell memory by nucleosome modification*,
> **Cell** 129, 813–822 (2007). https://doi.org/10.1016/j.cell.2007.02.053

Course: Physical Models of Living Systems, University of Padova (Physics of Data), Group 05.

Part 3 asks how robust the memory is to **noise**, **DNA replication** and **short-range contacts**.

![Summary: landscape vs N, and lifetime vs N for all-to-all and neighbours-only contacts](figures/summary.png)

*Left: the hill between the silent and active states grows linearly with N. Right: with all-to-all contacts the lifetime grows exponentially with N; with neighbours only it stays almost flat, and a single border crosses the region in a time ∝ N².*

## The model in one paragraph

A DNA region has N nucleosomes, each **M** (silent), **U** (unmodified) or **A** (active).
At each step one nucleosome n1 is picked. With probability α = F/(1+F) a second nucleosome n2
is picked and, if it is M or A, n1 moves one step toward it (A ↔ U ↔ M): this is the positive
feedback. Otherwise a random (noise) conversion happens. F is the feedback-to-noise ratio.
At each cell division every nucleosome becomes U with probability ½.
Time is measured in attempted conversions per nucleosome.

## What is in this repository

| File | What it does |
|---|---|
| `code/dodd_model.py` | Exact Markov chain on the states (M, A): transition matrix, replication, stationary distribution, switching rate per generation, mean lifetime |
| `code/run_all.py` | Reproduces every number on the slides (below) |
| `code/neighbours_only.c` | Stochastic simulation where nucleosomes recruit only their two neighbours |
| `code/make_figure.py` | Makes `figures/summary.png` |
| `slides/` | Our Part 3 slides (PDF and PowerPoint) |

## How to run

```bash
pip install -r requirements.txt
cd code
python run_all.py                     # about 1 minute

gcc -O3 -o neighbours_only neighbours_only.c -lm
./neighbours_only 40 26 200 0 2e6 1   # lifetime from all M, N = 40, F = 26
./neighbours_only 40 77 400 1 1e7 1   # one border crossing time (~N^2)
```

## Main results

| Question | Result |
|---|---|
| Noise (F = 2.5, no division) | Hill of −ln P grows linearly with N: 4.04, 6.70, 9.38 for N = 20, 40, 60 |
| Recovery after division (F = 4) | δ drops 0.90 → 0.45; relaxation time ≈ 2.6, 90% back after ≈ 6 time units |
| Switching rate (F = 4, N = 60) | 1.4×10⁻⁴ per generation (1 in ~7000) for t_gen ≥ 20; t_gen = 5 is 20× worse |
| System size (F = 3.5, t_gen = 30) | Halving N (60 → 30) makes the state 30× less stable; ~3× per 10 nucleosomes |
| Enzyme asymmetry (β = 0.8) | Active state lost ~110× faster than the silent one |
| Contact range (F = 26) | All-to-all lifetime grows ×~250 per 10 nucleosomes (exponential); neighbours only stays ~10⁴ (almost flat); one border crossing grows like N² |

## Notes

- The partner n2 is drawn from all N nucleosomes, as in the paper ("from anywhere within the region").
- A switch is counted when A > 1.5 M (leaving the silent state), as in the paper's Figure 2E.
- The choices not fixed by the paper (ends of the region in the neighbours-only model) are ours.
- The paper itself is not included; please use the DOI link above.
