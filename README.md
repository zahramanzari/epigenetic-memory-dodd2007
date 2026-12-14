# Epigenetic memory by nucleosome modification (Dodd et al., 2007)

Simulations and exact calculations reproducing

> I. B. Dodd, M. A. Micheelsen, K. Sneppen, G. Thon,
> *Theoretical analysis of epigenetic cell memory by nucleosome modification*,
> **Cell** 129, 813–822 (2007). https://doi.org/10.1016/j.cell.2007.02.053

Course project, Physical Models of Living Systems, University of Padova (Physics of Data).

**Question of the paper:** how can a DNA region keep its silent or active state for thousands of
cell divisions, when every single nucleosome changes its mark many times per cell cycle?

![Summary: landscape vs N, and lifetime vs N for all-to-all and neighbours-only contacts](figures/summary.png)

*Left: the hill between the silent and active states grows linearly with N. Right: with all-to-all contacts
the lifetime grows exponentially with N; with neighbours only it stays almost flat, and a single border
crosses the region in a time ∝ N².*

## The model

A region has N = 60 nucleosomes, each **M** (silent), **U** (unmodified) or **A** (active).
At each step one nucleosome n1 is picked:

- with probability α = F/(1+F), a second nucleosome n2 is picked and, if it is M or A,
  n1 moves one step toward it (A ↔ U ↔ M). This is the **positive feedback** (recruitment);
- otherwise a **noise** conversion happens: A→U, U→A, U→M or M→U, each with probability ⅓.

F is the feedback-to-noise ratio. At each cell division every nucleosome becomes U with
probability ½. Time is measured in attempted conversions per nucleosome.
Because only the counts (M, A) matter when any nucleosome can recruit any other, the model is an
exact Markov chain on 1891 states, which we solve directly instead of only simulating it.

## Repository

| Path | Content |
|---|---|
| `notebooks/group_simulations.ipynb` | The group notebook: Figures 2–6 of the paper, with all plots saved |
| `code/dodd_model.py` | Independent, compact implementation of the exact Markov chain (sparse matrices) |
| `code/run_all.py` | Recomputes the key numbers of the Part 3 slides (about 1 minute) |
| `code/neighbours_only.c` | Fast stochastic simulation with neighbour-only contacts |
| `code/make_figure.py` | Makes `figures/summary.png` |
| `figures/` | Summary figure and the notebook's plots |
| `slides/` | Presentation slides (Part 3: robustness, replication, contact range) |

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/zahramanzari/epigenetic-memory-dodd2007/blob/main/notebooks/group_simulations.ipynb)

## Results, figure by figure

### Figure 2: feedback creates two stable states

<img src="figures/fig2_dynamics.png" width="48%"> <img src="figures/fig2e_landscape_lifetime.png" width="48%">

Below F = 1 the region fluctuates around a mixed state. Above it, two states appear (all M or
all A). The mean-field prediction D*² = (F − 1)(3F + 1)/(3F²) gives ±0.59 at F = 1.4 and ±0.76 at
F = 2, where the simulated distributions peak. The barrier between the states grows quickly with F
(2.6, 6.1, 12.2 at F = 1.5, 2, 3), and the mean lifetime of the silent state grows very steeply:
from 20 time units at F = 0.5 to 1.75×10⁸ at F = 4.

### Figure 3: bistability needs cooperativity

<img src="figures/fig3_cooperativity.png" width="80%">

The recruitment rules look linear, but the standard model is cooperative in a hidden way: turning
A into M takes two steps (A → U → M), each recruited by an M. Keeping only one type of recruited
reaction removes this: at F = 77 the gap score G is 1.00 for the standard model, but only 0.76
(modification only) and 0.66 (demodification only). Adding explicit cooperativity (two recruiters)
restores it (0.99 and 0.95).

### Figure 4: contacts must reach across the region

<img src="figures/fig4_contact_range.png" width="60%">

| F | all-to-all (exact) | neighbours only | power law 1/d^1.5 |
|---|---|---|---|
| 2.6 | G = 0.95 | 0.28 | 0.89 |
| 26 | 1.00 | 0.92 | 1.00 |
| 77 | 1.00 | 0.99 | 1.00 |

With neighbour-only contacts there is no dip between the states even at F = 77: a wrong patch is
never pushed back, only its border wanders (as in the 1D Ising model). A power law, with 44% of
contacts next door and 11% beyond 10 nucleosomes, behaves almost like all-to-all.

### Figure 5: the memory survives DNA replication

<img src="figures/fig5_replication.png" width="55%">

At F = 4 and t_gen = 30 the silent state switches 1.4×10⁻⁴ times per generation (about once in
7000 generations), close to the stability measured in fission yeast (~5×10⁻⁴). After a division δ
drops from 0.90 to 0.45 and recovers with a relaxation time of 2.6 time units (90% after 6), so once
the cycle is longer than about 20 time units its length no longer matters (the contour lines become
vertical). Very short cycles are dangerous: t_gen = 5 gives 3×10⁻³.

### Figure 6: predictions for experiments

<img src="figures/fig6_size_asymmetry.png" width="60%">

**A. Region size (F = 3.5, t_gen = 30).** The switching rate falls exponentially with N:
1.3×10⁻¹ at N = 10, 3.5×10⁻⁴ at N = 60, 1.4×10⁻⁵ at N = 90. Halving N from 60 to 30 makes the state
30× less stable; each extra 10 nucleosomes make it about 3× more stable.

**B. Enzyme asymmetry.** β multiplies only the recruited U → A reaction. At β = 1 both states are
equally stable (3.5×10⁻⁴). At β = 0.8 the active state is lost at 6.1×10⁻³ and the silent one at
5.5×10⁻⁵ per generation, a ratio of about 110 from a 20% change in one enzyme.

### Contact range and system size (Part 3 extension)

The paper shows that neighbour-only contacts give poor bistability. We asked how the lifetime
scales with N (figure at the top, F = 26, no replication):

- **all-to-all (exact):** 1.4×10⁵, 3.1×10⁷, 7.9×10⁹, 2.1×10¹², 4.5×10¹⁴ for N = 10 … 50, about
  ×250 per 10 nucleosomes, as expected from a hill that grows linearly with N;
- **neighbours only (simulation):** about 10⁴ for every N. A wrong patch must first appear, which
  takes about the same time for any N; then its border performs a random walk. Starting with one
  border in the middle, the time to reach all A or all M is 76, 336, 791, 1465, 2399 (≈ N²), in
  agreement with the diffusion equation ∂P/∂t = w ∂²P/∂k², whose slowest mode gives τ ≈ N²/(π²w).

## Cross-check

`code/dodd_model.py` was written independently of the notebook. The two agree on every number we
compared, for example a mean lifetime of 1.9×10⁵ (F = 2.5) and 1.75×10⁸ (F = 4), G = 0.949 at
F = 2.6, a hill of 9.38 at N = 60, and 3.48×10⁻⁴ switches per generation at F = 3.5.

## How to run

```bash
pip install -r requirements.txt

cd code
python run_all.py                     # key numbers, about 1 minute
python make_figure.py                 # figures/summary.png

gcc -O3 -o neighbours_only neighbours_only.c -lm
./neighbours_only 40 26 200 0 2e6 1   # lifetime from all M, N = 40, F = 26
./neighbours_only 40 77 400 1 1e7 1   # one border crossing (≈ N²)
```

The notebook runs in Colab or Jupyter. Figures 4 and 5 take a long time to recompute; their
outputs are saved in the notebook.

## Notes

- n2 is drawn from anywhere in the region, as in the paper. The switch from the silent state is
  counted when A > 1.5 M (paper, Figure 2E).
- In the neighbour-only model, the two end nucleosomes recruit their only neighbour; the paper does
  not specify this.
- The paper itself is not included; please use the DOI link above.

## License

MIT, see [LICENSE](LICENSE).
