"""Make figures/summary.png for the README.
Left: exact landscape -ln P(delta) for N = 20, 40, 60 (F = 2.5, no replication).
Right: mean lifetime vs N at F = 26: all-to-all (exact) vs neighbours only (simulation)."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from dodd_model import step_matrix, stationary, mean_lifetime

RED, GREY, GREEN = '#AA0004', '#7A7A7A', '#4E8A2A'
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))

for N, c in zip((20, 40, 60), ('#E0A0A0', '#C04848', RED)):
    P, S, idx = step_matrix(N, 2.5)
    pi = stationary(P)
    Pd = np.zeros(2 * N + 1); np.add.at(Pd, S[:, 0] - S[:, 1] + N, pi)
    V = -np.log(Pd); V -= V.min()
    a1.plot(np.arange(-N, N + 1) / N, V, color=c, lw=2, label=f'N = {N}')
a1.set_xlabel('imbalance  δ = (M − A) / N'); a1.set_ylabel('landscape  −ln P(δ)')
a1.set_title('Noise: the hill grows with N (F = 2.5, exact)', fontsize=11)
a1.legend(frameon=False)

Ns = np.array([10, 20, 30, 40, 50])
all_to_all = [mean_lifetime(N, 26) for N in Ns]
# neighbours only: ./neighbours_only N 26 200 0 2e6 N   (mean of 200 runs, about ±6%)
neighbours = [6.6e3, 7.9e3, 9.2e3, 8.6e3, 1.04e4]
# one border crossing: ./neighbours_only N 77 400 1 1e7 N
border = [76, 336, 791, 1465, 2399]
a2.semilogy(Ns, all_to_all, 'o-', color=RED, lw=2, label='all-to-all (exact)')
a2.semilogy(Ns, neighbours, 'o-', color=GREY, lw=2, label='neighbours only (simulation)')
a2.semilogy(Ns, border, 'o--', color=GREEN, lw=2, label='one border crossing ≈ N²')
a2.set_xlabel('N (nucleosomes)'); a2.set_ylabel('mean lifetime (time units)')
a2.set_title('Contact range: e^N vs almost flat (F = 26)', fontsize=11)
a2.legend(frameon=False, fontsize=9)
for ax in (a1, a2):
    ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
out = os.path.join(os.path.dirname(__file__), '..', 'figures', 'summary.png')
fig.savefig(out, dpi=150)
print('saved', os.path.abspath(out))
