"""Reproduce every number checked on the Part 3 slides. Run: python run_all.py"""
import numpy as np
from dodd_model import step_matrix, replication_matrix, stationary, switch_rate, mean_lifetime

print("Slide 2 - hill height of -ln P(delta), F = 2.5, no replication")
for N in (20, 40, 60):
    P, S, idx = step_matrix(N, 2.5)
    pi = stationary(P)
    Pd = np.zeros(2 * N + 1); np.add.at(Pd, S[:, 0] - S[:, 1] + N, pi)
    V = -np.log(Pd)
    print(f"  N = {N}: hill = {V[N] - V.min():.2f}")

print("\nSlide 3 - relaxation after replication, F = 4, t_gen = 30, N = 60")
N, F, tg = 60, 4.0, 30
P, S, idx = step_matrix(N, F); R = replication_matrix(N, S, idx)
PT, RT = P.T.tocsr(), R.T.tocsr()
d = (S[:, 0] - S[:, 1]) / N; side = (d > 0).astype(float)
v = np.zeros(len(S)); v[idx[(N, 0)]] = 1
for g in range(6):
    for _ in range(N * tg):
        v = (PT @ v) * side; v /= v.sum()
    if g < 5: v = RT @ v
pre = v @ d; v = RT @ v; post = v @ d
ts, ds = [0.0], [post]
for k in range(1, N * tg + 1):
    v = (PT @ v) * side; v /= v.sum()
    if k % 6 == 0: ts.append(k / N); ds.append(v @ d)
gap = (pre - np.array(ds)) / (pre - post); ts = np.array(ts)
print(f"  delta before {pre:.2f}, after {post:.2f}; gap/e at t = {ts[np.argmax(gap <= 1/np.e)]:.1f}; 90% back at t = {ts[np.argmax(gap <= .1)]:.1f}")

print("\nSlide 5 - switches per generation, F = 4, N = 60")
for tg in (5, 10, 20, 30, 100):
    r = switch_rate(60, 4, tg)
    print(f"  t_gen = {tg}: {r:.3g}  (1 in {1/r:.0f})")

print("\nSlide 9 - mean lifetime, all-to-all, F = 26 (exact)")
for N in (10, 20, 30, 40, 50):
    print(f"  N = {N}: {mean_lifetime(N, 26):.3g}")

print("\nSlide 10 - F = 3.5, t_gen = 30")
r = {N: switch_rate(N, 3.5, 30) for N in (30, 50, 60, 70)}
print(f"  N 60 -> 30: {r[30]/r[60]:.1f}x less stable; +10 nucleosomes: {r[50]/r[60]:.1f}x, {r[60]/r[70]:.1f}x")
rM, rA = switch_rate(60, 3.5, 30, .8, 'M'), switch_rate(60, 3.5, 30, .8, 'A')
print(f"  beta = 0.8: active lost {rA:.2g}, silent lost {rM:.2g}, ratio {rA/rM:.0f}")
