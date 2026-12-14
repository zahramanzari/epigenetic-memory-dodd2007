"""Exact Markov chain for the nucleosome model of Dodd et al. (Cell 2007), all-to-all contacts.

State = (M, A); U = N - M - A. One step = one attempted conversion:
  pick n1 at random;
  with probability alpha = F/(1+F): pick n2 anywhere in the region (all N);
      if n2 is M or A and differs from n1, move n1 one step toward n2 (A <-> U <-> M);
  otherwise (noise): each of A->U, U->A, U->M, M->U happens with probability 1/3.
Time unit = N attempts (one attempted conversion per nucleosome).
beta scales only the recruited U->A reaction (Figure 6B).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from scipy.stats import binom


def states(N):
    idx, lst = {}, []
    for M in range(N + 1):
        for A in range(N + 1 - M):
            idx[(M, A)] = len(lst)
            lst.append((M, A))
    return idx, np.array(lst)


def step_matrix(N, F, beta=1.0):
    """Transition matrix of one attempted conversion."""
    al, no = F / (1 + F), (1 - F / (1 + F)) / 3
    idx, S = states(N)
    rows, cols, vals = [], [], []
    for i, (M, A) in enumerate(S):
        U = N - M - A
        moves = {
            (M - 1, A): M / N * (al * A / N + no),          # M -> U
            (M, A - 1): A / N * (al * M / N + no),          # A -> U
            (M + 1, A): U / N * (al * M / N + no),          # U -> M
            (M, A + 1): U / N * (al * beta * A / N + no),   # U -> A (HAT)
        }
        moves = {k: v for k, v in moves.items() if v > 0}
        moves[(M, A)] = 1 - sum(moves.values())
        for k, v in moves.items():
            rows.append(i); cols.append(idx[k]); vals.append(v)
    n = len(S)
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n)), S, idx


def replication_matrix(N, S, idx):
    """DNA replication: each M and each A becomes U with probability 1/2."""
    rows, cols, vals = [], [], []
    for i, (M, A) in enumerate(S):
        pM, pA = binom.pmf(np.arange(M + 1), M, .5), binom.pmf(np.arange(A + 1), A, .5)
        for m in range(M + 1):
            for a in range(A + 1):
                rows.append(i); cols.append(idx[(m, a)]); vals.append(pM[m] * pA[a])
    n = len(S)
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))


def stationary(P):
    n = P.shape[0]
    A = (P.T - sp.identity(n)).tolil()
    A[0, :] = 1
    b = np.zeros(n); b[0] = 1
    pi = sl.spsolve(A.tocsc(), b)
    return np.maximum(pi, 0) / pi.sum()


def switch_rate(N, F, tgen, beta=1.0, side='M', max_gen=300):
    """Switches per generation. A switch = entering A > 1.5 M (leaving the M state),
    or M > 1.5 A when side='A'. Rate = 1 - dominant eigenvalue of the one-generation
    operator K (t_gen time units of dynamics, then replication), found by power iteration."""
    P, S, idx = step_matrix(N, F, beta)
    R = replication_matrix(N, S, idx)
    M, A = S[:, 0], S[:, 1]
    keep = (~((A > 1.5 * M) if side == 'M' else (M > 1.5 * A))).astype(float)
    PT, RT = P.T.tocsr(), R.T.tocsr()
    v = np.zeros(len(S)); v[idx[(N, 0)] if side == 'M' else idx[(0, N)]] = 1
    old = None
    for g in range(max_gen):
        w = v.copy()
        for _ in range(int(round(N * tgen))):
            w = (PT @ w) * keep
        w = (RT @ w) * keep
        r = 1 - w.sum() / v.sum()
        v = w / w.sum()
        if old is not None and g > 15 and abs(r - old) < 1e-5 * r:
            break
        old = r
    return r


def mean_lifetime(N, F):
    """Mean time (time units) from all M until A > 1.5 M, no replication."""
    P, S, idx = step_matrix(N, F)
    M, A = S[:, 0], S[:, 1]
    tr = np.where(~(A > 1.5 * M))[0]
    Q = P[tr][:, tr]
    T = sl.spsolve((sp.identity(len(tr)) - Q).tocsc(), np.ones(len(tr)))
    return T[list(tr).index(idx[(N, 0)])] / N
