from itertools import product

import numpy as np


def gibbs(feasible_scores, lam):
    w = {k: np.exp(lam * j) for k, j in feasible_scores.items()}
    z = sum(w.values())
    return {k: v / z for k, v in w.items()}


def tvd(p, q):
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in keys)


def spread(p, q):
    r = [p[k] / q[k] for k in p if q.get(k, 0.0) > 0 and p[k] > 0]
    return max(r) / min(r) if r else float("inf")


def inter_feasible(utility, weights, cap):
    N = utility.shape[0]
    total_w = sum(weights)
    out = {}
    for bits in product([0, 1], repeat=N):
        s = sum(w for b, w in zip(bits, weights) if b == 1)
        if (total_w - cap) <= s <= cap:
            key = "".join(str(b) for b in reversed(bits))
            out[key] = sum(utility[i, bits[i]] for i in range(N))
    return out


def intra_feasible(throughput, W):
    N, M = throughput.shape
    out = {}
    for codes in product(range(M), repeat=N):
        if all(codes.count(r) <= W[r] for r in range(M)):
            key = "".join(f"{c & 1}{(c >> 1) & 1}" for c in codes)[::-1]
            out[key] = sum(throughput[i, codes[i]] for i in range(N))
    return out
