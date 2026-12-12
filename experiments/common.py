from itertools import product

import numpy as np

from scqf.circuit import inter, intra

INTER_UTILITY = np.array([[6.01, 3.97],
                          [1.10, 8.36],
                          [6.88, 2.21],
                          [2.85, 9.11]])
INTRA_THROUGHPUT = np.array([[0.42, 0.90, 0.31],
                             [0.71, 0.62, 0.18],
                             [0.83, 0.11, 0.49]])
INTRA_CAPACITY = (1, 1, 1)


def gibbs(feasible_scores, lam):
    w = {k: np.exp(lam * j) for k, j in feasible_scores.items()}
    z = sum(w.values())
    return {k: v / z for k, v in w.items()}


def tvd(p, q):
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in keys)


def inter_feasible(utility, weights, cap):
    N = utility.shape[0]
    c0, c1 = inter.capacities(cap)
    out = {}
    for bits in product([0, 1], repeat=N):
        load1 = sum(w for b, w in zip(bits, weights) if b == 1)
        load0 = sum(weights) - load1
        if load0 <= c0 and load1 <= c1:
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


def law_from_counts(counts, meta, feasible):
    n_assign, n_cost = meta["n_assign"], meta["n_cost"]
    law, n_acc, n_leak, n_tot = {}, 0, 0, 0
    for bits, c in counts.items():
        bits = bits.replace(" ", "")
        n_tot += c
        if "1" in bits[::-1][n_assign:n_assign + n_cost]:
            continue
        code = bits[-n_assign:]
        if code not in feasible:
            n_leak += c
            continue
        law[code] = law.get(code, 0) + c
        n_acc += c
    if n_acc:
        law = {k: v / n_acc for k, v in law.items()}
    ref = gibbs(feasible, meta["lam"])
    return dict(accept=n_acc / n_tot, discard=1 - n_acc / n_tot,
                infeas=n_leak / n_tot,
                tvd=tvd(law, ref) if law else float("nan"))


def inter_case(demands=(1, 1, 1, 1), cap=2, k=1):
    demands = [int(d) for d in demands]
    caps = inter.capacities(cap)
    u = INTER_UTILITY[:len(demands)]
    qc, meta = inter.build_sampler(u, demands, caps, k=k)
    name = (f"inter-cell, {len(demands)} UE x 2 AP, demands {tuple(demands)}, "
            f"capacities {caps}")
    return name, qc, meta, inter_feasible(u, demands, caps)


def intra_case(k=1):
    W = list(INTRA_CAPACITY)
    qc, meta = intra.build_sampler(INTRA_THROUGHPUT, W=W, k=k)
    name = "intra-cell, 3 node x 3 RB, capacity 1 per RB"
    return name, qc, meta, intra_feasible(INTRA_THROUGHPUT, W)


def cases(k=1):
    return [inter_case(k=k), intra_case(k=k)]
