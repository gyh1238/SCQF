import numpy as np
from qiskit import QuantumCircuit, QuantumRegister
from qiskit.quantum_info import Statevector

from scqf.circuit import inter as inter
from scqf.circuit import intra as intra


def prep_law(build_prep, n_assign, n_cost, feasible):
    qc = build_prep()
    probs = Statevector.from_instruction(qc).probabilities_dict()
    out = {}
    for bits, p in probs.items():
        if p <= 0.0:
            continue
        rev = bits[::-1]
        if "1" in rev[n_assign:n_assign + n_cost]:
            continue
        code = bits[-n_assign:]
        if code not in feasible:
            continue
        out[code] = out.get(code, 0.0) + p
    total = sum(out.values())
    return {k: v / total for k, v in out.items()}, total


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


def _exp_angles(u_row, lam):
    u_max = float(np.max(u_row))
    g = np.exp(-lam * (u_max - np.asarray(u_row, dtype=float)))
    return 2.0 * np.arccos(np.sqrt(np.clip(g, 0.0, 1.0)))


def _prep_inter(utility, angles):
    N = utility.shape[0]
    assign = QuantumRegister(N, "assign")
    cost = QuantumRegister(N, "cost")
    qc = QuantumCircuit(assign, cost)
    qc.h(assign)
    for i in range(N):
        for j in range(2):
            th = angles[i][j]
            if th == 0.0:
                continue
            if j == 0:
                qc.x(assign[i])
            qc.cry(th, assign[i], cost[i])
            if j == 0:
                qc.x(assign[i])
    return qc


def _prep_intra(throughput, angles):
    N, M = throughput.shape
    assign = QuantumRegister(2 * N, "assign")
    cost = QuantumRegister(N, "cost")
    match = QuantumRegister(1, "match")
    qc = QuantumCircuit(assign, cost, match)
    qc.h(assign)
    for i in range(N):
        lsb, msb = intra._pair(assign, i)
        for r in range(M):
            th = angles[i][r]
            if th == 0.0:
                continue
            intra._mask_pair(qc, lsb, msb, r)
            qc.mcx([lsb, msb], match[0])
            qc.cry(th, match[0], cost[i])
            qc.mcx([lsb, msb], match[0])
            intra._mask_pair(qc, lsb, msb, r)
    return qc


def check_inter(utility, weights, cap, beta=inter.BETA):
    lam = beta / inter.utility_scale(utility)
    N = utility.shape[0]
    feas = {"".join(str(b) for b in reversed(bits)): score
            for bits, score in inter.enumerate_feasible(utility, weights, cap)}
    ref = gibbs(feas, lam)
    ang = [_exp_angles(utility[i], lam) for i in range(N)]
    law, mass = prep_law(lambda: _prep_inter(utility, ang), N, N, feas)
    rows = [("exponential", tvd(law, ref), spread(law, ref), mass)]
    return lam, len(feas), rows


def check_intra(throughput, W, beta=intra.BETA):
    lam = beta / intra.utility_scale(throughput)
    N, M = throughput.shape
    feas = {}
    for codes, score in intra.enumerate_feasible(throughput, W):
        bits = "".join(f"{c & 1}{(c >> 1) & 1}" for c in codes)
        feas[bits[::-1]] = score
    ref = gibbs(feas, lam)
    ang = [_exp_angles(throughput[i], lam) for i in range(N)]
    law, mass = prep_law(lambda: _prep_intra(throughput, ang), 2 * N, N, feas)
    rows = [("exponential", tvd(law, ref), spread(law, ref), mass)]
    return lam, len(feas), rows


def _report(title, lam, n_feas, rows):
    print()
    print(title)
    print(f"  lambda = {lam:.4f}   |F| = {n_feas}")
    print(f"  {'rotation':<28} {'TVD to exp[lam J]':>18} {'ratio spread':>13} "
          f"{'accepted mass':>14}")
    print("  " + "-" * 76)
    for name, t, s, m in rows:
        print(f"  {name:<28} {t:>18.2e} {s:>13.2f} {m:>14.4f}")


if __name__ == "__main__":
    print("=" * 80)
    print("  Does the accepted branch follow exp[lambda J] on the feasible set?")
    print("  ratio spread = max/min of law / exp[lambda J]; 1.00 when they agree")
    print("=" * 80)

    utility = np.array([[6.01, 3.97],
                        [1.10, 8.36],
                        [6.88, 2.21],
                        [2.85, 9.11]])
    _report("inter-cell, 4 UE x 2 AP, cap = 2",
            *check_inter(utility, [1, 1, 1, 1], 2))

    throughput = np.array([[0.42, 0.90, 0.31],
                           [0.71, 0.62, 0.18],
                           [0.83, 0.11, 0.49]])
    _report("intra-cell, 3 node x 3 RB, W = 1",
            *check_intra(throughput, [1, 1, 1]))
