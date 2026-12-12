import numpy as np
from math import ceil, log2
from itertools import product

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit.library import IntegerComparator

BETA = 1.5


def qft_on(circ, qubits):
    n = len(qubits)
    for j in range(n):
        circ.h(qubits[j])
        for k in range(j + 1, n):
            circ.cp(np.pi / (2 ** (k - j)), qubits[k], qubits[j])
    for j in range(n // 2):
        circ.swap(qubits[j], qubits[n - 1 - j])


def iqft_on(circ, qubits):
    n = len(qubits)
    for j in range(n // 2):
        circ.swap(qubits[j], qubits[n - 1 - j])
    for j in reversed(range(n)):
        for k in reversed(range(j + 1, n)):
            circ.cp(-np.pi / (2 ** (k - j)), qubits[k], qubits[j])
        circ.h(qubits[j])


def controlled_add(circ, ctrl, qubits, a):
    if a == 0:
        return
    qft_on(circ, qubits)
    for j, qj in enumerate(qubits):
        circ.cp(+2 * np.pi * a / (2 ** (j + 1)), ctrl, qj)
    iqft_on(circ, qubits)


def controlled_sub(circ, ctrl, qubits, a):
    if a == 0:
        return
    qft_on(circ, qubits)
    for j, qj in enumerate(qubits):
        circ.cp(-2 * np.pi * a / (2 ** (j + 1)), ctrl, qj)
    iqft_on(circ, qubits)


def _feasibility_layout(weights, cap):
    total_w = int(sum(weights))
    hi_violation = cap + 1
    lo_threshold = total_w - cap

    need_hi = hi_violation <= total_w
    need_lo = lo_threshold > 0

    n_cap = max(2, ceil(log2(total_w + 1)))

    n_anc_ic = 0
    for need, val in ((need_hi, hi_violation), (need_lo, lo_threshold)):
        if need:
            cmp = IntegerComparator(num_state_qubits=n_cap, value=val, geq=True)
            n_anc_ic = max(n_anc_ic, cmp.num_qubits - (n_cap + 1))

    return {
        "total_w": total_w, "cap": cap,
        "hi_violation": hi_violation, "lo_threshold": lo_threshold,
        "need_hi": need_hi, "need_lo": need_lo,
        "n_cap": n_cap, "n_anc_ic": n_anc_ic,
    }


def utility_scale(utility):
    return float(np.mean(np.max(np.asarray(utility, dtype=float), axis=1)))


def oracle_objective_phase(qc, assign, cost, utility, lam, sign=+1):
    N, M = utility.shape
    for i in range(N):
        u_max = float(np.max(utility[i]))
        for j in range(M):
            g = np.exp(-lam * (u_max - utility[i, j]))
            theta = 2.0 * np.arccos(np.sqrt(np.clip(g, 0.0, 1.0)))
            if theta == 0.0:
                continue
            if j == 0:
                qc.x(assign[i])
            qc.cry(sign * theta, assign[i], cost[i])
            if j == 0:
                qc.x(assign[i])


def build_sampler(utility, weights, cap, k=1, beta=BETA, lam=None,
                  measure=True):
    utility = np.asarray(utility, dtype=float)
    if lam is None:
        lam = beta / utility_scale(utility)
    N, M = utility.shape
    assert M == 2, "binary (2-AP) inter-cell encoding"
    weights = [int(w) for w in weights]
    lay = _feasibility_layout(weights, cap)

    assign = QuantumRegister(N, "assign")
    cost   = QuantumRegister(N, "cost")
    cap_r  = QuantumRegister(lay["n_cap"], "cap")
    ge_hi  = QuantumRegister(1, "ge_hi")
    ge_lo  = QuantumRegister(1, "ge_lo")
    anc_ic = QuantumRegister(max(1, lay["n_anc_ic"]), "anc_ic")
    sf     = QuantumRegister(1, "sf")
    regs = [assign, cost, cap_r, ge_hi, ge_lo, anc_ic, sf]
    if measure:
        regs.append(ClassicalRegister(2 * N, "c"))
    qc = QuantumCircuit(*regs, name="inter_sampler")

    def prep(inverse=False):
        if inverse:
            oracle_objective_phase(qc, assign, cost, utility, lam, sign=-1)
            qc.h(assign)
        else:
            qc.h(assign)
            oracle_objective_phase(qc, assign, cost, utility, lam, sign=+1)

    def evaluate(inverse=False):
        cap_lsb = cap_r[::-1]
        if not inverse:
            for i in range(N):
                controlled_add(qc, assign[i], cap_r, int(weights[i]))
        if lay["need_hi"]:
            c = IntegerComparator(lay["n_cap"], lay["hi_violation"], geq=True)
            c = c.inverse() if inverse else c
            qc.compose(c, cap_lsb + [ge_hi[0]] + list(anc_ic[:lay["n_anc_ic"]]),
                       inplace=True)
        if lay["need_lo"]:
            c = IntegerComparator(lay["n_cap"], lay["lo_threshold"], geq=True)
            c = c.inverse() if inverse else c
            qc.compose(c, cap_lsb + [ge_lo[0]] + list(anc_ic[:lay["n_anc_ic"]]),
                       inplace=True)
        if inverse:
            for i in reversed(range(N)):
                controlled_sub(qc, assign[i], cap_r, int(weights[i]))

    def mark():
        controls = list(cost)
        qc.x(cost)
        if lay["need_hi"]:
            qc.x(ge_hi[0])
            controls = controls + [ge_hi[0]]
        if lay["need_lo"]:
            controls = controls + [ge_lo[0]]
        qc.mcx(controls, sf[0])
        if lay["need_hi"]:
            qc.x(ge_hi[0])
        qc.x(cost)

    qc.x(sf); qc.h(sf)
    prep()
    qc.barrier()
    for _ in range(k):
        evaluate();  mark();  evaluate(inverse=True)
        qc.barrier()
        prep(inverse=True)
        qc.x(list(assign) + list(cost))
        qc.h(cost[-1])
        qc.mcx(list(assign) + list(cost)[:-1], cost[-1])
        qc.h(cost[-1])
        qc.x(list(assign) + list(cost))
        prep()
        qc.barrier()
    if measure:
        qc.measure(list(assign) + list(cost), range(2 * N))

    meta = dict(n_assign=N, n_cost=N, lam=float(lam), k=int(k), lay=lay,
                weights=weights, cap=cap)
    return qc, meta


def enumerate_feasible(utility, weights, cap):
    N = utility.shape[0]
    total_w = sum(weights)
    out = []
    for bits in product([0, 1], repeat=N):
        s = sum(w for b, w in zip(bits, weights) if b == 1)
        if (total_w - cap) <= s <= cap:
            score = sum(utility[i, bits[i]] for i in range(N))
            out.append((bits, score))
    out.sort(key=lambda x: -x[1])
    return out
