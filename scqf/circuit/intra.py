import numpy as np
from math import ceil, log2

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit.library import IntegerComparator

from scqf.circuit.qft import controlled_add, controlled_sub

BETA = 1.5


def _pair(assign, i):
    return assign[2 * i], assign[2 * i + 1]


def _mask_pair(qc, lsb, msb, r):
    if (r & 1) == 0:
        qc.x(lsb)
    if ((r >> 1) & 1) == 0:
        qc.x(msb)


def utility_scale(throughput):
    return float(np.mean(np.max(np.asarray(throughput, dtype=float), axis=1)))


def utility_rotation(qc, assign, cost, match_anc, throughput, lam, sign=+1):
    N, M = throughput.shape
    node_iter = range(N) if sign > 0 else reversed(range(N))
    for i in node_iter:
        lsb, msb = _pair(assign, i)
        w_max = float(np.max(throughput[i]))
        rb_iter = range(M) if sign > 0 else reversed(range(M))
        for r in rb_iter:
            g = np.exp(-lam * (w_max - throughput[i, r]))
            theta = 2.0 * np.arccos(np.sqrt(np.clip(g, 0.0, 1.0)))
            if theta == 0.0:
                continue
            _mask_pair(qc, lsb, msb, r)
            qc.mcx([lsb, msb], match_anc)
            qc.cry(sign * theta, match_anc, cost[i])
            qc.mcx([lsb, msb], match_anc)
            _mask_pair(qc, lsb, msb, r)


def feasibility_flags(qc, assign, anc_state, rb_viol, cnt, match_anc, ge, anc_ic,
                      N, M, W):
    for i in range(N):
        lsb, msb = _pair(assign, i)
        qc.mcx([lsb, msb], anc_state[i])
    qc.barrier()

    n_cnt = len(cnt)
    for r in range(M):
        for i in range(N):
            lsb, msb = _pair(assign, i)
            _mask_pair(qc, lsb, msb, r)
            qc.mcx([lsb, msb], match_anc)
            controlled_add(qc, match_anc, cnt, 1)
            qc.mcx([lsb, msb], match_anc)
            _mask_pair(qc, lsb, msb, r)

        cmp = IntegerComparator(n_cnt, W[r] + 1, geq=True)
        cmp_qubits = list(cnt)[::-1] + [ge] + list(anc_ic[:cmp.num_qubits - n_cnt - 1])
        qc.compose(cmp, cmp_qubits, inplace=True)
        qc.cx(ge, rb_viol[r])
        qc.compose(cmp.inverse(), cmp_qubits, inplace=True)

        for i in reversed(range(N)):
            lsb, msb = _pair(assign, i)
            _mask_pair(qc, lsb, msb, r)
            qc.mcx([lsb, msb], match_anc)
            controlled_sub(qc, match_anc, cnt, 1)
            qc.mcx([lsb, msb], match_anc)
            _mask_pair(qc, lsb, msb, r)
    qc.barrier()


def build_sampler(throughput, W=None, k=1, beta=BETA, lam=None, measure=True):
    throughput = np.asarray(throughput, dtype=float)
    if lam is None:
        lam = beta / utility_scale(throughput)
    N, M = throughput.shape
    assert M <= 3, "2-bit encoding supports up to 3 RBs (codes 00/01/10)"
    if W is None:
        W = [1] * M

    n_state = 2 * N
    n_cnt = max(1, ceil(log2(N + 1)))
    n_anc_ic = IntegerComparator(n_cnt, 1, geq=True).num_qubits - n_cnt - 1

    assign    = QuantumRegister(n_state, "assign")
    cost      = QuantumRegister(N, "cost")
    anc_state = QuantumRegister(N, "anc_state")
    rb_viol   = QuantumRegister(M, "rb_viol")
    cnt       = QuantumRegister(n_cnt, "cnt")
    match_anc = QuantumRegister(1, "match_anc")
    ge        = QuantumRegister(1, "ge")
    anc_ic    = QuantumRegister(max(1, n_anc_ic), "anc_ic")
    sf        = QuantumRegister(1, "sf")
    regs = [assign, cost, anc_state, rb_viol, cnt, match_anc, ge, anc_ic, sf]
    if measure:
        regs.append(ClassicalRegister(n_state + N, "c"))
    qc = QuantumCircuit(*regs, name="intra_sampler")

    def prep(inverse=False):
        if inverse:
            utility_rotation(qc, assign, cost, match_anc[0], throughput,
                                   lam, sign=-1)
            qc.h(assign)
        else:
            qc.h(assign)
            utility_rotation(qc, assign, cost, match_anc[0], throughput,
                                   lam, sign=+1)

    def mark():
        conds = list(cost) + list(anc_state) + list(rb_viol)
        qc.x(conds)
        qc.mcx(conds, sf[0])
        qc.x(conds)

    qc.x(sf); qc.h(sf)
    prep()
    qc.barrier()
    for _ in range(k):
        feasibility_flags(qc, assign, anc_state, rb_viol, cnt, match_anc[0],
                          ge[0], anc_ic, N, M, W)
        mark()
        feasibility_flags(qc, assign, anc_state, rb_viol, cnt, match_anc[0],
                          ge[0], anc_ic, N, M, W)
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
        qc.measure(list(assign) + list(cost), range(n_state + N))

    meta = dict(n_assign=n_state, n_cost=N, lam=float(lam), k=int(k),
                N=N, M=M, W=list(W))
    return qc, meta
