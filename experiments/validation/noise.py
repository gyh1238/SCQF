import argparse
import time

import numpy as np
from qiskit import transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error

from scqf.circuit import inter as inter
from scqf.circuit import intra as intra
from experiments.validation.rotation import gibbs, tvd

SHOTS = 10_000
BACKEND = "FakeSherbrooke"
BASIS = ["cx", "rz", "sx", "x"]


def routing_cost(qc, backend_name=BACKEND):
    from qiskit_ibm_runtime import fake_provider
    backend = getattr(fake_provider, backend_name)()

    flat = transpile(qc, basis_gates=BASIS, optimization_level=1)
    routed = transpile(qc, backend=backend, optimization_level=1,
                       seed_transpiler=7)

    def n2q(c):
        return sum(v for g, v in c.count_ops().items()
                   if g in ("cx", "ecr", "cz"))

    return dict(flat_2q=n2q(flat), routed_2q=n2q(routed),
                flat_depth=flat.depth(), routed_depth=routed.depth(),
                factor=n2q(routed) / max(n2q(flat), 1),
                device=backend_name,
                device_qubits=getattr(backend, "num_qubits", None))


def depolarizing(p2, p1=None, p_ro=None):
    p1 = p2 / 10.0 if p1 is None else p1
    p_ro = p2 / 5.0 if p_ro is None else p_ro
    m = NoiseModel(basis_gates=BASIS)
    if p1 > 0:
        m.add_all_qubit_quantum_error(depolarizing_error(p1, 1), ["sx", "x"])
    if p2 > 0:
        m.add_all_qubit_quantum_error(depolarizing_error(p2, 2), ["cx"])
    if p_ro > 0:
        m.add_all_qubit_readout_error([[1 - p_ro, p_ro], [p_ro, 1 - p_ro]])
    return m


def device_rates(backend_name=BACKEND):
    from qiskit_ibm_runtime import fake_provider
    target = getattr(fake_provider, backend_name)().target

    def median(names):
        vals = []
        for n in names:
            if n not in target:
                continue
            vals += [p.error for p in target[n].values()
                     if p is not None and p.error is not None and p.error > 0]
        return float(np.median(vals)) if vals else 0.0

    return median(["ecr", "cz", "cx"]), median(["sx", "x"]), median(["measure"])


def noisy_law(qc, meta, feasible, noise, shots, seed=11):
    tqc = transpile(qc, basis_gates=BASIS, optimization_level=1)
    sim = AerSimulator(noise_model=noise)
    counts = sim.run(tqc, shots=shots, seed_simulator=seed).result().get_counts()
    return law_from_counts(counts, meta, feasible)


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


INTER_UTILITY = np.array([[6.01, 3.97],
                          [1.10, 8.36],
                          [6.88, 2.21],
                          [2.85, 9.11]])


def inter_case(w=(1, 1, 1, 1), cap=2, k=1):
    w = list(w)
    u = INTER_UTILITY[:len(w)]
    qc, meta = inter.build_sampler(u, w, cap, k=k)
    feas = {"".join(str(b) for b in reversed(bits)): s
            for bits, s in inter.enumerate_feasible(u, w, cap)}
    return qc, meta, feas


def cases(k=1):
    qc_i, meta_i, feas_i = inter_case(k=k)

    throughput = np.array([[0.42, 0.90, 0.31],
                           [0.71, 0.62, 0.18],
                           [0.83, 0.11, 0.49]])
    W = [1, 1, 1]
    qc_r, meta_r = intra.build_sampler(throughput, W=W, k=k)
    feas_r = {}
    for codes, s in intra.enumerate_feasible(throughput, W):
        b = "".join(f"{c & 1}{(c >> 1) & 1}" for c in codes)
        feas_r[b[::-1]] = s

    return [("inter-cell, 4 UE x 2 AP", qc_i, meta_i, feas_i),
            ("intra-cell, 3 node x 3 RB", qc_r, meta_r, feas_r)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shots", type=int, default=SHOTS)
    ap.add_argument("--backend", default=BACKEND)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--sweep", action="store_true",
                    help="also sweep the two-qubit error rate")
    ap.add_argument("--only", choices=("inter", "intra"),
                    help="run one case (the intra circuit is much the slower)")
    a = ap.parse_args()

    p2, p1, ro = device_rates(a.backend)
    print("=" * 78)
    print(f"  Zone sampler, {a.shots:,} shots, k={a.k}")
    print(f"  {a.backend} median rates: 2q {p2:.2e}, 1q {p1:.2e}, "
          f"readout {ro:.2e}")
    print("=" * 78, flush=True)

    todo = [c for c in cases(a.k)
            if not a.only or c[0].startswith(a.only)]
    for name, qc, meta, feas in todo:
        rc = routing_cost(qc, a.backend)
        print()
        print(f"{name}   |F| = {len(feas)}   lambda = {meta['lam']:.4f}   "
              f"{qc.num_qubits} qubits")
        print(f"  lattice cost, transpile only: {rc['flat_2q']} -> "
              f"{rc['routed_2q']} two-qubit gates ({rc['factor']:.1f}x) on "
              f"{rc['device']} ({rc['device_qubits']} qubits), depth "
              f"{rc['flat_depth']} -> {rc['routed_depth']}")
        print(f"  {'':<24}{'accept':>9}{'discard':>9}"
              f"{'TVD to exp[lam J]':>20}{'infeas':>8}", flush=True)

        rows = [("noise-free", None),
                (f"{a.backend} rates", depolarizing(p2, p1, ro))]
        if a.sweep:
            rows += [(f"depolarizing p2={q:.0e}", depolarizing(q))
                     for q in (1e-4, 1e-3, 1e-2)]

        base = None
        for tag, model in rows:
            t = time.time()
            r = noisy_law(qc, meta, feas, model, a.shots)
            share = "" if base is None else \
                f"   {100 * r['accept'] / base:.0f}% of noise-free"
            if base is None:
                base = r["accept"]
            print(f"  {tag:<24}{r['accept']:>9.3f}{r['discard']:>9.3f}"
                  f"{r['tvd']:>20.3f}{r['infeas']:>8.4f}"
                  f"   [{time.time() - t:.0f}s]{share}", flush=True)


if __name__ == "__main__":
    main()
