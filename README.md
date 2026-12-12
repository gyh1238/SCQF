<div align="center">

# SCQF

### Scaling Network Management through Reusable Quantum Computation and Distributed Coordination

*One **quantum circuit structure** for heterogeneous assignment tasks, which checks the original
constraints directly and loads real-valued utilities without discretization. **Distributed
coordination** combines zone-sized circuits into one network-wide assignment that satisfies
every constraint and reaches **about 99% of the centralized optimum** for networks with more than a
hundred nodes.*

</div>

> **Paper.** Yong Hun Jang, Hong Ki Kim, and Sang Hyun Lee,
> *"Scaling Network Management through Reusable Quantum Computation and Distributed Coordination."*
> Submitted.
>
> **Predecessor.** [CQF](https://github.com/gyh1238/CQF): *A unified quantum framework for assignment
> optimization in network administration*, IEEE Commun. Mag., 2025.

<div align="center">
<img src="quantum_transaction/revision_261026/fig8.png" width="95%" alt="Zone partitioning and coordination on the campus digital twin">

*Zone partitioning and distributed coordination in the campus digital twin (Fig. 8): 25 APs on
registered base-station sites, 50 UEs, 13 zones under a 2,000 two-qubit-gate budget per zone oracle,
and 16 boundary UEs reconciled into one feasible assignment.*
</div>

This repository holds the code behind the paper. It covers the **zone-local quantum circuits** and
their exact certification, **runs on physical quantum processors** (IBM Quantum and IonQ), the
**distributed coordination protocol**, and the **digital twin and region-scale sweeps** that produce
the evaluation figures.

Five documents hold the detail:

- **[`quantum_transaction/README_figs.md`](quantum_transaction/README_figs.md)** lists every module by
  the question it answers, and the commands that regenerate each Sec. V result.
- **[`quantum_transaction/fig/README.md`](quantum_transaction/fig/README.md)** covers each figure:
  what every panel plots, the meaning of every symbol, and how the campus instance is built.
- **[`quantum_transaction/HW_RUNS.md`](quantum_transaction/HW_RUNS.md)** records every
  quantum-processor execution, with its job ID, settings and scored metrics.
- **[`quantum_transaction/ENCODING_NOTES.md`](quantum_transaction/ENCODING_NOTES.md)** explains what
  the assignment qubits hold and what it costs to widen them.
- **[`quantum_transaction/fig/complexity/QTG_Assignment_Complexity.md`](quantum_transaction/fig/complexity/QTG_Assignment_Complexity.md)**
  derives the circuit cost model and compares it with GAS and QTG.

---

## 1. Overview

User association, radio resource allocation, scheduling, offloading and slicing differ in their
objectives and constraints, but they share one structure: network nodes are matched to resources
under capacity limits. Quantum methods for these problems have mostly been developed on small
instances. Penalty-based formulations (QUBO, QAOA, annealing) change the objective and do not
guarantee feasibility. Enumeration oracles check constraints exactly but grow with the number of
configurations, and no single circuit fits a whole network on present hardware.

**SCQF** treats every such task as one assignment model and solves it zone by zone. Its
contributions:

1. **A unified quantum computation structure.** Index encoding replaces one-hot encoding and puts
   every candidate combination of a zone in superposition. Controlled rotations load real-valued
   utilities as amplitudes, with no objective register and no discretization. A QFT-based oracle
   accumulates resource use, compares it with each capacity and marks the feasible states, without
   penalty terms or enumerated configurations. Amplitude amplification then raises the acceptance
   probability and leaves the accepted distribution unchanged, so each accepted sample is a feasible
   assignment drawn with probability $\propto \exp[\lambda J_z]$.
2. **Distributed coordination.** The network is partitioned into zones that each fit a two-qubit
   gate budget. Zones sample independently, and classical coordination fixes the shared boundary
   UEs one at a time, most confident first. After each decision the remaining samples are
   re-conditioned, and a zone is re-sampled only when its effective sample size runs low. Every zone
   then keeps its best consistent sample, which yields a network-wide assignment that satisfies the
   original constraints.
3. **Validation across three levels.** The algorithm is checked by exact statevector simulation,
   noisy simulation and runs on physical quantum processors. Coordination is evaluated on a
   map-based digital twin and on region-scale sweeps up to 162 UEs.

---

## 2. Architecture

### 2.1 The zone-local circuit

<div align="center">
<img src="quantum_transaction/revision_261026/fig3.png" width="85%" alt="Quantum assignment structure">

*Quantum assignment structure (Fig. 3): preparation $\mathcal P_z$, then $k$ rounds of oracle
$\mathcal O_z$ and diffusion $\mathcal D_z$, then measurement.*
</div>

| Stage | What it does | Paper | Code |
|---|---|---|---|
| Preparation | $H^{\otimes Q_z}$ over candidate indices, $\lceil\log_2\lvert C_i\rvert\rceil$ qubits per UE | Fig. 4 | `circuit_inter.py`, `circuit_intra.py` |
| Utility rotation | $R_y(\theta_{i,j})$ with $\theta_{i,j}=2\arccos\sqrt{g_{i,j}}$ and $g_{i,j}=e^{-\lambda(u_i^{\max}-u_{i,j})}$ | Fig. 5 | same |
| Oracle | QFT adder accumulates load, subtracts $W+1$, the sign bit flags feasibility, and a superflag combines validity, AP and RB flags | Fig. 6 | same |
| Amplification | $\mathcal G_z=\mathcal D_z\mathcal O_z$ applied $k$ times; acceptance $P_z(k)=\sin^2[(2k+1)\arcsin\sqrt{\mu_z}]$ | Fig. 7 | same |
| Acceptance test | keep a shot only if every utility qubit reads 0 and the decoded assignment is feasible | Fig. 7 | `noise_oracle.law_from_counts` |

Two circuits are released, deliberately kept separate and each readable on its own. **Inter-cell**
association picks the AP, with one bit per UE and a QFT rate accumulator. **Intra-cell** allocation
picks the RB, with two bits per node, a QFT occupancy counter and validity flags.

### 2.2 Coordination of zone outputs

Each zone $z$ returns $K_z$ accepted samples. Only boundary UEs are shared between zones, so
coordination works on them alone:

- **Reweighting.** A zone whose acceptance is too low at the common $\lambda$ samples at the largest
  $\lambda_z\le\lambda$ that keeps the expected executions $K_z/P_z(k)$ within $10^4$. Importance
  weights $\propto e^{(\lambda-\lambda_z)J_z}$ restore the common $\lambda$.
- **Beliefs.** The marginal $\hat p_{z,i}(j)$ of each boundary UE is estimated in each of its zones,
  with smoothing $\alpha$. The belief is $b_{i,j}\propto\prod_{z\ni i}\hat p_{z,i}(j)$.
- **Sequential conditioning.** The most confident unresolved UE is fixed to the best candidate that
  is supported in every zone containing it. Samples that disagree are removed, and the beliefs of the
  remaining UEs are recomputed. This keeps the within-zone resource dependencies that a product of
  marginals would lose.
- **Selective resampling.** A zone is re-executed, with the decisions made so far fixed, only when its
  effective sample size $(\sum w)^2/\sum w^2$ falls below $K_{\min}$.

The implementation is `proto_zone.py` (zone-local distribution and sampler) and
`proto_coordination.py` (beliefs, decimation, withdrawal, resampling).

---

## 3. Repository layout

```
SCQF/
└── quantum_transaction/
    ├── model_*.py            shared model, no circuits: instance generator, campus geography,
    │                         3GPP UMi channel, zone partitioning, gate-cost model, HiGHS optimum
    ├── circuit_*.py          the two released oracles (inter-cell, intra-cell)
    ├── certify_*.py          exact statevector certification of the oracles and of the sampler
    ├── noise_*.py            the same circuits under calibrated device noise models
    ├── hw_oracle.py          IBM Quantum runs (qiskit-ibm-runtime)
    ├── ionq_oracle.py        IonQ runs through the IonQ API
    ├── braket_oracle.py      IonQ runs through Amazon Braket
    ├── hw_runs/              one JSON per hardware job: job ID, circuit, raw counts, metrics
    ├── proto_*.py            zone-local sampler and distributed coordination
    ├── fig_*.py              one script per evaluation figure
    ├── eps_export.py         EPS export with transparency flattened onto white
    ├── backoff_study.py      execution budget against utility loss
    ├── eval_numbers.py       every number Sec. V quotes, printed from the figures' own run
    ├── preview_seeds.py      contact sheets for choosing the snapshot instance
    ├── *_data.npz            cached sweeps behind fig_scaling and the (c3) ablation
    ├── fig/                  generated figures, standalone panels, campus rasters
    │   └── complexity/       latency model of one zone-oracle pass (Fig. 9)
    └── revision_261026/      Figs. 1-10 and Table II as the manuscript carries them
```

| Component | Maps to paper | What it is | Simulated or measured |
|---|---|---|---|
| `circuit_*`, `certify_*` | §IV, §V-B | The oracles and their exact checks against $\exp[\lambda J_z]$ | Exact statevector |
| `noise_*` | §V-B | Same circuits on FakeSherbrooke and other calibrated noise models | Simulated |
| `hw_oracle`, `ionq_oracle`, `braket_oracle`, `hw_runs/` | §V-B, Table II | Runs on ibm_boston, ibm_kingston, IonQ Forte-1 and Forte Enterprise | **Measured** |
| `proto_*`, `fig_snapshot` | §V-A, §V-C, Fig. 8 | Campus digital twin and boundary coordination | Simulated, with the certified sampler |
| `fig/complexity/` | §V-D, Fig. 9 | Modeled logical latency against a classical $\rho N_z^3$ reference | Closed-form model |
| `fig_scaling`, `backoff_study` | §V-E, Fig. 10 | Region-scale sweep at fixed density | Simulated |

**The circuit is certified where it can be simulated exactly, and the protocol is evaluated at scale
on the distribution that certification fixes.** A zone of the campus instance is too large to
simulate or to run on present hardware. `certify_sampler.py` therefore shows that the classical
sampler in `proto_zone.py` reproduces the accepted branch of the circuit, and the network-scale
experiments draw from that sampler. The expected number of quantum executions is still counted as
$K_z/P_z(k)$.

---

## 4. Evaluation

Captions, symbols and the numbers behind every panel are in
[`quantum_transaction/fig/README.md`](quantum_transaction/fig/README.md). The highlights follow.

### 4.1 Zone-local distributions (Fig. 8b)

On the campus digital twin, a 1.5 km × 1.5 km area around Korea University with APs on public
base-station sites, zones Z3 (3 APs, 7 UEs, 72 feasible assignments) and Z5 (2 APs, 7 UEs, 48
feasible assignments) are sampled with $K_z=200$. The TVD from the theoretical distribution is
**0.216** and **0.143**. For comparison, 200 draws from the ideal distribution have a mean TVD of 0.196
and 0.156, so the gap is at the shot-noise level.

### 4.2 Quantum processors (Table II)

| Circuit | Acceptance $k=0$ / $k=1$ | TVD $k=0$ / $k=1$ | $P(\mathrm{opt})$ $k=0$ / $k=1$ |
|---|---|---|---|
| 3 UEs, IBM | 0.298 / **0.337** | 0.038 / 0.106 | 0.425 / 0.373 |
| 4 UEs $(1,2,1,2)$, IBM | 0.138 / 0.125 | 0.049 / 0.159 | 0.436 / 0.299 |
| 4 UEs $(7,11,5,13)$, IBM | 0.139 / 0.036 | 0.028 / 0.248 | 0.431 / 0.222 |
| 4 UEs, unit, IBM | 0.107 / 0.050 | 0.015 / 0.302 | 0.630 / 0.331 |
| 4 UEs $(1,2,1,2)$, IonQ | 0.122 / 0.099 | 0.123 / 0.257 | 0.443 / 0.240 |

Without amplification, both platforms reproduce the noise-free distribution. Optimality is 43.6% on
IBM and 44.3% on IonQ, against 44.4% noise-free. One amplification round raises acceptance only for
the smallest circuit (364 routed two-qubit gates). Even at 1,868 routed gates, every measured
distribution stays closer to the theory than the fully depolarized reference does: optimality 0.222
against 0.167. The acceptance test discards every infeasible outcome, so hardware errors cost
efficiency and accuracy but never feasibility. Per-run detail, including the dynamical-decoupling
ablation, is in [`HW_RUNS.md`](quantum_transaction/HW_RUNS.md).

### 4.3 Boundary coordination (Fig. 8c, 8d)

UEs 6 and 25 can each use RB72 in zone Z3, but not together. The product of their marginals puts
0.17 on that infeasible pair, while the joint samples contain none. Sequential conditioning keeps
this dependency, and over 13 grid instances it raises utility by **1.2 pp** on average over
a one-pass baseline that uses the initial consensus throughout (Fig. 8c3). The 16 boundary UEs of
the snapshot are fixed in decreasing order of confidence, and only two re-sampling events are
needed (Fig. 8d). The final assignment reaches 100.00% of the HiGHS optimum on this instance.

### 4.4 Circuit cost and latency (Fig. 9)

<div align="center">
<img src="quantum_transaction/revision_261026/fig9.png" width="55%" alt="Modeled latency of one zone-oracle pass">
</div>

Depth and two-qubit count scale as $O(D_z(l_{\max,z}+Q_z^{\mathrm{cnt}})+\lvert\mathcal M_z\rvert Q_z^{\mathrm{cnt}})$,
which is linear in the number of UEs for bounded candidate degree and counter width. Direct utility
rotations remove the objective register that GAS and QTG need. At 12.5 ns per logical layer, the
oracle crosses a classical $0.398N_z^3$ ns reference at $N_z=31.1$ (serial) and $17.8$ (parallel,
$R_{\mathrm{cnt}}=4$), against 36.6 for GAS and 42.2 for QTG. The figure excludes repeated executions,
measurement and coordination.

### 4.5 Region scale (Fig. 10)

<div align="center">
<img src="quantum_transaction/revision_261026/fig10.png" width="45%" alt="Scaling with region size">
</div>

The sweep covers seven region sizes at fixed density and 40 feasible instances, from 18 to 162 UEs
and 5 to 45 zones:

- **Circuit size stays bounded.** The whole-region circuit grows 16-fold, while the largest zone
  stays within the 2,000-gate budget (38-43 qubits per zone, against 828 for the whole region).
- **Traffic per zone stays flat.** Aggregate traffic grows with the number of zones, while traffic
  per zone changes by a factor of only 1.06. Mean resampling stays below one per zone, and every
  instance completes on the first coordination attempt.
- **Quality holds.** Mean utility stays close to **99% of $J^\star$** over a ninefold growth in UEs,
  and every assignment satisfies the original constraints.
- **Execution budget is capped.** Capping executions per zone at $10^4$, down from a worst case of
  $2.84\times10^7$, costs at most 0.74% utility (`backoff_study.py`).

---

## 5. Running on quantum hardware

```bash
cd quantum_transaction
python hw_oracle.py  --dry-run                        # transpile only, no QPU
python hw_oracle.py  --backend ibm_kingston --only inter --k 1
python hw_oracle.py  --job <job_id>                   # re-score a finished job
python ionq_oracle.py --noise-model forte-enterprise-1 --shots 2000 \
    --only inter --demands 1,2,1,2 --cap 4 --k 1      # IonQ cloud simulator
python braket_oracle.py --dry-run --only inter --demands 1,2,1,2 --cap 4 --k 0
```

IonQ and Braket QPU submissions require an explicit `--confirm-qpu`, since they are billed per shot. Every finished job is written to `hw_runs/` and
scored by the same `noise_oracle.law_from_counts` that scores the simulations, so a hardware row and
a simulated row can be compared directly.

> Credentials are **not** bundled. IBM Quantum uses a saved `QiskitRuntimeService` account, IonQ the
> `IONQ_API_KEY` environment variable, and Amazon Braket the standard AWS credential chain.

---

## 6. Reproducing the evaluation

```bash
pip install numpy scipy matplotlib pillow qiskit qiskit-aer
# hardware and calibrated noise models only:
pip install qiskit-ibm-runtime qiskit-ionq amazon-braket-sdk qiskit-braket-provider requests

cd quantum_transaction
python certify_rotation.py            # V-B: does the oracle realize exp[lambda J]?
python certify_sampler.py             # V-B: the classical sampler is the circuit's accepted branch
python noise_oracle.py                # V-B: the same sampler on a calibrated noise model
python fig_snapshot.py                # Fig. 8 (about 1.5 min)
python fig/complexity/plot_qtg_assignment_runtime.py   # Fig. 9
python fig_scaling.py                 # Fig. 10 from the cache; --recollect to rerun the sweep
python backoff_study.py               # execution budget against utility
python eval_numbers.py                # every number Sec. V quotes
```

The figure scripts write PDF, PNG and EPS to `fig/`. `fig_scaling.py` caches its sweep in
`scaling_data.npz`, and `fig_snapshot.py` caches its ablation in `ablation_data.npz`; delete a cache
to recompute it. `proto_zone.K_ROUNDS` sets the number of amplification rounds $k$ (1, as in the
paper), and changing it invalidates both caches.

---

## 7. Glossary

| Term | Meaning |
|---|---|
| **UE / AP / RB** | User equipment / access point / resource block |
| **Zone** | Group of APs whose oracle fits the two-qubit gate budget; the unit of quantum execution |
| **Boundary UE** | UE with candidates in more than one zone; the only state that coordination reconciles |
| **$\lambda$, $\lambda_z$** | Common inverse temperature ($1.5/\bar u$), and the per-zone value actually sampled at |
| **$K_z$, $K_{\min}$** | Accepted samples per zone (200), and the effective-sample-size threshold for resampling (25) |
| **$\mu_z$, $P_z(k)$** | Acceptance probability without amplification, and after $k$ rounds |
| **Superflag** | Single qubit that is 1 only if validity, AP-capacity and RB-capacity flags all hold |
| **TVD** | Total variation distance between sampled and theoretical distributions over feasible assignments |
| **$J^\star$** | Centralized optimum from a MILP solved with HiGHS |
| **GAS / QTG** | Grover adaptive search / quantum tree generator, the structured-oracle baselines |

---

## 8. Citation

```bibtex
@article{jang2026scqf,
  title  = {Scaling Network Management through Reusable Quantum Computation
            and Distributed Coordination},
  author = {Jang, Yong Hun and Kim, Hong Ki and Lee, Sang Hyun},
  year   = {2026},
  note   = {Submitted. Update with final venue details.}
}
```

Questions: please open an issue.
