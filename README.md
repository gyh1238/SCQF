<div align="center">

# SCQF

### Scaling Network Management through Reusable Quantum Computation and Distributed Coordination

*A **reusable quantum circuit structure** for heterogeneous network assignment tasks, which checks the
original constraints directly and loads real-valued utilities without discretization, combined with
**distributed coordination** that reconciles zone-level quantum outputs into a consistent
network-wide assignment.*

</div>

> **Paper.** Yong Hun Jang, Hong Ki Kim, and Sang Hyun Lee,
> *"Scaling Network Management through Reusable Quantum Computation and Distributed Coordination."*
> Submitted to *IEEE Transactions on Network Science and Engineering*.

<div align="center">
<img src="figures/fig3.png" width="85%" alt="Quantum assignment structure">

***Fig. 3.** Quantum assignment structure: preparation, utility rotation, feasibility oracle,
amplitude amplification and measurement.*
</div>

This repository holds the code behind the paper: the zone-local quantum circuits and their exact
validation, runs on physical quantum processors (IBM Quantum and IonQ), the distributed coordination
protocol, and the digital twin and region-scale experiments that produce the evaluation figures.
Every figure of the paper is in [`figures/`](figures) and reproduced below.

---

## 1. Overview

User association, radio resource allocation, scheduling, offloading and slicing differ in their
objectives and constraints, but they share one structure: network nodes are matched to resources
under capacity limits. Penalty-based quantum formulations change the objective and do not guarantee
feasibility, and oracles that enumerate configurations grow with the number of configurations. No
single circuit fits a whole network on present hardware.

**SCQF** treats every such task as one assignment model and solves it zone by zone:

1. **A unified quantum computation structure.** Index encoding puts every candidate combination of a
   zone in superposition. Controlled rotations load real-valued utilities as amplitudes, with no
   objective register and no discretization. A QFT-based oracle accumulates resource use, compares
   it with each capacity and marks the feasible states. Amplitude amplification raises the
   acceptance probability and leaves the accepted distribution unchanged, so each accepted sample is
   a feasible assignment drawn with probability $\propto \exp[\lambda J_z]$.
2. **Distributed coordination.** The network is partitioned into zones that each fit a two-qubit gate
   budget. Zones sample independently. Classical coordination fixes the shared boundary UEs one at a
   time, most confident first, re-conditions the remaining samples after each decision, and
   re-samples a zone only when its effective sample size runs low. Each zone then keeps its best
   consistent sample, which yields a network-wide assignment that satisfies the original constraints.
3. **Validation across three levels.** Exact statevector simulation, noisy simulation and runs on
   physical quantum processors check the circuit. A map-based digital twin and region-scale sweeps up
   to 162 UEs evaluate the coordination.

---

## 2. Assignment model

<div align="center">
<img src="figures/fig1.png" width="60%" alt="Assignment structures for wireless network management">

***Fig. 1.** Assignment structures for wireless network management.*
</div>

Assigning item $i$ to candidate $j$ contributes utility $u_{i,j}$ and consumes $c_{i,j}$ units of the
capacity $W_j$. In inter-cell association the items are UEs and the candidates are APs, with
$c_{i,j}=d_i$. In intra-cell allocation the candidates are RBs, with $c_{i,j}=1$. The joint problem
uses candidates $j=(a,r)$ that load AP $a$ and RB $r$ at once.

<div align="center">
<img src="figures/fig2.png" width="80%" alt="Quantum search representation of candidate assignments">

***Fig. 2.** Quantum search representation of candidate assignments with constraint feasibility
evaluation and measurement probabilities.*
</div>

---

## 3. Quantum assignment algorithm

The zone circuit follows the structure of Fig. 3 at the top of this page.

| Stage | What it does | Figure | Code |
|---|---|---|---|
| Preparation $\mathcal P_z$ | $H^{\otimes Q_z}$ over candidate indices, $\lceil\log_2\lvert C_i\rvert\rceil$ qubits per UE | Fig. 4 | `scqf/circuit/` |
| Utility rotation $\Theta_z$ | $R_y(\theta_{i,j})$ with $\theta_{i,j}=2\arccos\sqrt{g_{i,j}}$ and $g_{i,j}=e^{-\lambda(u_i^{\max}-u_{i,j})}$ | Fig. 5 | `scqf/circuit/` |
| Oracle $\mathcal O_z$ | QFT adder accumulates load, subtracts $W+1$, the sign bit flags feasibility, and a superflag combines the validity, AP and RB flags | Fig. 6 | `scqf/circuit/` |
| Amplification $\mathcal G_z$ | $\mathcal D_z\mathcal O_z$ applied $k$ times, with acceptance $P_z(k)=\sin^2[(2k+1)\arcsin\sqrt{\mu_z}]$ | Fig. 7 | `scqf/circuit/` |
| Acceptance test | keep a shot only if every utility qubit reads 0 and the decoded assignment is feasible | Fig. 7 | `experiments/validation/noise.py` |

<table>
<tr>
<td width="50%"><img src="figures/fig4.png" alt="Index encoding"><br><em><b>Fig. 4.</b> Index encoding and assignment-state preparation.</em></td>
<td width="50%"><img src="figures/fig5.png" alt="Utility rotation"><br><em><b>Fig. 5.</b> Utility weight mapping and quantum implementation.</em></td>
</tr>
<tr>
<td width="50%"><img src="figures/fig6.png" alt="Capacity oracle"><br><em><b>Fig. 6.</b> Quantum evaluation of a capacity constraint with the superflag.</em></td>
<td width="50%"><img src="figures/fig7.png" alt="Amplification"><br><em><b>Fig. 7.</b> One amplification round, the acceptance test, and invariance of the accepted distribution.</em></td>
</tr>
</table>

Two circuits are provided. `scqf/circuit/inter.py` selects the AP, with one bit per UE and a QFT rate
accumulator. `scqf/circuit/intra.py` selects the RB, with two bits per node, a QFT occupancy counter
and validity flags.

### Coordination of zone outputs

Each zone $z$ returns $K_z$ accepted samples, and coordination operates on the boundary UEs alone
(`scqf/coordination/`):

- **Reweighting.** A zone samples at the largest $\lambda_z\le\lambda$ that keeps the expected
  executions $K_z/P_z(k)$ within $10^4$. Importance weights $\propto e^{(\lambda-\lambda_z)J_z}$
  restore the common $\lambda$.
- **Beliefs.** Each boundary UE has a marginal $\hat p_{z,i}(j)$ in each of its zones, with smoothing
  $\alpha$, and a belief $b_{i,j}\propto\prod_{z\ni i}\hat p_{z,i}(j)$.
- **Sequential conditioning.** The most confident unresolved UE is fixed to the best candidate that
  has support in every zone containing it. Disagreeing samples are removed, and the beliefs of the
  remaining UEs are recomputed.
- **Selective resampling.** A zone is re-executed, with earlier decisions fixed, only when its
  effective sample size $(\sum w)^2/\sum w^2$ falls below $K_{\min}$.

---

## 4. Repository layout

```
SCQF/
├── scqf/                     the method
│   ├── network/              instance generator, campus geography, 3GPP UMi channel,
│   │                         zone partitioning, two-qubit gate cost, centralized optimum
│   ├── circuit/              inter-cell and intra-cell zone circuits
│   └── coordination/         zone-local sampler and distributed coordination
├── experiments/
│   ├── validation/           exact statevector checks and calibrated noise models
│   ├── hardware/             IBM Quantum, IonQ and Amazon Braket runs
│   │   └── runs/             one JSON per job: job ID, circuit, raw counts, metrics
│   └── evaluation/           Figs. 8-10 and the numbers quoted in the evaluation
│       └── cache/            cached sweeps behind Fig. 8(c3) and Fig. 10
├── data/                     campus basemap, placement masks, base-station sites
└── figures/                  Figs. 1-10 (PNG; Figs. 8-10 also PDF and EPS)
```

| Component | Paper | What it is | Simulated or measured |
|---|---|---|---|
| `scqf/circuit`, `experiments/validation/rotation.py`, `sampler.py` | §IV, §V-B | The circuits and their exact checks against $\exp[\lambda J_z]$ | Exact statevector |
| `experiments/validation/noise.py` | §V-B | The same circuits under calibrated device noise | Simulated |
| `experiments/hardware/` | §V-B, Table II | Runs on ibm_boston, ibm_kingston, IonQ Forte-1 and Forte Enterprise | **Measured** |
| `scqf/coordination`, `experiments/evaluation/snapshot.py` | §V-A, §V-C, Fig. 8 | Campus digital twin and boundary coordination | Simulated |
| `experiments/evaluation/latency.py` | §V-D, Fig. 9 | Modeled logical latency against a classical $\rho N_z^3$ reference | Closed-form model |
| `experiments/evaluation/scaling.py`, `budget.py` | §V-E, Fig. 10 | Region-scale sweep at fixed density | Simulated |

A zone of the campus instance is too large to simulate or run on present hardware.
`experiments/validation/sampler.py` shows that the classical sampler in `scqf/coordination/zone.py`
reproduces the accepted branch of the circuit exactly, and the network-scale experiments draw from
that sampler. The expected number of quantum executions is still counted as $K_z/P_z(k)$.

---

## 5. Evaluation

### 5.1 Campus digital twin and coordination (Fig. 8)

<div align="center">
<img src="figures/fig8.png" width="95%" alt="Fig. 8">

***Fig. 8.** Zone partitioning and distributed coordination in the campus digital twin: (a) network
deployment and zone partitioning, (b) zone-local assignment distributions, (c) resource dependencies
and the effect of sequential conditioning, and (d) boundary assignment and selective resampling.*
</div>

The twin covers a 1.5 km × 1.5 km area around Korea University, with APs on public base-station
sites and coverage from the UMi Street Canyon model of 3GPP TR 38.901. Twenty-five APs and 50 UEs
form 13 zones under a budget of 2,000 two-qubit gates per zone oracle, with 16 boundary UEs.

- **(b)** Zones Z3 (3 APs, 7 UEs, 72 feasible assignments) and Z5 (2 APs, 7 UEs, 48 feasible
  assignments) are sampled with $K_z=200$. Their TVD to the theoretical distribution is **0.216** and
  **0.143**.
- **(c)** UEs 6 and 25 can each use RB72 in Z3, but not together. The product of their marginals
  puts 0.17 on that infeasible pair, while the joint samples contain none. Sequential conditioning
  keeps this dependency and raises utility by **1.2 pp** on average over a one-pass baseline.
- **(d)** Boundary UEs are fixed in decreasing order of confidence, with two re-sampling events.

### 5.2 Quantum processors (Table II)

| Circuit | Acceptance $k=0$ / $k=1$ | TVD $k=0$ / $k=1$ | $P(\mathrm{opt})$ $k=0$ / $k=1$ |
|---|---|---|---|
| 3 UEs, IBM | 0.298 / **0.337** | 0.038 / 0.106 | 0.425 / 0.373 |
| 4 UEs $(1,2,1,2)$, IBM | 0.138 / 0.125 | 0.049 / 0.159 | 0.436 / 0.299 |
| 4 UEs $(7,11,5,13)$, IBM | 0.139 / 0.036 | 0.028 / 0.248 | 0.431 / 0.222 |
| 4 UEs, unit, IBM | 0.107 / 0.050 | 0.015 / 0.302 | 0.630 / 0.331 |
| 4 UEs $(1,2,1,2)$, IonQ | 0.122 / 0.099 | 0.123 / 0.257 | 0.443 / 0.240 |

Without amplification, both platforms reproduce the noise-free distribution: optimality is 43.6% on
IBM and 44.3% on IonQ, against 44.4% noise-free. One amplification round raises acceptance only for
the smallest circuit (364 routed two-qubit gates). Even at 1,868 routed gates, every measured
distribution stays closer to the theory than the fully depolarized reference: optimality 0.222
against 0.167. The acceptance test discards every infeasible outcome, so hardware errors cost
efficiency and accuracy but never feasibility.

### 5.3 Circuit cost and latency (Fig. 9)

<div align="center">
<img src="figures/fig9.png" width="55%" alt="Fig. 9">

***Fig. 9.** Modeled latency of one zone-oracle pass against zone size.*
</div>

Depth and two-qubit count scale as $O(D_z(l_{\max,z}+Q_z^{\mathrm{cnt}})+\lvert\mathcal M_z\rvert Q_z^{\mathrm{cnt}})$,
which is linear in the number of UEs for bounded candidate degree and counter width. At 12.5 ns per
logical layer, the oracle crosses a classical $0.398N_z^3$ ns reference at $N_z=31.1$ (serial) and
$17.8$ (parallel, $R_{\mathrm{cnt}}=4$), against 36.6 for GAS and 42.2 for QTG.

### 5.4 Region scale (Fig. 10)

<div align="center">
<img src="figures/fig10.png" width="45%" alt="Fig. 10">

***Fig. 10.** Scaling of circuit complexity, coordination traffic, and solution utility with network
region size.*
</div>

The sweep covers seven region sizes at fixed density and 40 instances, from 18 to 162 UEs:

- **Circuit size stays bounded.** The whole-region circuit grows 16-fold, while the largest zone
  stays within the 2,000-gate budget (38-43 qubits per zone, against 828 for the whole region).
- **Traffic per zone stays flat.** Aggregate traffic grows with the number of zones, while traffic
  per zone changes by a factor of 1.06. Every instance completes on the first coordination attempt.
- **Quality holds.** Mean utility stays close to **99% of $J^\star$** over a ninefold growth in UEs,
  and every assignment satisfies the original constraints.
- **Execution budget is capped.** Capping executions per zone at $10^4$, down from $2.84\times10^7$,
  costs at most 0.74% utility.

---

## 6. Running

All commands run from the repository root.

```bash
pip install -r requirements.txt

python -m experiments.validation.rotation      # utility rotation against exp[lambda J]
python -m experiments.validation.sampler       # classical sampler against the circuit
python -m experiments.validation.noise         # circuits under the FakeSherbrooke noise model
python -m experiments.evaluation.snapshot      # Fig. 8
python -m experiments.evaluation.latency       # Fig. 9
python -m experiments.evaluation.scaling       # Fig. 10 (--recollect reruns the sweep)
python -m experiments.evaluation.budget        # execution budget against utility
python -m experiments.evaluation.numbers       # numbers quoted in Sec. V
```

Figures are written to `figures/`. Delete a file in `experiments/evaluation/cache/` to recompute it.

### Quantum hardware

```bash
python -m experiments.hardware.ibm --dry-run --only inter --k 1
python -m experiments.hardware.ibm --backend ibm_boston --only inter --demands 1,2,1,2 --cap 4 --k 1
python -m experiments.hardware.ibm --job <job_id>
python -m experiments.hardware.ionq --noise-model forte-enterprise-1 --shots 2000 \
    --only inter --demands 1,2,1,2 --cap 4 --k 1
python -m experiments.hardware.braket --dry-run --shots 500 --only inter --demands 1,2,1,2 --cap 4 --k 0
```

IonQ and Braket QPU submissions require `--confirm-qpu`. Every finished job is saved to
`experiments/hardware/runs/` and scored with the same function as the simulations.

> Credentials are not included. IBM Quantum uses a saved `QiskitRuntimeService` account, IonQ the
> `IONQ_API_KEY` environment variable, and Amazon Braket the standard AWS credential chain.

---

## 7. Glossary

| Term | Meaning |
|---|---|
| **UE / AP / RB** | User equipment / access point / resource block |
| **Zone** | Group of APs whose oracle fits the two-qubit gate budget; the unit of quantum execution |
| **Boundary UE** | UE with candidates in more than one zone |
| **$\lambda$, $\lambda_z$** | Common inverse temperature ($1.5/\bar u$), and the per-zone value used for sampling |
| **$K_z$, $K_{\min}$** | Accepted samples per zone (200), and the effective-sample-size threshold for resampling (25) |
| **$\mu_z$, $P_z(k)$** | Acceptance probability without amplification, and after $k$ rounds |
| **Superflag** | Qubit that is 1 only if the validity, AP-capacity and RB-capacity flags all hold |
| **TVD** | Total variation distance between sampled and theoretical distributions |
| **$J^\star$** | Centralized optimum from a MILP solved with HiGHS |
| **GAS / QTG** | Grover adaptive search / quantum tree generator |

---

## 8. Citation

```bibtex
@article{jang2026scqf,
  title  = {Scaling Network Management through Reusable Quantum Computation
            and Distributed Coordination},
  author = {Jang, Yong Hun and Kim, Hong Ki and Lee, Sang Hyun},
  year   = {2026},
  note   = {Submitted to IEEE Transactions on Network Science and Engineering}
}
```
