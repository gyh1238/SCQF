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
<img src="figures/overview.png" width="62%" alt="Campus network split into zones">

*A campus network of 25 access points and 50 users, split into 13 zones that are each small enough for
one quantum circuit. Most users belong to a single zone; the users drawn as rings can be served by
access points in two zones, and they are the only part of the problem the zones have to agree on.*
</div>

This repository holds the code behind the paper: the quantum circuits that solve one zone, their
validation in simulation and on quantum processors from IBM and IonQ, the coordination that joins the
zones, and the campus and large-network experiments. Every figure of the paper is in
[`figures/`](figures) and reproduced below.

---

## 1. Overview

Many network management tasks, such as connecting users to access points, giving them radio
resources, scheduling or placing services, have the same shape: each user picks one of a few
candidates, every pick earns some benefit, and each candidate can serve only so much. The goal is
the set of picks with the largest total benefit that breaks no capacity limit.

Quantum search can look at all combinations of picks at once, but existing quantum methods either
fold the limits into the objective as penalties, which no longer guarantees a valid answer, or list
whole configurations, which grows too fast. And no single circuit for a whole network fits on present
hardware.

**SCQF** answers both problems:

1. **One circuit design for many tasks.** A user's pick is stored as a short index, so a few qubits
   hold all of a user's candidates. The benefit of each pick is written into the amplitudes by
   rotations, without rounding it to a fixed number of levels. A checking circuit adds up how much
   each candidate is loaded, compares the total with its capacity and marks only the combinations
   that respect every limit. Amplitude amplification makes valid combinations more likely to be
   measured without changing how they are weighted against each other, so every accepted measurement
   is a valid assignment, and better assignments come up more often.
2. **Zones and coordination.** The network is split into zones, each small enough for one circuit.
   Zones are solved independently and report the assignments they measured. Users that two zones
   share are then settled one at a time, starting with the one the zones agree on most. After each
   decision the zones drop the measurements that disagree with it, and a zone is run again only if
   too few measurements remain. Finally each zone keeps its best remaining assignment, and together
   they form one valid assignment for the whole network.
3. **Tested at three levels.** Exact simulation and noisy simulation check the circuit, and so do
   runs on IBM and IonQ quantum processors. A campus model built from real map data, and networks of
   up to 162 users, test the coordination.

---

## 2. Assignment model

<div align="center">
<img src="figures/fig1.png" width="60%" alt="Assignment structures for wireless network management">

***Fig. 1.** Assignment structures for wireless network management.*
</div>

Two tasks serve as examples throughout. In **user association** a user picks an access point, and
each access point can carry a limited total demand. In **resource allocation** a user picks a radio
resource block of its access point, and each block can be used only a limited number of times. The
campus experiments combine both: a candidate is an access point together with one of its resource
blocks.

<div align="center">
<img src="figures/fig2.png" width="80%" alt="Quantum search representation of candidate assignments">

***Fig. 2.** Quantum search representation of candidate assignments with constraint feasibility
evaluation and measurement probabilities.*
</div>

---

## 3. The zone circuit

<div align="center">
<img src="figures/fig3.png" width="85%" alt="Quantum assignment structure">

***Fig. 3.** Quantum assignment structure.*
</div>

| Step | What it does | Figure | Code |
|---|---|---|---|
| Preparation | puts every combination of candidate indices in superposition, a few qubits per user | Fig. 4 | `scqf/circuit/` |
| Utility rotation | rotates one extra qubit per user so that better picks keep more amplitude | Fig. 5 | `scqf/circuit/` |
| Feasibility check | adds up the load on each candidate, compares it with the capacity and marks combinations that respect every limit | Fig. 6 | `scqf/circuit/` |
| Amplification | raises the probability of measuring a valid combination, keeping their relative weights | Fig. 7 | `scqf/circuit/` |
| Acceptance | keeps a measurement only if it decodes to a valid assignment and the utility qubits agree | Fig. 7 | `experiments/validation/noise.py` |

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

Two circuits are provided. `scqf/circuit/inter.py` picks the access point for each user, and
`scqf/circuit/intra.py` picks the resource block.

### Joining the zones

`scqf/coordination/` turns the measurements of all zones into one assignment:

- **Sample budget.** Strong preference for good assignments makes valid ones rarer, so a zone that
  would need too many circuit runs is sampled with a milder preference and its measurements are
  reweighted afterwards. This caps the runs per zone at 10,000.
- **Agreement.** For each shared user, every zone it belongs to estimates how often each candidate
  appears in its measurements, and the estimates are multiplied.
- **One user at a time.** The shared user with the clearest preference is fixed first, to a candidate
  that every one of its zones has measured. Measurements that disagree are dropped, and the
  preferences of the remaining shared users are recomputed. This keeps dependencies inside a zone,
  for example two users that cannot both take the same resource block.
- **Rerun when needed.** A zone is run again, with the decisions so far fixed, only when too few
  useful measurements remain.

---

## 4. Repository layout

```
SCQF/
├── scqf/                     the method
│   ├── network/              network generator, campus map, radio channel model,
│   │                         zone splitting, circuit cost, exact classical optimum
│   ├── circuit/              the two zone circuits
│   └── coordination/         zone sampler and coordination
├── experiments/
│   ├── validation/           exact and noisy simulation of the circuits
│   ├── hardware/             runs on IBM Quantum, IonQ and Amazon Braket
│   │   └── runs/             one record per job: job ID, circuit, raw counts, scores
│   └── evaluation/           Figs. 8-10, the overview map and the numbers quoted in the paper
│       └── cache/            stored results of the longer sweeps
├── data/                     campus map, placement masks, base-station sites
└── figures/                  Figs. 1-10 and the overview map
```

| Component | Paper | What it is | Simulated or measured |
|---|---|---|---|
| `scqf/circuit`, `experiments/validation/rotation.py`, `sampler.py` | §IV, §V-B | The circuits, and exact checks that they weight valid assignments as intended | Exact simulation |
| `experiments/validation/noise.py` | §V-B | The same circuits with the noise of a real IBM device | Simulated |
| `experiments/hardware/` | §V-B, Table II | Runs on ibm_boston, ibm_kingston, IonQ Forte-1 and Forte Enterprise | **Measured** |
| `scqf/coordination`, `experiments/evaluation/snapshot.py` | §V-A, §V-C, Fig. 8 | Campus model and coordination | Simulated |
| `experiments/evaluation/latency.py` | §V-D, Fig. 9 | Estimated circuit time against a classical solver | Model |
| `experiments/evaluation/scaling.py`, `budget.py` | §V-E, Fig. 10 | Networks of growing size | Simulated |

A campus zone is too large to simulate as a circuit or to run on present hardware.
`experiments/validation/sampler.py` shows that a classical sampler in `scqf/coordination/zone.py`
produces exactly the same accepted assignments as the circuit, so the network experiments use that
sampler and still count how many circuit runs a real device would need.

---

## 5. Evaluation

### 5.1 Campus model and coordination (Fig. 8)

<div align="center">
<img src="figures/fig8.png" width="95%" alt="Fig. 8">

***Fig. 8.** Zone partitioning and distributed coordination in the campus digital twin: (a) network
deployment and zone partitioning, (b) zone-local assignment distributions, (c) resource dependencies
and the effect of sequential conditioning, and (d) boundary assignment and selective resampling.*
</div>

The campus model covers a 1.5 km × 1.5 km area around Korea University. Access points stand on
public base-station sites, and coverage follows the street-canyon path-loss model of 3GPP TR 38.901.
Each zone circuit is limited to 2,000 two-qubit gates, which splits the 25 access points and
50 users into 13 zones, with 16 users shared between zones.

- **(b)** With 200 accepted measurements per zone, the measured distributions of two zones follow the
  intended ones, with total variation distances of 0.216 and 0.143.
- **(c)** Users 6 and 25 can each take resource block 72, but not both. Treating the users
  independently puts 17% on that impossible combination, while the zone's measurements contain none.
  Settling shared users one at a time keeps such dependencies and raises total benefit by 1.2
  percentage points on average over settling them all at once.
- **(d)** Shared users are settled in order of how clear their preference is, and two zones need a
  rerun.

### 5.2 Quantum processors (Table II)

| Circuit | Accepted fraction, without / with amplification | Distance to intended distribution | Probability of the best assignment |
|---|---|---|---|
| 3 users, IBM | 0.298 / **0.337** | 0.038 / 0.106 | 0.425 / 0.373 |
| 4 users, demands (1,2,1,2), IBM | 0.138 / 0.125 | 0.049 / 0.159 | 0.436 / 0.299 |
| 4 users, demands (7,11,5,13), IBM | 0.139 / 0.036 | 0.028 / 0.248 | 0.431 / 0.222 |
| 4 users, unit demands, IBM | 0.107 / 0.050 | 0.015 / 0.302 | 0.630 / 0.331 |
| 4 users, demands (1,2,1,2), IonQ | 0.122 / 0.099 | 0.123 / 0.257 | 0.443 / 0.240 |

Without amplification both platforms match the noise-free circuit: the best assignment is measured
43.6% of the time on IBM and 44.3% on IonQ, against 44.4% without noise. Amplification adds gates,
and on present hardware it pays off only for the smallest circuit. Even the largest circuit, with
1,868 two-qubit gates after routing, still favours good assignments over random valid ones (0.222
against 0.167). Invalid measurements are always discarded, so hardware noise costs efficiency and
accuracy but never produces an invalid assignment.

### 5.3 Circuit time (Fig. 9)

<div align="center">
<img src="figures/fig9.png" width="55%" alt="Fig. 9">

***Fig. 9.** Modeled latency of one zone-oracle pass against zone size.*
</div>

The circuit grows linearly with the number of users in a zone, because it handles one candidate at a
time instead of whole configurations. Assuming 12.5 ns per error-corrected layer, one pass becomes
faster than a classical solver at 31 users per zone, or 18 with four parallel counters, against 37
and 42 for two earlier quantum designs (GAS and QTG).

### 5.4 Larger networks (Fig. 10)

<div align="center">
<img src="figures/fig10.png" width="45%" alt="Fig. 10">

***Fig. 10.** Scaling of circuit complexity, coordination traffic, and solution utility with network
region size.*
</div>

Seven network sizes, 40 networks in all, from 18 to 162 users:

- **Circuits stay small.** A single circuit for the whole network grows 16-fold, while the largest
  zone circuit stays within 2,000 two-qubit gates and 38 to 43 qubits.
- **Traffic per zone stays flat.** Total coordination traffic grows with the number of zones, while
  each zone sends about the same amount. Every network is settled on the first attempt.
- **Quality holds.** The total benefit stays near 99% of the exact optimum as the network grows
  ninefold, and every assignment respects all limits.
- **Circuit runs are capped.** Limiting each zone to 10,000 runs, down from up to 28 million, costs at
  most 0.74% of the total benefit.

---

## 6. Running

All commands run from the repository root.

```bash
pip install -r requirements.txt

python -m experiments.validation.rotation      # utility rotation, exact simulation
python -m experiments.validation.sampler       # classical sampler against the circuit
python -m experiments.validation.noise         # circuits with IBM device noise
python -m experiments.evaluation.overview      # overview map
python -m experiments.evaluation.snapshot      # Fig. 8
python -m experiments.evaluation.latency       # Fig. 9
python -m experiments.evaluation.scaling       # Fig. 10 (--recollect reruns the sweep)
python -m experiments.evaluation.budget        # cost of capping circuit runs
python -m experiments.evaluation.numbers       # numbers quoted in the paper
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

`--k` is the number of amplification rounds. IonQ and Braket submissions to a real processor require
`--confirm-qpu`. Every finished job is saved to `experiments/hardware/runs/` and scored the same way
as the simulations.

> Credentials are not included. IBM Quantum uses a saved `QiskitRuntimeService` account, IonQ the
> `IONQ_API_KEY` environment variable, and Amazon Braket the standard AWS credential chain.

---

## 7. Citation

```bibtex
@article{jang2026scqf,
  title  = {Scaling Network Management through Reusable Quantum Computation
            and Distributed Coordination},
  author = {Jang, Yong Hun and Kim, Hong Ki and Lee, Sang Hyun},
  year   = {2026},
  note   = {Submitted to IEEE Transactions on Network Science and Engineering}
}
```
