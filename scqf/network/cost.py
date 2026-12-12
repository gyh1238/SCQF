from math import ceil, log2

import numpy as np

LAMBDA_KINGSTON = 0.00118
LAMBDA_BOSTON = 0.00068

CEIL_KINGSTON = int(round(np.log(2) / LAMBDA_KINGSTON))
CEIL_BOSTON = int(round(np.log(2) / LAMBDA_BOSTON))

BUDGET_DEFAULT = 2000


def mcx_2q(n_controls):
    if n_controls <= 0:
        return 0
    if n_controls == 1:
        return 1
    if n_controls == 2:
        return 6
    return 6 * (2 * n_controls - 3)


def _qft_2q(w):
    return w * (w - 1) // 2


def zone_2q_cost(inst, ap_set, detail=False):
    ap_set = set(int(a) for a in ap_set)
    rb_owner = inst.rb_owner
    in_zone_rb = np.array([o in ap_set for o in rb_owner])

    ue_idx = [i for i, c in enumerate(inst.cand) if in_zone_rb[c].any()]
    n_z = len(ue_idx)
    if n_z == 0:
        empty = dict(n2q=0, n_ue=0, q_state=0, n_qubits=0, n_rb_used=0, n_ap=len(ap_set))
        return empty if detail else 0

    ell = {i: inst.code_width(i) for i in ue_idx}
    q_state = sum(ell.values())
    w = max(1, ceil(log2(n_z + 1)))

    c_rot = 0
    for i in ue_idx:
        for _ in inst.cand[i]:
            c_rot += 2 * mcx_2q(ell[i]) + 2

    c_val = 0
    for i in ue_idx:
        n_invalid = 2 ** ell[i] - len(inst.cand[i])
        c_val += n_invalid * mcx_2q(ell[i])

    rbs_used = {}
    for i in ue_idx:
        for r in inst.cand[i]:
            if in_zone_rb[r]:
                rbs_used.setdefault(int(r), []).append(i)
    c_rb = 0
    for r, users in rbs_used.items():
        acc = sum(2 * mcx_2q(ell[i]) + w for i in users)
        c_rb += 2 * _qft_2q(w) + 2 * acc + 2 * mcx_2q(w)

    c_ap = 0
    for a in ap_set:
        users = [(i, r) for i in ue_idx for r in inst.cand[i] if rb_owner[r] == a]
        if not users:
            continue
        acc = sum(2 * mcx_2q(ell[i]) + w for i, _ in users)
        c_ap += 2 * _qft_2q(w) + 2 * acc + 2 * mcx_2q(w)

    n_flags = n_z + n_z + len(rbs_used) + len(ap_set)
    c_sf = mcx_2q(n_flags)

    n2q = 2 * (c_rot + c_val + c_rb + c_ap) + c_sf

    if not detail:
        return n2q

    n_qubits = (q_state + n_z + n_z + len(rbs_used) + len(ap_set)
                + w + max(1, w - 1) + 1)
    return dict(n2q=int(n2q), n_ue=n_z, ue_idx=ue_idx, q_state=q_state,
                n_qubits=int(n_qubits), n_rb_used=len(rbs_used), n_ap=len(ap_set),
                counter_w=w,
                breakdown=dict(rot=2 * c_rot, val=2 * c_val, rb=2 * c_rb,
                               ap=2 * c_ap, superflag=c_sf))


def centralized_2q_cost(inst):
    return zone_2q_cost(inst, set(range(inst.n_ap)), detail=True)
