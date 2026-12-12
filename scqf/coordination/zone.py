from dataclasses import dataclass
from itertools import product

import numpy as np


@dataclass
class Zone:
    idx: int
    aps: list
    ue: list
    cand: list
    uloc: list
    owned: list
    rbs: list
    w_rb: int
    w_ap: int
    rb_owner: np.ndarray
    boundary_local: list
    boundary_global: list

    @property
    def n_ue(self):
        return len(self.ue)

    def code_widths(self):
        return [max(1, int(np.ceil(np.log2(len(c))))) for c in self.cand]


def build_zone(inst, part, z):
    aps = part.zones[z]
    ap_set = set(aps)
    in_zone_rb = np.array([o in ap_set for o in inst.rb_owner])

    ue, cand, uloc, owned = [], [], [], []
    for i, c in enumerate(inst.cand):
        m = in_zone_rb[c]
        if not m.any():
            continue
        ue.append(i)
        cand.append(np.asarray(c))
        owned.append(m)
        uloc.append(np.where(m, inst.util[i], 0.0))

    rbs = sorted({int(r) for c, m in zip(cand, owned) for r in c[m]})
    bl = [k for k, i in enumerate(ue) if len(part.ue_zones[i]) > 1]
    return Zone(idx=z, aps=list(aps), ue=ue, cand=cand, uloc=uloc, owned=owned,
                rbs=rbs, w_rb=inst.w_rb, w_ap=inst.w_ap, rb_owner=inst.rb_owner,
                boundary_local=bl, boundary_global=[ue[k] for k in bl])


def feasible(zone, codes):
    rb_load, ap_load = {}, {}
    for k, ci in enumerate(codes):
        if not zone.owned[k][ci]:
            continue
        r = int(zone.cand[k][ci])
        rb_load[r] = rb_load.get(r, 0) + 1
        if rb_load[r] > zone.w_rb:
            return False
        a = int(zone.rb_owner[r])
        ap_load[a] = ap_load.get(a, 0) + 1
        if ap_load[a] > zone.w_ap:
            return False
    return True


def local_utility(zone, codes):
    return float(sum(zone.uloc[k][ci] for k, ci in enumerate(codes)))


def enumerate_zone(zone, lam, pinned=None):
    pinned = pinned or {}
    if zone.n_ue == 0:
        return np.zeros((0, 0), dtype=int), np.zeros(0), np.zeros(0)
    doms = [[pinned[k]] if k in pinned else range(len(zone.cand[k]))
            for k in range(zone.n_ue)]
    rows, util = [], []
    for codes in product(*doms):
        if feasible(zone, codes):
            rows.append(codes)
            util.append(local_utility(zone, codes))
    if not rows:
        return np.zeros((0, zone.n_ue), dtype=int), np.zeros(0), np.zeros(0)
    util = np.asarray(util)
    logp = lam * util
    p = np.exp(logp - logp.max())
    return np.asarray(rows, dtype=int), p / p.sum(), util


def acceptance_mass(zone, lam):
    wts = _per_ue_weights(zone, lam)
    acc = 0.0
    for codes in product(*[range(len(c)) for c in zone.cand]):
        if not feasible(zone, codes):
            continue
        w = 1.0
        for k, ci in enumerate(codes):
            w *= wts[k][ci] / len(zone.cand[k])
        acc += w
    return acc


def _per_ue_weights(zone, lam):
    out = []
    for k in range(zone.n_ue):
        u = zone.uloc[k]
        out.append(np.exp(-lam * (u.max() - u)))
    return out


def sample_zone(zone, lam, k_accept, rng, pinned=None, max_draws=400_000):
    pinned = pinned or {}
    n = zone.n_ue
    if n == 0:
        return np.zeros((0, 0), dtype=int), np.zeros(0), 1.0, 0
    wts = _per_ue_weights(zone, lam)
    probs = [w / w.sum() for w in wts]

    rb_tab = [np.where(zone.owned[k], zone.cand[k], -1) for k in range(n)]
    ap_tab = [np.where(zone.owned[k], zone.rb_owner[zone.cand[k]], -1) for k in range(n)]
    u_tab = [np.asarray(zone.uloc[k]) for k in range(n)]

    kept_codes, kept_util = [], []
    n_kept = 0
    draws = 0
    batch = 4096
    while n_kept < k_accept and draws < max_draws:
        b = min(batch, max_draws - draws)
        if b <= 0:
            break
        codes = np.empty((b, n), dtype=int)
        for k in range(n):
            if k in pinned:
                codes[:, k] = pinned[k]
            else:
                codes[:, k] = rng.choice(len(probs[k]), size=b, p=probs[k])
        draws += b

        rb_sel = np.stack([rb_tab[k][codes[:, k]] for k in range(n)], axis=1)
        ap_sel = np.stack([ap_tab[k][codes[:, k]] for k in range(n)], axis=1)
        ok = np.ones(b, dtype=bool)
        for r in zone.rbs:
            ok &= (rb_sel == r).sum(axis=1) <= zone.w_rb
        for a in zone.aps:
            ok &= (ap_sel == a).sum(axis=1) <= zone.w_ap

        sel = codes[ok]
        n_kept += len(sel)
        if len(sel):
            util = np.stack([u_tab[k][sel[:, k]] for k in range(n)], axis=1).sum(axis=1)
            kept_codes.append(sel)
            kept_util.append(util)

    if kept_codes:
        codes_out = np.concatenate(kept_codes)[:k_accept]
        util_out = np.concatenate(kept_util)[:k_accept]
    else:
        codes_out = np.zeros((0, n), dtype=int)
        util_out = np.zeros(0)
    mu_hat = n_kept / max(draws, 1)
    return codes_out, util_out, mu_hat, draws


K_ROUNDS = 1


def accept_probability(mu, k=K_ROUNDS):
    mu = np.clip(np.asarray(mu, dtype=float), 0.0, 1.0)
    return np.sin((2 * k + 1) * np.arcsin(np.sqrt(mu))) ** 2


def choose_execution_exponent(zone, beta_target, ubar, k_accept, shot_budget,
                              tol=1e-3, k=K_ROUNDS):
    def shots_at(b):
        mu = acceptance_mass(zone, b / ubar)
        p = accept_probability(mu, k)
        return mu, (k_accept / p if p > 0 else np.inf)

    mu, s = shots_at(beta_target)
    if s <= shot_budget:
        return beta_target, mu, s, k_accept

    mu0, s0 = shots_at(0.0)
    if s0 > shot_budget:
        p0 = float(accept_probability(mu0, k))
        k_eff = max(1, int(shot_budget * p0))
        return 0.0, mu0, k_eff / p0, k_eff

    lo, hi = 0.0, beta_target
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if shots_at(mid)[1] <= shot_budget:
            lo = mid
        else:
            hi = mid
    mu, s = shots_at(lo)
    return lo, mu, s, k_accept


def amplification_rounds(mu):
    mu = float(np.clip(mu, 1e-12, 1.0))
    return max(0, int(round(np.pi / (4 * np.arcsin(np.sqrt(mu))) - 0.5)))
