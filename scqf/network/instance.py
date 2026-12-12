from dataclasses import dataclass
from math import ceil, log2

import numpy as np


@dataclass
class Instance:
    ap_xy: np.ndarray
    ue_xy: np.ndarray
    rb_owner: np.ndarray
    cand: list
    util: list
    w_rb: int
    w_ap: int
    g: int
    seed: int
    geo: object = None

    @property
    def n_ap(self):
        return len(self.ap_xy)

    @property
    def n_ue(self):
        return len(self.ue_xy)

    @property
    def n_rb(self):
        return len(self.rb_owner)

    def code_width(self, i):
        return max(1, ceil(log2(len(self.cand[i]))))

    def ues_of_ap(self, a):
        out = []
        for i, c in enumerate(self.cand):
            if np.any(self.rb_owner[c] == a):
                out.append(i)
        return out


def make_instance(g=5, ue_per_ap=2.0, n_rb_per_ap=4, radius=1.2,
                  max_deg=2, w_rb=1, w_ap=4, seed=0, jitter=0.18, geo=False):
    rng = np.random.default_rng(seed)
    window = None

    if geo:
        from scqf.network import geo as campus
        window = campus.window_for(g)
        ap_xy = campus.place_aps(rng, g, window, jitter=jitter)
        if len(ap_xy) == 0:
            raise ValueError(f"no AP could be placed in {window}")
    else:
        gx, gy = np.meshgrid(np.arange(g), np.arange(g))
        ap_xy = np.stack([gx.ravel(), gy.ravel()], axis=1).astype(float)
        ap_xy += rng.normal(0.0, jitter, ap_xy.shape)
    n_ap = len(ap_xy)

    rb_owner = np.repeat(np.arange(n_ap), n_rb_per_ap)
    n_rb = len(rb_owner)
    rb_gain = rng.normal(0.0, 0.6, n_rb)

    n_ue = int(round(ue_per_ap * n_ap))
    if geo:
        ue_xy = campus.place_ues(rng, n_ue, window)
    else:
        ue_xy = rng.uniform(-0.5, g - 0.5, size=(n_ue, 2))

    if geo:
        cand, util, keep = _umi_candidates(ap_xy, ue_xy, rb_owner,
                                           window.m_per_unit, max_deg)
        return Instance(ap_xy=ap_xy, ue_xy=ue_xy[keep], rb_owner=rb_owner,
                        cand=cand, util=util, w_rb=w_rb, w_ap=w_ap, g=g,
                        seed=seed, geo=window)

    dist = np.linalg.norm(ue_xy[:, None, :] - ap_xy[None, :, :], axis=2)
    offer = {}
    for a in range(n_ap):
        covered = np.where(dist[:, a] <= radius)[0]
        covered = covered[np.argsort(dist[covered, a])]
        pool = np.where(rb_owner == a)[0]
        for rank, i in enumerate(covered):
            offer[(int(i), a)] = int(pool[rank % len(pool)])

    cand, util, keep = [], [], []
    for i in range(n_ue):
        near = np.where(dist[i] <= radius)[0]
        if len(near) == 0:
            continue
        rbs = np.array([offer[(i, int(a))] for a in near])
        u = (10.0 * np.exp(-dist[i, near] / (0.6 * radius)) + rb_gain[rbs]
             + rng.normal(0, 0.15, len(near)))
        u = np.maximum(u, 0.05)
        order = np.argsort(-u)[:max_deg]
        cand.append(rbs[order])
        util.append(u[order])
        keep.append(i)

    return Instance(ap_xy=ap_xy, ue_xy=ue_xy[keep], rb_owner=rb_owner,
                    cand=cand, util=util, w_rb=w_rb, w_ap=w_ap, g=g, seed=seed,
                    geo=window)


def _umi_candidates(ap_xy, ue_xy, rb_owner, m_per_unit, max_deg):
    from scqf.network import channel as ch
    rx, snr = ch.links(ue_xy * m_per_unit, ap_xy * m_per_unit)
    heard = rx >= ch.RX_MIN_DBM
    picks = []
    for i in range(len(ue_xy)):
        ok = np.where(heard[i])[0]
        picks.append(ok[np.argsort(-rx[i, ok])][:max_deg])

    offer = {}
    for a in range(len(ap_xy)):
        covered = np.where(heard[:, a])[0]
        covered = covered[np.argsort(-rx[covered, a])]
        pool = np.where(rb_owner == a)[0]
        for rank, i in enumerate(covered):
            offer[(int(i), a)] = int(pool[rank % len(pool)])

    cand, util, keep = [], [], []
    for i, p in enumerate(picks):
        if len(p) == 0:
            continue
        cand.append(np.array([offer[(i, int(a))] for a in p]))
        util.append(np.maximum(ch.spectral_efficiency(snr[i, p]), 0.05))
        keep.append(i)
    return cand, util, keep


def utility_scale(inst):
    return float(np.mean([u.max() for u in inst.util]))
