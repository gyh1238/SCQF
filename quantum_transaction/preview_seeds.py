"""
Contact sheet of candidate snapshot regions.
============================================
The snapshot figure shows one instance, and which one is a presentation
choice as much as a statistical one: every seed is a valid draw from the
same generator, but they do not all read equally well as a picture.

This renders the partition panel for a range of seeds side by side so the
region can be chosen by eye, and prints the numbers that matter for the
choice: how many APs the ground actually accepted, how evenly the
partitioner split the region, whether it left many single-AP zones, how
heavy the boundary is, and how tangled the map looks.  Tangle is the number
of crossings between drawn UE-to-AP links; the sheets show the least tangled
seeds first, after those whose zones are each one connected territory
and all hold UEs.  The utility ratio is printed but never sorted on, so the
choice stays one of legibility.

Instances come from `fig_snapshot.build_instance`, so the preview is
drawn on whatever geometry the figure uses -- with `snap.GEO` set, the same
window of campus, over the same basemap.

Set the chosen value as `SEED` in `fig_snapshot.py`.

Usage:  python preview_seeds.py [n_seeds] [n_shown]
"""

import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from model_instance import utility_scale
from model_partition import partition_aps
from proto_coordination import run_protocol
from model_reference import solve_centralized
import fig_snapshot as snap


PER_SHEET = 6


def tangle(inst, part):
    """(crossings between the drawn boundary links, their total length in m)."""
    seg = [(inst.ue_xy[i], inst.ap_xy[inst.rb_owner[r]])
           for i in part.boundary for r in inst.cand[i]]
    def side(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    n = 0
    for x, (a, b) in enumerate(seg):
        for c, d in seg[x + 1:]:
            n += (side(a, b, c) * side(a, b, d) < 0
                  and side(c, d, a) * side(c, d, b) < 0)
    scale = inst.geo.m_per_unit if inst.geo is not None else 1.0
    return n, scale * sum(float(np.linalg.norm(a - b)) for a, b in seg)


def fragments(inst, part, n=200):
    """How many pieces the zone territories are in beyond one per zone."""
    from scipy import ndimage as ndi
    t = (np.arange(n) + 0.5) / n * inst.geo.side
    gx, gy = np.meshgrid(t, t)
    d2 = ((gx[..., None] - inst.ap_xy[:, 0]) ** 2
          + (gy[..., None] - inst.ap_xy[:, 1]) ** 2)
    terr = part.zone_of[np.argmin(d2, axis=2)]
    return sum(ndi.label(terr == z)[1] - 1 for z in range(part.n_zones))


def looks(seed):
    """What the map of `seed` looks like, without running the protocol on it."""
    inst = snap.build_instance(seed)
    part = partition_aps(inst)
    frag = fragments(inst, part)
    empty = sum(st["n_ue"] == 0 for st in part.stats)
    ones = sum(st["n_ue"] == 1 for st in part.stats)
    return (frag, empty + ones, tangle(inst, part)[0],
            sum(len(z) == 1 for z in part.zones)), seed


def evaluate(seed):
    inst = snap.build_instance(seed)
    opt, _, ok = solve_centralized(inst)
    if not ok:
        return None
    part = partition_aps(inst)
    res = run_protocol(inst, part, beta=snap.BETA, ubar=utility_scale(inst),
                       k_accept=snap.K_ACCEPT, shot_budget=snap.SHOT_BUDGET,
                       rng=np.random.default_rng(1000 + seed), collect=True)
    if not res["feasible"]:
        return None
    active = [r for r in res["reports"] if r["zone"].n_ue > 0]
    n_ap = [len(z) for z in part.zones if z]
    n_ue = [r["zone"].n_ue for r in active]
    cross, length = tangle(inst, part)
    return dict(frag=fragments(inst, part), cross=cross, length=length, n_bnd=len(part.boundary),
                empty=part.n_zones - len(active), exc=res["exceptions"],
                seed=seed, inst=inst, part=part, res=res, active=active,
                ratio=100.0 * res["utility"] / opt, n_ap=inst.n_ap,
                zones=len(active), singles=sum(1 for a in n_ap if a == 1),
                ap_spread=float(np.std(n_ap)), ue_spread=float(np.std(n_ue)),
                bdens=100.0 * part.boundary_density)


def main(n_seeds=200, n_shown=24):
    ranked = sorted(looks(s) for s in range(n_seeds))
    print(f"{sum(k[0] == 0 for k, _ in ranked)} of {n_seeds} seeds have "
          "every zone in one piece")
    cands = []
    for _, sd in ranked:             # infeasible draws are passed over
        if len(cands) == n_shown:
            break
        if (c := evaluate(sd)) is not None:
            cands.append(c)
        else:
            print(f"seed {sd} passed over: no feasible result")
    print(f"{'seed':>4} {'frag':>5} {'cross':>6} {'km':>5} {'APs':>4} {'UEs':>4} {'zones':>6} "
          f"{'empty':>6} {'1-AP':>5} {'|B|':>4} {'|B|%':>5} {'resamp':>7} {'ratio%':>7}")
    for c in cands:
        print(f"{c['seed']:>4} {c['frag']:>5} {c['cross']:>6} {c['length'] / 1000:>5.1f} "
              f"{c['n_ap']:>4} {c['inst'].n_ue:>4} {c['zones']:>6} {c['empty']:>6} "
              f"{c['singles']:>5} {c['n_bnd']:>4} {c['bdens']:>5.0f} "
              f"{c['exc']:>7} {c['ratio']:>7.2f}")
    print(f"mean ratio {np.mean([c['ratio'] for c in cands]):.2f}%")

    cmap = plt.get_cmap("tab20")
    shown = cands[:n_shown]
    for page in range(0, len(shown), PER_SHEET):
        # the figure's own map size, enlarged on export, so that markers and
        # labels have the proportions they will have in the paper
        fig, axes = plt.subplots(2, 3, figsize=(8.4, 6.1))
        for ax in np.ravel(axes):
            ax.axis("off")
        for ax, c in zip(np.ravel(axes), shown[page:page + PER_SHEET]):
            ax.axis("on")
            zcol = {z: cmap(i % 20) for i, z in
                    enumerate(sorted(r["zone"].idx for r in c["active"]))}
            snap.panel_map(ax, c["inst"], c["part"], c["active"], zcol)
            ax.get_legend().remove()
            ax.set_title(f"seed {c['seed']}: {c['zones']} zones, "
                         f"{c['n_bnd']} boundary, {c['cross']} crossings",
                         fontsize=8, pad=4)
        fig.tight_layout()
        path = f"fig/seed_preview_{page // PER_SHEET + 1}.png"
        fig.savefig(path, dpi=220, facecolor="white")
        plt.close(fig)
        print("wrote", path)


if __name__ == "__main__":
    main(*(int(a) for a in sys.argv[1:3]))
