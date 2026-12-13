from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scqf.network.instance import make_instance, utility_scale
from scqf.network.partition import partition_aps
from scqf.coordination.protocol import run_protocol
from scqf.network.reference import solve_centralized
from experiments.evaluation import campus_panels as panels
from experiments.evaluation.export import raster_dpi, save_eps, save_figure

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures" / "campus_coordination"
G = 5
SEED = 176
BETA = 1.5
K_ACCEPT = 200
SHOT_BUDGET = 10_000
ZONE_PANELS = (3, 5)
PAIRS = {3: (6, 25), 5: (6, 25)}
ABLATION_CACHE = Path(__file__).resolve().parent / "cache" / "ablation_data.npz"
ABLATION_G = (4, 5, 6, 7)
ABLATION_SEEDS = range(4)


def build_instance(seed, g=None):
    return make_instance(g=G if g is None else g, seed=seed, geo=True)


def run_seed(seed):
    inst = build_instance(seed)
    opt, _, ok = solve_centralized(inst)
    if not ok:
        return None
    part = partition_aps(inst)
    res = run_protocol(inst, part, beta=BETA, ubar=utility_scale(inst),
                       k_accept=K_ACCEPT, shot_budget=SHOT_BUDGET,
                       rng=np.random.default_rng(1000 + seed), collect=True)
    return (100.0 * res["utility"] / opt, seed, inst, part, res, opt)


def strongest_pair(rep, only=None):
    zone, bl = rep["zone"], rep["zone"].boundary_local
    codes, w = rep["codes"], rep["weights"]
    if len(bl) < 2 or len(codes) == 0:
        return None
    best = None
    for a in range(len(bl)):
        for b in range(a + 1, len(bl)):
            ka, kb = bl[a], bl[b]
            if only and {int(zone.ue[ka]), int(zone.ue[kb])} != set(only):
                continue
            j = np.zeros((len(zone.cand[ka]), len(zone.cand[kb])))
            for row, wt in zip(codes, w):
                j[row[ka], row[kb]] += wt
            if j.sum() <= 0:
                continue
            j = j / j.sum()
            prod = np.outer(j.sum(axis=1), j.sum(axis=0))
            tv = 0.5 * float(np.abs(j - prod).sum())
            if best is None or tv > best[0]:
                best = (tv, ka, kb, j, prod)
    return best


def ablation_data():
    if ABLATION_CACHE.exists():
        return np.load(ABLATION_CACHE)["data"]
    rows = []
    for g in ABLATION_G:
        for sd in ABLATION_SEEDS:
            inst = build_instance(sd, g=g)
            opt, _, ok = solve_centralized(inst)
            if not ok:
                continue
            part = partition_aps(inst)
            ub = utility_scale(inst)
            kw = dict(beta=BETA, ubar=ub, k_accept=K_ACCEPT,
                      shot_budget=SHOT_BUDGET)
            a = run_protocol(inst, part, rng=np.random.default_rng(5),
                             use_joint=True, **kw)
            b = run_protocol(inst, part, rng=np.random.default_rng(5),
                             use_joint=False, **kw)
            if not (a["feasible"] and b["feasible"]):
                print(f"ablation g={g} seed={sd} left out: feasible "
                      f"joint={a['feasible']} one-pass={b['feasible']}, utility "
                      f"{100 * a['utility'] / opt:.2f} {100 * b['utility'] / opt:.2f}")
                continue
            rows.append((100 * b["utility"] / opt, 100 * a["utility"] / opt))
    data = np.array(rows)
    np.savez(ABLATION_CACHE, data=data)
    return data


def main():
    ratio, seed, inst, part, res, opt = run_seed(SEED)
    reports = res["reports"]
    active = [r for r in reports if r["zone"].n_ue > 0]
    print(f"campus: g={G} seed={seed} UEs={inst.n_ue} zones={len(active)} "
          f"ratio={ratio:.2f}%")

    cmap = plt.get_cmap("tab20")
    zcol = {z: cmap(i % 20) for i, z in
            enumerate(sorted(r["zone"].idx for r in active))}

    H = 3.95
    t_top, map_w, b_bot, row_gap = 0.36, 2.6, 0.52, 0.72
    top_f = 1 - t_top / H
    fig = plt.figure(figsize=(panels.FIG_W, H))
    left = fig.add_gridspec(1, 1, left=0.03 / panels.FIG_W, right=(0.03 + map_w) / panels.FIG_W,
                            top=top_f, bottom=top_f - map_w / H)
    x0, x1 = (0.03 + map_w + 0.56) / panels.FIG_W, 0.975
    h_ax = (H - t_top - b_bot - row_gap) / 2
    blk = fig.add_gridspec(2, 5, width_ratios=[1, 0.44, 1, 0.58, 1],
                           left=x0, right=x1, top=top_f, bottom=b_bot / H,
                           wspace=0, hspace=row_gap / h_ax)
    cell = {(r, c): blk[r, 2 * c] for r in range(2) for c in range(3)}

    at = {rep["zone"].idx: ri for ri, rep in enumerate(reports)}
    pairs = [(at[z], strongest_pair(reports[at[z]], pr)) for z, pr in PAIRS.items()]
    mark = sorted({int(reports[ri]["zone"].ue[k])
                   for ri, best in pairs for k in best[1:3]})

    ax_map = fig.add_subplot(left[0])
    panels.panel_map(ax_map, inst, part, active, zcol, mark=mark)
    panels.tag(ax_map, "a")

    by_idx = {r["zone"].idx: r for r in active}
    zone_panels = [by_idx[z] for z in ZONE_PANELS]
    for j, r in enumerate(zone_panels):
        ax = fig.add_subplot(cell[0, j])
        panels.panel_zone_law(ax, r, zcol, j == 0)
        panels.tag(ax, f"b{j + 1}")

    for j, item in enumerate(pairs):
        ax = fig.add_subplot(cell[1, j])
        panels.panel_boundary(ax, item, inst, reports, zcol, j == 0)
        panels.tag(ax, f"c{j + 1}")
    abl = ablation_data()
    ax = fig.add_subplot(cell[1, len(pairs)])
    panels.panel_ablation(ax, abl)
    panels.tag(ax, f"c{len(pairs) + 1}")
    ax = fig.add_subplot(cell[0, len(zone_panels)])
    panels.panel_order(ax, res)
    panels.tag(ax, "d")

    OUT.parent.mkdir(exist_ok=True)
    save_figure(fig, OUT, formats=("pdf", "png"), dpi=400,
          bbox_inches="tight", pad_inches=0.02)
    save_eps(fig, OUT.with_suffix(".eps"), dpi=raster_dpi(fig, floor=400),
             bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"wrote {OUT}.pdf, .png and .eps")


if __name__ == "__main__":
    main()
