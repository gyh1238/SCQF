import argparse
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

from scqf.network.instance import make_instance, utility_scale
from experiments.evaluation.export import save_eps
from scqf.network.partition import partition_aps
from scqf.network.cost import centralized_2q_cost, BUDGET_DEFAULT
from scqf.coordination.protocol import run_protocol
from scqf.network.reference import solve_centralized

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures" / "network_scaling"
CACHE = Path(__file__).resolve().parent / "cache" / "scaling_data.npz"
G_VALUES = (3, 4, 5, 6, 7, 8, 9)
SEEDS = tuple(range(6))
BETA = 1.5
K_ACCEPT = 200
SHOT_BUDGET = 10_000


def collect(verbose=True):
    rec = []
    skipped = 0
    for g in G_VALUES:
        for s in SEEDS:
            t0 = time.time()
            inst = make_instance(g=g, seed=s)
            opt, _, ok = solve_centralized(inst)
            if not ok:
                skipped += 1
                if verbose:
                    print(f"  g={g} seed={s}: infeasible instance, skipped")
                continue
            part = partition_aps(inst)
            res = run_protocol(inst, part, beta=BETA, ubar=utility_scale(inst),
                               k_accept=K_ACCEPT, shot_budget=SHOT_BUDGET,
                               rng=np.random.default_rng(1000 + s))
            cen = centralized_2q_cost(inst)
            rec.append((g, s, inst.n_ue, res["n_active_zones"],
                        100.0 * res["utility"] / opt,
                        max(st["n2q"] for st in part.stats),
                        cen["n2q"],
                        max(st["n_qubits"] for st in part.stats),
                        cen["n_qubits"],
                        100.0 * part.boundary_density,
                        res["comm_bits"], res["exceptions"],
                        float(res["feasible"]), res["shots_max"],
                        res["attempts"], res["n_backed_off"], res["ess_min"],
                        res["beta_min"]))
            if verbose:
                print(f"  g={g} seed={s}: UEs={inst.n_ue:3d} zones={res['n_active_zones']:2d} "
                      f"ratio={rec[-1][4]:.2f}% feas={res['feasible']} "
                      f"({time.time()-t0:.1f}s)")
    arr = np.array(rec, dtype=float)
    np.savez(CACHE, data=arr, skipped=skipped)
    return arr, skipped


def load():
    if not CACHE.exists():
        return collect()
    z = np.load(CACHE)
    return z["data"], int(z["skipped"])


COL = dict(ratio="#1f6fb4", zone="#2e8b57", cen="#c1440e")

FIG_W = 3.5
FS_LABEL = 8.0
FS_TICK = 7.5
FS_LEGEND = 7.0
FS_NOTE = 7.0
FS_LETTER = 8.5
MS = 3.6
LW = 1.3


def _save(fig, stem, formats=("pdf", "png"), **kw):
    for ext in formats:
        fig.savefig(f"{stem}.{ext}", transparent=ext != "png", facecolor="white", **kw)


def _tint(color, frac):
    r, g, b = to_rgb(color)
    return (1 - frac + frac * r, 1 - frac + frac * g, 1 - frac + frac * b)


def _ylabel(ax, concept, metric):
    ax.set_ylabel(f"{concept}\n{metric}", fontsize=FS_LABEL, linespacing=1.3)


def _letter(ax, letter):
    ax.text(0.012, 0.975, f"({letter})", transform=ax.transAxes, ha="left",
            va="top", fontsize=FS_LETTER, fontweight="bold", zorder=10)


def panel_cost(ax, x, z2q, z2lo, z2hi, c2q):
    ax.set_yscale("log")
    ax.axhline(BUDGET_DEFAULT, color=COL["zone"], ls="--", lw=0.9,
               dashes=(4, 3), alpha=0.9)
    ax.text(x[-1], BUDGET_DEFAULT * 1.25, f"budget {BUDGET_DEFAULT}",
            ha="right", va="bottom", fontsize=FS_NOTE, color=COL["zone"])

    ax.plot(x, c2q, "s--", color=COL["cen"], ms=MS, lw=LW,
            label="centralized: whole region")
    ax.fill_between(x, z2lo, z2hi, color=_tint(COL["zone"], 0.20), lw=0)
    ax.plot(x, z2q, "o-", color=COL["zone"], ms=MS, lw=LW,
            label="distributed: largest zone")
    ax.annotate(f"×{c2q[-1]/c2q[0]:.0f}", (x[-1], c2q[-1]),
                textcoords="offset points", xytext=(-4, 6), ha="right",
                fontsize=FS_NOTE, color=COL["cen"])
    ax.annotate(f"×{z2q[-1]/z2q[0]:.2f}", (x[-1], z2q[-1]),
                textcoords="offset points", xytext=(-4, -11), ha="right",
                fontsize=FS_NOTE, color=COL["zone"])
    _ylabel(ax, "circuit complexity", "two-qubit gates per pass")
    ax.set_ylim(min(z2q) / 3, max(c2q) * 12)
    ax.legend(loc="upper left", bbox_to_anchor=(0.08, 1.0), fontsize=FS_LEGEND,
              framealpha=0.95, borderpad=0.3, handlelength=1.8,
              labelspacing=0.3)
    ax.grid(alpha=0.25, which="both", lw=0.4)
    ax.tick_params(labelsize=FS_TICK)


def panel_comm(ax, x, tot_kb, per_kb):
    ax.set_yscale("log")
    ax.plot(x, tot_kb, "s--", color=COL["cen"], ms=MS, lw=LW,
            label="whole region, one round")
    ax.plot(x, per_kb, "o-", color=COL["zone"], ms=MS, lw=LW,
            label="per zone")
    ax.annotate(f"×{tot_kb[-1]/tot_kb[0]:.1f} for ×{x[-1]/x[0]:.1f} zones",
                (x[-1], tot_kb[-1]), textcoords="offset points",
                xytext=(-4, 6), ha="right", fontsize=FS_NOTE, color=COL["cen"])
    ax.annotate(f"×{per_kb[-1]/per_kb[0]:.2f}", (x[-1], per_kb[-1]),
                textcoords="offset points", xytext=(-4, -11), ha="right",
                fontsize=FS_NOTE, color=COL["zone"])
    _ylabel(ax, "communication volume", "coordination traffic [kB]")
    ax.set_ylim(min(per_kb) / 3, max(tot_kb) * 12)
    ax.legend(loc="upper left", bbox_to_anchor=(0.08, 1.0), fontsize=FS_LEGEND,
              framealpha=0.95, borderpad=0.3, handlelength=1.8,
              labelspacing=0.3)
    ax.grid(alpha=0.25, which="both", lw=0.4)
    ax.tick_params(labelsize=FS_TICK)


def panel_quality(ax, x, ratio, rlo, rhi, n_ues):
    ax.axhline(100, color="#999999", lw=0.8, ls="-")
    ax.fill_between(x, rlo, rhi, color=_tint(COL["ratio"], 0.22), lw=0,
                    label="range over instances")
    ax.plot(x, ratio, "^-", color=COL["ratio"], ms=MS + 0.6, lw=LW,
            label="mean")
    ax.text(x[-1], 100.12, "centralized optimum", ha="right",
            va="bottom", fontsize=FS_NOTE, color="#666666")
    ax.set_ylim(95, 100.9)
    ax.set_yticks([95, 96, 97, 98, 99, 100])
    _ylabel(ax, "solution accuracy", r"$J/J^{\star}$ [%]")
    ax.legend(loc="lower left", bbox_to_anchor=(0.08, 0.0), fontsize=FS_LEGEND,
              framealpha=0.95, borderpad=0.3, handlelength=1.8,
              labelspacing=0.3, ncol=2, columnspacing=1.0)
    ax.grid(alpha=0.25, lw=0.4)
    ax.tick_params(labelsize=FS_TICK)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{xi:.0f}\n{nu:.0f}" for xi, nu in zip(x, n_ues)],
                       fontsize=FS_TICK)
    line = FS_TICK * 1.2
    for j, word in enumerate(("zones", "UEs")):
        ax.annotate(word, (0, 0), xycoords="axes fraction",
                    xytext=(-4, -7 - j * line), textcoords="offset points",
                    ha="right", va="top", fontsize=FS_TICK, color="#555555")
    ax.set_xlabel("region size: zones produced, UEs covered",
                  fontsize=FS_LABEL, labelpad=4)


def plot(arr, skipped):
    cols = dict(g=0, seed=1, n_ue=2, zones=3, ratio=4, zone2q=5, cen2q=6,
                zoneq=7, cenq=8, bdens=9, bits=10, exc=11, feas=12,
                shots_max=13, attempts=14, backed_off=15, ess_min=16,
                beta_min=17)
    gs = np.unique(arr[:, cols["g"]])

    def agg(key, band="sd"):
        m, lo, hi, x = [], [], [], []
        for g in gs:
            v = arr[arr[:, cols["g"]] == g, cols[key]]
            m.append(v.mean())
            lo.append(v.min() if band == "range" else v.mean() - v.std())
            hi.append(v.max() if band == "range" else v.mean() + v.std())
            x.append(arr[arr[:, cols["g"]] == g, cols["zones"]].mean())
        return np.array(x), np.array(m), np.array(lo), np.array(hi)

    x, ratio, rlo, rhi = agg("ratio", band="range")
    _, z2q, z2lo, z2hi = agg("zone2q")
    _, c2q, _, _ = agg("cen2q")

    n_ues = [arr[arr[:, cols["g"]] == g, cols["n_ue"]].mean() for g in gs]

    _, bits, _, _ = agg("bits")
    tot_kb = bits / 8 / 1024
    per_kb = tot_kb / x

    fig, (ax_c, ax_m, ax_q) = plt.subplots(
        3, 1, figsize=(FIG_W, 5.2), sharex=True,
        gridspec_kw=dict(height_ratios=[1.15, 1.15, 1]))
    panel_cost(ax_c, x, z2q, z2lo, z2hi, c2q)
    panel_comm(ax_m, x, tot_kb, per_kb)
    panel_quality(ax_q, x, ratio, rlo, rhi, n_ues)
    for ax, letter in ((ax_c, "a"), (ax_m, "b"), (ax_q, "c")):
        _letter(ax, letter)

    fig.subplots_adjust(left=0.205, right=0.975, top=0.99, bottom=0.115,
                        hspace=0.12)
    OUT.parent.mkdir(exist_ok=True)
    _save(fig, OUT, dpi=400, bbox_inches="tight", pad_inches=0.02)
    save_eps(fig, OUT.with_suffix(".eps"), bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"wrote {OUT}.pdf, .png and .eps")

    print("\n zones   UEs   ratio%      max zone 2q     centralized 2q   |B|%")
    for i, g in enumerate(gs):
        m = arr[:, cols["g"]] == g
        print(f" {x[i]:5.1f} {arr[m, cols['n_ue']].mean():5.0f}  "
              f"{ratio[i]:6.2f}+-{arr[m, cols['ratio']].std():4.2f}   "
              f"{z2q[i]:8.0f}         {c2q[i]:10.0f}   "
              f"{arr[m, cols['bdens']].mean():5.1f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--recollect", action="store_true")
    a = ap.parse_args()
    if a.recollect and CACHE.exists():
        CACHE.unlink()
    arr, skipped = load()
    plot(arr, skipped)
