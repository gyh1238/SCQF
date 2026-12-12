import matplotlib.pyplot as plt

from experiments.evaluation import campus as snap


def main():
    ratio, seed, inst, part, res, opt = snap.run_seed(snap.SEED)
    active = [r for r in res["reports"] if r["zone"].n_ue > 0]
    cmap = plt.get_cmap("tab20")
    zcol = {z: cmap(i % 20) for i, z in
            enumerate(sorted(r["zone"].idx for r in active))}
    fig, ax = plt.subplots(figsize=(4.6, 5.0))
    snap.panel_map(ax, inst, part, active, zcol, plain=True)
    out = snap.ROOT / "figures" / "campus_zones.png"
    fig.savefig(out, dpi=250, bbox_inches="tight", pad_inches=0.03, facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
