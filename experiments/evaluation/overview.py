import io

import numpy as np
import matplotlib.pyplot as plt
from PIL import Image

from experiments.evaluation import campus
from experiments.evaluation.campus_panels import panel_map, _tint

FIGURES = campus.ROOT / "figures"
CIRCUIT_W = 900
GAP = 25
DPI = 200


def _render(fig, dpi=DPI):
    buf = io.BytesIO()
    fig.savefig(buf, dpi=dpi, bbox_inches="tight", pad_inches=0.03, facecolor="white")
    plt.close(fig)
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def _sampled(r):
    rank = np.argsort(-r["uref"])
    key = {tuple(int(x) for x in row): t for t, row in enumerate(r["rows"][rank])}
    meas = np.zeros(len(rank))
    for row, wt in zip(r["codes"], r["weights"]):
        meas[key[tuple(int(x) for x in row)]] += wt
    return meas / meas.sum()


def _samples_strip(reports, zcol, width_px):
    fig, axes = plt.subplots(1, 2, figsize=(width_px / DPI, 1.75))
    for j, (ax, r) in enumerate(zip(axes, reports)):
        meas = _sampled(r)
        n = len(meas)
        ax.bar(np.arange(n), meas, width=0.9, color=_tint(zcol[r["zone"].idx], 0.85))
        pad = max(3, n * 0.16)
        ax.axvspan(n - 0.5, n + pad, color=_tint("#c1440e", 0.09), lw=0)
        ax.text(n + pad * 0.45, meas.max() * 0.5, "invalid", rotation=90,
                fontsize=6.5, color="#c1440e", ha="center", va="center")
        ax.set_xlim(-0.8, n + pad)
        ax.set_title(f"Zone {r['zone'].idx}: {r['zone'].n_ue} users, {n} valid assignments",
                     fontsize=7)
        ax.set_xlabel("valid assignments, best first", fontsize=6.8)
        if j == 0:
            ax.set_ylabel("sampled share", fontsize=6.8)
        ax.tick_params(labelsize=6.3)
    fig.tight_layout(w_pad=1.5)
    return _render(fig)


def main():
    ratio, seed, inst, part, res, opt = campus.run_seed(campus.SEED)
    active = [r for r in res["reports"] if r["zone"].n_ue > 0]
    cmap = plt.get_cmap("tab20")
    zcol = {z: cmap(i % 20) for i, z in
            enumerate(sorted(r["zone"].idx for r in active))}

    fig, ax = plt.subplots(figsize=(4.6, 5.0))
    panel_map(ax, inst, part, active, zcol, plain=True)
    zones = _render(fig, dpi=250)
    g = np.asarray(zones.convert("L")) < 200
    blank = np.where(~g.any(1))[0]
    cut = blank[blank > zones.height // 2][0]
    rest = np.where(g[cut:].any(1))[0] + cut
    map_img = zones.crop((0, 0, zones.width, cut))
    legend = zones.crop((0, rest[0], zones.width, rest[-1] + 1))
    cols = np.where((np.asarray(legend.convert("L")) < 200).any(0))[0]
    legend = legend.crop((cols[0], 0, cols[-1] + 1, legend.height))

    by_idx = {r["zone"].idx: r for r in active}
    strip = _samples_strip([by_idx[z] for z in campus.ZONE_PANELS], zcol, CIRCUIT_W)
    strip = strip.resize((CIRCUIT_W, round(strip.height * CIRCUIT_W / strip.width)),
                         Image.LANCZOS)

    circuit = Image.open(FIGURES / "circuit_structure.png").convert("RGB")
    circuit = circuit.resize((CIRCUIT_W, round(circuit.height * CIRCUIT_W / circuit.width)),
                             Image.LANCZOS)

    H = map_img.height
    out = Image.new("RGB", (map_img.width + GAP + CIRCUIT_W, H), "white")
    out.paste(map_img, (0, 0))
    x0 = map_img.width + GAP
    out.paste(legend, (x0 + (CIRCUIT_W - legend.width) // 2, H - legend.height))
    free = H - legend.height - circuit.height - strip.height
    step = max(0, free // 3)
    out.paste(circuit, (x0, step))
    out.paste(strip, (x0, 2 * step + circuit.height))
    path = FIGURES / "overview.png"
    out.save(path, optimize=True)
    print(f"wrote {path} {out.size}")


if __name__ == "__main__":
    main()
