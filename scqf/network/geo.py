import os
from dataclasses import dataclass

import numpy as np

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data")

AP_MASK_FILE = "ap_allowed_mask.png"
UE_MASK_FILE = "ue_allowed_mask.png"
BASEMAP_FILE = "campus.png"
BS_MAP_FILE = "real_bs.png"

BS_TO_CAMPUS = (2.50, 1.30, -335.0, 69.6)
BS_MERGE_PX = 18.0
BS_SNAP_MAX = 0.70
BS_CACHE = "bs_sites.npy"

M_PER_PX = 1500.0 / 1488.0

AP_SNAP_MAX = 0.55
AP_MIN_SEP = 0.35
_STRIDE_AP = 3
_STRIDE_UE = 2
_STRIDE_DEMAND = 8

_cache = {}


def _load(name):
    if name not in _cache:
        from PIL import Image
        path = os.path.join(DATA_DIR, name)
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{path} is missing; the campus rasters "
                f"({AP_MASK_FILE}, {UE_MASK_FILE}, {BASEMAP_FILE}) have to sit "
                f"in {DATA_DIR} for geo=True to work")
        _cache[name] = np.asarray(Image.open(path))
    return _cache[name]


def _mask(kind):
    return _load(AP_MASK_FILE if kind == "ap" else UE_MASK_FILE) > 0


def shape_px():
    return _mask("ap").shape


@dataclass(frozen=True)
class Window:
    g: int
    ppu: float
    col0: float
    row1: float
    side_px: int

    @property
    def side(self):
        return float(self.g)

    @property
    def x0(self):
        return 0.0

    @property
    def y0(self):
        return 0.0

    @property
    def x1(self):
        return float(self.g)

    @property
    def y1(self):
        return float(self.g)

    @property
    def lo(self):
        return np.zeros(2)

    @property
    def m_per_unit(self):
        return self.ppu * M_PER_PX

    def to_world(self, col, row):
        return ((np.asarray(col) - self.col0) / self.ppu,
                (self.row1 - np.asarray(row)) / self.ppu)

    def to_px(self, x, y):
        return (self.col0 + np.asarray(x) * self.ppu,
                self.row1 - np.asarray(y) * self.ppu)


def window_for(g):
    h, w = shape_px()
    side_px = min(h, w) - 1
    return Window(g=int(g), ppu=side_px / float(g),
                  col0=(w - 1 - side_px) / 2.0,
                  row1=(h - 1 + side_px) / 2.0,
                  side_px=int(side_px))


def _allowed_xy(kind, win, stride):
    key = ("xy", kind, win, stride)
    if key not in _cache:
        c0, r1 = win.to_px(win.x0, win.y0)
        c1, r0 = win.to_px(win.x1, win.y1)
        h, w = shape_px()
        r0, r1 = max(int(np.floor(r0)), 0), min(int(np.ceil(r1)) + 1, h)
        c0, c1 = max(int(np.floor(c0)), 0), min(int(np.ceil(c1)) + 1, w)
        sub = _mask(kind)[r0:r1:stride, c0:c1:stride]
        rr, cc = np.nonzero(sub)
        x, y = win.to_world(c0 + cc * stride, r0 + rr * stride)
        _cache[key] = np.stack([x, y], axis=1)
    return _cache[key]


def bs_sites():
    path = os.path.join(DATA_DIR, BS_CACHE)
    if "bs" not in _cache:
        if os.path.exists(path):
            _cache["bs"] = np.load(path)
        else:
            _cache["bs"] = _extract_bs()
            np.save(path, _cache["bs"])
    return _cache["bs"]


def _extract_bs():
    from scipy import ndimage as ndi
    from scipy.signal import fftconvolve
    from scipy.cluster.hierarchy import fcluster, linkage

    img = _load(BS_MAP_FILE)[..., :3].astype(int)
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    pin = ndi.binary_fill_holes(ndi.binary_closing(
        (b > 120) & (b - r > 50) & (b - g > 25), np.ones((3, 3))))

    lab, _ = ndi.label(pin)
    size = np.bincount(lab.ravel())[1:]
    alone = int(np.argmin(np.where((size > 900) & (size < 1400),
                                   size, 1 << 30))) + 1
    ys, xs = np.where(lab == alone)
    tpl = pin[max(ys.min() - 2, 0):ys.max() + 3,
              max(xs.min() - 2, 0):xs.max() + 3].astype(float)
    th, tw = tpl.shape
    ker = tpl - tpl.mean()
    norm = float((tpl * ker).sum())
    tip = int(np.where(tpl.any(axis=1))[0].max()) - th // 2

    work = pin.astype(float)
    hits = []
    while True:
        score = fftconvolve(work, ker[::-1, ::-1], mode="same") / norm
        found = 0
        while True:
            i = int(np.argmax(score))
            if score.flat[i] < 0.50:
                break
            y, x = divmod(i, score.shape[1])
            hits.append((x, y + tip))
            found += 1
            score[max(y - 13, 0):y + 14, max(x - 13, 0):x + 14] = -9.0
            y0, y1 = max(y - th // 2, 0), min(y - th // 2 + th, work.shape[0])
            x0, x1 = max(x - tw // 2, 0), min(x - tw // 2 + tw, work.shape[1])
            work[y0:y1, x0:x1] = np.minimum(work[y0:y1, x0:x1],
                                            1 - tpl[:y1 - y0, :x1 - x0])
        if found == 0:
            break

    sx, sy, dx, dy = BS_TO_CAMPUS
    xy = np.array(hits, dtype=float) * np.array([sx, sy]) + np.array([dx, dy])
    group = fcluster(linkage(xy, "single"), t=BS_MERGE_PX, criterion="distance")
    return np.array([xy[group == k].mean(axis=0) for k in np.unique(group)])


def bs_sites_units(win):
    px = bs_sites()
    x, y = win.to_world(px[:, 0], px[:, 1])
    xy = np.stack([x, y], axis=1)
    keep = ((xy[:, 0] >= 0) & (xy[:, 0] <= win.g) &
            (xy[:, 1] >= 0) & (xy[:, 1] <= win.g))
    return xy[keep]


def _balanced_assign(d2, cap):
    n, k = d2.shape
    order = np.argsort(d2, axis=None)
    owner = np.full(n, -1, dtype=int)
    count = np.zeros(k, dtype=int)
    left = n
    for flat in order:
        p, a = flat // k, flat % k
        if owner[p] < 0 and count[a] < cap:
            owner[p] = a
            count[a] += 1
            left -= 1
            if left == 0:
                break
    return owner


def place_aps(rng, g, win, jitter=0.18, iters=8):
    cand = _allowed_xy("ap", win, _STRIDE_AP)
    demand = _allowed_xy("ue", win, _STRIDE_DEMAND)
    if len(cand) == 0:
        raise ValueError(f"no AP-allowed pixel in {win}")
    if len(demand) == 0:
        raise ValueError(f"no UE-allowed pixel in {win}")

    gx, gy = np.meshgrid(np.arange(g), np.arange(g))
    ap = np.stack([gx.ravel(), gy.ravel()], axis=1) + 0.5
    ap = ap + rng.normal(0.0, jitter, ap.shape)

    cap = int(np.ceil(len(demand) / len(ap)))
    for _ in range(iters):
        d2 = ((demand[:, None, :] - ap[None, :, :]) ** 2).sum(axis=2)
        owner = _balanced_assign(d2, cap)
        for k in range(len(ap)):
            mine = owner == k
            if mine.any():
                ap[k] = demand[mine].mean(axis=0)

    sites = bs_sites_units(win)
    free = np.ones(len(sites), bool)

    nearest = np.full(len(cand), np.inf)
    placed = []
    for p in ap:
        pick = None
        if len(sites):
            d = np.linalg.norm(sites - p, axis=1)
            ok = free & (d <= BS_SNAP_MAX)
            if placed:
                sep = np.linalg.norm(sites[:, None, :] - np.array(placed)[None],
                                     axis=2).min(axis=1)
                ok &= sep >= AP_MIN_SEP
            if ok.any():
                j = int(np.argmin(np.where(ok, d, np.inf)))
                free[j] = False
                pick = sites[j]
        if pick is None:
            d = np.linalg.norm(cand - p, axis=1)
            ok = (d <= AP_SNAP_MAX) & (nearest >= AP_MIN_SEP)
            if not ok.any():
                continue
            pick = cand[np.argmin(np.where(ok, d, np.inf))]
        placed.append(pick)
        nearest = np.minimum(nearest, np.linalg.norm(cand - pick, axis=1))
    return np.array(placed, dtype=float).reshape(-1, 2)


def place_ues(rng, n, win):
    cand = _allowed_xy("ue", win, _STRIDE_UE)
    if len(cand) == 0:
        raise ValueError(f"no UE-allowed pixel in {win}")
    idx = rng.integers(0, len(cand), size=n)
    half = 0.5 * _STRIDE_UE / win.ppu
    return cand[idx] + rng.uniform(-half, half, size=(n, 2))


def basemap(win, pad=0.0, wash=0.38, desat=0.85):
    img = _load(BASEMAP_FILE)
    h, w = img.shape[:2]
    c0, r1 = win.to_px(win.x0 - pad, win.y0 - pad)
    c1, r0 = win.to_px(win.x1 + pad, win.y1 + pad)
    r0, r1 = max(int(np.floor(r0)), 0), min(int(np.ceil(r1)) + 1, h)
    c0, c1 = max(int(np.floor(c0)), 0), min(int(np.ceil(c1)) + 1, w)

    rgb = img[r0:r1, c0:c1, :3].astype(float) / 255.0
    if img.shape[2] == 4:
        a = img[r0:r1, c0:c1, 3:4].astype(float) / 255.0
        rgb = rgb * a + (1.0 - a)
    lum = rgb @ np.array([0.2126, 0.7152, 0.0722])
    rgb = desat * lum[..., None] + (1.0 - desat) * rgb
    rgb = wash + (1.0 - wash) * rgb

    xa, ya = win.to_world(c0, r1 - 1)
    xb, yb = win.to_world(c1 - 1, r0)
    return rgb, (float(xa), float(xb), float(ya), float(yb))
