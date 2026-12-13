import numpy as np

from scqf.coordination.zone import (build_zone, enumerate_zone, sample_zone,
                       choose_execution_exponent)


def _marginal(codes, w, k, n_val, alpha=0.5):
    c = np.bincount(codes[:, k], weights=w, minlength=n_val).astype(float)
    return (c + alpha) / (c.sum() + alpha * n_val)


def _confidence(b):
    if len(b) < 2:
        return 1.0
    p = b[b > 0]
    return 1.0 + float((p * np.log(p)).sum()) / np.log(len(b))


def _ess(w):
    if len(w) == 0:
        return 0.0
    s1 = float(w.sum())
    s2 = float((w ** 2).sum())
    return s1 * s1 / s2 if s2 > 0 else 0.0


def _weights(util, d_lambda, n_target):
    if len(util) == 0:
        return np.zeros(0)
    lw = d_lambda * np.asarray(util, dtype=float)
    w = np.exp(lw - lw.max())
    s = w.sum()
    return w * (n_target / s) if s > 0 else np.ones(len(w))


def run_protocol(inst, part, beta, ubar, k_accept=200, k_min=25,
                 shot_budget=10_000, rng=None, collect=False, max_attempts=4,
                 use_joint=True):
    rng = rng or np.random.default_rng(0)
    last = None
    for attempt in range(max_attempts):
        res = _run_once(inst, part, beta, ubar, k_accept, k_min,
                        shot_budget, rng, collect, use_joint)
        res["attempts"] = attempt + 1
        last = res
        if res["feasible"]:
            return res
    return last


def _run_once(inst, part, beta, ubar, k_accept, k_min, shot_budget, rng,
              collect, use_joint=True):
    lam = beta / ubar

    zones, reports = [], []
    for z in range(part.n_zones):
        zone = build_zone(inst, part, z)
        if zone.n_ue == 0:
            continue
        rows, pref, uref = enumerate_zone(zone, lam)
        beta_z, mu_z, shots, k_eff = choose_execution_exponent(
            zone, beta, ubar, k_accept, shot_budget)
        lam_z = beta_z / ubar
        codes, util, mu_hat, draws = sample_zone(zone, lam_z, k_eff, rng)
        w = _weights(util, lam - lam_z, max(len(util), 1))
        zones.append(zone)
        reports.append(dict(zone=zone, rows=rows, pref=pref, uref=uref,
                            beta_z=beta_z, mu=mu_z, mu_hat=mu_hat,
                            codes=codes, util=util, weights=w,
                            k_eff=k_eff, shots=shots, ess=_ess(w)))

    holders = {}
    for ri, rep in enumerate(reports):
        for k in rep["zone"].boundary_local:
            holders.setdefault(rep["zone"].ue[k], []).append((ri, k))
    bnd = [i for i, hs in holders.items() if len(hs) > 1]

    base = [rep["codes"].copy() for rep in reports]
    base_w = [rep["weights"].copy() for rep in reports]
    base_u = [rep["util"].copy() for rep in reports]
    feas = [rep["rows"] for rep in reports]

    committed = {}
    exceptions = 0
    exc_by_zone = [0] * len(reports)
    backtracks = 0
    trace = []

    def zone_pins(ri, extra=None):
        zone = reports[ri]["zone"]
        extra = extra or {}
        pins = {}
        for kk in range(zone.n_ue):
            u = zone.ue[kk]
            if u in extra:
                pins[kk] = int(extra[u])
            elif u in committed:
                pins[kk] = committed[u]
        return pins

    def cond_ok(ri, pins):
        rows = feas[ri]
        if len(rows) == 0:
            return False
        m = np.ones(len(rows), dtype=bool)
        for k, v in pins.items():
            m &= rows[:, k] == v
        return bool(m.any())

    def conditioned(ri):
        zone = reports[ri]["zone"]
        rows = base[ri]
        if len(rows) == 0:
            return rows, base_w[ri], base_u[ri]
        m = np.ones(len(rows), dtype=bool)
        for kk in range(zone.n_ue):
            if zone.ue[kk] in committed:
                m &= rows[:, kk] == committed[zone.ue[kk]]
        return rows[m], base_w[ri][m], base_u[ri][m]

    bnd_set = set(bnd)

    def admissible(i, v, extra=None):
        e = dict(extra or {})
        e[i] = int(v)
        return all(cond_ok(ri, zone_pins(ri, e)) for ri, k in holders[i])

    def neighbours(i):
        s = set()
        for ri, _ in holders[i]:
            zone = reports[ri]["zone"]
            s |= {zone.ue[kk] for kk in range(zone.n_ue)
                  if zone.ue[kk] in bnd_set and zone.ue[kk] not in committed}
        s.discard(i)
        return s

    def safe(i, v):
        if not admissible(i, v):
            return False
        e = {i: int(v)}
        for j in neighbours(i):
            if not any(admissible(j, w, e) for w in range(len(inst.cand[j]))):
                return False
        return True

    def value_order(i, b):
        vals = [int(v) for v in np.argsort(-b)]
        good = [v for v in vals if safe(i, v)]
        return good + [v for v in vals if v not in good]

    seq = []
    order_of, pos_of, belief_of = {}, {}, {}
    max_backtracks = 8 * max(len(bnd), 1)
    aborted = False
    level = 0

    while level < len(bnd):
        if backtracks > max_backtracks:
            aborted = True
            break

        if level == len(seq):
            kept = [conditioned(ri) if use_joint else (base[ri], base_w[ri],
                                                       base_u[ri])
                    for ri in range(len(reports))]
            best_i, best_conf, best_b = None, -1.0, None
            for i in bnd:
                if i in committed:
                    continue
                n_val = len(inst.cand[i])
                b = np.ones(n_val)
                for ri, k in holders[i]:
                    ck, wk, _ = kept[ri]
                    if len(ck) == 0:
                        continue
                    b *= _marginal(ck, wk, k, n_val)
                b = b / b.sum()
                conf = _confidence(b)
                if conf > best_conf:
                    best_i, best_conf, best_b = i, conf, b
            seq.append(best_i)
            order_of[best_i] = value_order(best_i, best_b)
            pos_of[best_i] = -1
            belief_of[best_i] = (best_b.copy(), best_conf)

        i = seq[level]
        p = pos_of[i] + 1
        while p < len(order_of[i]) and not admissible(i, order_of[i][p]):
            p += 1

        if p < len(order_of[i]):
            committed[i] = int(order_of[i][p])
            pos_of[i] = p
            level += 1
            for ri, _ in holders[i]:
                ck, wk, _ = conditioned(ri)
                if _ess(wk) < k_min:
                    rep = reports[ri]
                    zone = rep["zone"]
                    lam_z = rep["beta_z"] / ubar
                    new, new_u, _, _ = sample_zone(zone, lam_z, rep["k_eff"],
                                                   rng, pinned=zone_pins(ri))
                    if len(new):
                        base[ri] = new
                        base_u[ri] = new_u
                        base_w[ri] = _weights(new_u, lam - lam_z, max(len(new_u), 1))
                        exceptions += 1
                        exc_by_zone[ri] += 1
        else:
            committed.pop(i, None)
            pos_of[i] = -1
            del seq[level:]
            level -= 1
            backtracks += 1
            if level < 0:
                aborted = True
                break
            committed.pop(seq[level], None)

    for u in seq:
        if u in committed:
            b, c = belief_of[u]
            trace.append(dict(ue=u, belief=b, value=committed[u], conf=c))

    assign = {}
    final_resamples = 0
    for ri, rep in enumerate(reports):
        zone = rep["zone"]
        cand_rows, _, cand_u = conditioned(ri)
        if len(cand_rows) == 0:
            lam_z = rep["beta_z"] / ubar
            cand_rows, cand_u, _, _ = sample_zone(zone, lam_z, rep["k_eff"],
                                                  rng, pinned=zone_pins(ri))
            final_resamples += 1
            exc_by_zone[ri] += 1
        if len(cand_rows) == 0:
            continue
        pick = cand_rows[int(np.argmax(cand_u))]
        for k in range(zone.n_ue):
            i = zone.ue[k]
            if i in committed:
                assign[i] = committed[i]
            elif i not in assign:
                assign[i] = int(pick[k])

    util_total = 0.0
    rb_load, ap_load = {}, {}
    ok_global = True
    for i, ci in assign.items():
        r = int(inst.cand[i][ci])
        util_total += float(inst.util[i][ci])
        rb_load[r] = rb_load.get(r, 0) + 1
        a = int(inst.rb_owner[r])
        ap_load[a] = ap_load.get(a, 0) + 1
    if any(v > inst.w_rb for v in rb_load.values()):
        ok_global = False
    if any(v > inst.w_ap for v in ap_load.values()):
        ok_global = False
    if len(assign) != inst.n_ue:
        ok_global = False

    bits = 0
    for ri, rep in enumerate(reports):
        zone = rep["zone"]
        w = sum(max(1, int(np.ceil(np.log2(len(zone.cand[k])))))
                for k in zone.boundary_local)
        bits += (1 + exc_by_zone[ri]) * rep["k_eff"] * (w + 32)

    out = dict(utility=util_total, feasible=ok_global, assign=assign,
               n_boundary=len(bnd), exceptions=exceptions,
               final_resamples=final_resamples, backtracks=backtracks,
               aborted=aborted, comm_bits=bits,
               shots_max=max((r["shots"] for r in reports), default=0.0),
               shots_total=sum(r["shots"] for r in reports),
               beta_min=min((r["beta_z"] for r in reports), default=beta),
               n_backed_off=sum(1 for r in reports if r["beta_z"] < beta - 1e-6),
               ess_min=min((r["ess"] for r in reports), default=0.0),
               mu_min=min((r["mu"] for r in reports), default=1.0),
               n_active_zones=len(reports))
    if collect:
        out["reports"] = reports
        out["trace"] = trace
        out["holders"] = holders
        out["committed"] = committed
        out["exc_by_zone"] = exc_by_zone
    return out
