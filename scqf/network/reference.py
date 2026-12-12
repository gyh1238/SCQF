import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix


def _matrices(inst):
    cols, obj, ue_of, rb_of = [], [], [], []
    for i, (c, u) in enumerate(zip(inst.cand, inst.util)):
        for r, uu in zip(c, u):
            cols.append((i, int(r)))
            obj.append(float(uu))
            ue_of.append(i)
            rb_of.append(int(r))
    return np.array(ue_of), np.array(rb_of), np.array(obj), cols


def solve_centralized(inst, time_limit=120.0):
    ue_of, rb_of, obj, cols = _matrices(inst)
    n = len(obj)

    rows, cidx, vals, lo, hi = [], [], [], [], []
    nr = 0

    for i in range(inst.n_ue):
        k = np.where(ue_of == i)[0]
        rows += [nr] * len(k); cidx += list(k); vals += [1.0] * len(k)
        lo.append(1.0); hi.append(1.0); nr += 1

    for r in np.unique(rb_of):
        k = np.where(rb_of == r)[0]
        rows += [nr] * len(k); cidx += list(k); vals += [1.0] * len(k)
        lo.append(-np.inf); hi.append(float(inst.w_rb)); nr += 1

    ap_of = inst.rb_owner[rb_of]
    for a in np.unique(ap_of):
        k = np.where(ap_of == a)[0]
        rows += [nr] * len(k); cidx += list(k); vals += [1.0] * len(k)
        lo.append(-np.inf); hi.append(float(inst.w_ap)); nr += 1

    A = coo_matrix((vals, (rows, cidx)), shape=(nr, n))
    res = milp(c=-obj, constraints=LinearConstraint(A, lo, hi),
               integrality=np.ones(n), bounds=Bounds(0, 1),
               options=dict(time_limit=time_limit, presolve=True))
    if not res.success:
        return None, None, False
    x = np.round(res.x).astype(int)
    assign = {int(cols[k][0]): int(cols[k][1]) for k in np.where(x == 1)[0]}
    return float(obj @ x), assign, True


def check_feasible(inst):
    val, _, ok = solve_centralized(inst)
    return ok
