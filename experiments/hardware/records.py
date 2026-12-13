import json
import os

from experiments.common import cases, inter_case

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")


def n2q(c):
    return sum(v for g, v in c.count_ops().items()
               if g in ("cx", "ecr", "cz", "rzz"))


def parse_demands(text):
    return [int(d) for d in text.split(",")] if text else None


def parse_cap(text):
    if text is None:
        return None
    caps = [int(c) for c in str(text).split(",")]
    return caps * 2 if len(caps) == 1 else caps


def select(only, k, demands=None, cap=None):
    if demands is not None:
        if only != "inter":
            raise SystemExit("--demands/--cap need --only inter")
        if cap is None:
            raise SystemExit("--demands and --cap go together")
        return [inter_case(demands, cap, k)]
    return [c for c in cases(k) if not only or c[0].startswith(only)]


def case_key(name, k, demands, cap):
    key = name.split(",")[0]
    if demands is not None:
        key += ("_d" + "-".join(str(d) for d in demands)
                + "_c" + "-".join(str(c) for c in cap))
    return f"{key}_k{k}"


def find(job_id):
    import glob
    found = glob.glob(os.path.join(OUT_DIR, f"*_{job_id}.json"))
    if not found:
        return None, {}
    with open(found[0], encoding="utf-8") as f:
        return found[0], json.load(f)


def save(record):
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(
        OUT_DIR, f"{record['backend']}_{record['case_key']}_{record['job_id']}.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(record, f, indent=1)
    return path


def report(name, r):
    print(f"  {name:<28} accept {r['accept']:.3f}   discard {r['discard']:.3f}"
          f"   TVD {r['tvd']:.3f}   infeas {r['infeas']:.4f}", flush=True)
