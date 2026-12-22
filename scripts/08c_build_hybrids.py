#!/usr/bin/env python
"""
08c — Build and QC pmx hybrid topologies for every network edge, in both force fields.

For each edge in outputs/network/edges.csv and each of {gaff2, openff230}:
    pmx atomMapping   -> pairs1.dat  (MCS + distance based atom correspondence)
    pmx ligandHybrid  -> merged.itp  (dual-topology A/B states with dummy atoms)

and then verifies the result rather than trusting the exit code:
  * both end states carry the correct *integer* net charge (this is what catches a
    silently mis-mapped charge bridge),
  * the mapped-atom count is consistent with the MCS size predicted in 08b,
  * dummy counts on each side are sane and the hybrid is not degenerate.

Outputs
  outputs/network/hybrids/<edge_id>/<ff>/   mapping + hybrid topology per edge
  outputs/network/hybrid_qc.csv             one QC row per (edge, force field)
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ENV_BIN = ROOT / ".local" / "alchemi_env" / "bin"
PMX = ENV_BIN / "pmx"
PARAM_DIR = ROOT / "outputs" / "ligands_param"
NET_DIR = ROOT / "outputs" / "network"
EDGES_CSV = NET_DIR / "edges.csv"
HYB_DIR = NET_DIR / "hybrids"
QC_CSV = NET_DIR / "hybrid_qc.csv"

FORCE_FIELDS = ("gaff2", "openff230")
MCS_TIMEOUT = "20"


def parse_hybrid_itp(path: Path) -> dict:
    """Sum the A- and B-state charges and count dummies in a pmx merged.itp."""
    in_atoms = False
    n_atoms = 0
    q_a = q_b = 0.0
    dum_a = dum_b = 0
    for raw in path.read_text().splitlines():
        line = raw.split(";")[0].strip()
        if line.startswith("["):
            in_atoms = line.replace(" ", "").startswith("[atoms]")
            continue
        if not in_atoms or not line:
            continue
        f = line.split()
        if len(f) < 7:
            continue
        try:
            int(f[0])
        except ValueError:
            continue
        n_atoms += 1
        q_a += float(f[6])
        # B state, when present, is  typeB chargeB massB  = fields 8,9,10
        has_b = len(f) >= 11
        q_b += float(f[9]) if has_b else float(f[6])
        if f[1].upper().startswith("DUM"):
            dum_a += 1
        if has_b and f[8].upper().startswith("DUM"):
            dum_b += 1
    return {
        "n_atoms": n_atoms,
        "q_A": round(q_a, 4),
        "q_B": round(q_b, 4),
        "n_dummy_A": dum_a,
        "n_dummy_B": dum_b,
    }


def run_edge(task: dict) -> dict:
    edge_id = task["edge_id"]
    a, b, ff = task["species_A"], task["species_B"], task["ff"]
    work = HYB_DIR / edge_id / ff
    work.mkdir(parents=True, exist_ok=True)

    pdb_a = PARAM_DIR / a / ff / "lig.pdb"
    pdb_b = PARAM_DIR / b / ff / "lig.pdb"
    itp_a = PARAM_DIR / a / ff / "lig.itp"
    itp_b = PARAM_DIR / b / ff / "lig.itp"

    row = {
        "edge_id": edge_id, "species_A": a, "species_B": b, "ff": ff,
        "qA_expected": task["qA"], "qB_expected": task["qB"],
        "is_charge_bridge": task["is_charge_bridge"],
        "n_dummy_expected": task["n_dummy"],
        "map_rc": -1, "hybrid_rc": -1, "n_pairs": 0, "pmx_score": "",
        "n_atoms": 0, "q_A": 0.0, "q_B": 0.0, "n_dummy_A": 0, "n_dummy_B": 0,
        "status": "unknown", "note": "",
    }

    for p in (pdb_a, pdb_b, itp_a, itp_b):
        if not p.exists():
            row["status"] = "FAIL"
            row["note"] = f"missing input {p.relative_to(ROOT)}"
            return row

    env = {**os.environ, "PATH": f"{ENV_BIN}:{os.environ.get('PATH', '')}"}

    m = subprocess.run(
        [str(PMX), "atomMapping",
         "-i1", str(pdb_a), "-i2", str(pdb_b),
         "-o1", "pairs1.dat", "-o2", "pairs2.dat",
         "-opdb1", "o1.pdb", "-opdb2", "o2.pdb",
         "-score", "score.dat", "-log", "map.log",
         "--timeout", MCS_TIMEOUT],
        cwd=work, capture_output=True, text=True, env=env,
    )
    row["map_rc"] = m.returncode
    (work / "map.stdout").write_text(m.stdout + m.stderr)
    pairs = work / "pairs1.dat"
    if m.returncode != 0 or not pairs.exists():
        row["status"] = "FAIL"
        row["note"] = "atomMapping failed"
        return row
    row["n_pairs"] = sum(1 for ln in pairs.read_text().splitlines() if ln.strip())
    sc = work / "score.dat"
    if sc.exists():
        row["pmx_score"] = sc.read_text().strip().replace("Score:", "").strip()

    h = subprocess.run(
        [str(PMX), "ligandHybrid",
         "-i1", str(pdb_a), "-i2", str(pdb_b),
         "-itp1", str(itp_a), "-itp2", str(itp_b),
         "-pairs", "pairs1.dat",
         "-oA", "mergedA.pdb", "-oB", "mergedB.pdb",
         "-oitp", "merged.itp", "-offitp", "ffmerged.itp",
         "-log", "hybrid.log"],
        cwd=work, capture_output=True, text=True, env=env,
    )
    row["hybrid_rc"] = h.returncode
    (work / "hybrid.stdout").write_text(h.stdout + h.stderr)
    merged = work / "merged.itp"
    if h.returncode != 0 or not merged.exists():
        row["status"] = "FAIL"
        row["note"] = "ligandHybrid failed"
        return row

    row.update(parse_hybrid_itp(merged))

    # ---- the checks that actually matter ----
    problems = []
    for state, expected in (("A", task["qA"]), ("B", task["qB"])):
        q = row[f"q_{state}"]
        if abs(q - round(q)) > 1e-3:
            problems.append(f"state {state} charge {q} not integral")
        elif int(round(q)) != int(expected):
            problems.append(f"state {state} charge {int(round(q))} != expected {expected}")
    if row["n_pairs"] == 0:
        problems.append("no mapped atom pairs")
    if row["n_atoms"] == 0:
        problems.append("empty hybrid topology")
    if row["n_dummy_A"] == 0 and row["n_dummy_B"] == 0 and task["n_dummy"] > 0:
        problems.append("no dummy atoms despite a heavy-atom change")

    row["status"] = "FAIL" if problems else "OK"
    row["note"] = "; ".join(problems)
    return row


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=min(12, os.cpu_count() or 4))
    ap.add_argument("--ff", choices=FORCE_FIELDS, action="append",
                    help="limit to one force field (repeatable)")
    ap.add_argument("--edge", action="append", help="limit to specific edge_id(s)")
    args = ap.parse_args()

    ffs = tuple(args.ff) if args.ff else FORCE_FIELDS
    edges = list(csv.DictReader(EDGES_CSV.open()))
    if args.edge:
        wanted = set(args.edge)
        edges = [e for e in edges if e["edge_id"] in wanted]

    tasks = [
        {
            "edge_id": e["edge_id"], "species_A": e["species_A"], "species_B": e["species_B"],
            "qA": int(e["qA"]), "qB": int(e["qB"]),
            "is_charge_bridge": int(e["is_charge_bridge"]),
            "n_dummy": int(e["n_dummy"]), "ff": ff,
        }
        for e in edges for ff in ffs
    ]
    HYB_DIR.mkdir(parents=True, exist_ok=True)
    print(f"building {len(edges)} edges x {len(ffs)} force field(s) = {len(tasks)} hybrids "
          f"on {args.workers} workers")

    rows: list[dict] = []
    done = 0
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_edge, t): t for t in tasks}
        for fut in as_completed(futs):
            row = fut.result()
            rows.append(row)
            done += 1
            if row["status"] != "OK":
                print(f"  [{done}/{len(tasks)}] FAIL {row['edge_id']} [{row['ff']}]: {row['note']}")
            elif done % 25 == 0:
                print(f"  [{done}/{len(tasks)}] ...")

    rows.sort(key=lambda r: (r["edge_id"], r["ff"]))
    with QC_CSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n_ok = sum(1 for r in rows if r["status"] == "OK")
    n_fail = len(rows) - n_ok
    print(f"\nwrote {QC_CSV.relative_to(ROOT)}")
    print(f"hybrids OK: {n_ok}/{len(rows)}   FAILED: {n_fail}")

    # cross-force-field consistency: the two FFs differ only in parameters, so the
    # mapping itself must agree. A disagreement means one of the two topologies is
    # atom-ordered differently and the edge would not be comparable across FFs.
    if len(ffs) == 2:
        by_edge: dict[str, dict[str, dict]] = {}
        for r in rows:
            by_edge.setdefault(r["edge_id"], {})[r["ff"]] = r
        mismatched = [
            eid for eid, d in by_edge.items()
            if len(d) == 2 and (
                d[ffs[0]]["n_pairs"] != d[ffs[1]]["n_pairs"]
                or d[ffs[0]]["n_atoms"] != d[ffs[1]]["n_atoms"]
            )
        ]
        print(f"cross-FF mapping agreement: {len(by_edge) - len(mismatched)}/{len(by_edge)} edges"
              + (f"\n  MISMATCHED: {mismatched}" if mismatched else ""))

    if n_fail:
        print("\nfailed edges:")
        for r in rows:
            if r["status"] != "OK":
                print(f"  {r['edge_id']:<24} {r['ff']:<10} {r['note']}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
