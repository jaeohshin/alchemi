#!/usr/bin/env python
"""
09p — Turn per-edge ddG into the two CSVs the challenge actually wants.

This is the half of the pipeline that did not exist. Everything upstream of it
produces a ddG per edge per force field; the submission needs 50 rows of
per-compound potency plus one row per edge, in kcal/mol, with no NaN and no
missing compound. See notes/04_evidence_and_verdicts.md for the plan this implements and for which of
its choices are settled and which are not.

    108 edges  ->  per-species dG (cinnabar MLE)  ->  50 molecules  ->  CSVs

Two of those steps need a decision rather than an implementation, so this
script **refuses to guess**: `--ff` and `--microstates` have no defaults. The
point is that the choice is made once, in the open, and recorded in the output,
rather than falling out of a default nobody looked at. Mey et al. 4.1.

Fixed arithmetic, not a choice
-----------------------------
A 1:1 racemate is assayed as one compound, so each enantiomer sits at half the
total concentration and the *association* constants average:

    dG_app = -RT ln[ ( exp(-dG_R/RT) + exp(-dG_S/RT) ) / 2 ]

Protonation microstates take the same form with unequal weights,

    dG_app = -RT ln[ sum_i w_i exp(-dG_i/RT) ]

and those weights come from a pKa this project does not have. That is why
`--microstates` is a required argument and why `dominant` prints the weights it
used along with the note that chose them.

Usage
-----
    # prove the plumbing before any real number depends on it
    python scripts/09p_assemble_submission.py --synthetic \
        --ff average --microstates dominant --out /tmp/dryrun

    # the real thing, once the edges are in
    python scripts/09p_assemble_submission.py \
        --ff average --microstates dominant --out outputs/submission
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
NET = ROOT / "outputs" / "network" / "edges.csv"
BLINDED = ROOT / "data" / "raw" / "alchemistry-2027-challenge_TEST_BLINDED.csv"

# kcal/mol at the simulation temperature.
RT_KCAL = 0.0019872041 * 298.15

# Populations of the protonation microstates at pH 7.5, for `--microstates
# dominant`. These are NOT computed here: they are read off the literature pKa
# ranges in notes/01_system_and_setup.md, and the note is carried into the output so that nobody
# reads a weight of 1.0 as a measurement.
#
#   A_027  both amines pKa 8.5-9.3  -> +2 is >90% populated, minor state is
#          worth ~0.06 kcal/mol, so taking the dominant state loses little
#   A_052  pKa 6.8-7.5              -> the +2 fraction is anywhere from 0.17 to
#          0.50. Taking +1 as dominant is a DECISION, not a measurement, and it
#          is wrong by up to ~0.6 kcal/mol on this one compound
DOMINANT_MICROSTATE = {
    "A_027": ({"A_027": 1.0, "A_027_q1": 0.0},
              "pKa 8.5-9.3 (notes/01_system_and_setup.md): the +2 state is >90% populated at "
              "pH 7.5; the minor state would shift dG by ~0.06 kcal/mol"),
    "A_052": ({"A_052": 1.0, "A_052_q2": 0.0},
              "pKa 6.8-7.5 (notes/01_system_and_setup.md): +1 taken as dominant, but the +2 "
              "fraction is 0.17-0.50 across that range. THIS IS A CHOICE, not "
              "a measurement, and it is wrong by up to ~0.6 kcal/mol here"),
}

FFS = ("gaff2", "openff230")


# ------------------------------------------------------------------ inputs ---

def read_network() -> list[dict]:
    with NET.open() as fh:
        return list(csv.DictReader(fh))


def read_official() -> list[dict]:
    with BLINDED.open() as fh:
        return list(csv.DictReader(fh))


def species_to_molecule(net: list[dict]) -> dict[str, str]:
    m: dict[str, str] = {}
    for r in net:
        m[r["species_A"]] = r["molecule_A"]
        m[r["species_B"]] = r["molecule_B"]
    return m


def read_edge(edge_id: str, ff: str) -> tuple[float, float] | None:
    """(ddG, err) in kcal/mol for one edge in one force field, or None."""
    p = RUN_ROOT / edge_id / ff / "edge_replicates.json"
    if not p.exists():
        return None
    try:
        d = json.loads(p.read_text())
    except ValueError:
        return None
    v, e = d.get("ddG_mean_kcal"), d.get("ddG_err_kcal")
    if v is None or e is None or not math.isfinite(v) or not math.isfinite(e):
        return None
    return float(v), float(e)


def combine_force_fields(per_ff: dict[str, tuple[float, float]], how: str
                         ) -> tuple[float, float, float | None]:
    """Return (ddG, err, ff_spread). ff_spread is None unless averaging.

    Averaging follows Gapsys et al. 2020, which averages the two force fields
    precisely because they disagree. The disagreement is not thrown away: half
    the gap is reported as a systematic term beside the statistical error, so a
    reader can see which edges the two models fight over.
    """
    if how in FFS:
        v, e = per_ff[how]
        return v, e, None
    vs = [per_ff[f][0] for f in FFS]
    es = [per_ff[f][1] for f in FFS]
    mean = sum(vs) / 2
    stat = math.sqrt(sum(e ** 2 for e in es)) / 2
    spread = abs(vs[0] - vs[1]) / 2
    return mean, math.hypot(stat, spread), spread


# -------------------------------------------------------------------- MLE ---

def run_mle(edges: list[tuple[str, str, float, float]]
            ) -> tuple[dict[str, float], dict[str, float], object]:
    """Per-species dG and its uncertainty, from cinnabar's MLE."""
    from cinnabar import FEMap
    from openff.units import unit

    fe = FEMap()
    for a, b, v, e in edges:
        fe.add_relative_calculation(a, b, v * unit.kilocalorie_per_mole,
                                    max(e, 1e-6) * unit.kilocalorie_per_mole,
                                    source="pmx/BAR")
    if not fe.check_weakly_connected():
        raise SystemExit(
            "the edge graph is not connected — some species would have no dG "
            "at all, and the submission forbids a missing row. Check which "
            "edges were excluded (notes/04_evidence_and_verdicts.md section 3: minimum degree is 2, so "
            "losing two edges at one node orphans it)")
    fe.generate_absolute_values()
    df = fe.get_absolute_dataframe()
    df = df[df["computational"].fillna(False)]
    dg = dict(zip(df["label"].astype(str), df["DG (kcal/mol)"].astype(float)))
    err = dict(zip(df["label"].astype(str),
                   df["uncertainty (kcal/mol)"].astype(float)))
    return dg, err, fe


# ----------------------------------------------------- species -> molecule ---

def boltzmann_combine(dgs: list[float], errs: list[float], weights: list[float]
                      ) -> tuple[float, float]:
    """-RT ln sum_i w_i exp(-dG_i/RT), with the error propagated analytically.

    The derivative of the result with respect to dG_i is the Boltzmann-weighted
    population of state i, so a state with weight zero contributes no error,
    and a dominant state passes its error through unchanged -- which is the
    behaviour you want and a useful check that the algebra is right.
    """
    w = np.asarray(weights, dtype=float)
    g = np.asarray(dgs, dtype=float)
    e = np.asarray(errs, dtype=float)
    keep = w > 0
    if not keep.any():
        raise ValueError("all microstate weights are zero")
    w, g, e = w[keep], g[keep], e[keep]
    shift = g.min()                       # for numerical stability
    terms = w * np.exp(-(g - shift) / RT_KCAL)
    total = terms.sum()
    dg = shift - RT_KCAL * math.log(total)
    frac = terms / total                  # d(dG)/d(dG_i)
    return float(dg), float(np.sqrt(((frac * e) ** 2).sum()))


def microstate_weights(molecule: str, species: list[str], how: str,
                       table: dict) -> tuple[dict[str, float], str]:
    if how == "equal":
        n = len(species)
        return ({s: 1.0 / n for s in species},
                f"--microstates equal: {n} states weighted 1/{n}, which is an "
                f"assumption, not a pKa")
    if how == "dominant":
        if molecule in table:
            w, note = table[molecule]
            missing = set(species) - set(w)
            if missing:
                raise SystemExit(f"{molecule}: no weight given for {missing}")
            return {s: w[s] for s in species}, note
        n = len(species)
        return ({s: 1.0 / n for s in species},
                f"racemate: {n} enantiomers at 1:1, which is the assay's own "
                f"composition and not an assumption")
    raise SystemExit(f"unknown --microstates {how}")


def collapse_network(spreads: dict, by_id: dict, mol_dg: dict,
                     weights: dict[str, dict[str, float]], how: str
                     ) -> tuple[list[dict], dict]:
    """Species-level edges -> one row per molecule pair.

    The two do not correspond one to one, and the dry run is how we found out.
    108 species edges are 2 within-molecule edges plus 99 distinct molecule
    pairs, 7 of which carry two species edges each; every one of those 7
    involves a racemate, since R and S each have their own edge to the partner,
    and the submission rejects a duplicated pair.

    The dry run then found something worse. Nine species edges land on a
    microstate that `--microstates dominant` weights to **zero** -- six on
    `A_027_q1` and three on `A_052_q2`. Quoting those under the molecule's name
    reports a ddG to a state the prediction file has discarded, and on the
    synthetic data that disagreed with the molecule-level value by up to
    2.6 kcal/mol. Those edges are not wasted -- the MLE uses them to place the
    microstate, and the charge bridge carries that to the state we keep -- but
    they are not a measurement of the molecule-level edge.

    So `measured` means measured *where it is well defined*: where every species
    on both ends carries a non-zero weight. Where it is not, the pair falls back
    to the molecule-level difference, and the count is reported rather than
    buried.

    `measured`   the inverse-variance mean of the species edges. These are the
                 numbers actually computed, which is what a reader re-deriving
                 their own MLE from the file needs. Still an approximation for a
                 racemate: a molecule's dG is a Boltzmann combination, and the
                 difference of two combinations equals the weighted mean of the
                 species ddG only when the enantiomers' dG agree.

    `from-mle`   the difference of the combined per-molecule dG, so this file
                 and predictions.csv agree by construction. But the error is
                 then a propagation of two MLE absolute uncertainties, and
                 feeding MLE output back into someone else's MLE is circular.

    Whichever is chosen, the gap between the two is printed, so the choice can
    be audited rather than trusted.
    """
    def kept(species: str, molecule: str) -> bool:
        w = weights.get(molecule)
        return True if w is None else w.get(species, 0.0) > 0.0

    pairs: dict[tuple[str, str], list[tuple[float, float]]] = {}
    ill_defined: set[tuple[str, str]] = set()
    for eid, (v, e, _spread) in spreads.items():
        r = by_id[eid]
        a, b = r["molecule_A"], r["molecule_B"]
        if a == b:
            continue           # a protonation-microstate edge is not a network edge
        key = (a, b) if a < b else (b, a)
        pairs.setdefault(key, [])
        if not (kept(r["species_A"], a) and kept(r["species_B"], b)):
            ill_defined.add(key)
            continue
        pairs[key].append((v if (a, b) == key else -v, e))

    rows, disagreements, fell_back = [], [], []
    for (a, b), obs in sorted(pairs.items()):
        from_mle = from_mle_err = None
        if a in mol_dg and b in mol_dg:
            from_mle = mol_dg[b][0] - mol_dg[a][0]
            from_mle_err = float(math.hypot(mol_dg[a][1], mol_dg[b][1]))
        if obs:
            w = np.array([1.0 / max(e, 1e-6) ** 2 for _v, e in obs])
            vals = np.array([v for v, _e in obs])
            measured = float((vals * w).sum() / w.sum())
            measured_err = float(1.0 / math.sqrt(w.sum()))
        else:
            if from_mle is None:
                continue                      # nothing to say about this pair
            measured, measured_err = from_mle, from_mle_err
            fell_back.append((a, b))
        if from_mle is None:
            from_mle, from_mle_err = measured, measured_err
        if len(obs) > 1 or abs(from_mle - measured) > 0.05:
            disagreements.append((a, b, len(obs), measured, from_mle))
        v, e = ((measured, measured_err) if how == "measured"
                else (from_mle, from_mle_err))
        rows.append({"Molecule_Name_A": a, "Molecule_Name_B": b,
                     "denv2_ns2b_ns3_potency_predicted_ddg": f"{v:.4f}",
                     "denv2_ns2b_ns3_potency_predicted_ddg_uncertainty":
                         f"{e:.4f}"})

    if ill_defined:
        print(f"\n  {len(ill_defined)} molecule pair(s) have species edges "
              f"landing on a zero-weight microstate; those edges are not a "
              f"molecule-level measurement and were not averaged in:")
        for a, b in sorted(ill_defined):
            print(f"    {a}-{b}")
    if fell_back:
        print(f"  {len(fell_back)} of those had no well-defined species edge "
              f"left and fell back to the molecule-level difference: "
              f"{', '.join(f'{a}-{b}' for a, b in sorted(fell_back))}")
    if disagreements:
        print(f"\n  network ddG: the two rules differ on "
              f"{len(disagreements)} of {len(pairs)} pairs "
              f"(using --network-ddg {how}); largest:")
        for a, b, n, m, g in sorted(disagreements,
                                    key=lambda t: -abs(t[3] - t[4]))[:8]:
            print(f"    {a}-{b} ({n} species edge{'s' if n != 1 else ''}): "
                  f"measured {m:+.3f} vs from-mle {g:+.3f} "
                  f"({g - m:+.3f} kcal/mol)")
    return rows, {"pairs_with_zero_weight_species_edge": sorted(ill_defined),
                  "pairs_fallen_back_to_mle": sorted(fell_back),
                  "n_pairs_where_rules_differ": len(disagreements)}


# ------------------------------------------------------------- validation ---

def validate(rows: list[dict], official: list[dict], net_rows: list[dict]
             ) -> list[str]:
    """Everything the challenge checks, checked here instead of at the deadline."""
    problems = []
    want = [r["Molecule_Name"] for r in official]
    got = [r["Molecule_Name"] for r in rows]
    if len(rows) != 50:
        problems.append(f"{len(rows)} rows, the schema demands exactly 50")
    if got != want:
        missing, extra = set(want) - set(got), set(got) - set(want)
        if missing:
            problems.append(f"missing compounds: {sorted(missing)}")
        if extra:
            problems.append(f"compounds not in the official 50: {sorted(extra)}")
        if not missing and not extra:
            problems.append("rows are not in the official order")
    smiles = {r["Molecule_Name"]: r["CXSMILES (CDD Compatible)"] for r in official}
    for r in rows:
        for col in ("denv2_ns2b_ns3_potency_predicted",
                    "denv2_ns2b_ns3_potency_predicted_uncertainty"):
            v = r[col]
            if v == "" or not math.isfinite(float(v)):
                problems.append(f"{r['Molecule_Name']}: {col} is {v!r}")
        if r["CXSMILES (CDD Compatible)"] != smiles.get(r["Molecule_Name"]):
            problems.append(f"{r['Molecule_Name']}: CXSMILES does not match the "
                            f"challenge's own string")
    seen = set()
    for r in net_rows:
        a, b = r["Molecule_Name_A"], r["Molecule_Name_B"]
        if a == b:
            problems.append(f"self-loop on {a}")
        if (a, b) in seen or (b, a) in seen:
            problems.append(f"duplicate edge {a}-{b}")
        seen.add((a, b))
    return problems


# -------------------------------------------------------------------- main ---

def synthetic_edges(net: list[dict], seed: int = 0
                    ) -> dict[str, dict[str, tuple[float, float]]]:
    """Invent a self-consistent set of ddG, to prove the chain before real ones.

    Drawn from a planted per-species dG so the MLE has a right answer to find:
    if the recovered dG do not match the planted ones up to a constant, the
    plumbing is wrong and we find out now rather than in January.
    """
    rng = np.random.default_rng(seed)
    species = sorted({r["species_A"] for r in net} | {r["species_B"] for r in net})
    truth = {s: float(v) for s, v in zip(species, rng.normal(-9, 1.5, len(species)))}
    out: dict[str, dict[str, tuple[float, float]]] = {}
    for r in net:
        per_ff = {}
        for ff in FFS:
            true = truth[r["species_B"]] - truth[r["species_A"]]
            err = 0.25
            per_ff[ff] = (true + float(rng.normal(0, err)), err)
        out[r["edge_id"]] = per_ff
    out["_truth"] = truth                                    # type: ignore[assignment]
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ff", required=True, choices=list(FFS) + ["average"],
                    help="how to combine the two force fields. No default: "
                         "notes/04_evidence_and_verdicts.md section 5(b) leaves this open")
    ap.add_argument("--microstates", required=True,
                    choices=["dominant", "equal"],
                    help="how to weight protonation microstates. No default: "
                         "notes/04_evidence_and_verdicts.md section 5(d) leaves this open")
    ap.add_argument("--network-ddg", required=True,
                    choices=["measured", "from-mle"],
                    help="how to collapse species edges onto molecule pairs. "
                         "No default: the dry run discovered this choice and "
                         "notes/04_evidence_and_verdicts.md records it as open")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--synthetic", action="store_true",
                    help="invent self-consistent ddG and check the chain "
                         "recovers the planted dG; writes nothing real")
    args = ap.parse_args()

    net = read_network()
    official = read_official()
    sp2mol = species_to_molecule(net)

    # ---- gather per-edge ddG -------------------------------------------------
    truth = None
    if args.synthetic:
        got = synthetic_edges(net)
        truth = got.pop("_truth")
    else:
        got = {}
        for r in net:
            per_ff = {f: read_edge(r["edge_id"], f) for f in FFS}
            need = FFS if args.ff == "average" else (args.ff,)
            if all(per_ff[f] is not None for f in need):
                got[r["edge_id"]] = {f: per_ff[f] for f in need
                                     if per_ff[f] is not None}

    print(f"edges with a ddG: {len(got)} of {len(net)}")
    if not got:
        raise SystemExit("no edges have a ddG yet — nothing to assemble")

    edges, spreads = [], {}
    by_id = {r["edge_id"]: r for r in net}
    for eid, per_ff in got.items():
        v, e, spread = combine_force_fields(per_ff, args.ff)
        r = by_id[eid]
        edges.append((r["species_A"], r["species_B"], v, e))
        spreads[eid] = (v, e, spread)

    # ---- MLE over species ----------------------------------------------------
    dg, dg_err, fe = run_mle(edges)
    print(f"MLE: {len(dg)} species, graph connected")

    if truth is not None:
        common = sorted(set(dg) & set(truth))
        a = np.array([dg[s] for s in common])
        b = np.array([truth[s] for s in common])
        resid = (a - a.mean()) - (b - b.mean())
        print(f"synthetic check: recovered dG match the planted ones to "
              f"RMS {np.sqrt((resid ** 2).mean()):.3f} kcal/mol "
              f"(max {np.abs(resid).max():.3f}) after mean-centring")

    # ---- species -> molecule -------------------------------------------------
    by_mol: dict[str, list[str]] = {}
    for s, m in sp2mol.items():
        by_mol.setdefault(m, []).append(s)

    notes: dict[str, str] = {}
    weights: dict[str, dict[str, float]] = {}
    mol_dg: dict[str, tuple[float, float]] = {}
    for m, species in sorted(by_mol.items()):
        species = sorted(species)
        if any(s not in dg for s in species):
            continue
        if len(species) == 1:
            mol_dg[m] = (dg[species[0]], dg_err[species[0]])
            continue
        w, note = microstate_weights(m, species, args.microstates,
                                     DOMINANT_MICROSTATE)
        notes[m] = note
        weights[m] = w
        mol_dg[m] = boltzmann_combine([dg[s] for s in species],
                                      [dg_err[s] for s in species],
                                      [w[s] for s in species])
        print(f"  {m}: {' + '.join(f'{s}x{w[s]:.2f}' for s in species)} "
              f"-> {mol_dg[m][0]:+.3f} +- {mol_dg[m][1]:.3f} kcal/mol")
        print(f"      {note}")

    # ---- write ---------------------------------------------------------------
    smiles = {r["Molecule_Name"]: r["CXSMILES (CDD Compatible)"] for r in official}
    rows = []
    for r in official:
        m = r["Molecule_Name"]
        if m not in mol_dg:
            print(f"  ! {m} has no dG — the submission would be short a row")
            continue
        v, e = mol_dg[m]
        rows.append({"Molecule_Name": m,
                     "CXSMILES (CDD Compatible)": smiles[m],
                     "denv2_ns2b_ns3_potency_predicted": f"{v:.4f}",
                     "denv2_ns2b_ns3_potency_predicted_uncertainty": f"{e:.4f}"})

    net_rows, net_meta = collapse_network(spreads, by_id, mol_dg, weights,
                                          args.network_ddg)

    problems = validate(rows, official, net_rows)
    args.out.mkdir(parents=True, exist_ok=True)
    meta = {"ff_combination": args.ff, "microstates": args.microstates,
            "network_ddg": args.network_ddg,
            "network_collapse": net_meta,
            "microstate_notes": notes, "n_edges_used": len(got),
            "n_edges_total": len(net), "synthetic": args.synthetic,
            "validation_problems": problems}
    (args.out / "method_choices.json").write_text(json.dumps(meta, indent=2))

    if problems:
        print("\nNOT WRITING THE CSVs — the submission would be rejected:")
        for p in problems:
            print(f"  ! {p}")
        print(f"\nchoices recorded in {args.out / 'method_choices.json'}")
        raise SystemExit(1)

    for name, data, cols in (
            ("predictions.csv", rows, list(rows[0])),
            ("network.csv", net_rows, list(net_rows[0]))):
        with (args.out / name).open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(data)
        print(f"wrote {args.out / name} ({len(data)} rows)")
    print(f"choices recorded in {args.out / 'method_choices.json'}")


if __name__ == "__main__":
    main()
