#!/usr/bin/env python
"""
09b — Run the pmx non-equilibrium switching protocol for one edge, both legs.

Per leg (complex, water):
  1. equilibrium MD at each end state (init-lambda 0 and 1), writing full-precision
     frames with velocities,
  2. N switching runs in each direction started from those frames
     (A->B driven by delta-lambda = +1/nsteps, B->A by -1/nsteps),
  3. pmx analyse over the forward/reverse dH/dl files -> dG for that leg.

Then  ddG = dG(complex) - dG(water)  in kJ/mol, reported also in kcal/mol.

Sampling comes from the edge's tier in outputs/network/production_plan.csv, so the
measured wall time is representative of what the full map would cost.

Usage
  python scripts/09b_run_pmx_edge.py --edge A_023__A_050 --ff gaff2
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import hashlib
import json
import os
import queue
import re
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Which GROMACS. This was a fixed path until three sites had to share one
# checkout: the gpfs tree carries two builds, gromacs-2025.6 (sm_89 only, for
# ada's RTX 4090s) and gromacs-2025.6-multi (sm_75/80/86/89/90, which is the
# only one that runs on syntax's A10 and A40 cards -- the sm_89 build reports
# such a GPU as "non-functional" and aborts before the first step, because PTX
# is forward-compatible only and cannot be JITed down an architecture).
# ALCHEMI_GMX picks one. It names the install PREFIX, not the binary, because
# that is what 00f_env.sh has always exported under this name and two meanings
# for one variable is how a site ends up silently running the wrong thing.
# Unset, the default is what it always was, so no existing invocation changes.
def _gmx_bin() -> Path:
    p = os.environ.get("ALCHEMI_GMX")
    if not p:
        return ROOT / ".local" / "gromacs-2025.6" / "bin" / "gmx"
    q = Path(p)
    return q / "bin" / "gmx" if q.is_dir() else q


GMX = _gmx_bin()
PMX = ROOT / ".local" / "alchemi_env" / "bin" / "pmx"
CFG_DIR = ROOT / "configs"
NET_DIR = ROOT / "outputs" / "network"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"

DT_PS = 0.002

# What 09o's end-state pose test can and cannot see, measured on the bridge edge
# by displacing state B's ligand by a known amount: it fires at 0.20 nm and is
# silent at 0.15, and a same-state control reads +0.002 +- 0.009 nm.
# Exit code for "refused before doing any work", which 09g must not count as a
# failure. Anything that has actually started and then broken exits 1.
REFUSED_BEFORE_WORK = 3

# What a leg did not have to do, because an earlier attempt had already done it.
# wall_hours measures the time this process spent, which is the cost of the run
# only when the run started from nothing. The one finished C_heavy edge reported
# its complex leg at 0.009 h -- 32 seconds -- because both equilibrations and
# all 240 switches were carried over from four earlier driver restarts. The
# result was sound and the cost was fiction, and it was about to be used to
# size the campaign. So the summary now says which it is.
_REUSED: list[str] = []

POSE_FLOOR_NOTE = "detects a shift of ~0.2 nm, silent below ~0.15"


def provenance() -> dict:
    """Where this number came from: site, host, and the GROMACS build.

    Three sites now feed one pool of results and two of them carry different
    GROMACS builds, so "which gmx produced this" stopped being answerable from
    the directory it sits in. Only the lines that can change a number are
    fingerprinted -- version, precision, SIMD, GPU and FFT backends -- not the
    whole --version banner, which also prints the build host and date and would
    make two identical builds look different.

    If two sites disagree on an edge, this is what says whether the build is a
    candidate explanation. It cannot prove the builds agree; that is what the
    single-point energy comparison is for.
    """
    keep = ("GROMACS version", "Precision", "SIMD instructions",
            "GPU support", "CUDA runtime", "FFT library")
    fields, out = {}, {}
    try:
        txt = subprocess.run([str(GMX), "--version"], capture_output=True,
                             text=True, timeout=120).stdout
        for line in txt.splitlines():
            if ":" in line:
                k, v = line.split(":", 1)
                if k.strip() in keep:
                    fields[k.strip()] = v.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    out["gmx_path"] = str(GMX)
    out["gmx_fields"] = fields
    out["gmx_build_id"] = hashlib.sha256(
        json.dumps(fields, sort_keys=True).encode()).hexdigest()[:12] if fields else None
    out["site"] = os.environ.get("ALCHEMI_SITE") or ""
    out["host"] = os.uname().nodename
    return out


def run(cmd: list[str], cwd: Path, stdin_text: str | None = None, quiet: bool = True) -> str:
    env = os.environ.copy()
    env.pop("GMXLIB", None)
    res = subprocess.run(cmd, cwd=cwd, env=env, input=stdin_text, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        raise RuntimeError(f"{' '.join(str(c) for c in cmd[:3])} failed:\n{res.stdout[-3000:]}")
    return res.stdout


def write_mdp(template: Path, out: Path, subs: dict[str, str]) -> None:
    text = template.read_text()
    for k, v in subs.items():
        text = text.replace(k, v)
    # A charge-bridge complex leg carries a flat-bottom restraint on the
    # co-alchemical ion (written by 09a). It must be present in EVERY stage --
    # equilibration and both switching directions -- because the frames that seed
    # the switches are drawn from the restrained ensemble; applying it to only
    # some stages would sample one ensemble and integrate work in another.
    # equilibration mdps are written in the leg dir, switching mdps one level
    # below it (switchAB/, switchBA/), so look in both
    for cand in (out.parent / "pull_coion.mdp",
                 out.parent.parent / "pull_coion.mdp"):
        if cand.exists():
            text = text.rstrip() + "\n\n" + cand.read_text()
            break
    out.write_text(text)


def mps_running() -> bool:
    """True if a CUDA MPS control daemon owned by this user is up."""
    res = subprocess.run(["pgrep", "-u", str(os.getuid()), "-f",
                          "nvidia-cuda-mps-control"],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return res.returncode == 0


# v-rescale coupling time. Gapsys et al. 2020 use 0.1 ps, and that is what the
# mdp templates in configs/ carry. It is repeated here because fix_tc has to
# rewrite the tau-t line anyway -- the complex leg couples two groups and so
# needs two values -- and a rewrite that invented its own number would silently
# override the templates. It did exactly that until 2026-12-22: the templates
# said 0.1 and every run came out at 0.5.
TAU_T = "0.1"


def tc_groups(leg: str) -> tuple[str, str, str]:
    """(tc-grps, tau-t, ref-t) — the water leg has no protein group to couple separately."""
    if leg == "complex":
        return ("Protein_LIG Water_and_ions", f"{TAU_T}     {TAU_T}",
                "298.15  298.15")
    return "System", TAU_T, "298.15"


def fix_tc(mdp: Path, leg: str, nstdhdl: str | None = None) -> None:
    grps, tau, ref = tc_groups(leg)
    text = mdp.read_text().replace("TCGRPS", grps)
    text = re.sub(r"^tau-t\s*=.*$", f"tau-t                   = {tau}", text, flags=re.M)
    text = re.sub(r"^ref-t\s*=.*$", f"ref-t                   = {ref}", text, flags=re.M)
    mdp.write_text(text)
    assert_protocol(mdp, nstdhdl)


# The settings this project has committed to following, from Gapsys et al. 2020
# (see notes/03_protocol_and_principles.md). Checked on the mdp file that
# grompp is actually about to read, not on the template, because the template
# is only the start of the story: substitutions and fix_tc both rewrite lines,
# and a rewrite that disagrees with the protocol used to pass unnoticed.
# Every row of the conformance table in notes/03_protocol_and_principles.md that an mdp file can carry.
# The six that were here first were the ones a bug had already been found in;
# the rest were claimed in writing as "match" and never checked, which is the
# same gap Principle 5 was written about. A claim nobody verifies is a claim
# about the template at best, and tau-t showed what the template is worth.
PROTOCOL = {
    "rcoulomb": "1.1",
    "rvdw": "1.1",
    "rvdw-switch": "1.0",
    "vdw-modifier": "Potential-switch",
    "tau-p": "5.0",
    "ref-t": "298.15",
    # PME grid spacing, claimed as 0.12 nm against the reference.
    "fourierspacing": "0.12",
    # LINCS on h-bonds.
    "constraints": "h-bonds",
    "constraint-algorithm": "lincs",
    # Dispersion correction, claimed as EnerPres.
    "DispCorr": "EnerPres",
    # Thermostat and barostat by name, not only by their time constants. The
    # barostat is a documented, justified departure (C-rescale for
    # Parrinello-Rahman) and asserting it is how the departure stays the one
    # that was argued for rather than whatever a later edit leaves behind.
    "tcoupl": "V-rescale",
    "pcoupl": "C-rescale",
    # Soft core. The reference states no values, so these cannot be compared
    # to it -- but they are ours and they must not drift.
    "sc-alpha": "0.3",
    "sc-power": "1",
    "sc-sigma": "0.25",
}


def assert_protocol(mdp: Path, nstdhdl: str | None = None) -> None:
    """Check the mdp grompp is about to read against the committed protocol.

    nstdhdl is the one key that legitimately differs between the two runs --
    0 for equilibration, 1 for switching -- so it is passed in rather than
    listed above. Passing it is how a switch run that silently stopped
    writing dH/dl would be caught.
    """
    text = mdp.read_text()
    want_all = {**PROTOCOL, "tau-t": TAU_T}
    if nstdhdl is not None:
        want_all["nstdhdl"] = nstdhdl
    bad = []
    for key, want in want_all.items():
        m = re.search(rf"^{re.escape(key)}\s*=\s*(.+?)\s*$", text, flags=re.M)
        if m is None:
            bad.append(f"{key} is missing")
        else:
            # GROMACS reads these names case-insensitively, so a difference of
            # case is not a departure and must not be reported as one.
            got = m.group(1).split()[0]
            if got.lower() != want.lower():
                bad.append(f"{key} = {m.group(1)!r}, protocol says {want}")
    if bad:
        raise SystemExit(f"{mdp} departs from the reference protocol:\n  "
                         + "\n  ".join(bad))


def gpu_mdrun(deffnm: str, work: Path, ntomp: int, pinoffset: int = 0,
              cpi: bool = False) -> None:
    cmd = [str(GMX), "mdrun", "-deffnm", deffnm, "-ntmpi", "1", "-ntomp", str(ntomp),
           "-nb", "gpu", "-pme", "gpu", "-bonded", "gpu",
           "-pin", "on", "-pinoffset", str(pinoffset), "-pinstride", "1"]
    if cpi:
        # Continue from the checkpoint, appending to the existing trr/edr/log.
        # mdrun truncates those files back to the checkpoint's step first, so the
        # trajectory stays exactly as if the run had never been interrupted --
        # which is what lets extract_frames keep treating it as one piece.
        cmd += ["-cpi", f"{deffnm}.cpt", "-append"]
    run(cmd, cwd=work)


def replicate_seed(edge_id: str, ff: str, leg: str, state: int, replicate: int,
                   kind: str) -> int:
    """A reproducible seed that is distinct for every (edge, ff, leg, state,
    replicate, kind).

    Replicates have to be INDEPENDENT, not repeats: all three sources this
    project follows treat replicate spread as the primary convergence
    diagnostic, and two runs started from identical coordinates with identical
    velocities would just agree with each other and say nothing. Each replicate
    therefore draws its own Maxwell-Boltzmann velocities. Deriving the seed from
    a hash rather than a random draw keeps the run reproducible -- Principle 4,
    record the reason -- and the seed is written into eq<N>.params.json.
    """
    key = f"{edge_id}|{ff}|{leg}|{state}|{replicate}|{kind}".encode()
    # GROMACS seeds are signed 32-bit; keep it positive and non-zero
    return int.from_bytes(hashlib.sha256(key).digest()[:4], "big") % (2 ** 31 - 2) + 1


def equilibrate(work: Path, leg: str, state: int, eq_ns: float, n_frames: int,
                ntomp: int, pinoffset: int = 0,
                seeds: tuple[int, int] | None = None) -> Path:
    """Run equilibrium MD at one end state; return the trajectory with velocities."""
    tag = f"eq{state}"
    nsteps = int(eq_ns * 1000 / DT_PS)
    # Discard the first THIRD as further equilibration, then take n_frames
    # evenly from the rest. Gapsys et al. 2020 (Chem Sci 11, 1140) discard the
    # first 2 ns of their 6 ns and take 80 snapshots from the last 4; the 20%
    # this used to be gave frames from 1.26 ns on, a shorter relaxation
    # allowance than the protocol we otherwise match exactly, and we also skip
    # the 10 ps NVT stage they run first. Costs no GPU time: the same run,
    # frames taken later. It does shorten the spacing between snapshots by
    # about a sixth, so they are slightly more correlated -- the trade the
    # reference protocol itself accepts. Decided 2026-12-24.
    nstframe = max(1, (nsteps * 2 // 3) // n_frames)
    # The sampling this trajectory is meant to represent. A checkpoint may only be
    # resumed into a run asking for the same thing: continuing a 6 ns checkpoint
    # under a 12 ns plan would silently deliver 6 ns of sampling with 12 ns of
    # frame spacing.
    gen_seed, ld_seed = seeds if seeds else (-1, -1)

    # Which minimised structure this end state starts from.  09a writes em.gro
    # (state A minimised, free-energy = no) always, and em1.gro (state B
    # minimised at lambda = 1) only under --minimise-end-states.  So the file
    # decides, not a flag here: an edge built without the flag has no em1.gro
    # and runs exactly as every finished run did.
    start = "em.gro"
    if state == 1 and (work / "em1.gro").exists():
        start = "em1.gro"

    want = {"eq_ns": eq_ns, "nsteps": nsteps, "nstframe": nstframe,
            "n_frames": n_frames, "state": state,
            "gen_seed": gen_seed, "ld_seed": ld_seed}
    # Recorded only when it is not the default, so that params files written
    # before em1.gro existed still compare equal and in-flight runs are not
    # discarded; a partial run that acquires an em1.gro correctly is.
    if start != "em.gro":
        want["start"] = start
    pfile = work / f"{tag}.params.json"
    try:
        have = json.loads(pfile.read_text()) if pfile.exists() else None
    except json.JSONDecodeError:
        have = None
    # Runs made before this marker existed have no params file; a completed one
    # (its .gro is present) is still trusted, since the plan has not changed under it.
    same = have == want or (have is None and (work / f"{tag}.gro").exists())

    # mdrun writes the final confout (<tag>.gro) only when it reaches the last
    # step, so .gro is the completion marker.
    if (work / f"{tag}.trr").exists() and (work / f"{tag}.gro").exists() and same:
        print(f"      {tag}: already complete, reusing", flush=True)
        _REUSED.append(tag)
        return work / f"{tag}.trr"

    resume = False
    if (work / f"{tag}.cpt").exists() and (work / f"{tag}.tpr").exists() and same \
            and not (work / f"{tag}.gro").exists():
        # Interrupted part way -- a SLURM time limit, a preemption, a Ctrl-C.
        # mdrun -cpi -append rewinds trr/edr/log to the checkpoint and carries on
        # to the tpr's nsteps, so no sampling is lost and none is double counted.
        resume = True
        print(f"      {tag}: resuming from checkpoint ({tag}.cpt)", flush=True)
    elif (work / f"{tag}.trr").exists() or (work / f"{tag}.cpt").exists():
        why = ("the plan changed since it was written" if not same
               else f"no usable {tag}.cpt")
        print(f"      {tag}: discarding an interrupted run — {why}", flush=True)
        for junk in (f"{tag}.trr", f"{tag}.cpt", f"{tag}_prev.cpt", f"{tag}.edr",
                     f"{tag}.log", f"{tag}.gro"):
            (work / junk).unlink(missing_ok=True)

    if not resume:
        mdp = work / f"{tag}.mdp"
        write_mdp(CFG_DIR / "pmx_eq.mdp", mdp,
                  {"NSTEPS": str(nsteps), "INITLAMBDA": str(state),
                   "NSTFRAME": str(nstframe),
                   # Fresh Maxwell-Boltzmann velocities per replicate; with
                   # generated velocities the start configuration must be
                   # constrained, hence continuation = no.
                   "GENVEL": "yes", "CONTINUATION": "no",
                   "GENSEED": str(gen_seed), "LDSEED": str(ld_seed)})
        fix_tc(mdp, leg, nstdhdl="0")
        if start != "em.gro":
            print(f"      {tag}: starting from {start} (state B was minimised)",
                  flush=True)
        run([str(GMX), "grompp", "-f", mdp.name, "-c", start, "-r", start,
             "-p", "topol.top", "-n", "index.ndx", "-o", f"{tag}.tpr",
             "-maxwarn", "4"], cwd=work)
        pfile.write_text(json.dumps(want, indent=2))

    t0 = time.time()
    gpu_mdrun(tag, work, ntomp, pinoffset, cpi=resume)
    print(f"      {tag}: {eq_ns} ns {'resumed and ' if resume else ''}done in "
          f"{(time.time() - t0) / 60:.1f} min", flush=True)
    return work / f"{tag}.trr"


def extract_frames(work: Path, state: int, n_frames: int) -> list[Path]:
    """Split the equilibrium trajectory into per-frame .gro files (with velocities)."""
    fdir = work / f"frames{state}"
    if fdir.exists():
        shutil.rmtree(fdir)
    fdir.mkdir()
    run([str(GMX), "trjconv", "-f", f"../eq{state}.trr", "-s", f"../eq{state}.tpr",
         "-o", "frame.gro", "-sep", "-vel", "yes"], cwd=fdir, stdin_text="System\n")
    frames = sorted(fdir.glob("frame*.gro"), key=lambda p: int(re.findall(r"\d+", p.name)[-1]))
    # the equilibrium run writes n_frames+1 (t=0 included); drop t=0, keep the last n
    return frames[-n_frames:]


def _one_switch(sdir: Path, leg: str, i: int, frame: Path, ntomp: int,
                slot: int) -> Path:
    """grompp + mdrun a single switch, pinned to its own core block."""
    out = sdir / f"dhdl{i}.xvg"
    run([str(GMX), "grompp", "-f", "switch.mdp", "-c", str(frame.resolve()),
         "-r", str(frame.resolve()), "-p", "../topol.top", "-n", "../index.ndx",
         "-o", f"s{i}.tpr", "-maxwarn", "4"], cwd=sdir)
    run([str(GMX), "mdrun", "-s", f"s{i}.tpr", "-deffnm", f"s{i}",
         "-dhdl", f"dhdl{i}.xvg", "-ntmpi", "1", "-ntomp", str(ntomp),
         "-nb", "gpu", "-pme", "gpu", "-bonded", "gpu",
         "-pin", "on", "-pinoffset", str(slot * ntomp), "-pinstride", "1"], cwd=sdir)
    for junk in (f"s{i}.tpr", f"s{i}.log", f"s{i}.edr", f"s{i}.trr", f"s{i}.gro",
                 f"s{i}.cpt", f"s{i}_prev.cpt", f"s{i}.xtc"):
        (sdir / junk).unlink(missing_ok=True)
    return out


def dhdl_complete(path: Path, switch_ps: int) -> bool:
    """True if this dH/dl file covers the whole switch.

    mdrun streams dhdl as it goes, so a run killed partway -- by a SLURM time
    limit, a preemption, or Ctrl-C -- leaves a well-formed but SHORT file.
    Reusing one would silently integrate a partial lambda path and report it as
    a finished switch, which is worse than losing the work: the number would
    look fine. The last sample must sit at the end of the switch.
    """
    try:
        with path.open("rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - 4096))
            tail = fh.read().decode("utf-8", "replace").splitlines()
    except OSError:
        return False
    for line in reversed(tail):
        line = line.strip()
        if not line or line[0] in "@#":
            continue
        try:
            t = float(line.split()[0])
        except (ValueError, IndexError):
            return False
        # allow one step of slack, nothing more
        return t >= switch_ps - DT_PS * 1.5
    return False


def switch_runs(work: Path, leg: str, direction: str, frames: list[Path],
                switch_ps: int, ntomp: int, par: int) -> list[Path]:
    """Drive lambda across the full range from each starting frame.

    The switches are independent, so they run `par` at a time. This is only worth
    doing with CUDA MPS active (scripts/00d_mps.sh start) — without it the GPU
    time-slices the contexts and concurrency gains almost nothing.
    """
    nsteps = int(switch_ps / DT_PS)
    init_lambda, delta = ("0", f"{1.0 / nsteps:.10f}") if direction == "AB" \
        else ("1", f"{-1.0 / nsteps:.10f}")
    sdir = work / f"switch{direction}"
    sdir.mkdir(exist_ok=True)
    mdp = sdir / "switch.mdp"
    write_mdp(CFG_DIR / "pmx_switch.mdp", mdp,
              {"NSTEPS": str(nsteps), "INITLAMBDA": init_lambda, "DELTALAMBDA": delta})
    fix_tc(mdp, leg, nstdhdl="1")

    todo, partial = [], 0
    for i, f in enumerate(frames):
        dh = sdir / f"dhdl{i}.xvg"
        if dh.exists():
            if dhdl_complete(dh, switch_ps):
                continue
            dh.unlink()
            # leftovers from the killed mdrun, which only deletes them on success
            for junk in (f"s{i}.tpr", f"s{i}.log", f"s{i}.edr", f"s{i}.trr",
                         f"s{i}.gro", f"s{i}.cpt", f"s{i}_prev.cpt", f"s{i}.xtc"):
                (sdir / junk).unlink(missing_ok=True)
            partial += 1
        todo.append((i, f))
    done = len(frames) - len(todo)
    if done:
        print(f"      switch {direction}: reusing {done} complete dH/dl files",
              flush=True)
        _REUSED.append(f"{direction}:{done}/{len(frames)} switches")
    if partial:
        print(f"      switch {direction}: discarded {partial} truncated dH/dl "
              f"files from an interrupted run", flush=True)

    t0 = time.time()
    if todo:
        # a free-slot pool gives each concurrent mdrun a distinct core block
        slots: queue.Queue[int] = queue.Queue()
        for s in range(par):
            slots.put(s)

        def worker(item: tuple[int, Path]) -> Path:
            i, frame = item
            slot = slots.get()
            try:
                return _one_switch(sdir, leg, i, frame, ntomp, slot)
            finally:
                slots.put(slot)

        n_done = 0
        with cf.ThreadPoolExecutor(max_workers=par) as pool:
            futures = {pool.submit(worker, item): item[0] for item in todo}
            for fut in cf.as_completed(futures):
                fut.result()          # re-raise any failure
                n_done += 1
                if n_done % 20 == 0 or n_done == len(todo):
                    el = time.time() - t0
                    print(f"      switch {direction}: {n_done}/{len(todo)} "
                          f"({el / 60:.1f} min, {el / n_done:.2f} s/switch, "
                          f"par={par} x {ntomp} threads)", flush=True)

    missing = [i for i in range(len(frames)) if not (sdir / f"dhdl{i}.xvg").exists()]
    if missing:
        raise RuntimeError(f"switch {direction}: missing dH/dl for frames {missing}")
    return [sdir / f"dhdl{i}.xvg" for i in range(len(frames))]


def analyse(work: Path, fwd: list[Path], rev: list[Path]) -> dict:
    # -oA/-oB write one line per transition: the dhdl file and its integrated
    # work. Costs nothing, and without them the per-transition work values are
    # thrown away -- which forecloses the diagnostics Baumann et al. 2021 put
    # first, above all the trend of work against transition index. Frames are
    # extracted in time order and dhdl<i> indexes that order, so the index IS
    # simulation time: a drift along it means the end state was still relaxing
    # when the switches were launched, and no amount of extra switches fixes
    # that. See 09m_work_diagnostics.py.
    out = run([str(PMX), "analyse",
               "-fA", *[str(p) for p in fwd], "-fB", *[str(p) for p in rev],
               "-o", "results.txt", "-w", "wplot.png", "-b", "1000", "-t", "298.15",
               "-oA", "work_fwd.dat", "-oB", "work_rev.dat"],
              cwd=work)
    (work / "analyse.stdout").write_text(out)
    text = (work / "results.txt").read_text()
    res: dict = {"raw": text}
    # pmx writes e.g.  "  BAR: dG =     3.47 kJ/mol"
    #                  "  BAR: Std Err (bootstrap)  =     2.12 kJ/mol"
    #                  "  JARZ: dG Mean    =     3.47 kJ/mol"
    for key, dg_pat in (
        ("BAR", r"^\s*BAR: dG\s*=\s*(-?[\d.]+)"),
        ("CGI", r"^\s*CGI: dG\s*=\s*(-?[\d.]+)"),
        ("JARZ", r"^\s*JARZ: dG Mean\s*=\s*(-?[\d.]+)"),
    ):
        m = re.search(dg_pat, text, re.M)
        if not m:
            continue
        entry = {"dG_kJ": float(m.group(1))}
        e = re.search(rf"^\s*{key}: Std Err \(bootstrap\)\s*=\s*([\d.]+)", text, re.M)
        if e is None and key == "JARZ":
            e = re.search(r"^\s*JARZ: Std Err Forward \(bootstrap\)\s*=\s*([\d.]+)", text, re.M)
        entry["err_kJ"] = float(e.group(1)) if e else float("nan")
        res[key] = entry

    # BAR Conv is the Hahn & Then convergence measure. Per pmx's own
    # BAR.calc_conv docstring: "the closer the value to zero the better the BAR
    # convergence" -- zero is ideal, NOT one.
    m = re.search(r"^\s*BAR: Conv\s*=\s*(-?[\d.]+)", text, re.M)
    if m:
        res["BAR_convergence"] = float(m.group(1))
    e = re.search(r"^\s*BAR: Conv Std Err \(bootstrap\)\s*=\s*([\d.]+)", text, re.M)
    if e:
        res["BAR_convergence_err"] = float(e.group(1))

    # pmx prints two BAR errors and we were keeping only the bootstrap, which
    # is the smaller of the two on every leg measured so far (tier-A complex:
    # analytical 1.28 vs bootstrap 1.06; bridge water: 1.71 vs 0.93). Baumann
    # et al. use the ANALYTICAL error as their phase-space-overlap flag -- "a
    # high uncertainty estimate indicates a potential overlap problem" -- so
    # discarding it threw away the one overlap signal pmx already computes,
    # and reporting only the bootstrap understated the error on both legs.
    e = re.search(r"^\s*BAR: Std Err \(analytical\)\s*=\s*([\d.]+)", text, re.M)
    if e:
        res["BAR_err_analytical_kJ"] = float(e.group(1))
        boot = res.get("BAR", {}).get("err_kJ")
        if boot is not None and boot == boot:  # not NaN
            res["BAR_err_reported_kJ"] = round(max(boot, float(e.group(1))), 3)

    # Forward/reverse work distributions. Their widths are the dissipation
    # diagnostic: a wide forward distribution relative to the reverse means the
    # switch is too fast in that direction, which is what longer switches fix.
    for direction, tag in (("fwd", "Forward"), ("rev", "Reverse")):
        m = re.search(rf"^\s*CGI: {tag} Gauss mean\s*=\s*(-?[\d.]+)\s*kJ/mol\s*"
                      rf"std\s*=\s*([\d.]+)", text, re.M)
        if m:
            res[f"work_{direction}_mean_kJ"] = float(m.group(1))
            res[f"work_{direction}_std_kJ"] = float(m.group(2))
    if "work_fwd_std_kJ" in res and res.get("work_rev_std_kJ"):
        res["work_std_ratio"] = round(
            res["work_fwd_std_kJ"] / res["work_rev_std_kJ"], 3)
    if "work_fwd_mean_kJ" in res and "work_rev_mean_kJ" in res:
        # total dissipated work around the cycle (Crooks hysteresis)
        res["hysteresis_kJ"] = round(
            res["work_fwd_mean_kJ"] - res["work_rev_mean_kJ"], 2)

    # Crooks Gaussian-overlap sanity from the KS test
    res["ks_ok"] = text.count("KS-Test Ok")
    return res


def run_leg(edge_id: str, ff: str, leg: str, plan: dict, ntomp: int, par: int,
            eq_ntomp: int, replicate: int = 1) -> dict:
    work = RUN_ROOT / edge_id / ff / f"r{replicate}" / leg
    if not (work / "em.gro").exists():
        raise SystemExit(f"{work} not set up — run 09a_setup_pmx_edge.py first")
    n_frames = int(plan["n_switches"])
    # Per-leg equilibration, mirroring the per-leg switch length the plan
    # already carries. It exists because a charge bridge's water leg showed a
    # BAR Conv six sigma from zero while its complex leg was clean: the legs do
    # not converge at the same rate, and without this the only way to give the
    # water leg more sampling was to give the complex leg -- six times the
    # atoms -- the same, which is most of the cost for none of the problem.
    key_eq = f"equil_ns_{leg}"
    eq_ns = float(plan[key_eq]) if plan.get(key_eq) else float(plan["equil_ns"])
    # Per-leg switch length. The complex leg's forward work distribution is 2.2x
    # wider than its reverse (12.31 vs 5.63 kJ/mol) while the water leg is
    # symmetric (1.14), but the 09c calibration showed that a 4x longer switch
    # does NOT narrow that ratio (2.19 / 2.11 / 2.35 at 50 / 100 / 200 ps) even
    # though it does cut the dissipation (37.5 -> 30.1 kJ/mol). The asymmetry is
    # a property of the end-state ensembles -- growing a group into a tight
    # pocket samples a far wider range of steric cost than deleting one does --
    # not of the switching rate, so the override is left at parity by default.
    key = f"switch_ps_{leg}"
    switch_ps = int(plan[key]) if plan.get(key) else int(plan["switch_ps"])

    print(f"    leg: {leg}  ({n_frames} switches x {switch_ps} ps, {eq_ns} ns equilibration)",
          flush=True)
    _REUSED.clear()
    t0 = time.time()
    # the two end states are independent runs -> equilibrate them side by side
    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(equilibrate, work, leg, state, eq_ns, n_frames,
                            eq_ntomp, state * eq_ntomp,
                            (replicate_seed(edge_id, ff, leg, state, replicate, "gen"),
                             replicate_seed(edge_id, ff, leg, state, replicate, "ld")))
                for state in (0, 1)]
        for fut in futs:
            fut.result()
    print(f"      equilibration done in {(time.time() - t0) / 60:.1f} min "
          f"(2 end states concurrently)", flush=True)
    frames_a = extract_frames(work, 0, n_frames)
    frames_b = extract_frames(work, 1, n_frames)
    fwd = switch_runs(work, leg, "AB", frames_a, switch_ps, ntomp, par)
    rev = switch_runs(work, leg, "BA", frames_b, switch_ps, ntomp, par)
    res = analyse(work, fwd, rev)
    res["wall_hours"] = round((time.time() - t0) / 3600, 3)
    # wall_hours is a cost only if nothing was carried over from an earlier
    # attempt. Anything else is this process's share of a cost spread over
    # several attempts, and must not be read as the price of the leg.
    res["wall_hours_is_cost"] = not _REUSED
    if _REUSED:
        res["reused_from_earlier_attempt"] = list(_REUSED)
    res["n_switches"] = n_frames
    res["replicate"] = replicate
    res["switch_ps"] = switch_ps
    # Record the equilibration this leg actually ran at, next to the switch
    # length, so a later remedy can read what to double instead of assuming
    # the tier default. The two legs can differ.
    res["equil_ns"] = eq_ns
    print(f"    leg {leg} done in {res['wall_hours']:.2f} h: "
          f"BAR dG = {res.get('BAR', {}).get('dG_kJ', float('nan')):.2f} kJ/mol",
          flush=True)
    return res


def pose_check(base: Path) -> dict:
    """Did the ligand keep its pose, and do both end states agree on it?

    Run here, at the end of the edge, because the equilibration trajectories it
    reads are the first thing the housekeeping deletes (09g.TIDY_GLOBS). It is
    the Mey-checklist item that nothing else in this project covers: every other
    diagnostic is computed per leg and would look perfectly healthy for an edge
    whose two end states had settled into different binding modes.

    Never allowed to fail an edge. The measurement is already on disk by the
    time this runs; a broken check must cost the diagnostic, not the run.
    """
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "_pose", Path(__file__).resolve().parent / "09o_pose_check.py")
        pose = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pose)
        return {leg: pose.assess_leg(base / leg) for leg in ("complex", "water")
                if (base / leg).is_dir()}
    except Exception as e:                                  # noqa: BLE001
        return {"error": f"{type(e).__name__}: {e}"}


def assess(summary: dict, results: dict) -> dict:
    """Decide which estimator this edge's dG may be read from, and why.

    The work distributions of the complex leg are asymmetric by construction
    (see run_leg). BAR tolerates that: it assumes only the Crooks relation, and
    needs overlap rather than equal widths. The Gaussian estimators do not --
    they subtract sigma^2/2kT, a correction that for the tier-A complex leg is
    30.6 kJ/mol against a mean forward work of 29.86, so a 10% error in the
    width moves dG by 6 kJ/mol. When the KS test rejects Gaussianity that
    correction is being applied to a distribution it does not describe, and CGI
    becomes unusable -- in the charge-bridge pilot JARZ_Gauss then disagreed
    with itself by 400 kJ/mol between directions (249.81 fwd vs 652.60 rev)
    while BAR and the bare Jarzynski average agreed to 0.44 kJ/mol.

    So asymmetry alone is not a defect. It turns into one only if it signals
    that an end-state ensemble is under-sampled, because then BAR is biased as
    well -- and that shows up as a non-zero BAR Conv, not as a width ratio.
    These flags separate the two.
    """
    flags: list[str] = []
    gaussian_ok = True
    for leg, res in results.items():
        # pmx prints one "KS-Test Ok" per direction, so 2 means both are Gaussian
        if res.get("ks_ok", 0) < 2:
            gaussian_ok = False
            flags.append(f"{leg}: work distributions fail the KS Gaussianity test "
                         f"({res.get('ks_ok', 0)}/2 directions Ok)")
        ratio = res.get("work_std_ratio")
        if ratio is not None and not 0.5 <= ratio <= 2.0:
            flags.append(f"{leg}: forward/reverse work widths differ by "
                         f"{ratio:.2f}x — expected for the complex leg, "
                         f"harmless to BAR, fatal to CGI")
        # BAR Conv is the Hahn & Then measure: zero is ideal. A value far from
        # zero means the two directions do not reconcile, i.e. genuine
        # under-sampling of an end state, which no estimator choice can repair.
        conv = res.get("BAR_convergence")
        conv_err = res.get("BAR_convergence_err") or 0.0
        if conv is not None and abs(conv) > max(0.5, 3 * conv_err):
            flags.append(f"{leg}: BAR Conv = {conv:+.2f} is far from zero — "
                         f"the two directions do not reconcile. Run 09m on "
                         f"this leg before changing a parameter: work that "
                         f"drifts with transition index means the end state "
                         f"was still relaxing (lengthen equil_ns); work that "
                         f"is stationary means the switch is too fast "
                         f"(lengthen switch_ps). Conv alone does not say which")
    # Do the estimators agree? Disagreement beyond the BAR error bar is the
    # practical symptom of a broken Gaussian assumption.
    bar = summary.get("ddG_BAR_kcal")
    bar_err = summary.get("ddG_BAR_err_kcal") or 0.0
    spread = {}
    if bar is not None:
        for est in ("CGI", "JARZ"):
            other = summary.get(f"ddG_{est}_kcal")
            if other is not None:
                spread[est] = round(other - bar, 3)
        worst = max((abs(v) for v in spread.values()), default=0.0)
        if worst > max(2 * bar_err, 0.5):
            flags.append(f"estimators disagree by up to {worst:.2f} kcal/mol "
                         f"(BAR err {bar_err:.2f}) — trust BAR")
    return {
        "primary_estimator": "BAR",
        "gaussian_estimators_usable": gaussian_ok,
        "estimator_offset_from_BAR_kcal": spread,
        "flags": flags,
    }


def frame_discard_fraction(run_dir: Path) -> float | None:
    """Fraction of the equilibration before the first extracted frame.

    From eq0.params.json of the complex leg (the water leg if there is no
    complex one): 1 - nstframe * n_frames / nsteps. None if it cannot be read.
    Never raises -- it describes a result that already exists and must not be
    able to lose it.
    """
    for leg in ("complex", "water"):
        try:
            d = json.loads((run_dir / leg / "eq0.params.json").read_text())
            return round(1.0 - d["nstframe"] * d["n_frames"] / d["nsteps"], 3)
        except Exception:
            continue
    return None


def site_water(run_dir: Path) -> str | None:
    """The site 09a placed a pocket water at, from the marker it leaves."""
    try:
        return json.loads(
            (run_dir / "complex" / "site_water.json").read_text())["site"]
    except Exception:
        return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge", required=True)
    ap.add_argument("--ff", default="gaff2", choices=("gaff2", "openff230"))
    ap.add_argument("--ntomp", type=int, default=2,
                    help="OpenMP threads per switching job (default 2)")
    ap.add_argument("--par", type=int, default=8,
                    help="switching jobs run concurrently (default 8); "
                         "par x ntomp should not exceed the core count")
    ap.add_argument("--eq-ntomp", type=int, default=8,
                    help="OpenMP threads per equilibration job; the two end states "
                         "run concurrently, so 2 x this should fit the core count")
    ap.add_argument("--reserve-cores", type=int, default=0, metavar="N",
                    help="leave N cores free for other work on this machine; par "
                         "and --eq-ntomp are derived from what is left. Because "
                         "every job is pinned from core 0 upwards, the reserved "
                         "cores are the top N and nothing of ours is scheduled "
                         "there. Costs throughput roughly in proportion, since "
                         "the alchemical non-bonded kernel runs on the CPU and "
                         "is about half of a switch's wall time.")
    ap.add_argument("--replicate", type=int, default=1, metavar="N",
                    help="which independent replicate to run (default 1). Results "
                         "go to <edge>/<ff>/r<N>/ and the end states get their own "
                         "generated velocities, so replicates are independent.")
    ap.add_argument("--allow-no-mps", action="store_true",
                    help="proceed even if the CUDA MPS daemon is not running")
    # smoke-test overrides: run the identical code path at a scale that finishes in
    # minutes, so pipeline bugs surface before hours of GPU time are committed
    ap.add_argument("--switches", type=int, help="override n_switches")
    ap.add_argument("--switch-ps", type=int, help="override switch_ps (both legs)")
    ap.add_argument("--complex-switch-ps", type=int,
                    help="override switch_ps for the complex leg only")
    ap.add_argument("--water-switch-ps", type=int,
                    help="override switch_ps for the water leg only")
    ap.add_argument("--equil-ns", type=float, help="override equil_ns (both legs)")
    ap.add_argument("--complex-equil-ns", type=float,
                    help="override equil_ns for the complex leg only")
    ap.add_argument("--water-equil-ns", type=float,
                    help="override equil_ns for the water leg only")
    args = ap.parse_args()

    plan = {r["edge_id"]: r for r in csv.DictReader((NET_DIR / "production_plan.csv").open())}
    if args.edge not in plan:
        raise SystemExit(f"unknown edge {args.edge}")
    p = dict(plan[args.edge])
    for key, val in (("n_switches", args.switches), ("switch_ps", args.switch_ps),
                     ("switch_ps_complex", args.complex_switch_ps),
                     ("switch_ps_water", args.water_switch_ps),
                     ("equil_ns", args.equil_ns),
                     ("equil_ns_complex", args.complex_equil_ns),
                     ("equil_ns_water", args.water_equil_ns)):
        if val is not None:
            p[key] = str(val)
            print(f"  OVERRIDE {key} = {val}")

    # "Both legs" has to mean both legs. The per-leg value WINS where it exists
    # (see the switch_ps_{leg} lookup above), and production_plan.csv ships
    # switch_ps_complex and switch_ps_water on every row -- so setting
    # switch_ps alone changed nothing at all, while the summary went on to
    # record the value that had been asked for.
    #
    # That cost the whole 200 ps arm. A_002__A_020 r11 and r12 were submitted
    # with --switch-ps 200, printed "OVERRIDE switch_ps = 200", wrote
    # "switch_ps": 200 into edge_summary.json -- and ran 25000 steps x 2 fs =
    # 50 ps, exactly like every baseline replicate. Two 2.2 h runs that measured
    # the protocol they were meant to be a control for, and an arm written up in
    # notes/04_evidence_and_verdicts.md 5m as "4x the switching cost bought nothing" when the cost was
    # never spent. The per-leg record in legs.<leg>.switch_ps held the truth
    # the whole time, which is how it was caught.
    #
    # A per-leg flag still wins over the blanket one: it is the more specific
    # request, and that is the only reason to type it.
    for blanket, per_leg in (("switch_ps", (args.complex_switch_ps,
                                            args.water_switch_ps)),
                             ("equil_ns", (args.complex_equil_ns,
                                           args.water_equil_ns))):
        val = args.switch_ps if blanket == "switch_ps" else args.equil_ns
        if val is None:
            continue
        for leg, explicit in zip(("complex", "water"), per_leg):
            if explicit is None:
                p[f"{blanket}_{leg}"] = str(val)
                print(f"  OVERRIDE {blanket}_{leg} = {val}  (from --"
                      f"{blanket.replace('_', '-')} {val})")
    print(f"edge {args.edge} [{args.ff}]  tier {p['tier']}  "
          f"charge_bridge={p['is_charge_bridge']}", flush=True)

    ncores = os.cpu_count() or 1
    if args.reserve_cores:
        budget = ncores - args.reserve_cores
        if budget < 2:
            raise SystemExit(f"  --reserve-cores {args.reserve_cores} leaves only "
                             f"{budget} of {ncores} cores — nothing to run on.")
        args.par = max(1, budget // args.ntomp)
        args.eq_ntomp = max(1, budget // 2)
        print(f"  reserving {args.reserve_cores} of {ncores} cores for other work "
              f"-> par={args.par} x ntomp={args.ntomp}, eq-ntomp={args.eq_ntomp}",
              flush=True)
    if args.par * args.ntomp > ncores:
        print(f"  WARNING: par x ntomp = {args.par * args.ntomp} exceeds "
              f"{ncores} cores — jobs will contend", flush=True)
    if not mps_running():
        msg = ("CUDA MPS is not running. Concurrent switching gains almost nothing "
               "without it (the GPU time-slices the contexts instead of overlapping "
               "them). Start it with:  source scripts/00d_mps.sh start")
        if args.allow_no_mps:
            print(f"  WARNING: {msg}", flush=True)
        else:
            # Exit 3, not 1: this refusal happens before any work is done and
            # costs no GPU time, and 09g must be able to tell it apart from a
            # run that tried and broke. Counting it as a failure once cost this
            # project both retries on two edges in 12 seconds -- the gate could
            # then never answer its question and the driver spun 47 times
            # printing the same verdict with nothing running.
            print(f"  {msg}\n  Or pass --allow-no-mps to proceed anyway.",
                  flush=True)
            raise SystemExit(REFUSED_BEFORE_WORK)
    print(f"  switching: {args.par} concurrent jobs x {args.ntomp} threads "
          f"({args.par * args.ntomp}/{ncores} cores), MPS active", flush=True)

    t0 = time.time()
    results = {leg: run_leg(args.edge, args.ff, leg, p, args.ntomp, args.par,
                            args.eq_ntomp, args.replicate)
               for leg in ("complex", "water")}

    summary = {
        "edge_id": args.edge, "ff": args.ff, "replicate": args.replicate,
        "tier": p["tier"],
        "is_charge_bridge": int(p["is_charge_bridge"]),
        "n_switches": int(p["n_switches"]),
        # What the legs ACTUALLY ran, not what was asked for. Taken from the
        # legs themselves, which record it per leg after the mdp is built; the
        # plan value is used only if a leg somehow reported none. r11 and r12
        # of A_002__A_020 wrote 200 here while running 50, and every analysis
        # downstream believed the file.
        "switch_ps": next((v["switch_ps"] for v in results.values()
                           if v.get("switch_ps") is not None),
                          int(p["switch_ps"])),
        # Per leg, alongside equil_ns_{leg}, so an asymmetric switch length is
        # visible without opening the legs block -- and so that the one field
        # cannot quietly stand for two different numbers.
        "switch_ps_complex": (results.get("complex") or {}).get("switch_ps"),
        "switch_ps_water": (results.get("water") or {}).get("switch_ps"),
        "equil_ns": float(p["equil_ns"]),
        "equil_ns_complex": float(p.get("equil_ns_complex")
                                  or p["equil_ns"]),
        "equil_ns_water": float(p.get("equil_ns_water") or p["equil_ns"]),
        # Which protocol arm this run belongs to, read from the same em1.gro
        # that decides where eq1 starts -- the file, not a flag.
        #
        # WHY IT IS HERE. It was not, and on 2026-12-23 that cost us the
        # reproducibility of a whole arm. The five --minimise-end-states runs
        # (A_002__A_020 r8/r9, A_020__A_050 r7/r8, A_029__A_033 r7) were
        # indistinguishable from baseline in their own summaries, em1.gro had
        # already been tidied, and the job log records the edge but not the
        # flag. The only surviving trace was logs/campaign/<edge>_<ff>_r<n>.log
        # on the computing site, which 09q did not carry to the desktop. So the
        # analysis machine held six replicates of A_020__A_050 from three
        # different protocols with nothing on disk to tell them apart, and 09j
        # duly averaged them into one number. A run that cannot say which
        # protocol produced it is not a replicate of anything.
        "state_b_minimised": int(any(
            (RUN_ROOT / args.edge / args.ff / f"r{args.replicate}" / leg
             / "em1.gro").exists() for leg in ("complex", "water"))),
        # The share of each end-state trajectory thrown away before the first
        # frame is taken, read back from what the equilibration actually used.
        # It changed from 0.20 to 1/3 on 2026-12-24 and nothing in a summary
        # said which a run had: for tiers B and C the switch count did not
        # change with it, so the two protocols were indistinguishable. Same
        # failure as state_b_minimised above, caught before it cost anything.
        "frame_discard_fraction": frame_discard_fraction(
            RUN_ROOT / args.edge / args.ff / f"r{args.replicate}"),
        # The pocket water 09a placed, if it placed one; None otherwise.
        "site_water": site_water(
            RUN_ROOT / args.edge / args.ff / f"r{args.replicate}"),
        # Recorded so that wall times are only ever compared like with like: the
        # tier-A pilot switched serially and cost 3x what the MPS pipeline does.
        "par": args.par, "ntomp": args.ntomp, "eq_ntomp": args.eq_ntomp,
        "reserved_cores": args.reserve_cores,
        "legs": {k: {kk: vv for kk, vv in v.items() if kk != "raw"}
                 for k, v in results.items()},
        "total_wall_hours": round((time.time() - t0) / 3600, 3),
        # True only when every leg ran from nothing. Read total_wall_hours as
        # the price of this edge only then; otherwise it is this process's
        # share of a cost spread over several attempts.
        "total_wall_hours_is_cost": all(
            v.get("wall_hours_is_cost", True) for v in results.values()),
        "provenance": provenance(),
    }
    for est in ("BAR", "CGI", "JARZ"):
        if est in results["complex"] and est in results["water"]:
            ddg_kj = results["complex"][est]["dG_kJ"] - results["water"][est]["dG_kJ"]

            def leg_err(leg: str) -> float:
                """The larger of pmx's two BAR errors, not just the bootstrap.
                The analytical one is the bigger on every leg measured here,
                and Baumann et al. read it as the phase-space-overlap flag, so
                taking the bootstrap alone understated the edge error. Only
                BAR has both; CGI and JARZ keep their bootstrap."""
                e = results[leg][est]["err_kJ"]
                if est != "BAR":
                    return e
                a = results[leg].get("BAR_err_analytical_kJ")
                return max(e, a) if a is not None and e == e else (a if e != e else e)

            err_kj = (leg_err("complex") ** 2 + leg_err("water") ** 2) ** 0.5
            summary[f"ddG_{est}_kJ"] = round(ddg_kj, 3)
            summary[f"ddG_{est}_kcal"] = round(ddg_kj / 4.184, 3)
            summary[f"ddG_{est}_err_kcal"] = round(err_kj / 4.184, 3)

    summary["qc"] = assess(summary, results)
    summary["pose"] = pose_check(RUN_ROOT / args.edge / args.ff
                                 / f"r{args.replicate}")

    out = RUN_ROOT / args.edge / args.ff / f"r{args.replicate}" / "edge_summary.json"
    out.write_text(json.dumps(summary, indent=2))
    print(f"\n{'=' * 64}")
    print(f"edge {args.edge} [{args.ff}] r{args.replicate} — "
          f"{summary['total_wall_hours']:.2f} h total")
    if "ddG_BAR_kcal" in summary:
        print(f"  ddG (BAR)  = {summary['ddG_BAR_kcal']:+.3f} "
              f"+- {summary['ddG_BAR_err_kcal']:.3f} kcal/mol")
    qc = summary["qc"]
    tag = "" if qc["gaussian_estimators_usable"] else "  [Gaussian assumption rejected]"
    for est in ("CGI", "JARZ"):
        if f"ddG_{est}_kcal" in summary:
            print(f"  ddG ({est}) = {summary[f'ddG_{est}_kcal']:+.3f} kcal/mol{tag}")
    print(f"  primary estimator: {qc['primary_estimator']}")
    for flag in qc["flags"]:
        print(f"  ! {flag}")
    for leg, p in summary["pose"].items():
        if not isinstance(p, dict):
            continue
        if "status" in p:
            print(f"  pose [{leg}]: {p['status']}")
            continue
        a = p.get("end_state_agreement", {})
        if a.get("within_state_A_nm") is not None:
            print(f"  pose [{leg}]: end states {a['between_states_nm']:.3f} nm apart "
                  f"against {a['within_state_A_nm']:.3f} nm within state A "
                  f"(excess {a['excess_nm']:+.3f} +- {a['excess_err_nm']:.3f} nm; "
                  f"{POSE_FLOOR_NOTE})")
        for flag in p.get("flags", []):
            print(f"  ! pose [{leg}]: {flag}")
    print(f"  wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
