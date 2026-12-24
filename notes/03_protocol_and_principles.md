# Operating principles and protocol conformance

Seven standing rules for this project, and a conformance table against the
protocol this method was validated with. Written 2026-12-22.

---

## Principle 1 — Follow the published protocol unless there is a measured reason not to

The reference is **Gapsys, Pérez-Benito, Aldeghi, Seeliger, van Vlijmen,
Tresadern & de Groot, "Large scale relative protein ligand binding affinities
using non-equilibrium alchemy", *Chem. Sci.* 2020, 11, 1140–1152**, which
validated exactly this GROMACS + pmx non-equilibrium method over 482
perturbations and 13 datasets (AUE 3.64 ± 0.14 kJ/mol, against FEP+ at
3.66 ± 0.14).

A deviation is allowed only when it is (a) forced by the hardware, or (b)
justified by a measurement recorded in this repository. "It seemed reasonable"
is not a justification. Where a deviation exists, this file names it, says
which, and says what would close it.

Two further sources set the quality gates: **Mey et al., LiveCoMS 2020, 2(1),
18378** (best practices, §12 checklist) and **Baumann, Gapsys, de Groot &
Mobley, *J. Phys. Chem. B* 2021, 125, 4241–4261** (how these calculations fail
and how to detect it).

### Corollary — internal consistency outranks external conformance

This network is cycle-closed: 108 edges over 54 independent cycles, and cycle
closure is the main quality signal. Two edges in the same cycle run under
different settings would break that signal in a way no diagnostic can
separate from a sampling problem. So the simulation parameters are frozen
across the whole network, and changing them means rerunning the edges already
done, not running the rest differently.

---

## Principle 2 — Any interruption must be resumable, and resuming must never shorten the sampling

Every stage reuses finished work and refuses partial work:

| stage | completion marker | on interruption |
|---|---|---|
| setup (09a) | `em.gro` | rebuilt |
| equilibration (09b) | `eq<N>.gro` | **continues** with `mdrun -cpi -append` from `eq<N>.cpt` |
| switching (09b) | last sample of `dhdl<i>.xvg` sits at the end of the switch | per-switch: complete ones kept, truncated ones discarded and redone |
| analysis (09b) | `edge_summary.json` | recomputed |

The hazard this guards against is not lost work but *silently shortened*
work. mdrun streams both `.trr` and `dhdl.xvg`, so a killed run leaves
well-formed short files. Reusing one yields a number that looks fine. Hence:

- A checkpoint is resumed only when `eq<N>.params.json` still matches the
  requested `eq_ns`, `nsteps`, `nstframe` and `n_frames`. Continuing a 6 ns
  checkpoint under a 12 ns plan would deliver 6 ns of sampling carrying 12 ns
  of frame spacing.
- A `dhdl<i>.xvg` is accepted only if its last sample is at `switch_ps`, which
  also stops a 50 ps calibration file being reused by a 200 ps run.

Both were verified by killing a real run, not by reading the code: a 1 ns
equilibration interrupted at 116.2 ps resumed to exactly 26 frames at a uniform
40 ps spacing from 0 to 1000 ps, with no duplicate or gap across the break.

---

## Principle 3 — The two sites run identical software, and an edge can move between them mid-flight

**Three sites now, and "the two sites" below is out of date in one important
way: ada and syntax are not two sites but one pool.** See "Three sites, two
pools" at the end of this principle.

Sites: this desktop (`/data/work/alchemi`, Ryzen 9 9950X, 1× RTX 4090) and the
ada cluster (`ada.kias.re.kr`, `/gpfs/jaeohshin/work/alchemi`, EPYC 7543, 16
RTX 4090s on `ada-001`–`003` plus 6 RTX 6000s on `ada-004`, all under SLURM).

**Work on ada goes through SLURM.** The login node has two idle 4090s and they
are not ours to take. Running there also measures badly: equilibration managed
20 ps/min against the desktop's 230 — 11.5× slower, because the node caps at
3.74 GHz and is shared with everyone's interactive work. Submit with
`09h_ada_edge.sbatch`, which drives the same campaign queue as a desktop
worker.

**How ada's queue schedules** (measured 2026-12-23): every `PriorityWeight*` is
0, so all jobs sit at priority 1 and the order is strict FIFO by job id —
nothing earns a better place except submitting earlier. `PreemptMode = OFF`, so
a started task always finishes. Backfill is on but useless here: every pending
job asks for one GPU, so no reservation gap ever opens. `MaxTime` is unlimited
and most users submit with no limit at all.

The consequence, and the local idiom: submit with `--hold` to fix the job id and
the place in line while consuming nothing, then `scontrol release` when the work
is genuinely ready. `%N` on the array caps concurrency, so all 432 tasks can
hold their positions without taking more than N GPUs — which matters in a FIFO
queue with no fairshare, where everything submitted later waits behind us.

**Division of work:** the desktop runs replicate 1, ada runs replicates 2 and
3. Not a hash split, because ada's availability is not ours to predict — all 22
cluster GPUs are allocated and ~74 jobs are queued ahead of us at equal
priority. If not one ada task ever runs, replicate 1 still completes here, all
54 cycles still close, and there is something to submit. A hash split would
scatter holes through every replicate and finish nothing.

| component | pinned to | checked by |
|---|---|---|
| GROMACS | 2025.6, CUDA 12.9, `sm_89` | `gmx --version` |
| pmx | deGrootLab/pmx `develop` @ **60e98f707** | commit sha, not pip's version string |
| Python | 3.11.18; numpy 2.4.6, scipy 1.17.1 | `09i_sync_ada.sh verify` |
| mdp / scripts | whatever `09i push` last sent | git commit, `09i push` refuses a dirty tree |
| pmx mutation force fields | `amber14sbmut.ff` in GROMACS's `top/` | `00e_install_mutff.sh --check`, run by `09i verify` |

**pip's version string is not the identity.** pmx's versioneer reports `2.1`
without git metadata and an untagged git-describe string with it, for the same
code. Compare commits.

**The one unavoidable difference** is SIMD: `AVX_512` on Zen 5, `AVX2_256` on
Zen 3. The binary cannot be copied between them; each site builds its own. This
changes floating-point summation order, so the two sites will not reproduce
each other bit for bit — the same is already true of two runs on one GPU, where
atomics make the order non-deterministic (measured: the alone-vs-alone spread
exceeds the alone-vs-MPS spread).

After any pmx reinstall, run `scripts/00c_patch_pmx_numpy2.py`, which carries
the pin in its header.

### Moving an edge between sites

`scripts/09i_sync_ada.sh` has `push`, `pull`, `verify`, and `move-out` /
`move-in` for one edge's whole working tree, checkpoints included. Caveat,
stated because it has NOT been tested: a GROMACS checkpoint holds physical
state and should resume under a differently-built `gmx` of the same version,
but mdrun may object to the build difference. Until an edge has actually been
carried across and finished, move edges **between** stages, not during one.

---

## Resumption is only half achieved for the equilibration pair (seen 2026-12-23)

Principle 2 says an interruption must be resumable. For the two end states run
concurrently, it currently is for one of them and not the other. Stopping the
desktop driver with SIGTERM while `A_002__A_050:openff230:r1` was equilibrating
left:

- `eq0.cpt` written, `eq0.log` carrying its full timing table -- it stopped
  gracefully and resumes with `-cpi -append`, losing nothing;
- `eq1.cpt` absent, `eq1.log` ending at *"Received the TERM signal, stopping
  within 80 steps"* -- it was cut off before it could finish those steps and
  write the checkpoint.

09b then does the right thing with that: the resume decision is per leg, so
`eq0` resumes and `eq1` falls to the `elif` branch, which discards the partial
run and starts it again. Nothing is corrupted and no sampling is double
counted. **The cost is the elapsed time of the second leg, every time the
driver is stopped** -- here about 14 minutes, but it scales with how far in the
interruption lands and could be an hour on a long equilibration.

Not acted on, and not urgent: correctness is fine, only time is lost. Worth
fixing when convenient, by letting both mdruns finish their graceful stop
before the parent exits rather than racing them.

## Three sites, two pools (measured 2026-12-23)

`syntax` joined ada and the desktop. The thing that matters for correctness is
not how many sites there are but **how many pools** — a pool being a set of
workers that can see each other's locks:

| pool | sites | runs live in | keeps workers apart by |
|---|---|---|---|
| `gpfs` | ada, syntax | `/gpfs/jaeohshin/work/alchemi` | the per-run `mkdir` lock, which works |
| `desktop` | the desktop | `/data/work/alchemi` | nothing the other pool can see |

ada and syntax share `/gpfs`, so **the lock does keep them apart, and this was
measured rather than assumed**: 200 rounds in which both hosts raced to `mkdir`
the same directory at the same instant gave **exactly one winner every round**
(ada 79, syntax 121, losses mirroring exactly), and in **all 200** the loser
could immediately read the winner's `owner.json` — 0 missing, 0 empty. There is
no stale-attribute window on this filesystem, so no shard is needed between ada
and syntax. Only the desktop needs partitioning, and
`configs/work_split.json` is where that is written down.

The pool is **derived** — from the filesystem the runs sit on, in both
`00f_env.sh` (`ALCHEMI_POOL`) and `09g` (`pool_id()`) — not declared as a list
of hostnames, because the filesystem is exactly what decides lock visibility and
a hostname list is wrong the first time a node is renamed.

**The collection step was the real hazard, not the queue.** `09i pull` was an
`rsync` straight into `outputs/pmx_runs`. rsync resolves a collision by mtime,
so two sites computing one run meant the newer file won and the other number
was gone with nothing printed — and the analysis would then be running on a
silent mixture of two sites, which cannot be reconstructed afterwards from the
files. `09q_collect.py` stages, compares and merges only what is missing; a run
both pools computed is never merged, and both copies are kept.

## Does the syntax build agree with ada's? (measured 2026-12-23)

`/gpfs` carries two GROMACS 2025.6 builds from the same source: `gromacs-2025.6`
(sm_89 only, ada's) and `gromacs-2025.6-multi` (sm_75/80/86/89/90). syntax has
no sm_89 card, so the question had to be answered before syntax could be used
at all. Single-point energies (`-nsteps 0`) were used because they carry **no
sampling noise** — any disagreement is the software, not statistics.

| comparison | Potential (kJ/mol) | difference |
|---|---|---|
| sm_89 build vs multi build, **same node, CPU path** | −656072.875000 / −656072.875000 | **bitwise identical, all 11 terms** |
| same build, GPU vs CPU | −656077.81 / −656072.88 | 5 kJ/mol (7.6e-6) |
| multi build, A10 vs A100 GPU | −656077.81 / −656075.88 | 2 kJ/mol (3.0e-6) |

The one term that was not bitwise equal between the builds, `Coul.-recip.` at
9e-8 relative, **agreed bitwise between the same two builds on the other node** —
so that is CPU PME thread-summation order, not the build. The build difference
is four orders of magnitude below the GPU-vs-CPU difference the protocol
already lives with.

That is the **software** settled, and it is why both gpfs sites were moved onto
the multi build: it makes ada and syntax bit-for-bit the same software, which is
what this principle asks for and which the sm_89-only build cannot give.

### The statistical half, answered 2026-12-23: no detectable site effect

`A_002__A_020` [gaff2], the same edge with identical inputs and identical seeds,
run on the desktop (RTX 4090, AVX_512, the desktop build) and on syntax (A10,
AVX2_256, the multi build, `gmx_build_id c9a832a7b104`), with four further
syntax replicates to supply the null:

| run | ΔΔG BAR | err | wall |
|---|---|---|---|
| desktop r1 | −0.698 | 0.174 | 2.13 h |
| syntax r1 | −0.332 | 0.160 | 2.57 h |
| syntax r4 | −0.550 | 0.188 | 2.69 h |
| syntax r5 | −0.906 | 0.170 | 2.73 h |
| syntax r6 | −0.588 | 0.181 | 2.40 h |
| syntax r7 | −0.657 | 0.152 | 2.74 h |

No QC flags on any of the six. Syntax's own spread: mean −0.607, **SD 0.207**,
SEM 0.093, range −0.906 to −0.332.

**The desktop value sits 0.44 replicate SD from the syntax mean.** There is no
site effect to see.

**Why the control was the whole experiment.** The paired r1-against-r1
comparison on its own reads **+0.366 ± 0.236 = 1.55 sigma** — marginal, and
easy to write up as a possible site effect. The replicate spread shows it is
nothing: syntax's five replicates span 0.574 kcal/mol by themselves, 1.6x that
paired difference. A one-pair site comparison, which is what this would have
been without r4-r7, has no usable null and should not be trusted in either
direction.

**A second result, free, and the project's first measurement of it: the
reported error understates the run-to-run spread by about a fifth.** Replicate
SD 0.207 against a mean reported BAR error of 0.170 on the same runs — a ratio
of **1.22**. This is the quantity Baumann et al. 2021 say the bootstrap
understates, and it had never been measured here on a tier-A edge. One edge,
five replicates, so the ratio itself carries real uncertainty; it is a first
number, not a correction factor to apply.

**Third, a correction to this project's own capacity estimate.** The A10 was
benchmarked at 143.4 ns/day against the desktop 4090's 254.7, i.e. 0.56x, and
that number was used to size the campaign. Measured on whole edges it is far
better: 2.63 h mean on syntax against 2.13 h on the desktop, a ratio of 1.23,
so **about 0.81x of a desktop GPU per edge, not 0.56x**. The benchmark measured
equilibration, which is GPU-bound; a whole edge is dominated by switching,
where GROMACS computes the perturbed non-bonded forces on the CPU and syntax's
64-core EPYC nodes compete better. Not a controlled hardware comparison -- the
two sites ran at par=6 and par=5 respectively -- but it is the ratio that
actually governs how long the campaign takes, and the old figure was
pessimistic by 45%.

**What this does NOT answer:** whether GPU architecture reaches ΔΔG. A
single-point energy is not a free energy, and a 3e-6 relative perturbation of a
total potential says nothing directly about a 0.17 kcal/mol edge error. That is a
statistical question, and its null is the replicate spread, not zero — so it is
being answered by running the same edge at both sites with identical inputs and
identical seeds (`A_002__A_020:gaff2`, desktop r1 against syntax r1) alongside
syntax replicates 4–7 to measure the seed-to-seed spread that any site
difference has to be judged against. **One pair has power only against gross
disagreement**; a real site effect smaller than the replicate spread would pass
unnoticed, which is why the spread is being measured at the same time.

Every `edge_summary.json` now carries a `provenance` block — site, host, gmx
path, and a fingerprint of only those `--version` fields that can change a
number. Not the whole banner: it also prints build host and date, which would
make two identical builds look different.

**The trap that nearly cost the first syntax runs:** pmx's mutation force fields
are installed into *a* GROMACS `share/gromacs/top`, and with two builds on gpfs
`00e` was putting them in the one nobody runs. Every topology this project
writes begins `#include "amber14sbmut.ff/forcefield.itp"`, so that is the same
failure that cost ada 32 edges in under two minutes. `00e` now follows
`ALCHEMI_GMX`. Likewise `00f_env.sh` decided the site by "has modules and
`/opt/ohpc/pub/cuda/12.9.1`" — which syntax also satisfies, so syntax would have
called itself ada and reached for the build that cannot run there.

## Principle 4 — Record the reason, not just the result

Every parameter in this project traces to either a cited paper or a measurement
in this repository. Negative results are recorded too: the switch-length
calibration that refuted longer complex switches, and the co-ion restraint that
measurement showed to be unnecessary, are both in the git history with their
numbers. A parameter nobody can justify is a bug waiting to be found by a
reviewer.

---

## Principle 5 — A parameter that is written down must be the parameter that runs

Added 2026-12-22, the same day it was broken. The commit that brought the mdp
templates to the reference values set `tau-t = 0.1` in both of them, and not
one run ever saw it: `fix_tc` in 09b rewrites the `tau-t` line — it has to,
because the complex leg couples two groups and so needs two values — and it
was rewriting it to a hardcoded `0.5`. The templates said one thing, every
simulation did another, and the conformance table in this very file said
**match**.

So conformance is now checked on the file grompp is about to read, not on the
template and not in prose: `assert_protocol()` in 09b compares the generated
mdp against the reference values for the cutoffs, the vdW switch and both
coupling times, and a departure stops the run. The general rule it encodes:

> Any value this project claims to use must be verified where it takes
> effect. A setting that passes through a code path that can rewrite it is
> not set until that rewrite has been checked.

This is why Principle 4 asks for the reason and not only the result — but a
recorded reason still does not prove the number reached the simulation. That
takes an assertion.

---

## Principle 6 — A remedy must name the measurement that chooses it

Found 2026-12-23, in code I had written two days earlier.

The unattended driver had one written remedy: if the charge bridge's water leg
came back with BAR Conv far from zero, double that leg's equilibration. The
prose around it was confident and the arithmetic was right. The choice was a
guess.

BAR Conv far from zero says the two directions do not reconcile. It does not
say why, and the two candidate causes take opposite remedies:

| what the work values show | what it means | what to lengthen |
|---|---|---|
| work drifts with transition index | the end state was still relaxing while frames were taken (Baumann 2021) | `equil_ns` |
| work stationary, Conv still bad | end states sampled, transitions too fast (Gapsys 2021) | `switch_ps` |

Frames are extracted in time order and `dhdl<i>` indexes that order, so the
transition index *is* simulation time. That is what makes the drift test able
to separate the two at no GPU cost, from work values already on disk.

The literature does not support the guess I made. No published study
prescribes a charge-specific equilibration length; Gapsys 2020 ran one
protocol for all 482 perturbations and contains no net-charge-changing pairs
at all. The one per-leg convergence dataset (Zhang & Chodera 2023) finds the
*complex* leg is the slow one — 27/28 apo legs converge within 10 ns/replica
while 7/28 complex legs do not — and states outright that introducing a
counterion to accommodate a charge change "does not significantly contribute
to slow convergence". Gapsys 2021 met this exact symptom on a charged ligand
and escalated the switch, 500 ps → 1 ns, with the second doubling to 2 ns
buying almost nothing.

> A remedy that does not name its diagnostic is a preference. Two knobs, one
> symptom, and no test between them means the unattended system spends GPU
> time on a coin flip — and reports success either way, because a rerun that
> changes nothing still exits 0.

One correction to how Principle 6 was first written, from a later reading of
Baumann: **the work-versus-transition-index slope is not their diagnostic.**
Their published list is replicate SD, the analytical BAR error as an overlap
flag, bimodality and steps in the work series, work correlated against
side-chain χ dihedrals, the fraction of switches reaching a target-state-like
configuration, dG invariance to switch length at fixed cost, **dG invariance
to the discard scan**, and binding-site water counts. The slope is a
reasonable extrapolation of that method and it is ours, not theirs; the
discard scan is theirs and is now implemented. The physical argument above —
frames are extracted in time order, so the index is simulation time — stands
on its own either way. (Not verified against the paper directly; recorded
here as a correction to be checked, not as a settled citation.)

Fixed by `09m.leg_drifts()`, which returns three answers, not two: drift,
no drift, and **cannot tell**. The third is not the second. With no work
values on disk the driver stops and says so, rather than defaulting to
whichever knob the author happened to favour.

Two smaller faults surfaced in the same place, both of which would have made
the fix cosmetic:

- The remedy hardcoded `12 → 24 ns` and `50 → 100 ps`. The bridge is tier C:
  it runs at 200 ps, not 50. It now reads what the leg actually ran at.
- `cycle()` called the remedy and returned `True` regardless. A remedy that
  refused to choose would have been recorded as a STOP in the report and then
  silently carried on. The verdict now propagates.

---

## Principle 7 — A pass/fail criterion must be one that passing data can pass

Found 2026-12-23, by testing the gate's own thresholds against synthetic data
that is correct by construction.

The gate asked whether each leg's BAR Conv sat within 3σ of **zero**. Zero is
not that statistic's null. Drawing Crooks-consistent Gaussian work through
pmx's own `BAR` class, at ΔG = 5 kJ/mol and n = 80, Conv tracks the
dissipation and not the convergence:

| W_diss (kJ/mol) | 2 | 5 | 18.8 | 30 | 61.6 |
|---|---|---|---|---|---|
| Conv, perfect data | +0.001 | +0.016 | +0.064 | +0.222 | +0.990 |

Our charge bridge's water leg dissipates 123 kJ/mol. A null drawn at its own
dissipation and n = 120 gives **Conv = +0.977 ± 0.107**, against a criterion
of 0.50. That leg could not pass however well it was equilibrated — and its
measured +0.63 was *better* than the ideal. The gate was guaranteed to fail
it, and then to spend GPU time on a remedy for a failure that was an artifact
of the test.

> Before a threshold is allowed to stop work, generate data that is correct by
> construction and check that it passes. It costs minutes and no GPU.

Against a null drawn at each leg's own observed widths the readings invert and
become useful: the tier-A complex leg's +0.22 sits −0.1σ from its null, fully
explained by its distribution shape, while the bridge water leg's +0.63 sits
+4.5σ from its own.

And the correction has its own limit, which the same discipline caught. The
Gaussian null is only a null where the work is Gaussian: on the four legs on
disk the residual flags **exactly** the two that fail pmx's KS test and clears
**exactly** the two that pass it. Applied to non-Gaussian work it measures
non-Gaussianity and reports it as a convergence failure — the same class of
error, one level up. So it returns no verdict unless both directions passed
KS.

### Every threshold in this repo, put through this test

All five were checked on 2026-12-23 against data constructed to pass them.
**All five failed** — every one was a number that passing data could not pass,
or that failing data could. They are struck through below with what replaced
them. Nothing here is a matter of taste: each line is a measurement.

A sixth was added and broken the same day, in the first draft of 09o: proof
that writing the principle down does not stop you breaking it. It is the last
entry.

- ~~cycle closure vs 1.0 kcal/mol~~ — **audited and replaced 2026-12-23.**
  No uncertainty was propagated onto the closure at all, so the fixed
  tolerance had a false-positive rate that swung with an error nobody
  computed: 3.2% at a per-edge error of 0.273 kcal/mol, 7.6% at 0.323,
  **30.7% at 0.564** — a one-in-three chance of changing the protocol on
  noise. Now `z = closure / sigma(closure)`, flagged at 2 sigma, which pins
  the false-positive rate at ~4.5% whatever the per-edge error is.

  The honest part: this buys almost no power. Against a 0.5 kcal/mol bias on
  one edge, 17.5% versus the old 14.6% at our measured error. Power is not a
  threshold problem, it is a replicate problem — it reaches 46% at a per-edge
  error of 0.15 kcal/mol and 81% at 0.10. So `q_cycle` now also warns when
  `sigma(closure) > 0.25`, because below that power the verdict "ok" means
  *not measured*, not *closes*, and saying otherwise would be the same
  mistake as the old tolerance in a new costume.
- ~~09m drift `>3σ AND >0.5 of width`, and halves at 4σ~~ — **audited and
  replaced 2026-12-23.** Calibrated on pure noise, the 3σ clause needed
  1.15 σ_W at n = 80 and 0.94 at n = 120, so it always bound before the width
  clause and the AND added nothing — the two clauses measured the same thing
  twice. The detection floor that left was **3.37 kcal/mol** of drift on the
  tier-A complex leg and **7.03 kcal/mol** on the bridge water leg. Nothing
  short of a catastrophe would have fired.

  Now two clauses on genuinely different axes — resolved (2σ) and large
  enough to matter (2 kJ/mol, half the scoring scale) — and each direction
  reports `drift_floor_kJ`, the smallest drift it could have resolved. That
  floor is what turns "no drift" into "cannot tell": on a leg with
  σ_W = 12 kJ/mol and n = 80 the floor is ~9.6 kJ/mol, so silence there is
  not evidence of a stationary end state, and `leg_drifts` now says so
  instead of sending the remedy to the switch length.

  Added alongside: **Baumann's discard scan**, recomputing dG after dropping
  the leading 0/10/20/40 transitions. It resolves 0.34 kJ/mol on stationary
  data where the slope's floor is 8–10, it says how much to discard rather
  than only that something is wrong, and it catches what the other two
  cannot. Measured on synthetic legs of 120 transitions:

  | planted fault | slope | halves | discard scan |
  |---|---|---|---|
  | nothing | 0.9σ no | 1.1σ no | 0.33σ no |
  | 20 bad frames at the start | 3.5σ **yes** | 1.8σ no | 7.3σ **yes** |
  | 30 kJ/mol linear drift | yes | — | 6.7σ **yes** |
  | excursion in the middle (50–70) | 0.9σ no | 1.1σ no | **2.5σ yes** |

  The last row is the case worth the code: a trajectory that hops basins
  mid-run has no slope and no first-half/second-half difference, and only a
  test that asks what dG does can see it. Note it fires at 2.5σ — marginal,
  not comfortable.
- ~~09j replicate SD `> 2 × mean bootstrap`, and `SD > 1.0 kcal/mol`~~ —
  **audited and replaced 2026-12-23.** The first tested the null that the
  bootstrap is right, which this script's own docstring rejects. Measured at
  n = 3: it fires on 1.8% of correct data and catches a genuine 2× under-
  statement **36.7%** of the time (64.1% at 3×). The sample SD at df = 2 is
  barely an estimate at all — the 95% interval on s/σ runs **[0.16, 1.92]**.
  A test that misses two thirds of what it looks for should not be the
  mechanism.

  No test now: the reported uncertainty is always the larger of the replicate
  SEM and the bootstrap error on the mean, so neither blindness can win by
  default. The replicate SD stays in the output as `ddG_scatter_sd_kcal` —
  under its own name, because it is √n too large to be an uncertainty on the
  mean and was being quoted as one. The `> 1.0 kcal/mol` check now applies to
  that reported uncertainty, which is what Mey's scale is about; it was being
  applied to the scatter.

  Where the scatter does exceed the bootstrap, the flag now says what to do
  about it — run another replicate, and how many would match the bootstrap's
  precision — rather than only that something is wrong.

  `cycle_closure` prefers this replicate-based error over the within-run
  bootstrap as soon as `edge_replicates.json` exists. The closure test is
  exactly where a within-run error's blindness would be invisible.
- ~~09l switch-length equivalence `gap <= max(2.0, 2×combined)`~~ —
  **audited and replaced 2026-12-23.** At this edge's measured errors
  (~1.76 kJ/mol per leg) that margin is **4.98 kJ/mol = 1.19 kcal/mol**,
  wider than the entire scoring scale, on a decision that would apply to 23
  edges. And `combined` overstates the error on the *difference*, because
  both switch sets start from the same equilibration frames and the shared
  end-state error cancels — so the old form was biased twice over toward the
  answer that saves compute. Tested against planted numbers:

  | scenario | old verdict | new verdict |
  |---|---|---|
  | truly equivalent, small errors | ok | ok |
  | truly equivalent, our errors | ok | **not shown** |
  | a real 3 kJ/mol difference, our errors | **ok** | not shown |
  | a 5 kJ/mol difference | FAIL | FAIL |

  The third row is the fault: a genuine 0.72 kcal/mol difference would have
  been declared equivalent, and tier C cut fourfold on it. The margin is now
  fixed in advance at 1 kJ/mol and the test has three outcomes — different,
  equivalent, or **not shown**, which is what one edge at this error actually
  returns.

  What that costs us honestly: showing equivalence at a 1 kJ/mol margin from
  dG alone would need about **2970 transitions per direction** against the 120
  run here. Q1 as designed cannot settle its own question. The affordable
  route is Baumann's comparison at **fixed total cost** — more short switches
  against fewer long ones — which is a different experiment, not more of this
  one. That decision is the user's: it governs 511 of the remaining 916 GPU-h.

- ~~end-state pose agreement vs 0.10 nm~~ — **written and replaced within the
  hour, 2026-12-23.** The first draft of `09o_pose_check.py` flagged an edge
  whose two end states' ligand positions differed by more than 0.10 nm, on the
  reasoning that 0.2 nm is the literature's "same pose" tolerance so half of it
  is safe. The healthy charge bridge measures **0.153 nm** between states —
  against **0.144 nm of jitter within state B itself**. The threshold failed
  data that passes its own null, exactly the failure mode this principle names,
  in a file written to serve the principle.

  Replaced by a null measured per edge from the same frames: the between-state
  RMSD is read against the **within-state** RMSD of the same edge, and only the
  excess is tested. Two real edges, both clean:

  | edge | within state A | between states | excess | sigma |
  |---|---|---|---|---|
  | `A_018__A_035` charge bridge, tier C | 0.096 nm | 0.153 nm | **+0.057 ± 0.008** | 7.3 |
  | `A_002__A_020` tier A | 0.085 nm | 0.085 nm | **+0.000 ± 0.007** | 0.1 |

  The bridge's excess is resolved at 7 sigma and still below the 0.10 nm floor,
  which is the point of having a floor in nanometres as well as a sigma: the
  edge removes a CF3 group, so state B's ligand settling 0.6 Å into the vacated
  volume is the expected physics, not a defect. A sigma test alone would have
  failed it.

  Sensitivity, measured by displacing state B's ligand by a known amount along
  a fixed axis and recomputing: fires at **0.20 nm**, silent at 0.15, and a
  same-state control (state A's own second half split in two) reads
  **+0.002 ± 0.009 nm**. So it detects a rigid pose shift of about 2 Å. A real
  binding-mode flip moves a ligand much further than that, so this is the
  conservative end of what it catches.

---

## The pose check, and what it cannot see

`09o_pose_check.py`, added 2026-12-23. It answers the Mey checklist item that
nothing else in this project touched — "check your ligands have the same,
biologically correct binding pose" — and it matters because **every other
diagnostic here is computed per leg.** An edge whose two end states had settled
into different binding modes would show healthy work distributions, a tidy BAR
error, a flat discard scan and a clean cycle closure, and the ΔΔG would still
be meaningless. Nothing would have said a word.

It costs no GPU time: it reads the equilibration trajectories the edge has
already written. It runs inside `09b` at the end of the edge, before
`09g.TIDY_GLOBS` deletes `eq?.trr`, and writes `pose_check.json` per leg plus a
`pose` block in `edge_summary.json`.

Three things it does that are easy to get wrong, each of which it got wrong
first:

1. **Dummy atoms are excluded.** In a pmx hybrid topology the atoms that exist
   only in state B are present in state A as non-interacting ghosts, so their
   coordinates there are meaningless. The bridge edge has 33 heavy atoms real
   in state A and 28 real in both; comparing all 33 across states compares five
   phantom positions. Cross-state comparisons use the intersection, each
   within-state comparison the atoms real in that state.

2. **PBC is left to GROMACS.** `trjconv -pbc cluster` over protein+ligand. Two
   hand-rolled attempts were wrong: the first assumed a diagonal box, and the
   system runs in a rhombic dodecahedron, which read as a **5.95 nm** pose
   change. Fixing that left a subtler one — `trjconv -pbc mol`'s per-molecule
   wrapping had put the NS2B chain one lattice vector from NS3 in 2 of 151
   frames, which threw the Cartesian fit by 3.2 nm and read as a 2.05 nm ligand
   excursion **in a frame where the ligand was still in contact with the
   protein at 0.26 nm**. Both artifacts looked exactly like the catastrophic
   finding the script exists to report.

3. **The reference frame is excluded from its own null.** The reference is
   state A's last frame, so leaving it in the within-state set contributes an
   exact zero and biases the null downward.

What it cannot see, stated so nobody reads more into a pass than is there:

- It compares **the second halves of two equilibrations**, not the switching
  trajectories. A pose that holds for 12 ns and breaks during a 200 ps switch
  is invisible.
- It is **one replicate's worth of sampling of one basin**. Agreement means the
  two end states relaxed into the same basin from the same starting structure,
  which they were always likely to do; it is not evidence that the basin is the
  crystallographic one. Nothing here checks the pose against experiment.
- It measures a **rigid displacement well and a torsional rearrangement
  poorly**: a ring flip that leaves heavy atoms near their old positions moves
  the RMSD very little. Baumann's work-versus-χ-dihedral correlation is the
  diagnostic for that, and it is still not written.
- On the **water leg it reports nothing**, because a binding pose is not
  defined there. A ligand-conformer check for the water leg does not exist.
- Once an edge is tidied, only `em/eq0/eq1.gro` survive, so a later re-run gets
  the between-state number **with no within-state null to read it against** —
  and the script says so rather than quoting the bare number.

---

## A trap in pmx's own output: the KS labels are swapped

`analyze_dhdl.py` prints, on failure:

```
---> KS-Test Failed. sqrt(N)*Dmax = 0.03, lambda0 = 1.44
```

and the format arguments are `% (q0, check0)`. So the number labelled
`sqrt(N)*Dmax` is the **Gaussian quality** (the p-value), and the number
labelled `lambda0` is the **actual sqrt(N)·Dmax statistic**. They are the
wrong way round, and `lambda0` is in fact fixed near 1.358 at alpha = 0.05 —
if you ever see it vary between directions, you are reading the statistic.

Read correctly, the bridge's complex leg fails normality for real: p = 0.03
with a statistic of 1.44 forward, p = 0.00 with 2.32 reverse, against a
critical value of about 1.36. Read as printed, the first looks like a Dmax of
0.03 and the leg looks fine.

**This does not make the leg unconverged.** BAR assumes only the Crooks
relation; non-Gaussian work invalidates CGI and JARZ_Gauss, which is a
different statement. Gate question 2 briefly failed the leg on the KS result
and was wrong to — the discard scan puts that same leg's dG shift at
1.28 kJ/mol over 40 dropped transitions, which is a settled end state.

---

## An analysis of mine that did not survive its own check

2026-12-23. Worth writing down because the discipline that caught it is the
same one applied to the thresholds, turned inward.

Taking nested subsets of the bridge complex leg's 120 work values — every
8th, 4th, 2nd, all — the BAR error fell far slower than 1/√n:

| every | n | err (kJ/mol) | err·√n |
|---|---|---|---|
| 8 | 15 | 1.86 | 7.21 |
| 4 | 30 | 1.63 | 8.91 |
| 2 | 60 | 1.69 | 13.12 |
| 1 | 120 | 1.21 | 13.24 |

`err·√n` should be constant for independent samples. It nearly doubles. The
obvious reading — the 120 switches drawn 80 ps apart are strongly correlated,
so extra switches buy little, so the lever is equilibration or replicates
rather than switch count — would have been a significant finding about the
whole budget.

It is wrong. `[::every]` always starts at index 0, so the subsets are nested
**and phase-locked**: they share frames and they all share the first one. The
dG values gave it away, stepping 284.41 / 284.39 / 286.17 / 286.02 — a 1.7
kJ/mol jump between the small and large subsets that has nothing to do with
sample size.

The clean version, four **disjoint** 30-switch subsets (offsets 0–3):

| offset | dG | own err |
|---|---|---|
| 0 | 284.39 | 1.56 |
| 1 | 285.71 | 1.52 |
| 2 | 287.71 | 2.59 |
| 3 | 285.88 | 1.28 |

Spread 3.32 kJ/mol, SD 1.37. If the switches were independent the full-set
error would be about 1.37/√4 = 0.69 kJ/mol; BAR reports 1.21. So BAR's
bootstrap is **conservative** here by roughly 1.75×, not optimistic, and the
switches carry close to independent information. The opposite of the finding
I nearly filed.

Two things to keep from it. First: nested subsets cannot measure correlation,
and any future use of `subset_bar` for that purpose must vary the offset.
Second, and useful: the spread across disjoint subsets of one leg — 3.32
kJ/mol, 0.79 kcal/mol here — is a free, within-replicate measure of how much
the answer moves with which frames happen to be chosen. It is not a substitute
for replicate spread, since every subset shares one equilibration, but it is
the cheapest lower bound on it available.

---

## Recommendations checked and declined

Principle 4 asks for the reason behind a decision. A decision *not* to change
something needs one too, or it looks like it was never considered.

### Pooling work values across replicates instead of averaging ddG — declined

Baumann et al. §4.5 pool all work values from their repeats into one free
energy estimate and use the separate repeats only for the uncertainty. The
argument for copying them here was that BAR is nonlinear, so the mean of three
biased estimates is not the pooled estimate, and that pooling triples the
sample count in the overlap region — which at ~3 crossings per direction
sounded decisive.

Measured, at 400 trials of 3 replicates x 120 transitions, Crooks-consistent:

| W_diss | regime | mean-of-3 bias / RMS | pooled bias / RMS |
|---|---|---|---|
| 5 | comfortable | −0.003 / 0.207 | −0.002 / 0.206 |
| 20 | **ours** | +0.024 / 0.712 | +0.017 / 0.714 |
| 35 | thin | −0.017 / 1.622 | −0.013 / **1.706** |

Identical within noise at our overlap, and slightly *worse* pooled when the
overlap is thin. BAR's nonlinearity is simply not severe enough at n = 120 per
replicate for the two to part company.

So the change is declined, and the reason is not only that it buys nothing: it
would also cost something real. Pooling produces one number with no spread
attached, and the replicate spread is our primary convergence diagnostic. A
replicate that lands in a different basin shows up as spread when the
estimates are averaged and vanishes into the pool when they are not.

Same caveat as everywhere else in this file: the draws are Gaussian and our
legs are not. If a leg's work turns out heavy-tailed enough for the
nonlinearity to bite, this measurement does not cover it — but the burden now
sits with the claim rather than with the status quo.

---

## DIAGNOSED: the A_033 edges die because only state A is ever minimised (2026-12-23)

Five of 108 edges touch A_033, the charge bridge `A_033__A_048` among them, and
all of the ones tried have failed. The cause is now established, and it is not
specific to A_033 -- A_033 is only where it bites.

**What was seen.** `A_029__A_033` and `A_005__A_033` failed under gaff2 with
`CUDA error #700 (cudaErrorIllegalAddress)` one minute in, and again under
openff230 with a listed 1-4 interaction at 8711 nm, 51 minutes in. Different
force field, different stage, different error. `eq1.log` for the openff230 run
is 20 KB against `eq0.log`'s 425 KB: state A equilibrated for its full 6 ns
while **state B died at step 0** -- `pressure scaling more than 1%, mu: 32356.9`,
temperature 1.88e6 K, pressure 1.7e7 bar.

**Two wrong explanations, both discarded by measurement.** The failures all
landed on syn04, which made the node the obvious suspect -- but three non-A_033
edges completed on syn04 in the same window. Concurrent MPS daemons were the
next suspect, and the thread-affinity story that went with it was checked and
found not to be happening at all (see the measurement in the pinning note). The
fault follows the *edge*, across two force fields and two nodes.

**The root cause, read out of the runs' own output.**

    em.log : free-energy = no
    eq1.log: free-energy = yes,  init-lambda = 1

`configs/em.mdp` has no free-energy section, so the minimisation relaxes
**state A only**. `eq1` is then handed that structure and asked to run state B
from it. Nothing in the protocol ever relaxes state B, and nothing ever checks
it.

**Confirmed by a controlled comparison** -- the same zero-step evaluation in
state B, on the structure `eq1` is actually given, same node and same binary:

| edge | state B on the A-minimised structure | A-state EM Fmax |
|---|---|---|
| `A_029__A_033` (fails in production) | **Constraint error in algorithm Lincs at step 0** | 472.36 |
| `A_005__A_029` (runs fine in production) | completes step 0, normal energies | 472.58 |

**The A state is indistinguishable between them.** Both minimise to Fmax ~472.
There is no quantity the current protocol computes that could tell a healthy
edge from one about to destroy itself -- which is why this cost four runs and
about two GPU-hours before anyone looked.

**The remedy, tested rather than assumed.** Minimising at lambda = 1 before
equilibrating state B:

| starting structure | state B at step 0 |
|---|---|
| A-minimised (current) | constraint error, run dies |
| **B-minimised** (EM with `free-energy = yes, init-lambda = 1`) | completes: T = 299.39 K, Epot -6.611e5, Constr. rmsd 3.5e-6 |

The B-state EM itself converges without trouble -- Fmax < 500 in 485 steps, to a
potential of -6.6124e5, slightly *below* the A-state minimum. So the fix is
cheap, and it is a few hundred steps per leg.

**NOT APPLIED.** Adding an end-state minimisation changes the protocol for every
edge in the network, including the 11 runs already finished, and this project
does not change a protocol parameter on the strength of one investigation. It
is the user's call. What is recorded here is the evidence and a tested remedy,
not a decision.

**One loose end.** Why the gaff2 run reported a CUDA illegal address rather than
a constraint error is unexplained. The most likely reading is the same
divergence reaching a GPU kernel before the constraint check reported, but that
has not been shown, and the four-offload diagnostic queued to test it is still
behind the GPU cap. It does not change the diagnosis: the B state is strained
at step 0 under both force fields.

## Resumption is only half achieved for the equilibration pair (seen 2026-12-23)

Principle 2 says an interruption must be resumable. For the two end states run
concurrently, it currently is for one of them and not the other. Stopping the
desktop driver with SIGTERM while `A_002__A_050:openff230:r1` was equilibrating
left:

- `eq0.cpt` written, `eq0.log` carrying its full timing table -- it stopped
  gracefully and resumes with `-cpi -append`, losing nothing;
- `eq1.cpt` absent, `eq1.log` ending at *"Received the TERM signal, stopping
  within 80 steps"* -- it was cut off before it could finish those steps and
  write the checkpoint.

09b then does the right thing with that: the resume decision is per leg, so
`eq0` resumes and `eq1` falls to the `elif` branch, which discards the partial
run and starts it again. Nothing is corrupted and no sampling is double
counted. **The cost is the elapsed time of the second leg, every time the
driver is stopped** -- here about 14 minutes, but it scales with how far in the
interruption lands and could be an hour on a long equilibration.

Not acted on, and not urgent: correctness is fine, only time is lost. Worth
fixing when convenient, by letting both mdruns finish their graceful stop
before the parent exits rather than racing them.

## Three sites, two pools (measured 2026-12-23)

`syntax` joined ada and the desktop. The thing that matters for correctness is
not how many sites there are but **how many pools** — a pool being a set of
workers that can see each other's locks:

| pool | sites | runs live in | keeps workers apart by |
|---|---|---|---|
| `gpfs` | ada, syntax | `/gpfs/jaeohshin/work/alchemi` | the per-run `mkdir` lock, which works |
| `desktop` | the desktop | `/data/work/alchemi` | nothing the other pool can see |

ada and syntax share `/gpfs`, so **the lock does keep them apart, and this was
measured rather than assumed**: 200 rounds in which both hosts raced to `mkdir`
the same directory at the same instant gave **exactly one winner every round**
(ada 79, syntax 121, losses mirroring exactly), and in **all 200** the loser
could immediately read the winner's `owner.json` — 0 missing, 0 empty. There is
no stale-attribute window on this filesystem, so no shard is needed between ada
and syntax. Only the desktop needs partitioning, and
`configs/work_split.json` is where that is written down.

The pool is **derived** — from the filesystem the runs sit on, in both
`00f_env.sh` (`ALCHEMI_POOL`) and `09g` (`pool_id()`) — not declared as a list
of hostnames, because the filesystem is exactly what decides lock visibility and
a hostname list is wrong the first time a node is renamed.

**The collection step was the real hazard, not the queue.** `09i pull` was an
`rsync` straight into `outputs/pmx_runs`. rsync resolves a collision by mtime,
so two sites computing one run meant the newer file won and the other number
was gone with nothing printed — and the analysis would then be running on a
silent mixture of two sites, which cannot be reconstructed afterwards from the
files. `09q_collect.py` stages, compares and merges only what is missing; a run
both pools computed is never merged, and both copies are kept.

## Does the syntax build agree with ada's? (measured 2026-12-23)

`/gpfs` carries two GROMACS 2025.6 builds from the same source: `gromacs-2025.6`
(sm_89 only, ada's) and `gromacs-2025.6-multi` (sm_75/80/86/89/90). syntax has
no sm_89 card, so the question had to be answered before syntax could be used
at all. Single-point energies (`-nsteps 0`) were used because they carry **no
sampling noise** — any disagreement is the software, not statistics.

| comparison | Potential (kJ/mol) | difference |
|---|---|---|
| sm_89 build vs multi build, **same node, CPU path** | −656072.875000 / −656072.875000 | **bitwise identical, all 11 terms** |
| same build, GPU vs CPU | −656077.81 / −656072.88 | 5 kJ/mol (7.6e-6) |
| multi build, A10 vs A100 GPU | −656077.81 / −656075.88 | 2 kJ/mol (3.0e-6) |

The one term that was not bitwise equal between the builds, `Coul.-recip.` at
9e-8 relative, **agreed bitwise between the same two builds on the other node** —
so that is CPU PME thread-summation order, not the build. The build difference
is four orders of magnitude below the GPU-vs-CPU difference the protocol
already lives with.

That is the **software** settled, and it is why both gpfs sites were moved onto
the multi build: it makes ada and syntax bit-for-bit the same software, which is
what this principle asks for and which the sm_89-only build cannot give.

### The statistical half, answered 2026-12-23: no detectable site effect

`A_002__A_020` [gaff2], the same edge with identical inputs and identical seeds,
run on the desktop (RTX 4090, AVX_512, the desktop build) and on syntax (A10,
AVX2_256, the multi build, `gmx_build_id c9a832a7b104`), with four further
syntax replicates to supply the null:

| run | ΔΔG BAR | err | wall |
|---|---|---|---|
| desktop r1 | −0.698 | 0.174 | 2.13 h |
| syntax r1 | −0.332 | 0.160 | 2.57 h |
| syntax r4 | −0.550 | 0.188 | 2.69 h |
| syntax r5 | −0.906 | 0.170 | 2.73 h |
| syntax r6 | −0.588 | 0.181 | 2.40 h |
| syntax r7 | −0.657 | 0.152 | 2.74 h |

No QC flags on any of the six. Syntax's own spread: mean −0.607, **SD 0.207**,
SEM 0.093, range −0.906 to −0.332.

**The desktop value sits 0.44 replicate SD from the syntax mean.** There is no
site effect to see.

**Why the control was the whole experiment.** The paired r1-against-r1
comparison on its own reads **+0.366 ± 0.236 = 1.55 sigma** — marginal, and
easy to write up as a possible site effect. The replicate spread shows it is
nothing: syntax's five replicates span 0.574 kcal/mol by themselves, 1.6x that
paired difference. A one-pair site comparison, which is what this would have
been without r4-r7, has no usable null and should not be trusted in either
direction.

**A second result, free, and the project's first measurement of it: the
reported error understates the run-to-run spread by about a fifth.** Replicate
SD 0.207 against a mean reported BAR error of 0.170 on the same runs — a ratio
of **1.22**. This is the quantity Baumann et al. 2021 say the bootstrap
understates, and it had never been measured here on a tier-A edge. One edge,
five replicates, so the ratio itself carries real uncertainty; it is a first
number, not a correction factor to apply.

**Third, a correction to this project's own capacity estimate.** The A10 was
benchmarked at 143.4 ns/day against the desktop 4090's 254.7, i.e. 0.56x, and
that number was used to size the campaign. Measured on whole edges it is far
better: 2.63 h mean on syntax against 2.13 h on the desktop, a ratio of 1.23,
so **about 0.81x of a desktop GPU per edge, not 0.56x**. The benchmark measured
equilibration, which is GPU-bound; a whole edge is dominated by switching,
where GROMACS computes the perturbed non-bonded forces on the CPU and syntax's
64-core EPYC nodes compete better. Not a controlled hardware comparison -- the
two sites ran at par=6 and par=5 respectively -- but it is the ratio that
actually governs how long the campaign takes, and the old figure was
pessimistic by 45%.

**What this does NOT answer:** whether GPU architecture reaches ΔΔG. A
single-point energy is not a free energy, and a 3e-6 relative perturbation of a
total potential says nothing directly about a 0.17 kcal/mol edge error. That is a
statistical question, and its null is the replicate spread, not zero — so it is
being answered by running the same edge at both sites with identical inputs and
identical seeds (`A_002__A_020:gaff2`, desktop r1 against syntax r1) alongside
syntax replicates 4–7 to measure the seed-to-seed spread that any site
difference has to be judged against. **One pair has power only against gross
disagreement**; a real site effect smaller than the replicate spread would pass
unnoticed, which is why the spread is being measured at the same time.

Every `edge_summary.json` now carries a `provenance` block — site, host, gmx
path, and a fingerprint of only those `--version` fields that can change a
number. Not the whole banner: it also prints build host and date, which would
make two identical builds look different.

**The trap that nearly cost the first syntax runs:** pmx's mutation force fields
are installed into *a* GROMACS `share/gromacs/top`, and with two builds on gpfs
`00e` was putting them in the one nobody runs. Every topology this project
writes begins `#include "amber14sbmut.ff/forcefield.itp"`, so that is the same
failure that cost ada 32 edges in under two minutes. `00e` now follows
`ALCHEMI_GMX`. Likewise `00f_env.sh` decided the site by "has modules and
`/opt/ohpc/pub/cuda/12.9.1`" — which syntax also satisfies, so syntax would have
called itself ada and reached for the build that cannot run there.

## Principle 4 — Record the reason, not just the result

Every parameter in this project traces to either a cited paper or a measurement
in this repository. Negative results are recorded too: the switch-length
calibration that refuted longer complex switches, and the co-ion restraint that
measurement showed to be unnecessary, are both in the git history with their
numbers. A parameter nobody can justify is a bug waiting to be found by a
reviewer.

---

## Principle 5 — A parameter that is written down must be the parameter that runs

Added 2026-12-22, the same day it was broken. The commit that brought the mdp
templates to the reference values set `tau-t = 0.1` in both of them, and not
one run ever saw it: `fix_tc` in 09b rewrites the `tau-t` line — it has to,
because the complex leg couples two groups and so needs two values — and it
was rewriting it to a hardcoded `0.5`. The templates said one thing, every
simulation did another, and the conformance table in this very file said
**match**.

So conformance is now checked on the file grompp is about to read, not on the
template and not in prose: `assert_protocol()` in 09b compares the generated
mdp against the reference values for the cutoffs, the vdW switch and both
coupling times, and a departure stops the run. The general rule it encodes:

> Any value this project claims to use must be verified where it takes
> effect. A setting that passes through a code path that can rewrite it is
> not set until that rewrite has been checked.

This is why Principle 4 asks for the reason and not only the result — but a
recorded reason still does not prove the number reached the simulation. That
takes an assertion.

---

## Principle 6 — A remedy must name the measurement that chooses it

Found 2026-12-23, in code I had written two days earlier.

The unattended driver had one written remedy: if the charge bridge's water leg
came back with BAR Conv far from zero, double that leg's equilibration. The
prose around it was confident and the arithmetic was right. The choice was a
guess.

BAR Conv far from zero says the two directions do not reconcile. It does not
say why, and the two candidate causes take opposite remedies:

| what the work values show | what it means | what to lengthen |
|---|---|---|
| work drifts with transition index | the end state was still relaxing while frames were taken (Baumann 2021) | `equil_ns` |
| work stationary, Conv still bad | end states sampled, transitions too fast (Gapsys 2021) | `switch_ps` |

Frames are extracted in time order and `dhdl<i>` indexes that order, so the
transition index *is* simulation time. That is what makes the drift test able
to separate the two at no GPU cost, from work values already on disk.

The literature does not support the guess I made. No published study
prescribes a charge-specific equilibration length; Gapsys 2020 ran one
protocol for all 482 perturbations and contains no net-charge-changing pairs
at all. The one per-leg convergence dataset (Zhang & Chodera 2023) finds the
*complex* leg is the slow one — 27/28 apo legs converge within 10 ns/replica
while 7/28 complex legs do not — and states outright that introducing a
counterion to accommodate a charge change "does not significantly contribute
to slow convergence". Gapsys 2021 met this exact symptom on a charged ligand
and escalated the switch, 500 ps → 1 ns, with the second doubling to 2 ns
buying almost nothing.

> A remedy that does not name its diagnostic is a preference. Two knobs, one
> symptom, and no test between them means the unattended system spends GPU
> time on a coin flip — and reports success either way, because a rerun that
> changes nothing still exits 0.

One correction to how Principle 6 was first written, from a later reading of
Baumann: **the work-versus-transition-index slope is not their diagnostic.**
Their published list is replicate SD, the analytical BAR error as an overlap
flag, bimodality and steps in the work series, work correlated against
side-chain χ dihedrals, the fraction of switches reaching a target-state-like
configuration, dG invariance to switch length at fixed cost, **dG invariance
to the discard scan**, and binding-site water counts. The slope is a
reasonable extrapolation of that method and it is ours, not theirs; the
discard scan is theirs and is now implemented. The physical argument above —
frames are extracted in time order, so the index is simulation time — stands
on its own either way. (Not verified against the paper directly; recorded
here as a correction to be checked, not as a settled citation.)

Fixed by `09m.leg_drifts()`, which returns three answers, not two: drift,
no drift, and **cannot tell**. The third is not the second. With no work
values on disk the driver stops and says so, rather than defaulting to
whichever knob the author happened to favour.

Two smaller faults surfaced in the same place, both of which would have made
the fix cosmetic:

- The remedy hardcoded `12 → 24 ns` and `50 → 100 ps`. The bridge is tier C:
  it runs at 200 ps, not 50. It now reads what the leg actually ran at.
- `cycle()` called the remedy and returned `True` regardless. A remedy that
  refused to choose would have been recorded as a STOP in the report and then
  silently carried on. The verdict now propagates.

---

## Principle 7 — A pass/fail criterion must be one that passing data can pass

Found 2026-12-23, by testing the gate's own thresholds against synthetic data
that is correct by construction.

The gate asked whether each leg's BAR Conv sat within 3σ of **zero**. Zero is
not that statistic's null. Drawing Crooks-consistent Gaussian work through
pmx's own `BAR` class, at ΔG = 5 kJ/mol and n = 80, Conv tracks the
dissipation and not the convergence:

| W_diss (kJ/mol) | 2 | 5 | 18.8 | 30 | 61.6 |
|---|---|---|---|---|---|
| Conv, perfect data | +0.001 | +0.016 | +0.064 | +0.222 | +0.990 |

Our charge bridge's water leg dissipates 123 kJ/mol. A null drawn at its own
dissipation and n = 120 gives **Conv = +0.977 ± 0.107**, against a criterion
of 0.50. That leg could not pass however well it was equilibrated — and its
measured +0.63 was *better* than the ideal. The gate was guaranteed to fail
it, and then to spend GPU time on a remedy for a failure that was an artifact
of the test.

> Before a threshold is allowed to stop work, generate data that is correct by
> construction and check that it passes. It costs minutes and no GPU.

Against a null drawn at each leg's own observed widths the readings invert and
become useful: the tier-A complex leg's +0.22 sits −0.1σ from its null, fully
explained by its distribution shape, while the bridge water leg's +0.63 sits
+4.5σ from its own.

And the correction has its own limit, which the same discipline caught. The
Gaussian null is only a null where the work is Gaussian: on the four legs on
disk the residual flags **exactly** the two that fail pmx's KS test and clears
**exactly** the two that pass it. Applied to non-Gaussian work it measures
non-Gaussianity and reports it as a convergence failure — the same class of
error, one level up. So it returns no verdict unless both directions passed
KS.

### Every threshold in this repo, put through this test

All five were checked on 2026-12-23 against data constructed to pass them.
**All five failed** — every one was a number that passing data could not pass,
or that failing data could. They are struck through below with what replaced
them. Nothing here is a matter of taste: each line is a measurement.

A sixth was added and broken the same day, in the first draft of 09o: proof
that writing the principle down does not stop you breaking it. It is the last
entry.

- ~~cycle closure vs 1.0 kcal/mol~~ — **audited and replaced 2026-12-23.**
  No uncertainty was propagated onto the closure at all, so the fixed
  tolerance had a false-positive rate that swung with an error nobody
  computed: 3.2% at a per-edge error of 0.273 kcal/mol, 7.6% at 0.323,
  **30.7% at 0.564** — a one-in-three chance of changing the protocol on
  noise. Now `z = closure / sigma(closure)`, flagged at 2 sigma, which pins
  the false-positive rate at ~4.5% whatever the per-edge error is.

  The honest part: this buys almost no power. Against a 0.5 kcal/mol bias on
  one edge, 17.5% versus the old 14.6% at our measured error. Power is not a
  threshold problem, it is a replicate problem — it reaches 46% at a per-edge
  error of 0.15 kcal/mol and 81% at 0.10. So `q_cycle` now also warns when
  `sigma(closure) > 0.25`, because below that power the verdict "ok" means
  *not measured*, not *closes*, and saying otherwise would be the same
  mistake as the old tolerance in a new costume.
- ~~09m drift `>3σ AND >0.5 of width`, and halves at 4σ~~ — **audited and
  replaced 2026-12-23.** Calibrated on pure noise, the 3σ clause needed
  1.15 σ_W at n = 80 and 0.94 at n = 120, so it always bound before the width
  clause and the AND added nothing — the two clauses measured the same thing
  twice. The detection floor that left was **3.37 kcal/mol** of drift on the
  tier-A complex leg and **7.03 kcal/mol** on the bridge water leg. Nothing
  short of a catastrophe would have fired.

  Now two clauses on genuinely different axes — resolved (2σ) and large
  enough to matter (2 kJ/mol, half the scoring scale) — and each direction
  reports `drift_floor_kJ`, the smallest drift it could have resolved. That
  floor is what turns "no drift" into "cannot tell": on a leg with
  σ_W = 12 kJ/mol and n = 80 the floor is ~9.6 kJ/mol, so silence there is
  not evidence of a stationary end state, and `leg_drifts` now says so
  instead of sending the remedy to the switch length.

  Added alongside: **Baumann's discard scan**, recomputing dG after dropping
  the leading 0/10/20/40 transitions. It resolves 0.34 kJ/mol on stationary
  data where the slope's floor is 8–10, it says how much to discard rather
  than only that something is wrong, and it catches what the other two
  cannot. Measured on synthetic legs of 120 transitions:

  | planted fault | slope | halves | discard scan |
  |---|---|---|---|
  | nothing | 0.9σ no | 1.1σ no | 0.33σ no |
  | 20 bad frames at the start | 3.5σ **yes** | 1.8σ no | 7.3σ **yes** |
  | 30 kJ/mol linear drift | yes | — | 6.7σ **yes** |
  | excursion in the middle (50–70) | 0.9σ no | 1.1σ no | **2.5σ yes** |

  The last row is the case worth the code: a trajectory that hops basins
  mid-run has no slope and no first-half/second-half difference, and only a
  test that asks what dG does can see it. Note it fires at 2.5σ — marginal,
  not comfortable.
- ~~09j replicate SD `> 2 × mean bootstrap`, and `SD > 1.0 kcal/mol`~~ —
  **audited and replaced 2026-12-23.** The first tested the null that the
  bootstrap is right, which this script's own docstring rejects. Measured at
  n = 3: it fires on 1.8% of correct data and catches a genuine 2× under-
  statement **36.7%** of the time (64.1% at 3×). The sample SD at df = 2 is
  barely an estimate at all — the 95% interval on s/σ runs **[0.16, 1.92]**.
  A test that misses two thirds of what it looks for should not be the
  mechanism.

  No test now: the reported uncertainty is always the larger of the replicate
  SEM and the bootstrap error on the mean, so neither blindness can win by
  default. The replicate SD stays in the output as `ddG_scatter_sd_kcal` —
  under its own name, because it is √n too large to be an uncertainty on the
  mean and was being quoted as one. The `> 1.0 kcal/mol` check now applies to
  that reported uncertainty, which is what Mey's scale is about; it was being
  applied to the scatter.

  Where the scatter does exceed the bootstrap, the flag now says what to do
  about it — run another replicate, and how many would match the bootstrap's
  precision — rather than only that something is wrong.

  `cycle_closure` prefers this replicate-based error over the within-run
  bootstrap as soon as `edge_replicates.json` exists. The closure test is
  exactly where a within-run error's blindness would be invisible.
- ~~09l switch-length equivalence `gap <= max(2.0, 2×combined)`~~ —
  **audited and replaced 2026-12-23.** At this edge's measured errors
  (~1.76 kJ/mol per leg) that margin is **4.98 kJ/mol = 1.19 kcal/mol**,
  wider than the entire scoring scale, on a decision that would apply to 23
  edges. And `combined` overstates the error on the *difference*, because
  both switch sets start from the same equilibration frames and the shared
  end-state error cancels — so the old form was biased twice over toward the
  answer that saves compute. Tested against planted numbers:

  | scenario | old verdict | new verdict |
  |---|---|---|
  | truly equivalent, small errors | ok | ok |
  | truly equivalent, our errors | ok | **not shown** |
  | a real 3 kJ/mol difference, our errors | **ok** | not shown |
  | a 5 kJ/mol difference | FAIL | FAIL |

  The third row is the fault: a genuine 0.72 kcal/mol difference would have
  been declared equivalent, and tier C cut fourfold on it. The margin is now
  fixed in advance at 1 kJ/mol and the test has three outcomes — different,
  equivalent, or **not shown**, which is what one edge at this error actually
  returns.

  What that costs us honestly: showing equivalence at a 1 kJ/mol margin from
  dG alone would need about **2970 transitions per direction** against the 120
  run here. Q1 as designed cannot settle its own question. The affordable
  route is Baumann's comparison at **fixed total cost** — more short switches
  against fewer long ones — which is a different experiment, not more of this
  one. That decision is the user's: it governs 511 of the remaining 916 GPU-h.

- ~~end-state pose agreement vs 0.10 nm~~ — **written and replaced within the
  hour, 2026-12-23.** The first draft of `09o_pose_check.py` flagged an edge
  whose two end states' ligand positions differed by more than 0.10 nm, on the
  reasoning that 0.2 nm is the literature's "same pose" tolerance so half of it
  is safe. The healthy charge bridge measures **0.153 nm** between states —
  against **0.144 nm of jitter within state B itself**. The threshold failed
  data that passes its own null, exactly the failure mode this principle names,
  in a file written to serve the principle.

  Replaced by a null measured per edge from the same frames: the between-state
  RMSD is read against the **within-state** RMSD of the same edge, and only the
  excess is tested. Two real edges, both clean:

  | edge | within state A | between states | excess | sigma |
  |---|---|---|---|---|
  | `A_018__A_035` charge bridge, tier C | 0.096 nm | 0.153 nm | **+0.057 ± 0.008** | 7.3 |
  | `A_002__A_020` tier A | 0.085 nm | 0.085 nm | **+0.000 ± 0.007** | 0.1 |

  The bridge's excess is resolved at 7 sigma and still below the 0.10 nm floor,
  which is the point of having a floor in nanometres as well as a sigma: the
  edge removes a CF3 group, so state B's ligand settling 0.6 Å into the vacated
  volume is the expected physics, not a defect. A sigma test alone would have
  failed it.

  Sensitivity, measured by displacing state B's ligand by a known amount along
  a fixed axis and recomputing: fires at **0.20 nm**, silent at 0.15, and a
  same-state control (state A's own second half split in two) reads
  **+0.002 ± 0.009 nm**. So it detects a rigid pose shift of about 2 Å. A real
  binding-mode flip moves a ligand much further than that, so this is the
  conservative end of what it catches.

---

## The pose check, and what it cannot see

`09o_pose_check.py`, added 2026-12-23. It answers the Mey checklist item that
nothing else in this project touched — "check your ligands have the same,
biologically correct binding pose" — and it matters because **every other
diagnostic here is computed per leg.** An edge whose two end states had settled
into different binding modes would show healthy work distributions, a tidy BAR
error, a flat discard scan and a clean cycle closure, and the ΔΔG would still
be meaningless. Nothing would have said a word.

It costs no GPU time: it reads the equilibration trajectories the edge has
already written. It runs inside `09b` at the end of the edge, before
`09g.TIDY_GLOBS` deletes `eq?.trr`, and writes `pose_check.json` per leg plus a
`pose` block in `edge_summary.json`.

Three things it does that are easy to get wrong, each of which it got wrong
first:

1. **Dummy atoms are excluded.** In a pmx hybrid topology the atoms that exist
   only in state B are present in state A as non-interacting ghosts, so their
   coordinates there are meaningless. The bridge edge has 33 heavy atoms real
   in state A and 28 real in both; comparing all 33 across states compares five
   phantom positions. Cross-state comparisons use the intersection, each
   within-state comparison the atoms real in that state.

2. **PBC is left to GROMACS.** `trjconv -pbc cluster` over protein+ligand. Two
   hand-rolled attempts were wrong: the first assumed a diagonal box, and the
   system runs in a rhombic dodecahedron, which read as a **5.95 nm** pose
   change. Fixing that left a subtler one — `trjconv -pbc mol`'s per-molecule
   wrapping had put the NS2B chain one lattice vector from NS3 in 2 of 151
   frames, which threw the Cartesian fit by 3.2 nm and read as a 2.05 nm ligand
   excursion **in a frame where the ligand was still in contact with the
   protein at 0.26 nm**. Both artifacts looked exactly like the catastrophic
   finding the script exists to report.

3. **The reference frame is excluded from its own null.** The reference is
   state A's last frame, so leaving it in the within-state set contributes an
   exact zero and biases the null downward.

What it cannot see, stated so nobody reads more into a pass than is there:

- It compares **the second halves of two equilibrations**, not the switching
  trajectories. A pose that holds for 12 ns and breaks during a 200 ps switch
  is invisible.
- It is **one replicate's worth of sampling of one basin**. Agreement means the
  two end states relaxed into the same basin from the same starting structure,
  which they were always likely to do; it is not evidence that the basin is the
  crystallographic one. Nothing here checks the pose against experiment.
- It measures a **rigid displacement well and a torsional rearrangement
  poorly**: a ring flip that leaves heavy atoms near their old positions moves
  the RMSD very little. Baumann's work-versus-χ-dihedral correlation is the
  diagnostic for that, and it is still not written.
- On the **water leg it reports nothing**, because a binding pose is not
  defined there. A ligand-conformer check for the water leg does not exist.
- Once an edge is tidied, only `em/eq0/eq1.gro` survive, so a later re-run gets
  the between-state number **with no within-state null to read it against** —
  and the script says so rather than quoting the bare number.

---

## A trap in pmx's own output: the KS labels are swapped

`analyze_dhdl.py` prints, on failure:

```
---> KS-Test Failed. sqrt(N)*Dmax = 0.03, lambda0 = 1.44
```

and the format arguments are `% (q0, check0)`. So the number labelled
`sqrt(N)*Dmax` is the **Gaussian quality** (the p-value), and the number
labelled `lambda0` is the **actual sqrt(N)·Dmax statistic**. They are the
wrong way round, and `lambda0` is in fact fixed near 1.358 at alpha = 0.05 —
if you ever see it vary between directions, you are reading the statistic.

Read correctly, the bridge's complex leg fails normality for real: p = 0.03
with a statistic of 1.44 forward, p = 0.00 with 2.32 reverse, against a
critical value of about 1.36. Read as printed, the first looks like a Dmax of
0.03 and the leg looks fine.

**This does not make the leg unconverged.** BAR assumes only the Crooks
relation; non-Gaussian work invalidates CGI and JARZ_Gauss, which is a
different statement. Gate question 2 briefly failed the leg on the KS result
and was wrong to — the discard scan puts that same leg's dG shift at
1.28 kJ/mol over 40 dropped transitions, which is a settled end state.

---

## An analysis of mine that did not survive its own check

2026-12-23. Worth writing down because the discipline that caught it is the
same one applied to the thresholds, turned inward.

Taking nested subsets of the bridge complex leg's 120 work values — every
8th, 4th, 2nd, all — the BAR error fell far slower than 1/√n:

| every | n | err (kJ/mol) | err·√n |
|---|---|---|---|
| 8 | 15 | 1.86 | 7.21 |
| 4 | 30 | 1.63 | 8.91 |
| 2 | 60 | 1.69 | 13.12 |
| 1 | 120 | 1.21 | 13.24 |

`err·√n` should be constant for independent samples. It nearly doubles. The
obvious reading — the 120 switches drawn 80 ps apart are strongly correlated,
so extra switches buy little, so the lever is equilibration or replicates
rather than switch count — would have been a significant finding about the
whole budget.

It is wrong. `[::every]` always starts at index 0, so the subsets are nested
**and phase-locked**: they share frames and they all share the first one. The
dG values gave it away, stepping 284.41 / 284.39 / 286.17 / 286.02 — a 1.7
kJ/mol jump between the small and large subsets that has nothing to do with
sample size.

The clean version, four **disjoint** 30-switch subsets (offsets 0–3):

| offset | dG | own err |
|---|---|---|
| 0 | 284.39 | 1.56 |
| 1 | 285.71 | 1.52 |
| 2 | 287.71 | 2.59 |
| 3 | 285.88 | 1.28 |

Spread 3.32 kJ/mol, SD 1.37. If the switches were independent the full-set
error would be about 1.37/√4 = 0.69 kJ/mol; BAR reports 1.21. So BAR's
bootstrap is **conservative** here by roughly 1.75×, not optimistic, and the
switches carry close to independent information. The opposite of the finding
I nearly filed.

Two things to keep from it. First: nested subsets cannot measure correlation,
and any future use of `subset_bar` for that purpose must vary the offset.
Second, and useful: the spread across disjoint subsets of one leg — 3.32
kJ/mol, 0.79 kcal/mol here — is a free, within-replicate measure of how much
the answer moves with which frames happen to be chosen. It is not a substitute
for replicate spread, since every subset shares one equilibration, but it is
the cheapest lower bound on it available.

---

## Recommendations checked and declined

Principle 4 asks for the reason behind a decision. A decision *not* to change
something needs one too, or it looks like it was never considered.

### Pooling work values across replicates instead of averaging ddG — declined

Baumann et al. §4.5 pool all work values from their repeats into one free
energy estimate and use the separate repeats only for the uncertainty. The
argument for copying them here was that BAR is nonlinear, so the mean of three
biased estimates is not the pooled estimate, and that pooling triples the
sample count in the overlap region — which at ~3 crossings per direction
sounded decisive.

Measured, at 400 trials of 3 replicates x 120 transitions, Crooks-consistent:

| W_diss | regime | mean-of-3 bias / RMS | pooled bias / RMS |
|---|---|---|---|
| 5 | comfortable | −0.003 / 0.207 | −0.002 / 0.206 |
| 20 | **ours** | +0.024 / 0.712 | +0.017 / 0.714 |
| 35 | thin | −0.017 / 1.622 | −0.013 / **1.706** |

Identical within noise at our overlap, and slightly *worse* pooled when the
overlap is thin. BAR's nonlinearity is simply not severe enough at n = 120 per
replicate for the two to part company.

So the change is declined, and the reason is not only that it buys nothing: it
would also cost something real. Pooling produces one number with no spread
attached, and the replicate spread is our primary convergence diagnostic. A
replicate that lands in a different basin shows up as spread when the
estimates are averaged and vanishes into the pool when they are not.

Same caveat as everywhere else in this file: the draws are Gaussian and our
legs are not. If a leg's work turns out heavy-tailed enough for the
nonlinearity to bite, this measurement does not cover it — but the burden now
sits with the claim rather than with the status quo.

---

## An open defect: A_033 edges die with CUDA error 700 (2026-12-23)

`A_029__A_033` and `A_005__A_033` both died about one minute into
equilibration with

    gmx::InternalError: Freeing of the device buffer failed.
    CUDA error #700 (cudaErrorIllegalAddress)

while `A_005__A_029`, started at the same moment with the same binary on the
same node, ran on untroubled. Recorded here because A_033 touches **5 of 108
edges**, the charge bridge `A_033__A_048` among them.

**What is known.** The topology is not broken: `A_029__A_033`'s own `eq0.tpr`
ran 2000 steps clean with `-nb cpu -pme cpu -bonded cpu`. So the fault is in a
GPU kernel or in the GPU context, not in the system being simulated.

**Two live hypotheses, and the honest state is that they are not yet
separated.**

1. *The topology meets a GPU kernel bug.* Both failures share A_033; the two
   edges that survived do not.
2. *Concurrency, not chemistry.* Both failures were on syn04 at a moment when
   up to seven of this project's jobs were on that node, each starting its own
   `nvidia-cuda-mps-control -d`. 09h's own comment already flags multi-daemon
   MPS on a shared node as untested, and an illegal memory access is exactly
   what a confused MPS context produces. Two of four concurrent jobs failing,
   and the two that failed happening to be the A_033 ones, fits this equally
   well.

The correlation with A_033 is suggestive and is **not** evidence until the
second hypothesis is excluded -- four jobs is a small enough sample that
"the two that failed" and "the two with A_033" coinciding is unremarkable.

**New evidence, 2026-12-24 04:05, and it fits neither hypothesis as stated.**
`A_036__A_043` -- a `B_extended` edge with **no A_033 in it** -- died in its
water leg's eq0 after 71 seconds:

    CUDA error #717 (cudaErrorInvalidAddressSpace): operation not supported
    on global/shared address space
    WARNING: Could not free page-locked memory. An unhandled error from a
    previous CUDA operation was detected.

Same family as the 700s: an address fault surfacing when a device buffer is
touched. Against the two hypotheses:

- **Hypothesis 1 (the A_033 topology) does not cover it.** This edge shares no
  species with A_033. Whatever this is, it is not specific to that ligand.
- **Hypothesis 2, in the form it was written -- many of OUR MPS daemons on one
  node -- does not cover it either.** `sacct` puts 504021_1 alone on **syn07**:
  the other five of our jobs were on syn05 and syn06, and 504023_1 only arrived
  at 04:05:25, nineteen seconds *after* this one ended. One job, one daemon.
- **The node was busy with other people's work**, though: `scontrol show node
  syn07` reports `gres/gpu=7` of 7 allocated and 56 of 64 CPUs. So "a shared
  node under load" survives; "our own concurrency" does not.
- **syn07 is not simply broken.** 504023_1 started on it 19 seconds later, same
  binary, and is running.

So the honest state is worse than before: a CUDA address fault has now appeared
on two unrelated topologies, under both high and low concurrency of our own, on
two different nodes, with a healthy run on the same node immediately afterwards.
The one thing all four failures share is **MPS**, which 09h's own comment
already flags as untested on a shared node. That is now the hypothesis worth
testing, and it is testable cheaply: re-run the same `eq0.tpr` with the MPS
daemon not started.

**05:35 — the decisive observation: two different CUDA codes on identical
input.** `A_036__A_043`'s water leg was attempted a third time. The structure
was not rebuilt (`[water] exists, skipping`), the interrupted checkpoints were
discarded, and `eq0` ran from the same `eq0.tpr` as attempt 2. It died at the
same point, after the same 71 seconds, with

    CUDA error #700 (cudaErrorIllegalAddress)

where attempt 2 on that identical file gave **#717
(cudaErrorInvalidAddressSpace)**. The three attempts in order:

| attempt | water structure | outcome |
|---|---|---|
| 1 | built fresh, EM Fmax 497.3 | eq0 ran 6 ns, **eq1** LINCS explosion at step 4 |
| 2 | rebuilt, EM Fmax 499.8 | **eq0** CUDA **#717** at 71 s |
| 3 | **reused attempt 2's** | **eq0** CUDA **#700** at 71 s |

**A deterministic input producing two different fault codes is not a topology
fault.** That is what cudabugB's header assumed — *"So it tracks the topology,
not the hardware"* — and it is now contradicted on its own terms. Nor is the
structure to blame: attempts 2 and 3 share it, and only one of them was ever
rebuilt by hand.

So **CUDA 700 has now appeared on `A_029__A_033`, `A_005__A_033` and
`A_036__A_043`** — two of the three sharing no species with A_033 — across
three nodes and both high and low concurrency of our own. Hypothesis 1 is not
tenable as the explanation.

**Diagnostic 504974 (`cudabugC`) queued**, modelled on cudabugB but aimed at
this edge's `water/eq0.tpr` and at the two factors never tested: it starts **no
MPS daemon**, and it runs the same offload under both the multi-arch and the
single-arch sm_89 build, with an all-CPU arm as the reference that says whether
the structure is sound. 25 minutes, one GPU, inside the project's six.

**A third hypothesis, checked and dismissed.** Every job on the node reports
`MPS serving CUDA_VISIBLE_DEVICES=0`, and the failing mdrun carried
`-pin on -pinoffset 0 -pinstride 1` while GROMACS printed *"Overriding thread
affinity set outside gmx mdrun"* -- which reads exactly like five to seven jobs
all pinning onto absolute cores 0-4 while 57 sit idle. It is not happening. The
affinities of eight running `gmx` processes on syn04 are 5, 7, 10, 12, 14, 40,
43 and 45 -- distinct, and clustered in per-job groups. SLURM's cgroup does
constrain them and GROMACS re-pins *within* the allowed mask rather than outside
it. Measured before changing anything, which is the only reason a plausible fix
to a non-bug did not get committed.

**Tests queued.** A single job running the same `eq0.tpr` under four offload
settings (`all_gpu`, `-bonded cpu`, `-pme cpu -bonded cpu`, all CPU), and a
straight resubmission of both edges. If `all_gpu` runs clean on its own, that
points at concurrency; if it reproduces alone, at the kernel. Both are behind
the 8-GPU QOS cap and will start as the current edges finish.

## Conformance table

Reference = Gapsys 2020 unless noted.

Every row below that an mdp file can carry is now asserted by
`09b.assert_protocol()` against the file grompp is about to read — 16 keys
plus `nstdhdl`, up from the 6 that were added the day `tau-t` was caught. The
rest were claimed here as **match** and checked by nobody, which is the gap
Principle 5 exists for: a claim nobody verifies is a claim about the template,
and `tau-t` showed what a template is worth. Verified both ways — the real
generated mdps pass, and `fourierspacing`, `DispCorr`, `sc-alpha`, `pcoupl`
and `constraints` are each caught when perturbed. Case differences are
accepted, since GROMACS reads these names case-insensitively.

Rows the mdp cannot carry — water model, salt, box shape, solvent buffer,
replicate count, SIMD — are setup or hardware and still rest on `09i verify`
and `09e`.

| parameter | reference | here | status |
|---|---|---|---|
| equilibration per end state | 6 ns NPT | 6 ns (tier A) | **match** |
| discarded before frames | first 2 ns (33%) | first 20% | **match**, near enough |
| frames per leg per direction | 80 | 80 (tier A) | **match** |
| transition length | 50 ps | 50 ps (tier A) | **match** |
| directions | both | both | **match** |
| water model | TIP3P | TIP3P | **match** |
| salt | 150 mM NaCl | 150 mM NaCl | **match** |
| box shape | dodecahedron | dodecahedron | **match** |
| estimator | CFT maximum likelihood (= BAR) | BAR | **match** |
| PME grid spacing | 0.12 nm | 0.12 nm | **match** |
| constraints | LINCS, h-bonds | LINCS, h-bonds | **match** |
| dispersion correction | EnerPres | EnerPres | **match** |
| solvent buffer | ≥1.5 nm to the walls | 1.5 nm, every leg | **match** (closed 2026-12-22) |
| real-space cutoff | 1.1 nm | 1.1 nm | **match** (closed 2026-12-22) |
| vdW treatment | switched smoothly 1.0 → 1.1 nm | `Potential-switch`, `rvdw-switch` 1.0, `rvdw` 1.1 | **match** (closed 2026-12-22) |
| thermostat τ | 0.1 ps (v-rescale) | 0.1 ps (v-rescale) | **match** (closed 2026-12-22) |
| independent replicates | 3 | 3, from independently generated velocities | **match** (closed 2026-12-22) |
| barostat | Parrinello–Rahman, τ = 5 ps | C-rescale, τ = 5 ps | **justified**: C-rescale is GROMACS 2025's recommended barostat and samples the correct ensemble, which Parrinello–Rahman does not during equilibration |
| soft core | "a modified soft-core potential", values not stated | α 0.3, p 1, σ 0.25 | **cannot be compared** — the reference gives no values |
| SIMD | not applicable | AVX_512 / AVX2_256 | **forced by hardware** |
| cycle closure | none — edges treated as independent pairs | 108 edges, 54 cycles | **we exceed the reference** |

### On replicates

All three sources ask for 3+ independent replicates, and Baumann 2021 makes
replicate spread the *primary* convergence diagnostic, warning that bootstrap
and analytical errors both underestimate the true uncertainty — a bootstrap
resamples work values drawn from one pair of end-state trajectories, so it
cannot see sampling that never happened.

The arithmetic that made this a deviation until 2026-12-22: 1 replicate × 2
force fields ≈ 12.7 days on one 4090, 3 replicates ≈ 38 days, against an
intermediate deadline of 2027-01-15. Three GPUs — one here, two on ada —
bring 3 replicates back to ~12.7 days of wall clock, so it is now affordable
and is the protocol.

**A replicate is independent, not a repeat.** Each end state draws fresh
Maxwell–Boltzmann velocities (`gen-vel = yes`, `continuation = no`, per-
replicate `gen-seed` and `ld-seed`); repeats from the same velocities would
only agree with each other and would say nothing about convergence. Seeds come
from a sha256 of `edge|ff|leg|state|replicate|kind`, so a replicate is
reproducible, and the seed it used is recorded in `eq<N>.params.json`.

`09j_aggregate_replicates.py` reports the mean and the replicate SD, and
compares that SD against the mean bootstrap error on purpose: when the spread
exceeds twice the bootstrap error, the edge is sampling-limited rather than
statistics-limited, and more switches will not help it. Per-leg diagnostics are
carried up as the worst case over replicates, never averaged — a BAR Conv of
+0.6 in one run and −0.6 in another is two sampling problems, not a clean zero.

The 54 cycles remain a second, independent check. The two see different things:
cycle closure catches random per-edge error but is blind to bias shared by
several edges in a cycle, which cancels inside it; replicate spread catches
unconverged sampling in a single edge regardless of its neighbours.

### Closed on 2026-12-22

Buffer, cutoff, vdW treatment, thermostat τ and the replicate count were all
brought to the reference values before the bulk of the campaign started.
Thermostat τ took two attempts: the first changed the templates only, and
Principle 5 exists because of it. By the corollary to
Principle 1 this invalidated the five edges already run under the old settings
(`A_023__A_050` and the 4 charge bridges); their verdict files are kept under
`outputs/pmx_runs/_superseded/preprotocol_20261222/` and the runs themselves
were deleted and are being redone. Doing this now cost about 16 GPU-h; doing it
after the remaining 104 edges would have cost the whole campaign.

Verified before committing the GPU time: both mdp templates pass grompp, and a
short mdrun confirms `Potential-switch` still runs on the GPU ("Using GPU 8x4
nonbonded short-range kernels"), which was the real risk -- an unsupported vdW
modifier would silently fall back to the CPU.

---

## Conformance against Behera et al. 2025 — the newest reference from the same group (2026-12-23)

Principle 1 names Gapsys et al. 2020 as the reference. **Behera, Hahn, Wilson,
Marsili, Tresadern, Gapsys & de Groot, J Chem Inf Model 2025;65(13):6927–6938,
[doi:10.1021/acs.jcim.5c00947](https://doi.org/10.1021/acs.jcim.5c00947)** is
the same group's current protocol on the same engine (GROMACS + pmx
non-equilibrium, 23 targets, 80 activity-cliff pairs, 3 replicas), and its
Methods are explicit where Gapsys 2020 is terse. Full text read here.

| | Behera 2025 | ours | |
|---|---|---|---|
| box, solute to wall | 15 Å | 15 Å | same |
| equilibration | 6 ns NPT (after 10 ps NVT) | 6 ns | same |
| soft-core σ, α | 0.25, 0.3 | 0.25, 0.3 | same |
| cutoffs | 11 Å direct; vdW switch 10→11 Å; DispCorr on E and P | 1.1 / 1.1 / switch 1.0; EnerPres | same |
| barostat τ | 5 ps | 5 ps | same |
| replicas | 3 | 3 | same |
| **switch, charge-conserving** | **200 ps** | **50 ps** (57 edges) / 100 (28) / 200 (19) | **deviation** |
| **switch, charge-changing** | **500 ps** | **200 ps** (our 4 bridges) | **deviation** |
| **frames discarded** | **first 2.250 of 6 ns = 37.5%** | **20%** | **deviation, tested below** |
| EM force tolerance | 100 kJ mol⁻¹ nm⁻¹ | 500 | deviation |
| integrator / thermostat | stochastic dynamics (`sd`) | leapfrog + V-rescale | deviation |
| charge handling | DSSB, 30 Å COM separation | co-alchemical ion | deviation by design |

### The discard deviation is now measured, and it is harmless

Our frames come from the last 80% of equilibration; theirs from the last 62.5%.
The difference is about 18 of 80 transitions, so `09m`'s existing `drop20`
discard scan tests it on data already here — a re-analysis, no resimulation.
**37 legs, 19 runs: zero shifts of 2σ or more; the largest is 1.39σ
(−1.84 kJ/mol).**

The legs with the worst work drift show the *smallest* shifts:

| edge | ff | rep | leg | work drift | dG shift at drop20 |
|---|---|---|---|---|---|
| `A_014__A_046` | gaff2 | r1 | complex | **5.25σ** | **0.01σ** |
| `A_020__A_050` | gaff2 | r4 | complex | 5.10σ | 0.29σ |
| `A_020__A_050` | gaff2 | r1 | complex | 4.16σ | 0.40σ |
| `A_002__A_020` | openff230 | r1 | complex | 3.53σ | 1.15σ |

So **a longer discard is not the remedy for the drift of §5e in `notes/04_evidence_and_verdicts.md`.**
Cutting the front off a window that drifts monotonically across its whole length
only slides the window along the same trend. The remedy, if the drift needs one,
is a longer equilibration that moves the window later, or enhanced sampling —
not a larger discard. Adopting their 37.5% would change no number we have and
costs nothing to adopt or to decline.

**The switch-length deviation is the one that is not settled**, and three
independent things now point the same way on it: our own gate question 1 (200 ps
is as accurate at matched cost and slightly more precise), our own overlap
diagnostic (**0/80 forward and reverse transitions cross dG on every complex leg
examined, hysteresis 38–55 kJ/mol** — but see `notes/04_evidence_and_verdicts.md` §5m: measured on all
28 complex legs now on disk, 14 cross zero times and 14 cross 1–11 times, and
which is which is set by dissipation, **not** by tier. Within `A_standard`
alone hysteresis runs 13.2–55.0 kJ/mol. This line describes the legs that were
on disk when it was written, as its own hysteresis qualifier says, and must not
be read as a statement about tier A), and this group's own published choice of
200 ps for charge-conserving and 500 ps for charge-changing. Our tier A — the
majority of the network at 57 of 108 edges — runs at 50 ps, a quarter of their
baseline, and our 4 charge bridges at 200 ps against their 500. Changing it is a
parameter change across a cycle-closed network and so a rerun of everything
done: the user's call, recorded here as a measured deviation, not a decision.

## A monitoring check that reported a healthy run as dead (2026-12-24)

`/usr/bin/find` on the desktop is **bfs 4.1.1, not GNU findutils**, and bfs
rejects GNU's relative timestamp forms:

    $ find <file> -newermt "-10 minutes"
    bfs: error: Invalid timestamp.
    Supported timestamp formats are ISO 8601-like, e.g. 2026-12-24T00:58:45

At 00:58 this was being used to check whether the live run was still writing,
with stderr sent to `/dev/null` as monitoring commands usually are. bfs exited
1 having printed nothing, so the check read as **"no files written in ten
minutes"** on a run whose GPU was at 99% — indistinguishable from a stall. The
run was in fact writing 40 files per ten minutes: `switchBA/dhdl46.xvg` had been
written 16 seconds earlier, which `stat` showed immediately.

Acting on that reading would have meant restarting a healthy driver and
discarding 3 hours of finished equilibration.

**Use `-mmin -N`**, which bfs accepts and GNU find accepts too, and do not
silence stderr on a check whose silence is itself the alarming answer. The
general form of the mistake: a check that fails closed, with its failure routed
to `/dev/null`, reports the emergency rather than its own breakage.

Progress of a live run also moves between files, which is the other half of why
mtime checks mislead here. In order: `eq0.log`/`eq1.log` while equilibrating,
then `switchAB/dhdl*.xvg`, then `switchBA/dhdl*.xvg`. `logs/driver.log` writes
only at run boundaries and `logs/campaign/<edge>_<ff>_r<n>.log` only at phase
boundaries, so an hour of silence in either is normal mid-run. The cheapest
sound check is the working directory of the running mdrun itself:

    ls -l /proc/$(pgrep -f 'gmx mdrun' | head -1)/cwd

## Two submissions that failed in three seconds and looked like queued work (2026-12-24)

`09h_ada_edge.sbatch` takes the job list as a **positional argument**, not an
environment variable:

    EDGE_FILE="${1:?usage: sbatch --array=... 09h_ada_edge.sbatch <job_list_file> [ff] [replicate]}"

Two jobs were submitted tonight with `--export=ALL,ALCHEMI_JOBS=...` and no
positional argument. Both arrays died in **3 seconds** with `State FAILED,
ExitCode 1:0`, printing only the usage line into `logs/rbfe_<id>_<task>.out`.
Nothing in `squeue` distinguished them from work waiting its turn until they
simply stopped being listed, and the slot warden had counted them as committed
in the meantime.

A third attempt failed differently and is the same lesson: the export value
holds spaces, and written unquoted in a shell script

    --export=ALL,ALCHEMI_EXTRA_ARGS=--complex-switch-ps 200 --water-switch-ps 200

the shell split it, so sbatch read `200` as the job list and answered
`Unable to open file 200`. It needs `--export="ALL,ALCHEMI_EXTRA_ARGS=..."`.

The working form, as `sacct -j <id> --format=SubmitLine%250` shows for 502821:

    sbatch --parsable --array=1-2 --job-name=c1water \
      --export="ALL,ALCHEMI_CAMPAIGN_ARGS=--place-site-water C1" \
      --partition=a40 --gres=gpu:1 --cpus-per-task=10 --hold \
      scripts/09h_ada_edge.sbatch jobs_c1water.txt gaff2

Note `--gres=gpu:1`, not `gpu:A40:1`; the partition already selects the model.
The in-file `#SBATCH` directives are ada's (`--partition=normal`,
`--gres=gpu:RTX4090:1`) and must be overridden on the command line for syntax,
which is why a bare submission there fails with `invalid partition specified`.

**Check a submission within a minute of releasing it.** `sacct -j <id>
--format=JobID,State,ExitCode,Elapsed` separates "waiting" from "dead on
arrival" in one call; an `Elapsed` under a minute with `State FAILED` is a
usage error, not a simulation that crashed. Copying a known-good `SubmitLine`
out of `sacct` is cheaper than reconstructing the interface from the script.

## The log that would have answered it was deleted by our own cleanup (2026-12-24)

Three tier-B runs died with CUDA 700/717 and fourteen isolated reruns cleared
every suspect — the topology, the build, MPS, the node, the card, the flags,
the run length, co-residency, concurrency. What none of them could explain was
why production fails and isolation does not.

The answer to that was being thrown away on every job. 09h put
`CUDA_MPS_LOG_DIRECTORY` inside `$MPS_ROOT` and its `trap cleanup EXIT` ran
`rm -rf "$MPS_ROOT"`. The CUDA error GROMACS prints is the *client's* view of a
fault; the MPS server's log is the only record from the other side, and all
three copies went into the same `rm`.

The general rule: **a cleanup trap must not delete diagnostic output.** Scratch
and evidence should not share a directory. When a pipeline starts a daemon,
that daemon's log belongs with the run's logs, not in the temporary tree that
gets removed on the way out — most cheaply by copying it out before the `rm`,
which costs kilobytes and no simulation parameter.

The second rule, which cost more: when isolated testing clears *every* suspect,
stop adding arms and ask what the real run records that the test does not.
Fourteen clean reruns were the signal to go looking for missing evidence, not
to look for a fifteenth variable.
