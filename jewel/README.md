# JEWEL 2.6.0 HepMC generation

Generates JEWEL vacuum and medium-modified (AuAu 200 GeV, 0-10%) HepMC2 files.
The defaults reproduce the setup of Luis's "genesis" production (with one bug
fixed, see below).

```
jewel/
├── install.sh          one-time: download + build JEWEL 2.6.0, fetch PDF set, build jetFilter
├── env.sh              source for a runtime env (pinned: sPHENIX ana.572 + cvmfs LHAPDF 6.5.4)
├── configs/
│   ├── vacuum/         jewel-2.6.0-vac
│   ├── medium/         jewel-2.6.0-simple, no recoils (+ medium.params.dat)
│   ├── medium_recoil/  same medium, recoils kept + thermal momenta subtracted by JEWEL
│   │                   (jewel-2.6.0-simple-subfix, see "Recoils")
│   └── medium_recoil_scat/  recoils kept, scattering centres written out, no subtraction
│       each: config.sh, params.tmpl.dat, tables/ (built by make_tables.sh)
├── scripts/
│   ├── make_tables.sh  build a config's integration tables (once per config, ~30 s)
│   ├── run_jewel.sh    run one job (what condor runs; also fine interactively)
│   ├── submit.sh       submit a production to condor
│   └── merge_hepmc.sh  concatenate per-job files into one HepMC file
├── filter/jetFilter.cc optional anti-kT event filter
├── subfix/             patch + build of the JEWEL binary used by medium_recoil
├── hardproc/           qq/qg/gg hard-process labels for v3 (see "Hard-process labels")
├── seeds.ledger        every NJOB (seed) range ever submitted
└── src/ bin/ pdfsets/  build products
```

## Quick start

```bash
cd /sphenix/user/tmengel/cycleGAN/jewel
./install.sh                         # already done; safe to re-run
scripts/make_tables.sh vacuum        # already done for vacuum and medium
scripts/make_tables.sh medium

# interactive test: 200 events
scripts/run_jewel.sh medium 899999 200 /tmp/$USER/jewel_test

# production: <config> <tag> <njobs> <nevent/job>; seed = job number 1..njobs
# (prepared for pthat16 with --dry-run; run without it to submit)
scripts/submit.sh vacuum pthat16 100 10000
scripts/submit.sh medium pthat16 100 10000
# more statistics later: jobs 101-200
scripts/submit.sh medium pthat16 100 10000 --first-job 101

# afterwards: one file with exactly 100k events
scripts/merge_hepmc.sh vacuum_100k.hepmc --max 100000 \
    /sphenix/tg/tg01/jets/tmengel/JEWEL_hepmc/pthat16/vacuum/raw/*.hepmc

# Optional: add "--filter R ptmin etamax" to submit.sh (or the same three
# args to run_jewel.sh) to also write filtered/ files keeping only events
# with an anti-kT jet above ptmin inside |eta| < etamax, e.g. the genesis
# selection "--filter 0.4 20 0.7".
```

Output goes to `$JEWEL_OUTPUT_ROOT/<tag>/<config>/` (default root
`/sphenix/tg/tg01/jets/tmengel/JEWEL_hepmc`), with `raw/` (every generated
event), `filtered/` (with `--filter`, plus `.stats` files of event counts and
summed weights), `logs/`, `config/` (snapshot of the exact params used), and
`condor/`. Every per-job file is a complete HepMC2 file.

Measured cost (one core, 2026-10-01): with PTMIN 5-16 and ETAMAX 2.0 the
medium takes ~0.1-0.2 s/event (pT-hat 5-10: 0.12; PTMIN 5 open-ended: 0.21),
vacuum ~0.01 s/event, so a 10k-event medium job takes ~20-35 min. Raw output
is ~6.5 kB/event.

## Seeds and reproducibility

JEWEL seeds PYTHIA with `NJOB*1000` (NJOB < 900000). `submit.sh` sets
**NJOB = job number** (1, 2, ...; `--first-job` to extend), so job k of a
production can always be regenerated:

    scripts/run_jewel.sh <config> <k> <nevent> <outdir>

This reproduces `raw/<config>_<k>.hepmc` byte for byte, provided the config
(fingerprint), the tables, `<nevent>` and the binary are unchanged. Checked
2026-10-01: same seed run twice locally and on a condor node gives identical
files. A different `<nevent>` gives different events, because the pp/pn/np/nn
event counts are drawn first. Each production directory has a
`production.txt` recording all of this (fingerprint, tables md5, binary md5,
environment), plus `config/` with the exact params.

`seeds.ledger` records every submitted range with its fingerprint. Reusing
job numbers is refused only for the same config with identical physics, since
only that would duplicate events (`--reproduce` overrides it for a
deliberate rerun). Vacuum and medium may use the same job numbers: with the
same NJOB they produce different events, because the medium setup consumes
random numbers. Smoke tests used 899100+.

## Physics settings (and what changed relative to genesis)

Both configs: `SQRTS 200`, `PDFSET 901200` (EPPS16nlo_CT14nlo_Au197, downloaded
to `pdfsets/`), `MASS 197 NPROTON 79`, `PTMIN 16 PTMAX -1` (parton pT-hat, no upper limit; as genesis), `ETAMAX 2.0` (medium extent; genesis used 1.1),
`WEIGHTED T WEXPO 8`. Medium: `TI 0.375 TAUI 0.4 TC 0.17`, 0-10%,
`SIGMANN 4.2` (42 mb), `MDSCALEFAC 1 MDFACTOR 0.45`, `KEEPRECOILS F`.

* **Fixed: integration tables.** JEWEL caches `xsecs.dat`/`pdfs.dat`/`splitint.dat`.
  `xsecs.dat` is tabulated over the Debye-mass range `[3*T_c, 3*T_max]`, which
  depends on the medium. Genesis reused one table set, built for a TI = 0.26
  medium (m_D grid 0.51-0.78 GeV), for both its vacuum and its TI = 0.375
  run, whose m_D reaches ~1.12 GeV. Here each config builds its own
  tables. In practice the impact was negligible: Luis's medium runs logged
  9418 out-of-range lookups over ~270k events, and a rerun with correct tables
  but genesis ETAMAX reproduces his jet observables (see Validation). The tables are fingerprinted against the params, so editing a config
  without rerunning `make_tables.sh` is an error, not a silent mismatch.
* **Explicit medium parameters.** 2.6.0 changed the built-in medium defaults to
  5 TeV values (TI 0.59, MDSCALEFAC 1). All keys are now set explicitly.
  Luis's `A 197` line was dropped because medium-simple.f has no such key (A
  comes from `MASS`).
* **Events are weighted.** With `WEXPO 8` the pT-hat spectrum is flattened and
  each event carries a weight (first weight on the HepMC `E` line). Any
  physical distribution (jet pT spectrum, R_AA, ...) needs these weights. If
  you'd rather train on unweighted samples, set `WEIGHTED F` (much slower to
  populate high pT) or resample by weight.
* **TI is the main knob.** 0.375 GeV at TAUI 0.4 fm is kept for continuity with
  genesis. For reference, the pre-2.6 JEWEL RHIC setting (TAUI 0.6, TI 0.36)
  Bjorken-scales to TI ≈ 0.41 at TAUI 0.4. The stock sPHENIX JEWEL 2.2.0 file
  uses 0.26, which is barely above T_c.
* NEVENT is approximate: with a nuclear PDF (ISOCHANNEL XX) JEWEL draws the
  pp/pn/np/nn event counts from Poisson distributions around NEVENT·Z²/A² etc.,
  so a job gives NEVENT ± ~√NEVENT events.
* ETAMAX does **not** restrict the hard scattering, which is generated at all
  rapidities. It sets the medium's rapidity
  extent, and partons beyond |eta| > ETAMAX+1 are not showered by JEWEL.

## Validation against Luis's genesis sample (2026-10-01)

`../qa/jewel/run_compare.sh <new_vacuum.hepmc> <new_medium.hepmc> <outdir>`
compares the first 100k events of a production with Luis's genesis files. It
applies the genesis selection (leading R=0.4 jet, |eta|<0.7, pT>20) to both and
writes `compare.pdf` plus a summary table. Results for `pthat16` (plots in
`/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03/qa/generator_vs_genesis/`):

* vacuum: all observables agree (pass rate 51.5% vs 51.5%; leading-jet pT,
  eta, mass, girth, z, radial profile, multiplicities, weights: chi2/ndf
  0.5-1.9, identical means).
* medium: leading-jet observables and the medium/vacuum yield ratio agree (0.425
  vs 0.436). Event-wide multiplicity is lower (57.1 vs 59.1) and additional
  jets slightly softer. That comes from ETAMAX 2.0, which quenches partons at
  1.1<|y|<2 whose lost energy (no recoils) leaves the event. A 20k-event
  check with ETAMAX 1.1 and new tables gives 59.9 +- 0.5, matching Luis.

## Recoils (`medium_recoil`, added 2026-11-18)

`medium_recoil` is `medium` with `KEEPRECOILS T`: the medium partons that scattered off the jet
are hadronised with it, so the energy the jet loses stays in the event. Everything else
(medium, phase space, weighting, PDF, tables) is identical to `medium`.

* **Thermal subtraction is done by JEWEL** (`DOSUBTRACTION T`, `RSUB 1.`, `PUTONSHELL 1`).
  Every recoil also carries the thermal momentum its scattering centre had before the
  collision. That is a lot: in 86 test events 57 GeV of pT per event (43 GeV inside |y| < 1.1,
  where the final state carries 101 GeV before and 59 GeV after subtraction). The usual route
  (`WRITESCATCEN T`, subtract in the analysis) cannot work here because the events go through
  GEANT4, so JEWEL's event-wise constituent subtraction (arXiv:2207.14814) is applied before
  the events are written. The files hold ordinary final-state particles only.
* **Patched binary.** Stock 2.6.0 `subtraction.C` drops the first two final-state hadrons of
  every event whenever they survive the subtraction (an offset meant for the boson of the
  gamma/Z/W+jet processes is always 2 and is applied to the particle list). Found by
  rerunning the same seed with `WRITESCATCEN T` and subtracting independently.
  `subfix/subtraction.patch` fixes it and `subfix/build.sh` builds
  `bin/jewel-2.6.0-simple-subfix`; with it the output matches the independent subtraction in
  particle count and summed pT for all 86 events compared. The stock `vac`/`simple` binaries
  are untouched.
* **Stock behaviour kept:** thermal momentum that finds no particle within RSUB is written as
  an extra pion (π+/π−/π0 picked with C `rand()`, so reproducible). This is small: 0.4 GeV of
  pT per event, 0.2 GeV inside |y| < 1.1, against 43 GeV subtracted there.
* `PUTONSHELL 1` keeps each particle's three-momentum and takes the energy from the PDG mass,
  which is what GEANT4 does with a primary anyway. Summed energy is therefore not conserved
  event by event (pT is).
* **Scheme dependence (checked 2026-11-23, `qa/recoil/subcheck/`).** On the same 100k events the
  leading-jet yield relative to vacuum is 0.38 with this event-wide subtraction, 0.42 with
  `RSUB 0.5` and 0.50 with per-jet 4MomSub (no-recoil: 0.43). Leading-jet girth is 0.101 here and
  0.110 with a jet-wise constituent subtraction (vacuum 0.107, no-recoil 0.096); jet mass does not
  change. The event-wide scheme takes about 0.9 GeV more out of the leading jet than 4MomSub. The
  sample is kept as produced: use it for recoil vs no-recoil and for images, not to decide whether
  quenched jets are broader or narrower than vacuum. `RSUB 0.5` leaves ~6 GeV of thermal pT per
  event unmatched (written as pions), against 0.4 GeV at 1.0.
* `configs/medium_recoil_scat` is the same physics with `WRITESCATCEN T`, `WRITEDUMMIES T` and no
  subtraction, for analysis-level subtraction studies (stock `simple` binary; not for GEANT4).
* Cost is the same as `medium` (~0.15 s/event). A same-seed `medium` and `medium_recoil` job
  share only their first event's hard scattering and then diverge (checked on job 1), so the two
  samples are independent, not matched pairs.

## Hard-process labels (`hardproc/`, 2026-10-27)

The HepMC files carry no hard-process record (beams and final-state hadrons only, process id -1).
`hardproc/` recovers it for existing productions without regenerating anything:

* `hardproc.patch` adds one `WRITE` per event of PYTHIA's 2→2 (`MSTI(1,15,16,21,22)`,
  `PARI(17,10)` and the outgoing partons, event-record lines 7 and 8) to `hardproc.dat`. It draws
  no random numbers, so a rerun with a production seed reproduces that job's HepMC byte for byte.
  `build.sh` builds patched `vac` and `simple` binaries into `hardproc/build/` (no `simple-subfix`,
  so `medium_recoil` is not covered).
* `submit_hardproc.sh` → `run_hardproc.sh` reruns production jobs on condor and keeps
  `hardproc.dat` only if the regenerated HepMC is identical to the production file. That held for
  all 100 vacuum and 100 medium v3 jobs. A rerun takes ~12 s (vacuum) or 12–23 min (medium).
* `make_labels.C` joins the per-job files into one labels tree per sample, aligned with the trees
  and images through `pass1_jobs.list`; `submit_split.sh` → `run_split.sh` → `split_by_class.C`
  splits the four v3 samples into qq / qg / gg.

Labels, split samples and their README are in the v3 tag's `labelled/`.

## Adding a config

Copy a config directory, edit `params.tmpl.dat` / `medium.params.dat`, and run
`scripts/make_tables.sh <new>`. It prints the parameter block JEWEL actually
read. Check it: JEWEL silently keeps the default for any value it fails to
parse. `JEWEL_BINARY` in `config.sh` picks `bin/jewel-2.6.0-<JEWEL_BINARY>`.

## Notes

* Build: stock hepforge tarball (byte-identical `jewel-2.6.0.f` to Luis's
  build), gfortran 14.2 from `ana.572`, linked against
  `/cvmfs/.../opt/sphenix/core/LHAPDF-6.5.4` with an rpath, so the binaries
  don't depend on the floating `new` nightly.
* JEWEL 2.6.0 uses LHAPDF **6** (`pythia6425mod-lhapdf6.f`), not LHAPDF 5.
