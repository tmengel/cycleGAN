# Recoil QA: vacuum vs medium (no recoils) vs medium_recoil

Compares the three v3 samples (`/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03`)
at generator level and after the sPHENIX simulation, over every event of each sample (~1M).
Output (plots, data, logs) goes to the tag's `qa/recoil/`.

Selection everywhere: leading anti-kT R = 0.4 jet with pT > 20 GeV and |eta| < 0.7 (the genesis
filter), on generator-level jets or on the truth jets of the trees.

| step | what | jobs |
|---|---|---|
| `gen.job` → `run_gen.sh <sample> <data>` | `qa/jewel/jetqa` on `hepmc/<sample>_all.hepmc` → `gen_<sample>.root`; also writes `weights_<sample>.txt`, the JEWEL weight of every event in order | 3 (5–15 min, 60 MB) |
| `sim.job` → `run_sim.sh ...` → `sim_hists.C` | trees → `sim/sim_<sample>_NN.root`, each histogram weighted (`w_`) and unweighted (`u_`) | 30, from `sim_jobs.list` (10 per sample) |
| `hadd` | `sim_<sample>.root` = sum of `sim/sim_<sample>_*.root` | interactive |
| `plot_recoil.C+("<data>", "<out>")` | `qa_recoil.pdf`, `page*.png`, summary table (`summary.txt`) | interactive |

Event e of `hepmc/<sample>_all.hepmc` is entry e of the sample's trees in segment order
(`hepmc/VERIFY.txt`), which is how `sim_hists.C` attaches weights to tree entries. It checks every
tree file's entry count against `code/production/fun4all_<sample>/condor/pass1_jobs.list`.

"Weighted" = physical distributions (JEWEL generates with a pT-hat^8 bias, WEXPO 8). "Unweighted" =
what an image-based training sample sees. Shapes are normalised to unit area; profiles
(`*_profile`, `calo_*`, `lead_z`, `tlead_cpt`) are per selected jet/event.

`make_tar.sh` / `tar.job` built the tag's `tarballs/images_medium_recoil{,_hijing}.tar`.

## subcheck/: does the result depend on the subtraction scheme?

100k events of config `medium_recoil_scat` (as `medium_recoil`, but scattering centres and dummies
written out and no subtraction in JEWEL), so every scheme can be applied to the same events.

| step | what |
|---|---|
| `subcheck.job` → `run_subcheck.sh` → `subcheck.cc` | generate 10 × 10k events, leading-jet yields for: none, 4MomSub, event-wide CS (ΔR_max 1.0 = production, 0.5), with and without leftovers |
| `plot_subcheck.C` | yield ratio to vacuum per scheme (`subcheck_yield_ratio.png`, `summary.txt`) |
| `shapecheck.job` → `run_shapecheck.sh` → `shapecheck.cc` | leading-jet girth, constituents, mass, profile for: none, event-wide CS 1.0 / 0.5, jet-wise CS |
| `plot_shapecheck.C` | shapes per scheme with vacuum and no-recoil for scale (`shapecheck.png`, `shapes_summary.txt`) |

`subcheck.cc`'s event-wide CS reproduces JEWEL's built-in `DOSUBTRACTION` particle for particle.
`make_slide_figs.C` makes the single-panel figures for `slides/v3_recoil`.

## girthcmp/: is the no-recoil narrowing visible at tower level?

Leading-jet girth of `vacuum` vs `medium` (no recoils) from the v3 trees, weighted, over segments
0–9999 (~100k events per sample): leading tower jet and leading truth jet, each with pT > 20 GeV and
|eta| < 0.7. Output goes to the tag's `qa/recoil/girthcmp/`, logs to `qa/recoil/logs/girthcmp_*`.

| step | what |
|---|---|
| `girthcmp.job` → `run_girthcmp.sh <sample> <run> <first> <nseg>` → `girthcmp.C` | 10 jobs per sample, 1000 segments each → `chunks/girth_<sample>_<first>.root` |
| `hadd` | `girth_<sample>.root` = sum of `chunks/girth_<sample>_*.root` |
| `plot_girthcmp.C("<dir>", "<dir>/girth_tower_vs_truth")` | `girth_tower_vs_truth.png`; prints the weighted means |

No-recoil jets are narrower at both levels: mean girth 0.097 vs 0.111 for truth jets (−12%) and
0.111 vs 0.119 for tower jets (−7%).
