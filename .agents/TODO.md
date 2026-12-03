# Tasks

References use `section.item` numbers, with `section.item.subitem` for nested tasks. Numbers are renumbered within each section when tasks move to Completed.

## 1. Current tasks

- [ ] **1.1** Validate the custom sink overlays after carrying forward upstream's per-level AGN feedback reservoir and optional gas/particle drag settings. In particular, check the interaction with the custom sink restart path and `init_sink.f90`, which was previously kept out of sync; runtime behavior still needs verification.
- [ ] **1.2** Review and resolve the related star/sink and metal conditional issues in the Oagertz patches:
  - [ ] **1.2.1** Determine whether the split `if (star.or.sink)` / `if (metal)` structure is needed. Preserve the existing splits until then; consult `src_orig` if useful.
  - [ ] **1.2.2** Resolve the sink.and.star + metal conflicting declarations.
- [ ] **1.3** Refactor patches, removing unnecessary duplicates, e.g. read_params.f90, by expanding the patch's root read_params.f90; modify Makefiles accordingly
- [ ] **1.4** Audit the patch READMEs against their corresponding upstream source files. For each overlay, verify that the README accurately describes the custom differences from upstream (separating them from synchronized upstream code), and update it where needed. Include relevant dependencies/interactions and any known issues, without duplicating details unnecessarily.
- [ ] **1.5** Address additional bugs and uncertain behavior reported in READMEs:
  - [ ] **1.5.1** `pm`: Restarting with a sink when the previous run had no sinks reportedly fails if the expected `sink_XXXXX.csv` file is absent. The README says attempted changes may have fixed this; verify.
  - [ ] **1.5.2** `oagertz`: Verify whether `kinetic_feedback` should always use the Fe slot `zp(...,METAL_FE)` for `ZSN`.
  - [ ] **1.5.3** `agama`: Reproduce the reported `gravana.f90` restart failure when no potential file is present (model `mmw_m1_a_pcg_hyr`, restart at `output_00227`) and determine whether the `clean_stop` is expected.
  - [ ] **1.5.4** `agama/interface`: Investigate the small reported memory increase (less than 0.1 MB per `agama_initfromfile()` call) despite deleting the potential object.
- [ ] **1.6** Automate upstream-update inventory and compile coverage: take the upstream changed-path list, find candidate overlay copies throughout `patch/tepper` independently of Makefile references, then map candidates to representative custom Makefiles by `PATCH` composition. Build in isolated trees or clean between configurations because `bin` artifacts are shared, and capture per-configuration results. Keep model-specific smoke simulations manual until representative remote test cases and feature settings are defined.
- [ ] **1.7** Investigate `dice_restart` restart-state restoration, using the original `patch/init/restart` as a reference before deciding whether any migration is needed. The original patch reportedly worked in its earlier RAMSES version; its behavior still needs evaluation against current `dev` and `oagertz`:
  - [ ] **1.7.1** Trace how the original patch restores time and enters the simulation loop, then compare that path with `dice_restart`. The original used negative `nrestart` and patched `init_time.f90` and `adaptive_loop.f90`; `dice_restart` introduced `nrestart2` to avoid those patched routines. Identify which behavior, if any, was lost.
  - [ ] **1.7.2** Resolve the stellar-time issue: reading the restart time correctly can produce negative stellar masses, while resetting time to zero affects stellar ages and subsequent evolution. Investigate the related `Main step`/`nstep_coarse` behavior using the comparison in 1.7.1.
  - [ ] **1.7.3** Check why two snapshots may be written immediately after restart when only one is expected.
  - [ ] **1.7.4** Determine whether `mcons` and `econs` resetting to zero on restart is a bug or intended diagnostic behavior.
  - [ ] **1.7.5** After the comparison, decide whether to migrate restart functionality from the old, no-longer-maintained patch into `dev` and merge it with the DICE patch. Preserve the additional features in `patch/tepper/dice_restart` if making changes.

## 2. Future tasks

- [ ] **2.1** Merge nexus with dice, and remove unnecessary patches
- [ ] **2.2** MAJOR: Migration of patches to Ramses 2

## 3. Completed

- [x] **3.1** Trace and remove the fork-only `f_esn` multipliers in `pm/feedback.f90` and `patch/tepper/pm/feedback.f90`; see `PATCHES.md` and the `pm` README for provenance.
- [x] **3.2** Discuss whether to package the upstream-update workflow as a Codex skill. Decision: defer the skill; point `AGENTS.md` to the detailed workflow and document the separate pushes there. Keep the automation task open, and reconsider a thin skill if future updates reveal missed steps.
- [x] **3.3** `oagertz`: Audited `SNunit_out` and `SFunit_out` with diagnostics disabled. They are unset but never used while their respective diagnostic flag is false; no code change is needed. See the `oagertz` README. No disabled-diagnostics runtime test was run.
