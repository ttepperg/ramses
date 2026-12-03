# Verification log

Record completed upstream-update checks here so each Makefile can be traced to the exact model or NML used. Add one row per check. Mark results performed on another system as user-reported, and mark unknown details as `not recorded` rather than inferring them from a README's suggested test cases.

| Date | Fork commit | Makefile | Model / NML | Check and result | Steps and exercised features | Evidence |
| --- | --- | --- | --- | --- | --- | --- |
| 2026-12-01 | not recorded | `Makefile_OAGERTZ_DICE_RESTARTPATCH_WH07` | `h_00_gh0_lr_ofe_wh_rs` | Compile passed; restart succeeded | Restart exercised; run length and star state not recorded | User-reported. Known `dice_restart` issues remain; see [README](../patch/tepper/oagertz/dice_restart/README). |
| 2026-12-01 | not recorded | `Makefile_DICEMULTIPATCH_GAS` | `hbd_10_gd0_sink_4` | Compile passed; short run passed | Loaded and advanced a few steps; exact count and optional paths not recorded | User-reported. |
| 2026-12-03 | `45faacf2` | `Makefile_OAGERTZ_AGAMA_GRAV_DICEPATCH_WH07` | `vintergatan-gm_z1` | Compile passed; short run passed | Ran for a few steps as planned; exact count and whether restart, stars, AGAMA, DICE, or merger-tree/unbinding paths were exercised not recorded | User-reported. |
| 2026-12-03 | `f0015aa3` | `Makefile_OAGERTZ_AGAMA_GRAV_DICEPATCH_WH07` | `vintergatan-gm_z1` | Compile passed; short run passed | Followed the recommended smoke check; exact step count and optional paths exercised not recorded | User-reported. |
| 2026-12-03 | `f0015aa3` | `Makefile_OAGERTZ_DICE_RESTARTPATCH` | `not run` | Compile passed | Compile-only check; restart behaviour not tested | User-reported. |

For compile-only checks, use `not run` in the model column. For smoke or restart runs, include the exact model or NML filename, run length, and whether restart, stars, and relevant optional paths were exercised. A successful smoke run does not establish scientific correctness.
