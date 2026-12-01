# Verification log

Record completed upstream-update checks here so each Makefile can be traced to the exact model or NML used. Add one row per check. Mark results performed on another system as user-reported, and mark unknown details as `not recorded` rather than inferring them from a README's suggested test cases.

| Date | Fork commit | Makefile | Model / NML | Check and result | Steps and exercised features | Evidence |
| --- | --- | --- | --- | --- | --- | --- |

For compile-only checks, use `not run` in the model column. For smoke or restart runs, include the exact model or NML filename, run length, and whether restart, stars, and relevant optional paths were exercised. A successful smoke run does not establish scientific correctness.
