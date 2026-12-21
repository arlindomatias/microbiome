# microbiome

Local notes (git-ignored). Projects, data and how to run: see `README.md`.

## Standard layout

Checked with `/repo-standardize` on 2026-12-18 (backup: `~/backup-standardize-2026-12-18/`). Personal paths removed from reports and from `scripts/amplicon/analysis.R`; nothing rerun. **Pending, already so before this change:** with the default triggers Snakemake schedules almost everything in both projects (169 and 75 jobs: environments changed, and code in the rats project). With `--rerun-triggers mtime` nothing is scheduled. **User decision 2026-12-18: leave it as it is.** Do not rerun or propose it.
