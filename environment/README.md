# Environment — verified vs unverified versions

Checked at packaging time, 2026-12-19.

## Verified

- **R 4.5.3 (2026-03-11), susieR 0.14.2, coloc 5.2.3, data.table 1.18.6.1.**
  Evidence: (1) original run logs print exactly these versions
  (`run_susie_coloc.log`, `run_susie_ancestry.log` in the project);
  (2) re-verified by invoking the retained micromamba environment's
  `Rscript` (`~/workspace/tools/micromamba/envs/susie`, conda-forge,
  micromamba 2.10.0 per manuscript) and querying `packageVersion()`.
  The environment itself is not shipped; recreate with e.g.
  `micromamba create -n susie -c conda-forge r-base=4.5.3 r-susier=0.14.2 r-coloc=5.2.3 r-data.table=1.18.6.1`.
- **Python 3.12.3** — system Python on the analysis host; tracebacks in
  project logs show `/usr/lib/python3.12/…`, and `python3 --version` at
  packaging returned 3.12.3.
- Python package versions **observed in that system Python at packaging**:
  pandas 2.1.4, numpy 1.26.4, scipy 1.11.4, matplotlib 3.6.3,
  requests 2.31.0, Pillow 10.2.0, openpyxl 3.1.2, python-docx 1.1.0
  (see `requirements.txt`).

## Unverified

- Exact Python package versions **at the time each script originally ran**:
  no lockfile/requirements file was kept in the project, so the observed
  versions above are the best available record, not a guarantee of the
  run-time set.
- **pyarrow** (required by `gtex_v10_sqtl.py`): not installed in the system
  Python checked at packaging; the script header says to run it "with a
  python that has pyarrow+pandas+requests". Which Python/pyarrow version
  produced `gtex_v10_coloc.tsv` is unverified. `requirements.txt` therefore
  lists pyarrow unpinned.
- Operating system / CPU architecture of the original runs: not recorded in
  the project (Linux host inferred from paths/logs only).
- Open Targets Platform release version at extraction: not pinned in code
  (GraphQL API v4 endpoint only).
