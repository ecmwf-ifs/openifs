# OpenIFS Docker CI test — control vs test branch

Builds two Docker images (one per branch). In each container, runs
`openifs-test.sh -cb` (configure + build), then `openifs-test.sh -t`
(ctest) with `IFS_TEST_BITIDENTICAL=init IFS_TEST_LEGACY=1` so the
framework drops a `SAVED_NORMS` reference file in every `test*/` subdir.
The two stages are run separately so build and ctest output can be captured
in isolation as separate artifacts.

The bit-comparison runs **inside** the test container — the host never
reads NORMS data. The host receives a text report
(`<control>-<sha7>__<test|dir>.txt`) plus raw per-branch build, ctest, and
LastTest output files. Three exit codes: **0** PASS, **1** FAIL, **2**
INCONCLUSIVE (control failed, bit-comparison skipped — see below).

## Prerequisites

- Docker installed and running
- Python 3 with `gitpython` and `pyyaml` (same venv as `../docker/`)
- Git configured with SSH access to the OpenIFS repository

```bash
cd scripts/ci/docker_ci

# Re-use the venv from the sibling docker/ builder
source ../docker/openifs-env/bin/activate     # (or create a new one)
python3 -m pip install gitpython pyyaml
```

## Quick start

1. Preview the merged config and `openifs-test.sh` commands (dry run — no
   clone, build or Docker run, no CI directories created):

   ```bash
   python3 ci-oifs-docker.py --cycle 49r1 --print-config
   ```

2. Run with a cycle preset. Pass `-c <override.yml>` to override
   `control_branch`, `test_branch`, or other keys locally without editing
   tracked files:

   ```bash
   python3 ci-oifs-docker.py --cycle 49r1
   python3 ci-oifs-docker.py --cycle 49r1 -c local_override.yml
   ```

   To run the host driver instead (from `scripts/ci/host_ci`):

   ```bash
   python3 ci-oifs-host.py --cycle 49r1
   ```

3. Read the report at `<ci_reports>/<control>-<sha7>__<test|dir>.txt` (the filename encodes the control branch + its 7-char commit SHA, and either the test branch or the basename of the local source dir when `test_branch` is empty or a path). The script
   exits **0** on PASS, **1** on FAIL, **2** on INCONCLUSIVE.

## What runs where

```
host                     control container        test container
────────────────────────────────────────────────────────────────────────────
ci-oifs-docker.py
  ├── build & test ─────► openifs-test.sh -cb, then -t (output captured)
  │   ◄── docker cp ──── ctest output  ──► openifs_test_output_control.txt
  │   ◄── docker cp ──── SAVED_NORMS tarball
  │   (control failure here is tolerated → INCONCLUSIVE; script continues)
  │
  ├── build & test ───────────────────────────────► openifs-test.sh -cb, then -t (captured)
  │   ◄── docker cp ─────────────────────────────── ctest output  ──► openifs_test_output_test.txt
  │
  ├── docker cp control tarball + bitcompare.py INTO test container
  ├── docker exec ────────────────────────────────► python3 bitcompare --report
  │   ◄── docker cp ─────────────────────────────── <control>-<sha7>__<test|dir>.txt
  │
   ├── append CI summary to the host-side report
  │
  └── exit 0 (PASS) | 1 (FAIL) | 2 (INCONCLUSIVE — control failed)
```

## Output and exit codes

After a run, these artefacts land in `<ci_reports>` when available:

| File | Contents |
| ---- | -------- |
| `<control>-<sha7>__<test\|dir>.txt` | Bit-comparison or skipped-comparison report plus CI summary |
| `openifs_build_output_control.txt` | Raw configure/build stdout/stderr from the control container |
| `openifs_test_output_control.txt` | Raw ctest stdout/stderr from the control container |
| `openifs_lasttest_output_control.txt` | CTest `LastTest.log` from the control container |
| `openifs_build_output_test.txt` | Raw configure/build stdout/stderr from the test container |
| `openifs_test_output_test.txt` | Raw ctest stdout/stderr from the test container |
| `openifs_lasttest_output_test.txt` | CTest `LastTest.log` from the test container |

The `<control>-<sha7>__…` file is the headline artefact. Its sections, in order:

1. **Bit-comparison body** — per-test PASS/FAIL lines from
   `openifs_branch_bitcompare.py`, ending with `RESULT: PASS|FAIL`.
   Replaced by a `BIT-COMPARISON SKIPPED` header + `RESULT: SKIPPED` when
   the control phase failed and there were no SAVED_NORMS to compare.
2. **`CI SUMMARY`** — branches with annotation
   (`built + tested` / `reused cached NORMS` / `FAILED — bit-comparison skipped`),
   per-branch build and test status, bit-comparison verdict and skip reason,
   final result (`PASS` / `FAIL` / `INCONCLUSIVE`), report path, control
   NORMS path, per-phase timings, total wall-clock.

### Exit codes

| Code | Meaning |
| ---- | ------- |
| 0    | **PASS** — both branches built and ctest'd, all SAVED_NORMS bit-matched |
| 1    | **FAIL** — both branches built and ctest'd, at least one test's SAVED_NORMS differed |
| 2    | **INCONCLUSIVE** — control phase failed (build or ctest); bit-comparison skipped. Useful when the test branch is the fix for a broken main: the test side still builds and runs, you just can't bit-compare against a missing reference. The test branch's own output files are still uploaded as separate artifacts |

The **test phase is strict**: a test-branch build/ctest failure is a hard
error and aborts the script (no INCONCLUSIVE fallback for that side).
For test-side debugging, set `remove_test_container: False` and inspect
the container with `docker exec -it oifs-ci-test /bin/bash`.

## Configuration

Both CI drivers (`ci-oifs-docker.py` and `../host_ci/ci-oifs-host.py`) load
configuration via `ci_lib.load_ci_config` from a shared layered layout under
`scripts/ci/`:

```text
scripts/ci/
├── config/
│   ├── defaults.yml          # Shared defaults for host and Docker CI
│   └── cycles/
│       ├── 48r1.yml          # Cycle-specific settings for 48r1
│       ├── 49r1.yml          # Cycle-specific settings for 49r1
│       └── 50r1.yml          # Cycle-specific settings for 50r1
├── docker_ci/config/
│   └── defaults.yml          # Docker-only defaults
└── host_ci/config/
    └── defaults.yml          # Host-only defaults
```

### Load modes and merge order

- **Layered mode (`--cycle <cycle>`, with optional `-c <override.yml>`)** —
  merges layers from lowest to highest precedence:
  1. `scripts/ci/config/defaults.yml`
  2. `scripts/ci/<driver>_ci/config/defaults.yml` (`docker_ci` or `host_ci`)
  3. `scripts/ci/config/cycles/<cycle>.yml` (top-level keys, then its optional
     `host:` or `docker:` sub-dict; both sub-dicts are stripped from the
     resolved flat config)
  4. Optional `-c` / `--config` YAML file as a small local override
  5. Programmatic overrides (used by GitHub Actions workflows)

  Unknown keys raise an error in layered mode.

- **Standalone mode (`-c <config.yml>` without `--cycle`)** — reads only the
  given file with no defaults layered underneath, unchanged from before.
  Omitted keys fall back to driver code defaults, and unknown keys log a
  warning.

Both drivers require at least one of `--cycle` or `-c`/`--config`. For host
runs, invoke `python3 ci-oifs-host.py --cycle 49r1` from `scripts/ci/host_ci`
(with the same `-c` and `--print-config` options).

### Dry run (`--print-config`)

Pass `--print-config` to print the ordered source list, the resolved YAML, the
control tarball path (the report filename is resolved at run time), and the
exact `control` and `test` `openifs-test.sh` commands, then exit 0. It clones,
builds and runs nothing: the only command started is the `git version` check
that GitPython makes when it is imported. It creates or deletes no CI
directories; Python may still write its usual `__pycache__` folders:

```bash
python3 ci-oifs-docker.py --cycle 49r1 --print-config
python3 ci-oifs-docker.py --cycle 49r1 -c local_override.yml --print-config
```

### Deprecated preset names

When `--cycle` is **not** given and a `-c` path does not exist on disk:

- `ci_test_<driver>_<N>r<M>.yml` maps to `--cycle <N>r<M>` with a deprecation
  warning (for example, `-c config/ci_test_docker_49r1.yml` maps to
  `--cycle 49r1`).
- Unnumbered `ci_test_<driver>.yml` maps to `--cycle 48r1` with a deprecation
  warning.

If a file already exists at that path (such as a personal copy), it loads in
standalone mode as before. With an explicit `--cycle`, `-c` is always a layered
override and a missing file is an error.

### Adding a new cycle

Create `scripts/ci/config/cycles/<N>r<M>.yml` with the cycle-specific keys
(`openifs_version`, `control_branch`, `openifs_test_extra_flags`) and optional
`host:` / `docker:` sub-dicts for driver-specific overrides.

### GitHub Actions fallback for older PRs

On pull requests, `.github/workflows/bit-compare-host.yml` and
`.github/workflows/bit-compare-docker.yml` inspect the checked-out PR head per
driver (`Detect CI config layout`):

- **Layered head** (has `scripts/ci/config/defaults.yml`): runs
  `Run CI config tests` and renders the config via `ci_lib.load_ci_config`.
- **Preset head** (no `scripts/ci/config/defaults.yml`, but has a numbered
  `ci_test_<driver>_<N>r<M>.yml`): renders with the previous inline preset
  logic (numeric fallback included).
- **Pre-preset head** (neither; e.g. older heads with only unnumbered
  `ci_test_host.yml`): renders a built-in minimal config with pinned switches
  and `-j 4` flags.

For preset and pre-preset heads, `Run CI config tests` is skipped and the
workflow emits a `::notice::` telling the author to merge `main`. This fallback
is temporary: merging `main` moves a PR onto the layered layout and removes the
fallback.

### Config tests

From the repository root (in a venv with `gitpython` and `pyyaml`):

```bash
python3 -m unittest discover -s scripts/ci/tests -v
```

For example, with the default local venv:

```bash
"$HOME/openifs-env/bin/python" -m unittest discover -s scripts/ci/tests -v
```

## Key config flags

All on/off switches (`clone_openifs_control`, `force_reclone`, `force_rebuild`,
`skip_url_validation`, `use_local_inidata_cache`,
`remove_existing_container_before_run`, `remove_test_container`,
`reuse_control_if_present`, `cleanup_control_build`,
`prune_docker_build_cache`, `include_openifs_data_downloads`) must be unquoted
YAML booleans (`True` / `False`). Quoted strings such as `"False"` are rejected
before any git, Docker, or filesystem work starts, because PyYAML parses them
as truthy strings.

| Flag | Purpose |
| ---- | ------- |
| `control_branch`                          | Remote branch name to use as the reference (always cloned, unless `clone_openifs_control: False` and you pre-populate the build dir) |
| `test_branch`                             | Accepts: empty (auto-resolves to `<ci-oifs-docker.py>/../..`), a directory path (used as a local source — `~` is expanded), or a remote branch name (cloned from `openifs_repo_url`). Detected automatically. Local sources are copied into the build dir, skipping `.git`, `build/`, `.cache`, `.bootstrap`, `__pycache__`, `openifs-env` |
| `openifs_repo_url`                        | Source repo (HTTPS or SSH) |
| `base_docker_image`                       | GCC tag from docker.io/library/gcc |
| `openifs_test_extra_flags`                | Extra configure-time args forwarded to `openifs-test.sh -cb` (e.g. `-j 4 --without-single-precision --cmake=BUILD_ifsbench=OFF --clean`). Not passed to the `-t` ctest call |
| `control_openifs_test_extra_flags` / `test_openifs_test_extra_flags` | Optional per-branch overrides for `openifs_test_extra_flags` (useful for cross-cycle comparisons). Leave empty (`""`) or omit to inherit `openifs_test_extra_flags` unchanged |
| `clone_openifs_control`                   | When False, do not clone the control branch — expect the source pre-populated at `<openifs_build_docker_dir>/build_dir_control/<openifs_version>/`. Test has no equivalent flag (auto-detected from `test_branch`) |
| `reuse_control_if_present`                | Skip the entire control phase if the image-keyed control NORMS tarball (`control_saved_norms_<version>_gcc<image>.tgz`) already exists |
| `test_stack_kib`                          | Set the soft stack limit in KiB for CTest and its child processes. Omit to inherit the container default. The requested limit must not exceed the container's hard limit. |
| `remove_existing_container_before_run`    | When True (default), remove any existing `oifs-ci-control` / `oifs-ci-test` container before starting a new run |
| `remove_test_container`                   | Whether to `docker rm -f` containers on success |
| `cleanup_control_build`                   | When True, remove the control container, control Docker image, and `build_dir_control` after exporting `SAVED_NORMS` and logs (default False locally; GitHub Actions overrides to True) |
| `prune_docker_build_cache`                | When True (with `cleanup_control_build: True`), also run `docker builder prune -f` after the control phase (default False locally so unrelated Docker build caches are preserved; GitHub Actions overrides to True) |
| `use_local_inidata_cache` / `local_inidata_cache_dir` | Optional host-side initial-data cache copied into the test image (default False / `""` in `../config/cycles/49r1.yml`) |
| `force_rebuild`, `force_reclone`          | Same semantics as `../docker/config/create_openifs_docker.yml`. Recommend `force_rebuild: False` for fast iteration: control and test images share their first ~80% of layers (apt install, OpenMPI build, user setup), so the second sequential build reuses the first's cache and only re-runs from `COPY ${OPENIFS_DIR}` onward. Flip to `True` only if you suspect cache corruption |

### 49r1 to 50r1: runtime stack limit

With GCC 14 on AArch64, the 50r1 forecast and SCM executables need about
12 MiB of stack at startup and segfault with the 8 MiB soft limit that
worked for 49r1. The 50r1 config (`scripts/ci/config/cycles/50r1.yml`, under
`docker:`) sets `test_stack_kib: 65536` (64 MiB);
all 23 OpenIFS CTest cases passed at that limit with bit-comparison disabled.
This is separate from `-j 1`, which limits build concurrency to avoid
running out of memory during compilation.

## Files

| File                              | Role |
| --------------------------------- | ---- |
| `ci-oifs-docker.py`               | Driver — orchestrates both branches and the in-container comparison |
| `Dockerfile.ci`                   | Toolchain (apt + OpenMPI build), CDO for surface-test postprocessing, and OpenIFS source. No SCM data, experiment data, or ifsdata/rtables/climate (CTest fetches its own inputs from ECPDS). |
| `openifs_branch_bitcompare.py`    | SAVED_NORMS comparator (per-test `filecmp`-based, with `--report`) |
| `config/defaults.yml`             | Docker-only CI defaults (`base_docker_image`, `Dockerfile.ci`, container/cache switches) |
| `../config/defaults.yml`          | Shared CI defaults for both `host_ci` and `docker_ci` |
| `../config/cycles/<cycle>.yml`    | Per-cycle settings (e.g. `48r1.yml`, `49r1.yml`, `50r1.yml`), with optional `host:` / `docker:` sub-dicts. GitHub Actions resolves the cycle derived from `bundle.yml` (falling back numerically to the latest `<N>r<M>.yml` with a warning) |
| `../host_ci/config/defaults.yml`  | Host-only CI defaults for `../host_ci/ci-oifs-host.py` |
| `../tests/`                       | `unittest` suite (`test_ci_config.py`) and legacy fixtures validating config loading, precedence, and workflow rendering |

Shared helpers (`shared_helpers.py`, `docker_lib.py`, `ci_lib.py`,
`read_yml_config.py`, `setup_logging.py`, `find_py_packages.py`) all live
in `../../shared/` and are imported via a `sys.path` insert at the top of
`ci-oifs-docker.py`.

## Base image

The CI is set up around the official `docker.io/library/gcc:<tag>` images
(Debian-based, GCC pre-installed). To switch to a different base image
family (e.g. plain Ubuntu, or a non-Debian distro), edit `Dockerfile.ci`:
update the `FROM` line and adjust the `apt install` packages — for plain
Ubuntu add `gcc-<N> g++-<N> gfortran-<N>`; for Alpine/RHEL/SUSE swap `apt`
for the matching package manager.

## NORMS convention

The CI relies on the `ifs-test` framework's environment variables (see
`../../ifs-test/README.md`):

- `IFS_TEST_BITIDENTICAL=init` → the framework writes `SAVED_NORMS` per test
- `IFS_TEST_LEGACY=1`          → use the `ifs-grep-norms.pl` legacy flow

## Out of scope

- 3D experiment download/runs (`openifs_expt_url`, `oifs-run`)
- SCM data download/runs (`scm_url`, `callscm`)
- Tolerance-based NORMS comparison (`IFS_TEST_TOLERANCE`) — bit-identical
  `filecmp` only
- CI runner integration (GitHub Actions / GitLab) — only the local scripts
