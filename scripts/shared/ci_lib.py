#! /usr/bin/env python3
#
# (C) Copyright 2011- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#
"""
CI-specific helpers used by ``ci/host_ci/ci-oifs-host.py`` and
``ci/docker_ci/ci-oifs-docker.py``.

The drivers build a control branch, build a test branch, bit-compare
SAVED_NORMS, and write a self-contained text report. Layered/standalone
config loading, validation, report-shaped output, command strings, and
summary formatting live here so both drivers share the exact same logic.
"""

from collections.abc import Mapping
import logging
import os
import re
import shlex
import subprocess

from read_yml_config import _expand_strings
from shared_helpers import format_duration, resolve_openifs_source, slug


# Standard env prefix that makes openifs-test.sh's framework drop a
# SAVED_NORMS reference file in every test*/ subdirectory.
TEST_ENV_PREFIX = "IFS_TEST_BITIDENTICAL=init IFS_TEST_LEGACY=1"

VALID_DRIVERS = ("host", "docker")

# Operational switches that must be real YAML booleans (not quoted strings
# such as "False", which PyYAML parses as truthy strings).
BOOLEAN_KEYS = frozenset({
    "clone_openifs_control",
    "force_reclone",
    "force_rebuild",
    "skip_url_validation",
    "use_local_inidata_cache",
    "remove_existing_container_before_run",
    "remove_test_container",
    "reuse_control_if_present",
    "cleanup_control_build",
    "prune_docker_build_cache",
    "include_openifs_data_downloads",
})

_SHARED_REQUIRED_KEYS = frozenset({
    "openifs_version",
    "openifs_repo_url",
    "control_branch",
    "test_branch",
    "ci_reports",
    "control_saved_norms_dir",
})

REQUIRED_KEYS = {
    "host": _SHARED_REQUIRED_KEYS | frozenset({
        "compiler_version",
        "openifs_build_host_dir",
    }),
    "docker": _SHARED_REQUIRED_KEYS | frozenset({
        "base_docker_image",
        "docker_template",
        "openifs_build_docker_dir",
    }),
}

_SHARED_OPTIONAL_KEYS = frozenset({
    "clone_openifs_control",
    "force_reclone",
    "reuse_control_if_present",
    "cleanup_control_build",
    "openifs_test_extra_flags",
    "control_openifs_test_extra_flags",
    "test_openifs_test_extra_flags",
})

KNOWN_KEYS = {
    "host": REQUIRED_KEYS["host"] | _SHARED_OPTIONAL_KEYS,
    "docker": REQUIRED_KEYS["docker"] | _SHARED_OPTIONAL_KEYS | frozenset({
        "include_openifs_data_downloads",
        "force_rebuild",
        "skip_url_validation",
        "use_local_inidata_cache",
        "local_inidata_cache_dir",
        "remove_existing_container_before_run",
        "remove_test_container",
        "prune_docker_build_cache",
        "test_stack_kib",
        # Optional keys also read by docker_lib.modify_dockerfile
        "climate_version",
        "openifs_expt_id",
        "scm_url",
        "openifs_expt_url",
        "openifs_data_base_url",
        "openifs_branch",
    }),
}

_CYCLE_FILE_RE = re.compile(r"^(\d+)r(\d+)\.yml$")


def _default_ci_root():
    """Return the default ``scripts/ci`` directory relative to ``ci_lib.py``."""
    return os.path.normpath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ci")
    )


def _load_yaml_mapping(path):
    """Load a YAML file and ensure its top-level value is a mapping."""
    import yaml

    with open(path, "r", encoding="utf-8") as f:
        data = yaml.safe_load(f)
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(
            f"Expected YAML mapping in {path}, got {type(data).__name__}"
        )
    return data


def map_legacy_preset_name(driver, config_path):
    """Map a legacy preset filename for ``driver`` to its cycle name, or None.

    Matches ``ci_test_<driver>_<N>r<M>.yml`` -> ``"<N>r<M>"`` and the
    unnumbered ``ci_test_<driver>.yml`` -> ``"48r1"``. Only the basename is
    inspected; any other name (including another driver's prefix) returns None.
    """
    if driver not in VALID_DRIVERS:
        raise ValueError(
            f"Unknown CI driver {driver!r}; expected one of {VALID_DRIVERS}"
        )
    basename = os.path.basename(config_path)
    if basename == f"ci_test_{driver}.yml":
        return "48r1"
    match = re.match(rf"^ci_test_{re.escape(driver)}_(\d+r\d+)\.yml$", basename)
    if match:
        return match.group(1)
    return None


def _resolve_cycle_file(cycles_dir, cycle, allow_cycle_fallback):
    """Return the path to ``<cycles_dir>/<cycle>.yml`` or numeric fallback."""
    if (
        os.sep in cycle
        or (os.altsep and os.altsep in cycle)
        or cycle in (".", "..")
    ):
        raise ValueError(f"Invalid cycle name: {cycle!r}")

    cycle_path = os.path.join(cycles_dir, f"{cycle}.yml")
    if os.path.isfile(cycle_path):
        return cycle_path

    candidates = []
    if os.path.isdir(cycles_dir):
        for entry in os.listdir(cycles_dir):
            match = _CYCLE_FILE_RE.match(entry)
            if match:
                full_path = os.path.join(cycles_dir, entry)
                if os.path.isfile(full_path):
                    candidates.append(
                        ((int(match.group(1)), int(match.group(2))), entry[:-4], full_path)
                    )
    candidates.sort(key=lambda item: item[0])

    if not allow_cycle_fallback:
        available = ", ".join(name for _, name, _ in candidates) or "none"
        raise FileNotFoundError(
            f"Cycle config not found: {cycle_path} (available cycles: {available})"
        )

    if not candidates:
        raise FileNotFoundError(
            f"Cycle config not found: {cycle_path}; "
            f"no <N>r<M>.yml cycle files exist under {cycles_dir}"
        )

    _, fallback_cycle, fallback_path = candidates[-1]
    logging.getLogger(__name__).warning(
        "Cycle config %s not found — falling back to %s (%s)",
        cycle_path, fallback_cycle, fallback_path,
    )
    return fallback_path


def _validate_layer(driver, data, source, *, strict_unknown):
    """Validate unknown keys and boolean operational switches in one layer."""
    unknown = sorted(str(k) for k in (set(data.keys()) - KNOWN_KEYS[driver]))
    if unknown:
        msg = (
            f"Unknown config key(s) for {driver} CI in {source}: "
            f"{', '.join(unknown)}"
        )
        if strict_unknown:
            raise ValueError(msg)
        logging.getLogger(__name__).warning(msg)

    for key, value in data.items():
        if key in BOOLEAN_KEYS and not isinstance(value, bool):
            raise ValueError(
                f"Invalid boolean value for '{key}' in {source}: "
                f"expected bool (True/False), got {type(value).__name__} ({value!r}). "
                "Remove quotes around True/False."
            )


def load_ci_config_with_sources(
    driver,
    cycle=None,
    config_path=None,
    overrides=None,
    allow_cycle_fallback=False,
    expand=True,
    ci_root=None,
):
    """Load, merge, validate, and optionally expand a CI configuration.

    Supports two load modes:

    - **Layered mode** (``cycle`` is provided): merges, from lowest to highest
      precedence:
        1. ``<ci_root>/config/defaults.yml``
        2. ``<ci_root>/<driver>_ci/config/defaults.yml``
        3. ``<ci_root>/config/cycles/<cycle>.yml`` (top-level keys, then its
           optional ``<driver>:`` sub-dict; both ``host`` and ``docker``
           sub-dicts are stripped from the resolved flat dict)
        4. Optional ``config_path`` YAML file (local override; must exist)
        5. Optional programmatic ``overrides`` mapping
      Unknown keys raise ``ValueError``.

    - **Standalone mode** (``cycle`` is None, ``config_path`` is provided):
      loads only ``config_path`` (resolved against the caller's cwd), with no
      defaults layered underneath. If the file does not exist and its basename
      matches a legacy preset name for ``driver`` (``ci_test_<driver>_<N>r<M>.yml``
      or unnumbered ``ci_test_<driver>.yml`` -> ``48r1``), logs a deprecation
      warning and loads that cycle in layered mode instead. Unknown keys log a
      warning in standalone mode.

    In both modes:
    - All operational switches in ``BOOLEAN_KEYS`` must be real YAML booleans
      (quoted ``"False"`` raises ``ValueError`` naming the key and source).
    - All other values pass through unchanged (no string check or coercion).
    - Required keys for ``driver`` (``REQUIRED_KEYS[driver]``) must be present.
    - When ``expand=True``, top-level string values have ``$VAR`` and ``~``
      expanded in a single pass via ``read_yml_config._expand_strings``; when
      ``expand=False``, strings are left untouched.

    Returns ``(config, sources)`` where ``config`` is the resolved flat dict
    and ``sources`` is the ordered list of source file paths (and
    ``"<overrides>"`` when programmatic overrides were applied).
    """
    if driver not in VALID_DRIVERS:
        raise ValueError(
            f"Unknown CI driver {driver!r}; expected one of {VALID_DRIVERS}"
        )

    if cycle is not None:
        if not isinstance(cycle, str) or not cycle.strip():
            raise ValueError(f"cycle must be a non-empty string, got {cycle!r}")
        cycle = cycle.strip()

    if config_path is not None:
        if not isinstance(config_path, str) or not config_path.strip():
            raise ValueError(
                f"config_path must be a non-empty string, got {config_path!r}"
            )

    if cycle is None and config_path is None:
        raise ValueError("At least one of cycle or config_path must be specified")

    if overrides is not None and not isinstance(overrides, Mapping):
        raise TypeError(
            f"overrides must be a mapping, got {type(overrides).__name__}"
        )

    root = os.path.abspath(ci_root) if ci_root is not None else _default_ci_root()

    config = {}
    sources = []
    abs_config = None
    standalone = None

    # Old preset-name mapping applies ONLY when --cycle is not given, and ONLY
    # when opening the supplied file fails with FileNotFoundError. Any other
    # OSError (such as PermissionError on an unreadable parent directory) must
    # propagate rather than silently falling back to a layered preset.
    if cycle is None and config_path is not None:
        abs_config = os.path.abspath(config_path)
        try:
            standalone = _load_yaml_mapping(abs_config)
        except FileNotFoundError:
            mapped_cycle = map_legacy_preset_name(driver, config_path)
            if mapped_cycle is None:
                raise
            logging.getLogger(__name__).warning(
                "Legacy config path '%s' no longer exists; mapping to "
                "--cycle %s. Please use '--cycle %s' instead.",
                config_path, mapped_cycle, mapped_cycle,
            )
            cycle = mapped_cycle
            config_path = None

    if cycle is not None:
        # Layered mode
        shared_defaults_path = os.path.join(root, "config", "defaults.yml")
        shared_defaults = _load_yaml_mapping(shared_defaults_path)
        _validate_layer(driver, shared_defaults, shared_defaults_path, strict_unknown=True)
        config.update(shared_defaults)
        sources.append(shared_defaults_path)

        driver_defaults_path = os.path.join(root, f"{driver}_ci", "config", "defaults.yml")
        driver_defaults = _load_yaml_mapping(driver_defaults_path)
        _validate_layer(driver, driver_defaults, driver_defaults_path, strict_unknown=True)
        config.update(driver_defaults)
        sources.append(driver_defaults_path)

        cycles_dir = os.path.join(root, "config", "cycles")
        cycle_path = _resolve_cycle_file(cycles_dir, cycle, allow_cycle_fallback)
        cycle_raw = _load_yaml_mapping(cycle_path)
        for sub in VALID_DRIVERS:
            if sub in cycle_raw and cycle_raw[sub] is not None and not isinstance(cycle_raw[sub], dict):
                raise ValueError(
                    f"Expected YAML mapping for '{sub}' section in {cycle_path}, "
                    f"got {type(cycle_raw[sub]).__name__}"
                )
        cycle_top = {k: v for k, v in cycle_raw.items() if k not in VALID_DRIVERS}
        _validate_layer(driver, cycle_top, cycle_path, strict_unknown=True)
        config.update(cycle_top)

        driver_block = cycle_raw.get(driver)
        if driver_block:
            _validate_layer(
                driver, driver_block, f"{cycle_path} ({driver}:)", strict_unknown=True
            )
            config.update(driver_block)
        sources.append(cycle_path)

        if config_path is not None:
            abs_override = os.path.abspath(config_path)
            override_layer = _load_yaml_mapping(abs_override)
            _validate_layer(driver, override_layer, abs_override, strict_unknown=True)
            config.update(override_layer)
            sources.append(abs_override)

        if overrides:
            overrides_dict = dict(overrides)
            _validate_layer(driver, overrides_dict, "<overrides>", strict_unknown=True)
            config.update(overrides_dict)
            sources.append("<overrides>")
    else:
        # Standalone mode (already loaded above)
        _validate_layer(driver, standalone, abs_config, strict_unknown=False)
        config.update(standalone)
        sources.append(abs_config)

        if overrides:
            overrides_dict = dict(overrides)
            _validate_layer(driver, overrides_dict, "<overrides>", strict_unknown=False)
            config.update(overrides_dict)
            sources.append("<overrides>")

    missing = sorted(REQUIRED_KEYS[driver] - config.keys())
    if missing:
        raise ValueError(
            f"Missing required config key(s) for {driver} CI: {', '.join(missing)}"
        )

    if expand:
        _expand_strings(config)

    return config, sources


def load_ci_config(
    driver,
    cycle=None,
    config_path=None,
    overrides=None,
    allow_cycle_fallback=False,
    expand=True,
    ci_root=None,
):
    """Load, merge, validate, and optionally expand a CI configuration.

    Convenience wrapper around :func:`load_ci_config_with_sources` that returns
    only the resolved config dictionary. Call
    :func:`load_ci_config_with_sources` when the ordered list of merged source
    files is also needed (e.g. for ``--print-config``).
    """
    config, _ = load_ci_config_with_sources(
        driver,
        cycle=cycle,
        config_path=config_path,
        overrides=overrides,
        allow_cycle_fallback=allow_cycle_fallback,
        expand=expand,
        ci_root=ci_root,
    )
    return config


def format_print_config(
    driver,
    config,
    sources,
    control_cmds,
    test_cmds,
    control_tarball=None,
):
    """Format the ``--print-config`` dry-run report for a CI driver.

    ``control_cmds`` and ``test_cmds`` are ``(cb_cmd, t_cmd)`` pairs as
    returned by :func:`build_test_commands`.
    """
    import yaml

    lines = [f"=== Config sources ({driver}) ==="]
    for idx, src in enumerate(sources, start=1):
        lines.append(f"  {idx}. {src}")

    lines.append("")
    lines.append("=== Resolved config ===")
    dumped = yaml.safe_dump(config, sort_keys=False, width=4096).rstrip("\n")
    lines.append(dumped)

    lines.append("")
    lines.append("=== Derived outputs ===")
    if control_tarball is not None:
        lines.append(f"control tarball: {control_tarball}")
    lines.append("report filename: resolved at run time")

    lines.append("")
    lines.append("=== openifs-test.sh commands ===")
    for label, (cb_cmd, t_cmd) in (("control", control_cmds), ("test", test_cmds)):
        lines.append(f"[{label}] build (-cb):")
        lines.append(f"  {cb_cmd}")
        lines.append(f"[{label}] test (-t):")
        lines.append(f"  {t_cmd}")

    return "\n".join(lines)


def _resolve_control_sha(config):
    """Return the 7-char commit SHA of ``control_branch`` on the remote."""
    out = subprocess.check_output(
        ["git", "ls-remote", config['openifs_repo_url'], config['control_branch']],
        text=True,
    ).strip()
    if not out:
        raise ValueError(
            f"Unable to resolve control branch/ref "
            f"'{config['control_branch']}' from remote "
            f"'{config['openifs_repo_url']}': git ls-remote returned no output"
        )
    return out.split()[0][:7]


def resolve_test_branch_label(config, script_file):
    """Return a human-readable label for the test branch in the CI summary.

    For a remote test_branch, returns ``branch (sha7)`` when ``git ls-remote``
    can resolve a SHA, else just the branch name. For a local checkout, queries
    git in the working tree and returns ``branch (sha7)``. Falls back to the
    ``GITHUB_HEAD_REF`` / ``GITHUB_REF_NAME`` env vars when HEAD is detached
    (the usual state after ``actions/checkout``). If git cannot answer at all,
    returns the raw path so the summary still has something to show.
    """
    kind, value = resolve_openifs_source(config.get('test_branch', ''), script_file)
    if kind == 'remote':
        try:
            out = subprocess.check_output(
                ["git", "ls-remote", config['openifs_repo_url'], value],
                text=True, stderr=subprocess.DEVNULL,
            ).strip()
            if out:
                return f"{value} ({out.split()[0][:7]})"
        except subprocess.CalledProcessError:
            pass
        return value

    try:
        sha = subprocess.check_output(
            ["git", "-C", value, "rev-parse", "--short", "HEAD"],
            text=True, stderr=subprocess.DEVNULL,
        ).strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return value

    branch = None
    try:
        head = subprocess.check_output(
            ["git", "-C", value, "rev-parse", "--abbrev-ref", "HEAD"],
            text=True, stderr=subprocess.DEVNULL,
        ).strip()
        if head and head != "HEAD":
            branch = head
    except subprocess.CalledProcessError:
        pass
    if not branch:
        branch = os.environ.get("GITHUB_HEAD_REF") or os.environ.get("GITHUB_REF_NAME")

    return f"{branch} ({sha})" if branch else sha


def report_filename(config, script_file):
    """Return the report filename, encoding the two compared branches.

    Format: ``<control>-<sha7>__<test_id>.txt``, where ``<sha7>`` is the
    7-char commit hash of ``control_branch`` resolved via ``git ls-remote``,
    and ``<test_id>`` is either ``slug(test_branch)`` for a remote branch
    or the basename of the resolved local source tree otherwise. Distinct
    comparisons sit alongside each other in ``ci_reports`` without
    overwriting one another.
    """
    control = slug(config['control_branch'])
    sha = _resolve_control_sha(config)
    kind, value = resolve_openifs_source(config.get('test_branch', ''), script_file)
    if kind != 'remote':
        test_id = slug(os.path.basename(os.path.realpath(value)))
    else:
        test_id = slug(value)
    return f"{control}-{sha}__{test_id}.txt"


def control_tarball_name(config, cache_key):
    """Return the filename for the cached control SAVED_NORMS tarball.

    ``cache_key`` distinguishes builds that should not share a cache
    (e.g. ``"gcc14"``): pass whatever string identifies the
    (compiler, version) combination.
    """
    return f"control_saved_norms_{config['openifs_version']}_{cache_key}.tgz"


def path_within_dir(path, parent_dir):
    """Return True if ``path`` resolves to ``parent_dir`` or a descendant of it."""
    if not path or not parent_dir:
        return False
    abs_path = os.path.realpath(os.path.abspath(path))
    abs_parent = os.path.realpath(os.path.abspath(parent_dir))
    try:
        return os.path.commonpath([abs_path, abs_parent]) == abs_parent
    except ValueError:
        return False


def build_test_commands(config, source_cmd, build_output_path, test_output_path, label=None):
    """Build the two openifs-test.sh command strings (configure+build, then ctest).

    Each stage is tee'd to its own file so the captured output survives in
    the uploaded artifact even when one of the stages fails. ``pipefail`` is
    enabled so a non-zero exit from openifs-test.sh propagates through
    ``tee`` — otherwise the shell pipeline would report ``tee``'s exit
    status (0) and silently mask build/test failures.

    When ``label`` (``"control"`` or ``"test"``) is given and
    ``<label>_openifs_test_extra_flags`` is non-empty in ``config``, it takes
    precedence over ``openifs_test_extra_flags``; an empty or omitted value
    inherits ``openifs_test_extra_flags`` unchanged.

    Raises ``ValueError`` if the selected flags have unbalanced quotes.
    """
    label_key = f"{label}_openifs_test_extra_flags" if label else None
    label_flags = str(config.get(label_key) or '').strip() if label_key else ''
    if label_flags:
        flags_key, extra_flags = label_key, label_flags
    else:
        flags_key = 'openifs_test_extra_flags'
        extra_flags = str(config.get(flags_key, '') or '').strip()
    try:
        tokens = shlex.split(extra_flags)
    except ValueError as e:
        raise ValueError(f"Invalid quoting in {flags_key} ({extra_flags!r}): {e}") from e
    quoted_flags = shlex.join(tokens)
    flags_part = f" {quoted_flags}" if quoted_flags else ""
    cb_cmd = (
        f"set -o pipefail; {source_cmd} && {TEST_ENV_PREFIX} "
        f"$OIFS_TEST/openifs-test.sh -cb{flags_part} 2>&1 | tee {build_output_path}"
    )
    t_cmd = (
        f"set -o pipefail; {source_cmd} && {TEST_ENV_PREFIX} "
        f"$OIFS_TEST/openifs-test.sh -t 2>&1 | tee {test_output_path}"
    )
    return cb_cmd, t_cmd


def write_synthetic_report(report_path, reason):
    """Write a placeholder report when bit-comparison was skipped.

    Used in the control-failure path: there is no bitcompare-generated
    report to copy out, so we synthesise one ourselves so the CI summary can
    still be appended to a report file.
    """
    os.makedirs(os.path.dirname(report_path), exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write("=" * 70 + "\n")
        f.write("BIT-COMPARISON SKIPPED\n")
        f.write("=" * 70 + "\n")
        f.write(reason + "\n")
        f.write("\nRESULT: SKIPPED\n")


def append_test_outputs_to_report(report_path, ci_reports, branches):
    """Append captured build + ctest output for each (label, branch_name) pair.

    For each label, looks for ``openifs_build_output_<label>.txt`` and
    ``openifs_test_output_<label>.txt`` in ``ci_reports``. Each section
    gets a banner so the report is self-documenting. Missing files (e.g.
    test failed before ctest ran, or build failed before any ctest output
    existed) are silently skipped.
    """
    kinds = [
        ("build",    "BUILD OUTPUT"),
        ("test",     "CTEST OUTPUT"),
        ("lasttest", "CTEST LASTTEST.LOG"),
    ]
    for label, branch_name in branches:
        for kind, banner in kinds:
            src = os.path.join(ci_reports, f"openifs_{kind}_output_{label}.txt")
            if not os.path.exists(src):
                continue
            with open(src, encoding="utf-8") as f_in:
                content = f_in.read()
            with open(report_path, "a", encoding="utf-8") as f_out:
                f_out.write("\n")
                f_out.write("=" * 70 + "\n")
                f_out.write(f"{banner} — {label} ({branch_name})\n")
                f_out.write("=" * 70 + "\n")
                f_out.write(content)
                if not content.endswith("\n"):
                    f_out.write("\n")


_CONTROL_ANNOTATION = {
    'ok':     'built + tested',
    'reused': 'reused cached NORMS',
    'failed': 'FAILED — bit-comparison skipped',
}


def _summary_line(label, value, width=22):
    return f"  {label:<{width}}: {value}"


def build_ci_summary(*, control_branch, test_branch, control_status,
                    control_build_status, control_test_status,
                    test_build_status, test_test_status,
                    control_tarball, bit_compare_status,
                    bit_compare_skip_reason, final_status,
                    report_path, timings, total, timing_keys):
    """Build the CI summary lines.

    ``timing_keys`` is the ordered list of timing entries to print. Both
    drivers include ``control-branch``, ``test-branch``, ``norms_compare``;
    docker_ci adds ``base_image`` to the front. Missing keys are skipped.
    """
    annotation = _CONTROL_ANNOTATION[control_status]
    bit_compare_value = bit_compare_status
    if bit_compare_skip_reason:
        bit_compare_value = f"{bit_compare_status} [{bit_compare_skip_reason}]"

    control_norms = (
        f"{control_tarball} (cached for reuse)"
        if control_status != 'failed'
        else "(not produced — control failed)"
    )
    lines = [
        "=" * 70,
        "CI SUMMARY",
        "=" * 70,
        _summary_line("control branch", f"{control_branch}  [{annotation}]"),
        _summary_line("control Build", control_build_status),
        _summary_line("control Test", control_test_status),
        _summary_line("test branch", test_branch),
        _summary_line("test Build", test_build_status),
        _summary_line("test Test", test_test_status),
        _summary_line("bit-comparison", bit_compare_value),
        _summary_line("bit-comparison result", final_status),
        _summary_line("report", report_path),
        _summary_line("control NORMS", control_norms),
    ]
    for k in timing_keys:
        if k in timings:
            lines.append(_summary_line(k, format_duration(timings[k])))
    lines.append(_summary_line("total", format_duration(total)))
    lines.append("=" * 70)
    return lines
