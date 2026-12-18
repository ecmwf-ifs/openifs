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
"""Unit and workflow tests for OpenIFS layered CI configurations.

Covers:
  (1) Legacy parity for host/docker x {48r1, 49r1} against e7aec5d fixtures.
  (2) Schema validation (required keys, unknown keys, quoted booleans,
      accepted legacy forms: integer compiler/image version, null test_branch).
  (3) 5-layer merge precedence and per-branch extra-flags inheritance.
  (4) Standalone -c backward compatibility and legacy preset-name mapping.
  (5) Numeric cycle fallback and error handling.
  (6) path_within_dir cleanup guard and malformed-quote handling.
  (7) Workflow 'Render CI config' execution (layered + single expansion).
  (8) '--print-config' dry-run smoke test with subprocess audit hook and
      filesystem-diff check.
  (9) Legacy-head regression (preset, pre-preset, and mixed-layout snapshots).

All tests read only the working tree and committed snapshots under
``scripts/ci/tests/fixtures/``; no test invokes git or accesses the network.
"""

import ast
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest
from unittest import mock

import yaml


TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
CI_ROOT = os.path.normpath(os.path.join(TESTS_DIR, ".."))
SCRIPTS_DIR = os.path.normpath(os.path.join(CI_ROOT, ".."))
REPO_ROOT = os.path.normpath(os.path.join(SCRIPTS_DIR, ".."))
SHARED_DIR = os.path.join(SCRIPTS_DIR, "shared")
FIXTURES_DIR = os.path.join(TESTS_DIR, "fixtures")
HEADS_DIR = os.path.join(FIXTURES_DIR, "heads")
RENDERED_DIR = os.path.join(FIXTURES_DIR, "rendered")
WORKFLOWS_DIR = os.path.join(REPO_ROOT, ".github", "workflows")

if SHARED_DIR not in sys.path:
    sys.path.insert(0, SHARED_DIR)

import ci_lib  # noqa: E402
import read_yml_config  # noqa: E402
import shared_helpers  # noqa: E402


def _load_module_from_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load module {name} from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


HOST_DRIVER_PATH = os.path.join(CI_ROOT, "host_ci", "ci-oifs-host.py")
DOCKER_DRIVER_PATH = os.path.join(CI_ROOT, "docker_ci", "ci-oifs-docker.py")
HOST_DRIVER = _load_module_from_path("ci_oifs_host_test_mod", HOST_DRIVER_PATH)
DOCKER_DRIVER = _load_module_from_path("ci_oifs_docker_test_mod", DOCKER_DRIVER_PATH)

DRIVER_PATHS = {
    "host": HOST_DRIVER_PATH,
    "docker": DOCKER_DRIVER_PATH,
}
DRIVER_MODULES = {
    "host": HOST_DRIVER,
    "docker": DOCKER_DRIVER,
}

# Driver code defaults for optional keys read via config.get(key, default).
DRIVER_CODE_DEFAULTS = {
    "host": {
        "clone_openifs_control": True,
        "force_reclone": False,
        "reuse_control_if_present": False,
        "cleanup_control_build": False,
        "openifs_test_extra_flags": "",
        "control_openifs_test_extra_flags": "",
        "test_openifs_test_extra_flags": "",
    },
    "docker": {
        "clone_openifs_control": True,
        "force_reclone": False,
        "force_rebuild": False,
        "use_local_inidata_cache": False,
        "local_inidata_cache_dir": "",
        "remove_existing_container_before_run": True,
        "remove_test_container": True,
        "reuse_control_if_present": False,
        "cleanup_control_build": False,
        "prune_docker_build_cache": False,
        "openifs_test_extra_flags": "",
        "control_openifs_test_extra_flags": "",
        "test_openifs_test_extra_flags": "",
    },
}

# Independent literal schema expectations derived from what the host/docker
# drivers, ci_lib, shared_helpers, and docker_lib actually read (NOT taken
# from ci_lib.REQUIRED_KEYS / ci_lib.BOOLEAN_KEYS, so dropping a key from the
# schema breaks the test suite).
EXPECTED_REQUIRED_KEYS = {
    "host": [
        "openifs_version",
        "openifs_repo_url",
        "control_branch",
        "test_branch",
        "compiler_version",
        "openifs_build_host_dir",
        "ci_reports",
        "control_saved_norms_dir",
    ],
    "docker": [
        "openifs_version",
        "openifs_repo_url",
        "control_branch",
        "test_branch",
        "base_docker_image",
        "docker_template",
        "openifs_build_docker_dir",
        "ci_reports",
        "control_saved_norms_dir",
    ],
}

EXPECTED_BOOLEAN_KEYS = {
    "host": [
        "clone_openifs_control",
        "force_reclone",
        "reuse_control_if_present",
        "cleanup_control_build",
    ],
    "docker": [
        "clone_openifs_control",
        "force_reclone",
        "reuse_control_if_present",
        "cleanup_control_build",
        "force_rebuild",
        "skip_url_validation",
        "use_local_inidata_cache",
        "remove_existing_container_before_run",
        "remove_test_container",
        "prune_docker_build_cache",
        "include_openifs_data_downloads",
    ],
}

# Fixed fake environment inputs matching scripts/ci/tests/fixtures/rendered/SOURCE.txt.
FAKE_GH_REPO = "org/repo"
FAKE_CONTROL_BRANCH = "pr-base"
FAKE_GH_WORKSPACE = "/fake/workspace"
FAKE_REPORTS_DIR = "/fake/work/ci_reports"
FAKE_NORMS_DIR = "/fake/work/control_saved_norms"
FAKE_MATRIX_GCC = "13"
WORK_DIR_SENTINEL = "/fake/work"

# Pinned workflow overrides added on top of the ab39ccd inline render in pre-preset mode.
PRE_PRESET_EXTRA_SWITCHES = {
    "host": {
        "cleanup_control_build": True,
    },
    "docker": {
        "clone_openifs_control": True,
        "use_local_inidata_cache": False,
        "remove_test_container": True,
        "cleanup_control_build": True,
        "prune_docker_build_cache": True,
    },
}


def _load_workflow_steps(driver):
    wf_path = os.path.join(WORKFLOWS_DIR, f"bit-compare-{driver}.yml")
    with open(wf_path, encoding="utf-8") as f:
        wf = yaml.safe_load(f)
    return wf["jobs"]["ci"]["steps"]


def _get_workflow_step(driver, step_name):
    for step in _load_workflow_steps(driver):
        if step.get("name") == step_name:
            return step
    raise AssertionError(
        f"Workflow step {step_name!r} not found in bit-compare-{driver}.yml"
    )


def _setup_fake_venv(work_dir):
    venv_path = os.path.join(work_dir, "venv")
    if os.path.exists(os.path.join(sys.prefix, "bin", "python")):
        os.symlink(sys.prefix, venv_path)
    else:
        bin_dir = os.path.join(venv_path, "bin")
        os.makedirs(bin_dir, exist_ok=True)
        os.symlink(sys.executable, os.path.join(bin_dir, "python"))
    return venv_path


def _parse_github_env(env_file):
    parsed = {}
    if not os.path.exists(env_file):
        return parsed
    with open(env_file, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if "=" in line:
                k, v = line.split("=", 1)
                parsed[k] = v
    return parsed


def _run_detect_layout_step(driver, workspace, github_env_path):
    step = _get_workflow_step(driver, "Detect CI config layout")
    env = os.environ.copy()
    env["GITHUB_WORKSPACE"] = workspace
    env["GITHUB_ENV"] = github_env_path
    res = subprocess.run(
        ["bash", "-eu"],
        input=step["run"],
        env=env,
        text=True,
        capture_output=True,
    )
    return res, _parse_github_env(github_env_path)


def _run_render_step(
    driver,
    workspace,
    work_dir,
    oifs_version,
    *,
    layout=None,
    reports_dir=FAKE_REPORTS_DIR,
    norms_dir=FAKE_NORMS_DIR,
    gh_workspace=FAKE_GH_WORKSPACE,
    gh_repo=FAKE_GH_REPO,
    control_branch=FAKE_CONTROL_BRANCH,
    matrix_gcc=FAKE_MATRIX_GCC,
    extra_env=None,
):
    step = _get_workflow_step(driver, "Render CI config")
    os.makedirs(work_dir, exist_ok=True)
    if not os.path.lexists(os.path.join(work_dir, "venv")):
        _setup_fake_venv(work_dir)
    env = os.environ.copy()
    env.pop("CI_CONFIG_LAYOUT", None)
    env.update({
        "GITHUB_WORKSPACE": workspace,
        "CI_DIR": os.path.join(workspace, "scripts", "ci", f"{driver}_ci"),
        "WORK_DIR": work_dir,
        "REPORTS_DIR": reports_dir,
        "NORMS_DIR": norms_dir,
        "OIFS_VERSION": oifs_version,
        "CONTROL_BRANCH": control_branch,
        "GH_REPO": gh_repo,
        "GH_WORKSPACE": gh_workspace,
        "MATRIX_GCC": matrix_gcc,
    })
    if layout is not None:
        env["CI_CONFIG_LAYOUT"] = layout
    if extra_env:
        env.update(extra_env)
    res = subprocess.run(
        ["bash", "-eu"],
        input=step["run"],
        env=env,
        text=True,
        capture_output=True,
    )
    out_path = os.path.join(work_dir, f"ci_test_{driver}.yml")
    return res, out_path


def _write_yaml(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        yaml.safe_dump(data, f, sort_keys=False)


def _copy_isolated_layered_workspace(dst_root, *, cycles=("48r1", "49r1")):
    """Build an isolated copy of scripts/ containing only the requested cycle files."""
    shutil.copytree(
        SHARED_DIR,
        os.path.join(dst_root, "scripts", "shared"),
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo"),
    )
    ci_dst = os.path.join(dst_root, "scripts", "ci")
    os.makedirs(os.path.join(ci_dst, "config", "cycles"), exist_ok=True)
    shutil.copyfile(
        os.path.join(CI_ROOT, "config", "defaults.yml"),
        os.path.join(ci_dst, "config", "defaults.yml"),
    )
    for cycle in cycles:
        shutil.copyfile(
            os.path.join(CI_ROOT, "config", "cycles", f"{cycle}.yml"),
            os.path.join(ci_dst, "config", "cycles", f"{cycle}.yml"),
        )
    for driver in ("host", "docker"):
        os.makedirs(os.path.join(ci_dst, f"{driver}_ci", "config"), exist_ok=True)
        shutil.copyfile(
            os.path.join(CI_ROOT, f"{driver}_ci", "config", "defaults.yml"),
            os.path.join(ci_dst, f"{driver}_ci", "config", "defaults.yml"),
        )


def _minimal_standalone_config(driver):
    if driver == "host":
        return {
            "openifs_version": "49r1",
            "openifs_repo_url": "https://github.com/ecmwf-ifs/openifs.git",
            "control_branch": "main",
            "test_branch": "",
            "compiler_version": "14",
            "openifs_build_host_dir": "/tmp/oifs_host_test",
            "ci_reports": "/tmp/oifs_host_test/ci_reports",
            "control_saved_norms_dir": "/tmp/oifs_host_test/norms",
        }
    return {
        "openifs_version": "49r1",
        "openifs_repo_url": "https://github.com/ecmwf-ifs/openifs.git",
        "control_branch": "main",
        "test_branch": "",
        "base_docker_image": "14",
        "docker_template": "./Dockerfile.ci",
        "openifs_build_docker_dir": "/tmp/oifs_docker_test",
        "ci_reports": "/tmp/oifs_docker_test/ci_reports",
        "control_saved_norms_dir": "/tmp/oifs_docker_test/norms",
    }


def _snapshot_tree(root):
    """Return a dict mapping relative paths under ``root`` to ('dir',) or ('file', bytes)."""
    entries = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        filenames.sort()
        rel_dir = os.path.relpath(dirpath, root)
        if rel_dir != ".":
            entries[rel_dir] = ("dir",)
        for fname in filenames:
            full = os.path.join(dirpath, fname)
            rel = os.path.relpath(full, root)
            with open(full, "rb") as f:
                entries[rel] = ("file", f.read())
    return entries


# ---------------------------------------------------------------------------
# (1) Legacy parity
# ---------------------------------------------------------------------------

class TestLegacyParity(unittest.TestCase):
    """Layered configs must match the e7aec5d legacy fixtures key by key."""

    def test_layered_matches_legacy_fixtures_key_by_key(self):
        for driver in ("host", "docker"):
            for cycle in ("48r1", "49r1"):
                with self.subTest(driver=driver, cycle=cycle):
                    fixture_path = os.path.join(
                        FIXTURES_DIR, f"legacy_{driver}_{cycle}.yml"
                    )
                    self.assertTrue(
                        os.path.isfile(fixture_path),
                        f"Missing legacy fixture: {fixture_path}",
                    )
                    expected_expanded = read_yml_config.main(fixture_path)
                    with open(fixture_path, encoding="utf-8") as f:
                        expected_raw = yaml.safe_load(f) or {}

                    actual_expanded = ci_lib.load_ci_config(
                        driver, cycle=cycle, expand=True
                    )
                    actual_raw = ci_lib.load_ci_config(
                        driver, cycle=cycle, expand=False
                    )

                    # host:/docker: sub-dicts must be stripped from flat output.
                    self.assertNotIn("host", actual_expanded)
                    self.assertNotIn("docker", actual_expanded)

                    # Every key present in the fixture must match in value and exact type.
                    for key, exp_val in expected_expanded.items():
                        self.assertIn(key, actual_expanded, f"Missing key {key!r}")
                        self.assertEqual(actual_expanded[key], exp_val, f"Key {key!r}")
                        self.assertIs(
                            type(actual_expanded[key]),
                            type(exp_val),
                            f"Type mismatch for key {key!r}",
                        )

                    # Any key absent from the fixture must equal the driver's code default.
                    for key in set(actual_expanded) - set(expected_expanded):
                        self.assertIn(
                            key,
                            DRIVER_CODE_DEFAULTS[driver],
                            f"Extra key {key!r} has no documented code default",
                        )
                        self.assertEqual(
                            actual_expanded[key],
                            DRIVER_CODE_DEFAULTS[driver][key],
                            f"Extra key {key!r} differs from driver code default",
                        )

                    # Exact parity: no extra or missing keys at all.
                    self.assertEqual(actual_expanded, expected_expanded)
                    self.assertEqual(actual_raw, expected_raw)

    def test_preserved_preset_differences(self):
        d48 = ci_lib.load_ci_config("docker", cycle="48r1", expand=False)
        d49 = ci_lib.load_ci_config("docker", cycle="49r1", expand=False)
        self.assertEqual(d48["base_docker_image"], "12")
        self.assertIs(d48["force_rebuild"], False)
        self.assertNotIn("use_local_inidata_cache", d48)
        self.assertEqual(d49["base_docker_image"], "14")
        self.assertIs(d49["force_rebuild"], True)
        self.assertIs(d49["use_local_inidata_cache"], False)
        self.assertEqual(d49["local_inidata_cache_dir"], "")

    def test_50r1_parity_with_cy50r1_preset_and_host_config(self):
        preset_path = os.path.join(
            HEADS_DIR,
            "cy50r1-3fc19c7",
            "scripts",
            "ci",
            "docker_ci",
            "config",
            "ci_test_docker_50r1.yml",
        )
        self.assertTrue(os.path.isfile(preset_path), f"Missing preset: {preset_path}")
        expected_expanded = read_yml_config.main(preset_path)
        with open(preset_path, encoding="utf-8") as f:
            expected_raw = yaml.safe_load(f) or {}

        docker_expanded = ci_lib.load_ci_config("docker", cycle="50r1", expand=True)
        docker_raw = ci_lib.load_ci_config("docker", cycle="50r1", expand=False)

        self.assertNotIn("host", docker_expanded)
        self.assertNotIn("docker", docker_expanded)

        # Deliberate differences from the CY50R1 Docker preset:
        # - 50r1 builds with --clean, like 48r1 and 49r1.
        # - While main is still 49r1, the control is built with the 49r1 flags.
        deliberate_changes = {
            "openifs_test_extra_flags": (
                "-j 4 --ninja --without-double-precision "
                "--cmake=BUILD_ifsbench=OFF --clean"
            ),
            "control_openifs_test_extra_flags": (
                "-j 4 --without-single-precision "
                "--cmake=BUILD_ifsbench=OFF --clean"
            ),
        }
        for key, value in deliberate_changes.items():
            self.assertEqual(docker_raw[key], value, f"Deliberate key {key!r}")
            self.assertEqual(docker_expanded[key], value, f"Deliberate key {key!r}")

        for key, exp_val in expected_expanded.items():
            if key in deliberate_changes:
                continue
            self.assertIn(key, docker_expanded, f"Missing key {key!r}")
            self.assertEqual(docker_expanded[key], exp_val, f"Key {key!r}")
            self.assertIs(
                type(docker_expanded[key]),
                type(exp_val),
                f"Type mismatch for key {key!r}",
            )
            self.assertEqual(docker_raw[key], expected_raw[key], f"Raw key {key!r}")

        # Keys absent from the CY50R1 preset must equal the Docker driver code defaults.
        for key in set(docker_expanded) - set(expected_expanded) - set(deliberate_changes):
            self.assertIn(
                key,
                DRIVER_CODE_DEFAULTS["docker"],
                f"Extra key {key!r} has no documented code default",
            )
            self.assertEqual(
                docker_expanded[key],
                DRIVER_CODE_DEFAULTS["docker"][key],
                f"Extra key {key!r} differs from driver code default",
            )
            self.assertEqual(
                docker_raw[key],
                DRIVER_CODE_DEFAULTS["docker"][key],
                f"Raw extra key {key!r} differs from driver code default",
            )

        # Host 50r1 shares version, control_branch, and flags, without test_stack_kib.
        host_50r1 = ci_lib.load_ci_config("host", cycle="50r1", expand=False)
        self.assertNotIn("host", host_50r1)
        self.assertNotIn("docker", host_50r1)
        self.assertEqual(host_50r1["openifs_version"], "50r1")
        self.assertEqual(host_50r1["control_branch"], "main")
        for key in deliberate_changes:
            self.assertEqual(host_50r1[key], docker_raw[key], f"Host key {key!r}")
        self.assertNotIn("test_stack_kib", host_50r1)

    def test_docker_50r1_test_stack_kib_wraps_test_command_only(self):
        cfg_50 = ci_lib.load_ci_config("docker", cycle="50r1")
        for label in ("control", "test"):
            with self.subTest(label=label):
                cb_cmd, t_cmd = DOCKER_DRIVER._build_stage_commands(cfg_50, label)
                self.assertTrue(
                    t_cmd.startswith("ulimit -Ss 65536 && {"),
                    f"Unexpected {label} test command: {t_cmd}",
                )
                self.assertTrue(t_cmd.endswith("; }"))
                self.assertNotIn("ulimit -Ss", cb_cmd)

        cfg_49 = ci_lib.load_ci_config("docker", cycle="49r1")
        for label in ("control", "test"):
            with self.subTest(cycle="49r1", label=label):
                cb_cmd, t_cmd = DOCKER_DRIVER._build_stage_commands(cfg_49, label)
                self.assertNotIn("ulimit -Ss", cb_cmd)
                self.assertNotIn("ulimit -Ss", t_cmd)

        for bad_val in (0, -1, "65536", True, False, None):
            with self.subTest(bad_test_stack_kib=bad_val):
                bad_cfg = dict(cfg_50, test_stack_kib=bad_val)
                with self.assertRaises(ValueError):
                    DOCKER_DRIVER._build_stage_commands(bad_cfg, "test")


# ---------------------------------------------------------------------------
# (2) Schema validation
# ---------------------------------------------------------------------------

class TestSchemaValidation(unittest.TestCase):
    """Required keys, unknown keys, boolean type checks, and legacy forms."""

    def test_missing_required_keys_fail_in_standalone_and_layered_modes(self):
        # Schema must match the independent literal required-key lists.
        self.assertEqual(
            set(ci_lib.REQUIRED_KEYS.keys()),
            set(EXPECTED_REQUIRED_KEYS.keys()),
        )
        for driver, expected_keys in EXPECTED_REQUIRED_KEYS.items():
            self.assertEqual(
                ci_lib.REQUIRED_KEYS[driver],
                frozenset(expected_keys),
                f"ci_lib.REQUIRED_KEYS[{driver!r}] does not match expected keys",
            )

        for driver, expected_keys in EXPECTED_REQUIRED_KEYS.items():
            base_standalone = _minimal_standalone_config(driver)
            for req_key in expected_keys:
                with self.subTest(mode="standalone", driver=driver, key=req_key):
                    with tempfile.TemporaryDirectory() as tmp:
                        cfg = dict(base_standalone)
                        del cfg[req_key]
                        path = os.path.join(tmp, "missing.yml")
                        _write_yaml(path, cfg)
                        with self.assertRaises(ValueError) as ctx:
                            ci_lib.load_ci_config(driver, config_path=path)
                        self.assertIn(req_key, str(ctx.exception))

                with self.subTest(mode="layered", driver=driver, key=req_key):
                    with tempfile.TemporaryDirectory() as tmp:
                        _copy_isolated_layered_workspace(tmp)
                        ci_root = os.path.join(tmp, "scripts", "ci")
                        # Strip req_key from every layer where it might live.
                        for rel in (
                            os.path.join("config", "defaults.yml"),
                            os.path.join(f"{driver}_ci", "config", "defaults.yml"),
                            os.path.join("config", "cycles", "49r1.yml"),
                        ):
                            fpath = os.path.join(ci_root, rel)
                            with open(fpath, encoding="utf-8") as f:
                                data = yaml.safe_load(f) or {}
                            data.pop(req_key, None)
                            if isinstance(data.get(driver), dict):
                                data[driver].pop(req_key, None)
                            _write_yaml(fpath, data)
                        with self.assertRaises(ValueError) as ctx:
                            ci_lib.load_ci_config(
                                driver, cycle="49r1", ci_root=ci_root
                            )
                        self.assertIn(req_key, str(ctx.exception))

    def test_neither_cycle_nor_config_raises(self):
        for driver in ("host", "docker"):
            with self.assertRaises(ValueError):
                ci_lib.load_ci_config(driver)

    def test_unknown_keys_error_in_layered_warn_in_standalone(self):
        for driver in ("host", "docker"):
            with tempfile.TemporaryDirectory() as tmp:
                override_path = os.path.join(tmp, "override.yml")
                _write_yaml(override_path, {"typo_flag_xyz": True})
                with self.subTest(mode="layered", driver=driver):
                    with self.assertRaises(ValueError) as ctx:
                        ci_lib.load_ci_config(
                            driver, cycle="49r1", config_path=override_path
                        )
                    self.assertIn("typo_flag_xyz", str(ctx.exception))
                    self.assertIn(override_path, str(ctx.exception))

                standalone = _minimal_standalone_config(driver)
                standalone["personal_extra_key"] = "keep-me"
                standalone_path = os.path.join(tmp, "standalone.yml")
                _write_yaml(standalone_path, standalone)
                with self.subTest(mode="standalone", driver=driver):
                    with self.assertLogs("ci_lib", level="WARNING") as logs:
                        cfg = ci_lib.load_ci_config(
                            driver, config_path=standalone_path
                        )
                    self.assertEqual(cfg["personal_extra_key"], "keep-me")
                    joined = "\n".join(logs.output)
                    self.assertIn("personal_extra_key", joined)
                    self.assertIn(standalone_path, joined)

    def test_quoted_booleans_rejected_for_every_switch_in_both_modes(self):
        # Schema must match the independent literal operational-switch lists.
        expected_all_booleans = frozenset().union(*EXPECTED_BOOLEAN_KEYS.values())
        self.assertEqual(
            ci_lib.BOOLEAN_KEYS,
            expected_all_booleans,
            "ci_lib.BOOLEAN_KEYS does not match expected operational switches",
        )
        for driver, expected_switches in EXPECTED_BOOLEAN_KEYS.items():
            self.assertEqual(
                ci_lib.BOOLEAN_KEYS & ci_lib.KNOWN_KEYS[driver],
                frozenset(expected_switches),
                f"Known boolean switches for {driver!r} do not match expected switches",
            )

        for driver, expected_switches in EXPECTED_BOOLEAN_KEYS.items():
            for key in expected_switches:
                for bad_value in ("False", "True"):
                    with self.subTest(driver=driver, key=key, bad_value=bad_value):
                        with tempfile.TemporaryDirectory() as tmp:
                            # Layered mode (override file)
                            override_path = os.path.join(tmp, "bad_override.yml")
                            _write_yaml(override_path, {key: bad_value})
                            with self.assertRaises(ValueError) as ctx:
                                ci_lib.load_ci_config(
                                    driver, cycle="49r1", config_path=override_path
                                )
                            msg = str(ctx.exception)
                            self.assertIn(key, msg)
                            self.assertIn(override_path, msg)

                            # Standalone mode
                            standalone = _minimal_standalone_config(driver)
                            standalone[key] = bad_value
                            standalone_path = os.path.join(tmp, "bad_standalone.yml")
                            _write_yaml(standalone_path, standalone)
                            with self.assertRaises(ValueError) as ctx:
                                ci_lib.load_ci_config(
                                    driver, config_path=standalone_path
                                )
                            msg = str(ctx.exception)
                            self.assertIn(key, msg)
                            self.assertIn(standalone_path, msg)

    def test_driver_cli_rejects_quoted_boolean_before_creating_work_dir(self):
        for driver in ("host", "docker"):
            build_key = f"openifs_build_{driver}_dir"
            for mode in ("layered", "standalone"):
                with self.subTest(driver=driver, mode=mode):
                    with tempfile.TemporaryDirectory() as tmp:
                        build_dir = os.path.join(tmp, "must_not_be_created")
                        if mode == "layered":
                            cfg_path = os.path.join(tmp, "bad.yml")
                            _write_yaml(
                                cfg_path,
                                {
                                    build_key: build_dir,
                                    "cleanup_control_build": "False",
                                },
                            )
                            cmd = [
                                sys.executable,
                                DRIVER_PATHS[driver],
                                "--cycle",
                                "49r1",
                                "-c",
                                cfg_path,
                            ]
                        else:
                            cfg = _minimal_standalone_config(driver)
                            cfg[build_key] = build_dir
                            cfg["cleanup_control_build"] = "False"
                            cfg_path = os.path.join(tmp, "bad_standalone.yml")
                            _write_yaml(cfg_path, cfg)
                            cmd = [
                                sys.executable,
                                DRIVER_PATHS[driver],
                                "-c",
                                cfg_path,
                            ]
                        res = subprocess.run(cmd, capture_output=True, text=True)
                        self.assertEqual(res.returncode, 1)
                        self.assertIn("cleanup_control_build", res.stderr)
                        self.assertIn(cfg_path, res.stderr)
                        self.assertFalse(
                            os.path.exists(build_dir),
                            f"Driver created {build_dir} despite validation failure",
                        )

    def test_accepted_legacy_forms_int_version_and_null_test_branch(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Host: compiler_version: 14 (int) and test_branch: null in both modes
            host_override = os.path.join(tmp, "host_override.yml")
            _write_yaml(host_override, {"compiler_version": 14, "test_branch": None})
            host_standalone = os.path.join(tmp, "host_standalone.yml")
            hs = _minimal_standalone_config("host")
            hs["compiler_version"] = 14
            hs["test_branch"] = None
            _write_yaml(host_standalone, hs)

            for label, cfg in (
                ("host-layered", ci_lib.load_ci_config("host", cycle="49r1", config_path=host_override)),
                ("host-standalone", ci_lib.load_ci_config("host", config_path=host_standalone)),
            ):
                with self.subTest(case=label):
                    self.assertIs(type(cfg["compiler_version"]), int)
                    self.assertEqual(cfg["compiler_version"], 14)
                    self.assertEqual(HOST_DRIVER._control_cache_key(cfg), "gcc14")
                    self.assertIsNone(cfg["test_branch"])
                    kind, path = shared_helpers.resolve_openifs_source(
                        cfg["test_branch"], HOST_DRIVER_PATH
                    )
                    self.assertEqual(kind, "auto")
                    self.assertEqual(os.path.realpath(path), os.path.realpath(REPO_ROOT))

            # Docker: base_docker_image: 14 (int) and test_branch: null in both modes
            docker_override = os.path.join(tmp, "docker_override.yml")
            _write_yaml(docker_override, {"base_docker_image": 14, "test_branch": None})
            docker_standalone = os.path.join(tmp, "docker_standalone.yml")
            ds = _minimal_standalone_config("docker")
            ds["base_docker_image"] = 14
            ds["test_branch"] = None
            _write_yaml(docker_standalone, ds)

            for label, cfg in (
                ("docker-layered", ci_lib.load_ci_config("docker", cycle="49r1", config_path=docker_override)),
                ("docker-standalone", ci_lib.load_ci_config("docker", config_path=docker_standalone)),
            ):
                with self.subTest(case=label):
                    self.assertIs(type(cfg["base_docker_image"]), int)
                    self.assertEqual(cfg["base_docker_image"], 14)
                    self.assertEqual(DOCKER_DRIVER._control_cache_key(cfg), "gcc14")
                    self.assertIsNone(cfg["test_branch"])
                    kind, path = shared_helpers.resolve_openifs_source(
                        cfg["test_branch"], DOCKER_DRIVER_PATH
                    )
                    self.assertEqual(kind, "auto")
                    self.assertEqual(os.path.realpath(path), os.path.realpath(REPO_ROOT))


# ---------------------------------------------------------------------------
# (3) 5-layer precedence and extra-flags inheritance
# ---------------------------------------------------------------------------

class TestLayeredPrecedenceAndFlags(unittest.TestCase):
    """5-layer merge precedence and control/test extra-flag inheritance."""

    def test_five_layer_precedence(self):
        for driver in ("host", "docker"):
            with self.subTest(driver=driver), tempfile.TemporaryDirectory() as tmp:
                ci_root = os.path.join(tmp, "ci")
                # Layer 1: shared defaults
                layer1 = os.path.join(ci_root, "config", "defaults.yml")
                _write_yaml(
                    layer1,
                    {
                        "openifs_repo_url": "https://example.invalid/l1.git",
                        "control_branch": "branch-l1",
                        "test_branch": "test-l1",
                        "ci_reports": "/l1/reports",
                        "control_saved_norms_dir": "/l1/norms",
                        "openifs_test_extra_flags": "--from-l1",
                        "cleanup_control_build": False,
                        "force_reclone": True,
                    },
                )
                # Layer 2: driver defaults
                layer2 = os.path.join(ci_root, f"{driver}_ci", "config", "defaults.yml")
                l2_data = {
                    "control_branch": "branch-l2",
                    "test_branch": "test-l2",
                    "ci_reports": "/l2/reports",
                    "openifs_test_extra_flags": "--from-l2",
                }
                if driver == "host":
                    l2_data.update({
                        "compiler_version": "12",
                        "openifs_build_host_dir": "/l2/work",
                    })
                else:
                    l2_data.update({
                        "base_docker_image": "12",
                        "docker_template": "./Dockerfile.ci",
                        "openifs_build_docker_dir": "/l2/work",
                        "force_rebuild": False,
                    })
                _write_yaml(layer2, l2_data)

                # Layer 3: cycle file (top-level + driver sub-block; other driver ignored)
                layer3 = os.path.join(ci_root, "config", "cycles", "49r1.yml")
                _write_yaml(
                    layer3,
                    {
                        "openifs_version": "49r1",
                        "control_branch": "branch-l3-top",
                        "test_branch": "test-l3-top",
                        "openifs_test_extra_flags": "--from-l3-top",
                        "host": {
                            "compiler_version": "13",
                            "openifs_test_extra_flags": "--from-l3-host",
                        },
                        "docker": {
                            "base_docker_image": "13",
                            "force_rebuild": True,
                            "openifs_test_extra_flags": "--from-l3-docker",
                        },
                    },
                )

                # Layer 4: -c override file
                layer4 = os.path.join(tmp, "local_override.yml")
                _write_yaml(
                    layer4,
                    {
                        "control_branch": "branch-l4",
                        "test_branch": "test-l4",
                    },
                )

                # Layer 5: programmatic overrides
                layer5 = {
                    "control_branch": "branch-l5",
                    "cleanup_control_build": True,
                }

                cfg, sources = ci_lib.load_ci_config_with_sources(
                    driver,
                    cycle="49r1",
                    config_path=layer4,
                    overrides=layer5,
                    expand=False,
                    ci_root=ci_root,
                )

                self.assertEqual(
                    sources,
                    [layer1, layer2, layer3, os.path.abspath(layer4), "<overrides>"],
                )
                self.assertNotIn("host", cfg)
                self.assertNotIn("docker", cfg)

                # Layer 1 kept when untouched above
                self.assertEqual(cfg["openifs_repo_url"], "https://example.invalid/l1.git")
                self.assertEqual(cfg["control_saved_norms_dir"], "/l1/norms")
                self.assertIs(cfg["force_reclone"], True)
                # Layer 2 beats layer 1
                self.assertEqual(cfg["ci_reports"], "/l2/reports")
                # Layer 3 driver sub-block beats layer 3 top-level and layer 2
                self.assertEqual(cfg["openifs_test_extra_flags"], f"--from-l3-{driver}")
                if driver == "host":
                    self.assertEqual(cfg["compiler_version"], "13")
                    self.assertNotIn("base_docker_image", cfg)
                    self.assertNotIn("force_rebuild", cfg)
                else:
                    self.assertEqual(cfg["base_docker_image"], "13")
                    self.assertIs(cfg["force_rebuild"], True)
                    self.assertNotIn("compiler_version", cfg)
                # Layer 4 beats layer 3
                self.assertEqual(cfg["test_branch"], "test-l4")
                # Layer 5 beats layer 4 and layer 1
                self.assertEqual(cfg["control_branch"], "branch-l5")
                self.assertIs(cfg["cleanup_control_build"], True)

    def test_extra_flags_inheritance_empty_vs_non_empty(self):
        base_flags = "-j 4 --without-single-precision --clean"
        src = "source /tmp/oifs-config.edit_me.sh"

        # Empty or omitted control/test flags inherit openifs_test_extra_flags.
        for control_val in (None, "", "   "):
            cfg = {"openifs_test_extra_flags": base_flags}
            if control_val is not None:
                cfg["control_openifs_test_extra_flags"] = control_val
            cb_ctrl, t_ctrl = ci_lib.build_test_commands(
                cfg, src, "/tmp/b.txt", "/tmp/t.txt", label="control"
            )
            cb_test, t_test = ci_lib.build_test_commands(
                cfg, src, "/tmp/b.txt", "/tmp/t.txt", label="test"
            )
            self.assertIn(f"-cb {base_flags} 2>&1", cb_ctrl)
            self.assertIn(f"-cb {base_flags} 2>&1", cb_test)
            self.assertIn("openifs-test.sh -t 2>&1", t_ctrl)
            self.assertIn("openifs-test.sh -t 2>&1", t_test)

        # Non-empty control_openifs_test_extra_flags overrides control only.
        cfg = {
            "openifs_test_extra_flags": base_flags,
            "control_openifs_test_extra_flags": "-j 2 --clean",
            "test_openifs_test_extra_flags": "",
        }
        cb_ctrl, _ = ci_lib.build_test_commands(
            cfg, src, "/tmp/b.txt", "/tmp/t.txt", label="control"
        )
        cb_test, _ = ci_lib.build_test_commands(
            cfg, src, "/tmp/b.txt", "/tmp/t.txt", label="test"
        )
        self.assertIn("-cb -j 2 --clean 2>&1", cb_ctrl)
        self.assertNotIn("--without-single-precision", cb_ctrl)
        self.assertIn(f"-cb {base_flags} 2>&1", cb_test)

        # Non-empty test_openifs_test_extra_flags overrides test only.
        cfg = {
            "openifs_test_extra_flags": base_flags,
            "control_openifs_test_extra_flags": "",
            "test_openifs_test_extra_flags": "-j 8 --ninja",
        }
        cb_ctrl, _ = ci_lib.build_test_commands(
            cfg, src, "/tmp/b.txt", "/tmp/t.txt", label="control"
        )
        cb_test, _ = ci_lib.build_test_commands(
            cfg, src, "/tmp/b.txt", "/tmp/t.txt", label="test"
        )
        self.assertIn(f"-cb {base_flags} 2>&1", cb_ctrl)
        self.assertIn("-cb -j 8 --ninja 2>&1", cb_test)
        self.assertNotIn("--without-single-precision", cb_test)

        # Docker local inidata cache appends --test-data-path only to test stage
        # and respects test_openifs_test_extra_flags when set.
        docker_cfg = dict(
            ci_lib.load_ci_config("docker", cycle="49r1"),
            use_local_inidata_cache=True,
            test_openifs_test_extra_flags="-j 8",
        )
        d_cb_ctrl, _ = DOCKER_DRIVER._build_stage_commands(docker_cfg, "control")
        d_cb_test, _ = DOCKER_DRIVER._build_stage_commands(docker_cfg, "test")
        self.assertNotIn("--test-data-path", d_cb_ctrl)
        self.assertIn(
            f"-cb -j 8 --test-data-path={DOCKER_DRIVER.INCONTAINER_INIDATA_CACHE} 2>&1",
            d_cb_test,
        )


# ---------------------------------------------------------------------------
# (4) Standalone backward compatibility & old-name mapping
# ---------------------------------------------------------------------------

class TestStandaloneAndOldNameMapping(unittest.TestCase):
    """Standalone -c semantics and deprecated legacy preset filename mapping."""

    def test_standalone_omitted_switches_stay_absent(self):
        for driver in ("host", "docker"):
            with self.subTest(driver=driver), tempfile.TemporaryDirectory() as tmp:
                path = os.path.join(tmp, "personal.yml")
                _write_yaml(path, _minimal_standalone_config(driver))
                cfg = ci_lib.load_ci_config(driver, config_path=path)
                for key in (
                    "force_reclone",
                    "cleanup_control_build",
                    "reuse_control_if_present",
                ):
                    self.assertNotIn(
                        key,
                        cfg,
                        f"Standalone mode must not inject default for {key!r}",
                    )
                    self.assertIs(cfg.get(key, False), False)

    def test_standalone_legacy_fixtures_equal_read_yml_config(self):
        for driver in ("host", "docker"):
            for cycle in ("48r1", "49r1"):
                with self.subTest(driver=driver, cycle=cycle):
                    fixture_path = os.path.join(
                        FIXTURES_DIR, f"legacy_{driver}_{cycle}.yml"
                    )
                    self.assertEqual(
                        ci_lib.load_ci_config(driver, config_path=fixture_path),
                        read_yml_config.main(fixture_path),
                    )

    def test_old_name_mapping_numbered_and_unnumbered(self):
        for driver in ("host", "docker"):
            with tempfile.TemporaryDirectory() as tmp:
                # Missing numbered preset -> maps to matching cycle with warning
                missing_49 = os.path.join(tmp, "config", f"ci_test_{driver}_49r1.yml")
                with self.subTest(driver=driver, case="missing-numbered"):
                    with self.assertLogs("ci_lib", level="WARNING") as logs:
                        mapped = ci_lib.load_ci_config(driver, config_path=missing_49)
                    self.assertEqual(mapped, ci_lib.load_ci_config(driver, cycle="49r1"))
                    self.assertIn("--cycle 49r1", "\n".join(logs.output))

                # Missing unnumbered preset -> maps to 48r1 with warning
                missing_unnumbered = os.path.join(tmp, "config", f"ci_test_{driver}.yml")
                with self.subTest(driver=driver, case="missing-unnumbered"):
                    with self.assertLogs("ci_lib", level="WARNING") as logs:
                        mapped = ci_lib.load_ci_config(
                            driver, config_path=missing_unnumbered
                        )
                    self.assertEqual(mapped, ci_lib.load_ci_config(driver, cycle="48r1"))
                    self.assertIn("--cycle 48r1", "\n".join(logs.output))

                # Existing file of the legacy name -> loads standalone (no defaults, no warning)
                for fname in (f"ci_test_{driver}_49r1.yml", f"ci_test_{driver}.yml"):
                    with self.subTest(driver=driver, case=f"existing-{fname}"):
                        existing = os.path.join(tmp, fname)
                        personal = _minimal_standalone_config(driver)
                        personal["control_branch"] = "my-personal-control"
                        _write_yaml(existing, personal)
                        with self.assertNoLogs("ci_lib", level="WARNING"):
                            loaded = ci_lib.load_ci_config(driver, config_path=existing)
                        self.assertEqual(loaded["control_branch"], "my-personal-control")
                        self.assertNotIn("force_reclone", loaded)

                # Arbitrary missing path -> error
                with self.subTest(driver=driver, case="other-missing"):
                    with self.assertRaises(FileNotFoundError):
                        ci_lib.load_ci_config(
                            driver, config_path=os.path.join(tmp, "nope.yml")
                        )

                # Other driver's missing preset name -> error (no cross-driver mapping)
                other = "docker" if driver == "host" else "host"
                with self.subTest(driver=driver, case="other-driver-missing"):
                    with self.assertRaises(FileNotFoundError):
                        ci_lib.load_ci_config(
                            driver,
                            config_path=os.path.join(tmp, f"ci_test_{other}_49r1.yml"),
                        )

                # Explicit --cycle + missing -c with legacy basename -> fails (no mapping)
                with self.subTest(driver=driver, case="explicit-cycle-blocks-mapping"):
                    with self.assertRaises(FileNotFoundError):
                        ci_lib.load_ci_config(
                            driver,
                            cycle="48r1",
                            config_path=missing_49,
                        )
                    with self.assertRaises(FileNotFoundError):
                        ci_lib.load_ci_config(
                            driver,
                            cycle="48r1",
                            config_path=missing_unnumbered,
                        )

    def test_unreadable_parent_dir_raises_permission_error_not_legacy_mapping(self):
        """Non-FileNotFoundError OSErrors must propagate, never trigger legacy mapping."""
        for driver in ("host", "docker"):
            for fname, expected_cycle in (
                (f"ci_test_{driver}_49r1.yml", "49r1"),
                (f"ci_test_{driver}.yml", "48r1"),
            ):
                # Real unreadable parent directory (os.path.exists returns False,
                # whereas open() raises PermissionError). Skipped only if root.
                if hasattr(os, "geteuid") and os.geteuid() != 0:
                    with self.subTest(
                        driver=driver, fname=fname, kind="real-unreadable-parent"
                    ), tempfile.TemporaryDirectory() as tmp:
                        locked_dir = os.path.join(tmp, "locked")
                        os.makedirs(locked_dir)
                        cfg_path = os.path.join(locked_dir, fname)
                        _write_yaml(cfg_path, _minimal_standalone_config(driver))
                        os.chmod(locked_dir, 0o000)
                        try:
                            # Confirm the trap condition: exists() reports False.
                            self.assertFalse(os.path.exists(cfg_path))
                            with self.assertNoLogs("ci_lib", level="WARNING"):
                                with self.assertRaises(PermissionError):
                                    ci_lib.load_ci_config(driver, config_path=cfg_path)
                        finally:
                            os.chmod(locked_dir, 0o700)

                # Unconditional mocked PermissionError (covers root environments too).
                with self.subTest(
                    driver=driver, fname=fname, kind="mocked-permission-error"
                ), tempfile.TemporaryDirectory() as tmp:
                    cfg_path = os.path.join(tmp, fname)
                    with mock.patch.object(
                        ci_lib,
                        "_load_yaml_mapping",
                        side_effect=PermissionError(13, "Permission denied", cfg_path),
                    ):
                        with self.assertNoLogs("ci_lib", level="WARNING"):
                            with self.assertRaises(PermissionError):
                                ci_lib.load_ci_config(driver, config_path=cfg_path)

                # Genuine FileNotFoundError with the same legacy basename still maps.
                with self.subTest(
                    driver=driver, fname=fname, kind="real-file-not-found"
                ), tempfile.TemporaryDirectory() as tmp:
                    missing_path = os.path.join(tmp, "absent", fname)
                    with self.assertLogs("ci_lib", level="WARNING") as logs:
                        mapped = ci_lib.load_ci_config(driver, config_path=missing_path)
                    self.assertEqual(
                        mapped, ci_lib.load_ci_config(driver, cycle=expected_cycle)
                    )
                    self.assertIn(f"--cycle {expected_cycle}", "\n".join(logs.output))

    def test_relative_config_path_resolves_against_caller_cwd(self):
        for driver in ("host", "docker"):
            with self.subTest(driver=driver), tempfile.TemporaryDirectory() as tmp:
                rel_name = os.path.join("subdir", "relative_cfg.yml")
                full_path = os.path.join(tmp, rel_name)
                cfg_data = _minimal_standalone_config(driver)
                cfg_data["control_branch"] = "cwd-resolved-branch"
                _write_yaml(full_path, cfg_data)

                # Direct loader call with cwd=tmp
                old_cwd = os.getcwd()
                try:
                    os.chdir(tmp)
                    loaded, sources = ci_lib.load_ci_config_with_sources(
                        driver, config_path=rel_name
                    )
                finally:
                    os.chdir(old_cwd)
                self.assertEqual(loaded["control_branch"], "cwd-resolved-branch")
                self.assertEqual(
                    os.path.realpath(sources[0]), os.path.realpath(full_path)
                )

                # Driver CLI invoked from tmp (not the script directory)
                res = subprocess.run(
                    [sys.executable, DRIVER_PATHS[driver], "-c", rel_name, "--print-config"],
                    cwd=tmp,
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertIn("cwd-resolved-branch", res.stdout)
                self.assertIn(os.path.realpath(full_path), os.path.realpath(res.stdout))


# ---------------------------------------------------------------------------
# (5) Numeric cycle fallback
# ---------------------------------------------------------------------------

class TestCycleFallback(unittest.TestCase):
    """Numeric <N>r<M>.yml fallback, ignoring non-cycle files, and strict errors."""

    def test_numeric_fallback_ignores_non_cycle_files_and_sorts_numerically(self):
        with tempfile.TemporaryDirectory() as tmp:
            _copy_isolated_layered_workspace(tmp, cycles=("48r1", "49r1"))
            ci_root = os.path.join(tmp, "scripts", "ci")
            cycles_dir = os.path.join(ci_root, "config", "cycles")

            # Add 49r2.yml and 49r10.yml: lexicographically "49r2" > "49r10",
            # numerically (49, 10) > (49, 2). Also add non-cycle files & a dir.
            _write_yaml(
                os.path.join(cycles_dir, "49r2.yml"),
                {
                    "openifs_version": "49r2",
                    "control_branch": "branch-49r2",
                    "openifs_test_extra_flags": "--from-49r2",
                },
            )
            _write_yaml(
                os.path.join(cycles_dir, "49r10.yml"),
                {
                    "openifs_version": "49r10",
                    "control_branch": "branch-49r10",
                    "openifs_test_extra_flags": "--from-49r10",
                },
            )
            # Non-cycle filenames that would win lexicographically over digits.
            _write_yaml(
                os.path.join(cycles_dir, "local.yml"),
                {
                    "openifs_version": "local",
                    "control_branch": "must-be-ignored",
                },
            )
            _write_yaml(
                os.path.join(cycles_dir, "zz_notes.yml"),
                {"openifs_version": "zz", "control_branch": "must-be-ignored"},
            )
            os.makedirs(os.path.join(cycles_dir, "999r9.yml"))

            with self.assertLogs("ci_lib", level="WARNING") as logs:
                cfg, sources = ci_lib.load_ci_config_with_sources(
                    "host",
                    cycle="50r1",
                    allow_cycle_fallback=True,
                    ci_root=ci_root,
                )
            self.assertEqual(cfg["control_branch"], "branch-49r10")
            self.assertEqual(cfg["openifs_test_extra_flags"], "--from-49r10")
            self.assertTrue(sources[2].endswith("49r10.yml"))
            self.assertIn("49r10", "\n".join(logs.output))

    def test_missing_cycle_fails_when_fallback_disabled(self):
        with tempfile.TemporaryDirectory() as tmp:
            _copy_isolated_layered_workspace(tmp, cycles=("48r1", "49r1"))
            ci_root = os.path.join(tmp, "scripts", "ci")
            with self.assertRaises(FileNotFoundError) as ctx:
                ci_lib.load_ci_config(
                    "host",
                    cycle="50r1",
                    allow_cycle_fallback=False,
                    ci_root=ci_root,
                )
            msg = str(ctx.exception)
            self.assertIn("50r1.yml", msg)
            self.assertIn("48r1", msg)
            self.assertIn("49r1", msg)

    def test_fallback_fails_when_no_cycle_files_exist(self):
        with tempfile.TemporaryDirectory() as tmp:
            _copy_isolated_layered_workspace(tmp, cycles=())
            ci_root = os.path.join(tmp, "scripts", "ci")
            # Put only a non-cycle file in cycles/
            _write_yaml(
                os.path.join(ci_root, "config", "cycles", "local.yml"),
                {"openifs_version": "local", "control_branch": "main"},
            )
            with self.assertRaises(FileNotFoundError) as ctx:
                ci_lib.load_ci_config(
                    "host",
                    cycle="50r1",
                    allow_cycle_fallback=True,
                    ci_root=ci_root,
                )
            self.assertIn("no <N>r<M>.yml cycle files", str(ctx.exception))

    def test_invalid_cycle_name_rejected(self):
        for bad in ("../49r1", "sub/49r1", ".", ".."):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    ci_lib.load_ci_config("host", cycle=bad)


# ---------------------------------------------------------------------------
# (6) path_within_dir cleanup guard & malformed-quote handling
# ---------------------------------------------------------------------------

class TestPathGuardAndQuoting(unittest.TestCase):
    """path_within_dir boundary cases and shlex quoting errors."""

    def test_path_within_dir_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            parent = os.path.join(tmp, "build_dir_control")
            child = os.path.join(parent, "nested", "report.txt")
            sibling_prefix = os.path.join(tmp, "build_dir_control_extra", "file.txt")
            outside = os.path.join(tmp, "outside_dir")
            os.makedirs(os.path.dirname(child), exist_ok=True)
            os.makedirs(os.path.dirname(sibling_prefix), exist_ok=True)
            os.makedirs(outside, exist_ok=True)

            # Symlink inside parent pointing outside, and symlink outside pointing inside
            link_escape = os.path.join(parent, "link_out")
            os.symlink(outside, link_escape)
            link_into = os.path.join(outside, "link_in")
            os.symlink(parent, link_into)

            self.assertTrue(ci_lib.path_within_dir(parent, parent))
            self.assertTrue(ci_lib.path_within_dir(child, parent))
            self.assertTrue(ci_lib.path_within_dir(os.path.join(link_into, "f"), parent))

            self.assertFalse(ci_lib.path_within_dir(sibling_prefix, parent))
            self.assertFalse(ci_lib.path_within_dir(tmp, parent))
            self.assertFalse(
                ci_lib.path_within_dir(os.path.join(parent, "..", "outside_dir"), parent)
            )
            self.assertFalse(ci_lib.path_within_dir(link_escape, parent))
            self.assertFalse(ci_lib.path_within_dir("", parent))
            self.assertFalse(ci_lib.path_within_dir(parent, ""))

    def test_host_cleanup_control_build_dir_protects_overlapping_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            ctrl_dir = os.path.join(tmp, "build_dir_control")
            os.makedirs(ctrl_dir)
            protected_inside = os.path.join(ctrl_dir, "ci_reports")
            os.makedirs(protected_inside)

            # Protected path inside build_dir_control -> must NOT delete
            with self.assertLogs(HOST_DRIVER.__name__, level="WARNING"):
                HOST_DRIVER.cleanup_control_build_dir(
                    tmp, protected_paths=(protected_inside,)
                )
            self.assertTrue(os.path.isdir(ctrl_dir))

            # Protected paths outside build_dir_control -> deletes cleanly
            outside = os.path.join(tmp, "ci_reports")
            HOST_DRIVER.cleanup_control_build_dir(tmp, protected_paths=(outside,))
            self.assertFalse(os.path.exists(ctrl_dir))

    def test_malformed_quote_handling_in_build_test_commands(self):
        src = "source /tmp/oifs-config.edit_me.sh"
        cases = [
            ("openifs_test_extra_flags", None, {"openifs_test_extra_flags": '--cmake="unclosed'}),
            (
                "control_openifs_test_extra_flags",
                "control",
                {
                    "openifs_test_extra_flags": "-j 4",
                    "control_openifs_test_extra_flags": "--flag 'unterminated",
                },
            ),
            (
                "test_openifs_test_extra_flags",
                "test",
                {
                    "openifs_test_extra_flags": "-j 4",
                    "test_openifs_test_extra_flags": '--bad="quote',
                },
            ),
        ]
        for key, label, cfg in cases:
            with self.subTest(key=key, label=label):
                with self.assertRaises(ValueError) as ctx:
                    ci_lib.build_test_commands(
                        cfg, src, "/tmp/b.txt", "/tmp/t.txt", label=label
                    )
                self.assertIn(key, str(ctx.exception))

        # Valid quoted flags are parsed and preserved safely.
        cb_cmd, _ = ci_lib.build_test_commands(
            {"openifs_test_extra_flags": '-j 4 --cmake="FOO=bar baz"'},
            src,
            "/tmp/b.txt",
            "/tmp/t.txt",
            label="test",
        )
        self.assertIn("-j 4 '--cmake=FOO=bar baz'", cb_cmd)

        # Drivers exit 1 with a clear error when --print-config sees malformed flags.
        for driver in ("host", "docker"):
            with self.subTest(driver=driver, cli="print-config-bad-quotes"):
                with tempfile.TemporaryDirectory() as tmp:
                    bad_override = os.path.join(tmp, "bad_flags.yml")
                    _write_yaml(bad_override, {"openifs_test_extra_flags": '--bad="unclosed'})
                    res = subprocess.run(
                        [
                            sys.executable,
                            DRIVER_PATHS[driver],
                            "--cycle",
                            "49r1",
                            "-c",
                            bad_override,
                            "--print-config",
                        ],
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(res.returncode, 1)
                    self.assertIn("openifs_test_extra_flags", res.stderr)


# ---------------------------------------------------------------------------
# (7) Workflow rendering (layered mode + single expansion)
# ---------------------------------------------------------------------------

class TestWorkflowRendering(unittest.TestCase):
    """Run real workflow 'Detect CI config layout' and 'Render CI config' scripts."""

    def test_workflow_structure_and_config_test_step(self):
        for driver in ("host", "docker"):
            with self.subTest(driver=driver):
                steps = _load_workflow_steps(driver)
                names = [s.get("name") for s in steps]
                venv_idx = names.index("Set up Python venv")
                test_idx = names.index("Run CI config tests")
                self.assertEqual(
                    test_idx,
                    venv_idx + 1,
                    "Run CI config tests must run immediately after Set up Python venv",
                )
                test_step = steps[test_idx]
                self.assertEqual(
                    test_step.get("if"),
                    "env.CI_CONFIG_LAYOUT == 'layered'",
                )
                self.assertIn('"${WORK_DIR}/venv/bin/python"', test_step["run"])

    def test_workflow_env_bindings_and_referenced_vars(self):
        """Parse both workflows and assert env: bindings and $GITHUB_ENV coverage."""
        expected_render_env = {
            "GH_REPO": "${{ github.repository }}",
            "GH_WORKSPACE": "${{ github.workspace }}",
            "MATRIX_GCC": "${{ matrix.gcc }}",
        }
        expected_prior_github_env = {
            "CI_DIR",
            "WORK_DIR",
            "NORMS_DIR",
            "REPORTS_DIR",
            "CONTROL_BRANCH",
            "OIFS_VERSION",
            "CPU_KEY",
            "CI_CONFIG_LAYOUT",
        }
        github_default_env = {"GITHUB_WORKSPACE", "GITHUB_ENV"}

        def _extract_github_env_exports(run_script):
            return set(
                re.findall(
                    r'echo\s+"([A-Z][A-Z0-9_]*)=[^"]*"\s*>>\s*"?\$GITHUB_ENV"?',
                    run_script,
                )
            )

        def _extract_bash_env_reads(bash_script):
            assigned = set(
                re.findall(r"(?m)^\s*([A-Z][A-Z0-9_]*)=", bash_script)
            )
            referenced = {
                m.group(1) or m.group(2)
                for m in re.finditer(
                    r"\$\{([A-Z][A-Z0-9_]*)\}|\$([A-Z][A-Z0-9_]*)",
                    bash_script,
                )
            }
            return referenced - assigned

        def _is_attr_chain(node, names):
            for name in reversed(names[1:]):
                if not isinstance(node, ast.Attribute) or node.attr != name:
                    return False
                node = node.value
            return isinstance(node, ast.Name) and node.id == names[0]

        def _extract_python_env_reads(py_source):
            tree = ast.parse(py_source)
            keys = set()
            for node in ast.walk(tree):
                if isinstance(node, ast.Subscript) and _is_attr_chain(
                    node.value, ("os", "environ")
                ):
                    self.assertIsInstance(
                        node.slice,
                        ast.Constant,
                        f"Non-literal os.environ subscript: {ast.dump(node)}",
                    )
                    self.assertIsInstance(node.slice.value, str)
                    keys.add(node.slice.value)
                elif isinstance(node, ast.Call) and (
                    _is_attr_chain(node.func, ("os", "environ", "get"))
                    or _is_attr_chain(node.func, ("os", "getenv"))
                ):
                    self.assertTrue(node.args, f"Missing key arg in {ast.dump(node)}")
                    self.assertIsInstance(
                        node.args[0],
                        ast.Constant,
                        f"Non-literal env lookup: {ast.dump(node)}",
                    )
                    self.assertIsInstance(node.args[0].value, str)
                    keys.add(node.args[0].value)
            return keys

        for driver in ("host", "docker"):
            with self.subTest(driver=driver):
                steps = _load_workflow_steps(driver)
                names = [s.get("name") for s in steps]
                detect_idx = names.index("Detect CI config layout")
                render_idx = names.index("Render CI config")
                self.assertLess(detect_idx, render_idx)

                # Environment step binds PR_BASE_REF properly.
                env_step = _get_workflow_step(driver, "Environment")
                self.assertEqual(
                    env_step.get("env"),
                    {"PR_BASE_REF": "${{ github.event.pull_request.base.ref }}"},
                )

                # Collect $GITHUB_ENV exports from steps prior to Detect and prior to Render.
                exported_before_detect = set()
                for s in steps[:detect_idx]:
                    exported_before_detect |= _extract_github_env_exports(
                        s.get("run", "")
                    )

                detect_step = steps[detect_idx]
                detect_env = detect_step.get("env") or {}
                self.assertEqual(
                    detect_env,
                    {},
                    "Detect CI config layout should not need custom env: bindings",
                )
                self.assertNotIn("${{", detect_step["run"])
                detect_exports = _extract_github_env_exports(detect_step["run"])
                self.assertIn("CI_CONFIG_LAYOUT", detect_exports)
                detect_reads = _extract_bash_env_reads(detect_step["run"])
                self.assertTrue(
                    detect_reads
                    <= (exported_before_detect | set(detect_env) | github_default_env),
                    f"Unbound env var(s) read by Detect CI config layout: "
                    f"{detect_reads - (exported_before_detect | set(detect_env) | github_default_env)}",
                )

                exported_before_render = set()
                for s in steps[:render_idx]:
                    exported_before_render |= _extract_github_env_exports(
                        s.get("run", "")
                    )
                self.assertTrue(
                    expected_prior_github_env <= exported_before_render,
                    f"Missing $GITHUB_ENV exports before Render CI config: "
                    f"{expected_prior_github_env - exported_before_render}",
                )

                render_step = steps[render_idx]
                render_env = render_step.get("env")
                self.assertEqual(render_env, expected_render_env)
                self.assertNotIn("${{", render_step["run"])

                # Split Render CI config run: into bash wrapper and Python heredoc.
                heredoc_match = re.search(
                    r"<<'PY'\n(.*?)\nPY\s*$",
                    render_step["run"],
                    flags=re.DOTALL,
                )
                self.assertIsNotNone(
                    heredoc_match,
                    "Expected <<'PY' heredoc in Render CI config",
                )
                bash_part = render_step["run"][: heredoc_match.start()]
                py_part = textwrap.dedent(heredoc_match.group(1))

                bash_reads = _extract_bash_env_reads(bash_part)
                py_reads = _extract_python_env_reads(py_part)
                all_render_reads = bash_reads | py_reads
                self.assertTrue(all_render_reads)

                available_to_render = (
                    set(render_env.keys())
                    | exported_before_render
                    | github_default_env
                )
                unbound = all_render_reads - available_to_render
                self.assertEqual(
                    unbound,
                    set(),
                    f"Render CI config reads unbound env var(s): {sorted(unbound)}",
                )
                # Every key declared in Render CI config env: must be used.
                unused_env = set(render_env.keys()) - all_render_reads
                self.assertEqual(
                    unused_env,
                    set(),
                    f"Render CI config declares unused env var(s): {sorted(unused_env)}",
                )

    def test_layered_workflow_rendering_48r1_49r1_and_synthetic_50r1(self):
        with tempfile.TemporaryDirectory() as tmp:
            workspace = os.path.join(tmp, "ws")
            _copy_isolated_layered_workspace(workspace, cycles=("48r1", "49r1"))

            for driver in ("host", "docker"):
                env_file = os.path.join(tmp, f"github_env_{driver}")
                det_res, det_env = _run_detect_layout_step(driver, workspace, env_file)
                self.assertEqual(det_res.returncode, 0, det_res.stderr)
                self.assertEqual(det_env.get("CI_CONFIG_LAYOUT"), "layered")
                self.assertNotIn("::notice::", det_res.stdout)

                for oifs_version in ("48r1", "49r1", "50r1"):
                    with self.subTest(driver=driver, oifs_version=oifs_version):
                        work_dir = os.path.join(tmp, f"work_{driver}_{oifs_version}")
                        res, out_path = _run_render_step(
                            driver,
                            workspace,
                            work_dir,
                            oifs_version,
                            layout="layered",
                        )
                        self.assertEqual(res.returncode, 0, res.stderr)
                        self.assertTrue(os.path.isfile(out_path))
                        self.assertNotIn("::error::", res.stdout + res.stderr)

                        with open(out_path, encoding="utf-8") as f:
                            rendered = yaml.safe_load(f)

                        self.assertEqual(rendered["openifs_version"], oifs_version)
                        self.assertEqual(
                            rendered["openifs_repo_url"],
                            f"https://github.com/{FAKE_GH_REPO}.git",
                        )
                        self.assertEqual(rendered["control_branch"], FAKE_CONTROL_BRANCH)
                        self.assertEqual(rendered["test_branch"], FAKE_GH_WORKSPACE)
                        self.assertEqual(rendered[f"openifs_build_{driver}_dir"], work_dir)
                        self.assertEqual(rendered["ci_reports"], FAKE_REPORTS_DIR)
                        self.assertEqual(rendered["control_saved_norms_dir"], FAKE_NORMS_DIR)
                        self.assertIs(rendered["clone_openifs_control"], True)
                        self.assertIs(rendered["force_reclone"], True)
                        self.assertIs(rendered["reuse_control_if_present"], True)
                        self.assertIs(rendered["cleanup_control_build"], True)

                        if driver == "host":
                            self.assertEqual(rendered["compiler_version"], FAKE_MATRIX_GCC)
                        else:
                            self.assertEqual(rendered["base_docker_image"], FAKE_MATRIX_GCC)
                            self.assertEqual(rendered["docker_template"], "./Dockerfile.ci")
                            self.assertIs(rendered["include_openifs_data_downloads"], False)
                            self.assertIs(rendered["use_local_inidata_cache"], False)
                            self.assertIs(rendered["remove_test_container"], True)
                            self.assertIs(rendered["prune_docker_build_cache"], True)

                        if oifs_version == "50r1":
                            self.assertIn("::warning::", res.stdout)
                            # Values other than overrides must come from 49r1.yml
                            c49 = ci_lib.load_ci_config(
                                driver,
                                cycle="49r1",
                                expand=False,
                                ci_root=os.path.join(workspace, "scripts", "ci"),
                            )
                            self.assertEqual(
                                rendered["openifs_test_extra_flags"],
                                c49["openifs_test_extra_flags"],
                            )
                            if driver == "docker":
                                self.assertIs(rendered["force_rebuild"], True)
                                self.assertEqual(rendered["local_inidata_cache_dir"], "")
                        else:
                            self.assertNotIn("::warning::", res.stdout)

                        # Loading rendered file via driver loader (expand=True) equals
                        # a single expansion of the layered config with the same overrides.
                        expected_overrides = {
                            "openifs_version": oifs_version,
                            "openifs_repo_url": f"https://github.com/{FAKE_GH_REPO}.git",
                            "control_branch": FAKE_CONTROL_BRANCH,
                            "test_branch": FAKE_GH_WORKSPACE,
                            f"openifs_build_{driver}_dir": work_dir,
                            "ci_reports": FAKE_REPORTS_DIR,
                            "control_saved_norms_dir": FAKE_NORMS_DIR,
                            "clone_openifs_control": True,
                            "force_reclone": True,
                            "reuse_control_if_present": True,
                            "cleanup_control_build": True,
                        }
                        if driver == "host":
                            expected_overrides["compiler_version"] = FAKE_MATRIX_GCC
                        else:
                            expected_overrides.update({
                                "base_docker_image": FAKE_MATRIX_GCC,
                                "docker_template": "./Dockerfile.ci",
                                "include_openifs_data_downloads": False,
                                "use_local_inidata_cache": False,
                                "remove_test_container": True,
                                "prune_docker_build_cache": True,
                            })

                        loaded_from_rendered = ci_lib.load_ci_config(
                            driver, config_path=out_path, expand=True
                        )
                        if oifs_version == "50r1":
                            with self.assertLogs("ci_lib", level="WARNING"):
                                single_pass = ci_lib.load_ci_config(
                                    driver,
                                    cycle=oifs_version,
                                    allow_cycle_fallback=True,
                                    expand=True,
                                    overrides=expected_overrides,
                                    ci_root=os.path.join(workspace, "scripts", "ci"),
                                )
                        else:
                            single_pass = ci_lib.load_ci_config(
                                driver,
                                cycle=oifs_version,
                                allow_cycle_fallback=True,
                                expand=True,
                                overrides=expected_overrides,
                                ci_root=os.path.join(workspace, "scripts", "ci"),
                            )
                        self.assertEqual(loaded_from_rendered, single_pass)

    def test_single_expansion_preserves_literal_dollar_home(self):
        """Render writes unexpanded strings so driver expands exactly once."""
        with tempfile.TemporaryDirectory() as tmp:
            workspace = os.path.join(tmp, "ws")
            _copy_isolated_layered_workspace(workspace, cycles=("48r1", "49r1"))

            # Two distinct probes proving strictly-single expansion:
            # 1) WORK_DIR literally contains "$HOME" in its path name.
            # 2) REPORTS_DIR references "$INJECTED_VAR" whose env value is literally
            #    "$HOME/reports". A single pass yields "$HOME/reports"; a double pass
            #    would re-expand "$HOME" into os.environ["HOME"].
            fake_home = os.path.join(tmp, "fake_home")
            os.makedirs(fake_home)

            for driver in ("host", "docker"):
                with self.subTest(driver=driver):
                    work_dir = os.path.join(tmp, f"work_{driver}_$HOME")
                    reports_val = "$INJECTED_VAR/ci_reports"
                    norms_val = "/fake/$HOME/norms"

                    res, out_path = _run_render_step(
                        driver,
                        workspace,
                        work_dir,
                        "49r1",
                        layout="layered",
                        reports_dir=reports_val,
                        norms_dir=norms_val,
                        extra_env={
                            "HOME": fake_home,
                            "INJECTED_VAR": "$HOME",
                        },
                    )
                    self.assertEqual(res.returncode, 0, res.stderr)

                    # Raw rendered file must NOT have expanded env vars yet.
                    with open(out_path, encoding="utf-8") as f:
                        raw_rendered = yaml.safe_load(f)
                    self.assertEqual(raw_rendered[f"openifs_build_{driver}_dir"], work_dir)
                    self.assertIn("$HOME", raw_rendered[f"openifs_build_{driver}_dir"])
                    self.assertEqual(raw_rendered["ci_reports"], reports_val)
                    self.assertEqual(raw_rendered["control_saved_norms_dir"], norms_val)

                    # Driver loader expands once.
                    with mock.patch.dict(
                        os.environ,
                        {"HOME": fake_home, "INJECTED_VAR": "$HOME"},
                    ):
                        loaded = ci_lib.load_ci_config(
                            driver, config_path=out_path, expand=True
                        )
                        expected_overrides = {
                            "openifs_version": "49r1",
                            "openifs_repo_url": f"https://github.com/{FAKE_GH_REPO}.git",
                            "control_branch": FAKE_CONTROL_BRANCH,
                            "test_branch": FAKE_GH_WORKSPACE,
                            f"openifs_build_{driver}_dir": work_dir,
                            "ci_reports": reports_val,
                            "control_saved_norms_dir": norms_val,
                            "clone_openifs_control": True,
                            "force_reclone": True,
                            "reuse_control_if_present": True,
                            "cleanup_control_build": True,
                        }
                        if driver == "host":
                            expected_overrides["compiler_version"] = FAKE_MATRIX_GCC
                        else:
                            expected_overrides.update({
                                "base_docker_image": FAKE_MATRIX_GCC,
                                "docker_template": "./Dockerfile.ci",
                                "include_openifs_data_downloads": False,
                                "use_local_inidata_cache": False,
                                "remove_test_container": True,
                                "prune_docker_build_cache": True,
                            })
                        single_pass = ci_lib.load_ci_config(
                            driver,
                            cycle="49r1",
                            expand=True,
                            overrides=expected_overrides,
                            ci_root=os.path.join(workspace, "scripts", "ci"),
                        )

                    self.assertEqual(loaded, single_pass)
                    # Single expansion turns "$INJECTED_VAR/ci_reports" -> "$HOME/ci_reports",
                    # NOT "<fake_home>/ci_reports".
                    self.assertEqual(loaded["ci_reports"], "$HOME/ci_reports")
                    # Literal "$HOME" in WORK_DIR / NORMS_DIR expanded once to fake_home.
                    self.assertEqual(
                        loaded[f"openifs_build_{driver}_dir"],
                        work_dir.replace("$HOME", fake_home),
                    )
                    self.assertEqual(
                        loaded["control_saved_norms_dir"],
                        f"/fake/{fake_home}/norms",
                    )


# ---------------------------------------------------------------------------
# (8) --print-config smoke test
# ---------------------------------------------------------------------------

_BLOCKING_AUDIT_SITECUSTOMIZE = textwrap.dedent("""\
    import json, os, sys

    log_path = os.environ.get("CI_PRINT_CONFIG_AUDIT_LOG")
    if log_path:
        def _log(rec):
            with open(log_path, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec) + "\\n")

        def _is_git_version(executable, argv):
            if not isinstance(argv, (list, tuple)) or len(argv) != 2:
                return False
            if os.path.basename(str(argv[0])) != "git" or str(argv[1]) != "version":
                return False
            if executable is not None and os.path.basename(str(executable)) != "git":
                return False
            return True

        _log({"event": "hook_installed"})

        def _hook(event, args):
            if event == "subprocess.Popen" or event.startswith("os.posix_spawn"):
                executable, argv = args[0], args[1]
                argv_out = (
                    [str(a) for a in argv]
                    if isinstance(argv, (list, tuple))
                    else str(argv)
                )
                if _is_git_version(executable, argv):
                    _log({
                        "event": event,
                        "status": "allowed",
                        "executable": str(executable),
                        "argv": argv_out,
                    })
                    return
                _log({
                    "event": event,
                    "status": "blocked",
                    "executable": str(executable),
                    "argv": argv_out,
                })
                raise RuntimeError(
                    f"Blocked unexpected subprocess during --print-config: {event} {argv_out!r}"
                )
            if event == "os.system" or event.startswith(("os.exec", "os.spawn")):
                raw_args = [str(a) for a in args[:2]]
                _log({
                    "event": event,
                    "status": "blocked",
                    "args": raw_args,
                })
                raise RuntimeError(
                    f"Blocked unexpected process call during --print-config: {event} {raw_args!r}"
                )

        sys.addaudithook(_hook)
""")


def _write_blocking_audit_sitecustomize(hook_dir):
    sitecustomize = os.path.join(hook_dir, "sitecustomize.py")
    with open(sitecustomize, "w", encoding="utf-8") as f:
        f.write(_BLOCKING_AUDIT_SITECUSTOMIZE)
    return sitecustomize


class TestPrintConfigSmoke(unittest.TestCase):
    """--print-config must run no subprocess except 'git version' and create no dirs."""

    def test_print_config_child_process_audit_hook_and_filesystem_unchanged(self):
        for driver in ("host", "docker"):
            with self.subTest(driver=driver), tempfile.TemporaryDirectory() as tmp:
                clean_repo = os.path.join(tmp, "repo")
                temp_home = os.path.join(tmp, "home")
                hook_dir = os.path.join(tmp, "hook")
                os.makedirs(temp_home)
                os.makedirs(hook_dir)

                # Clean copy of scripts/ without any pre-existing __pycache__ or .pyc
                shutil.copytree(
                    SCRIPTS_DIR,
                    os.path.join(clean_repo, "scripts"),
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo"),
                )

                # Blocking audit hook installed via sitecustomize.py on PYTHONPATH.
                audit_log = os.path.join(hook_dir, "audit.jsonl")
                _write_blocking_audit_sitecustomize(hook_dir)

                before_repo = _snapshot_tree(clean_repo)
                before_home = _snapshot_tree(temp_home)

                driver_script = os.path.join(
                    clean_repo, "scripts", "ci", f"{driver}_ci", f"ci-oifs-{driver}.py"
                )
                env = os.environ.copy()
                env["HOME"] = temp_home
                env["PYTHONPATH"] = hook_dir
                env["CI_PRINT_CONFIG_AUDIT_LOG"] = audit_log
                env.pop("PYTHONDONTWRITEBYTECODE", None)

                # Run WITHOUT -B so Python writes __pycache__ naturally.
                res = subprocess.run(
                    [sys.executable, driver_script, "--cycle", "49r1", "--print-config"],
                    cwd=clean_repo,
                    env=env,
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(res.returncode, 0, res.stderr)

                # Check output structure
                self.assertIn(f"=== Config sources ({driver}) ===", res.stdout)
                self.assertIn("=== Resolved config ===", res.stdout)
                self.assertIn("=== Derived outputs ===", res.stdout)
                self.assertIn("report filename: resolved at run time", res.stdout)
                self.assertIn("=== openifs-test.sh commands ===", res.stdout)
                self.assertIn("[control] build (-cb):", res.stdout)
                self.assertIn("[test] test (-t):", res.stdout)

                # Verify audit hook ran, blocked nothing, and allowed only 'git version'.
                self.assertTrue(
                    os.path.isfile(audit_log),
                    "Audit hook did not run (sitecustomize.py was not imported)",
                )
                with open(audit_log, encoding="utf-8") as f:
                    events = [json.loads(line) for line in f if line.strip()]
                self.assertTrue(
                    any(e.get("event") == "hook_installed" for e in events),
                    "Audit hook sentinel missing",
                )
                blocked = [e for e in events if e.get("status") == "blocked"]
                self.assertEqual(
                    blocked,
                    [],
                    f"Blocking audit hook caught unexpected launches: {blocked}",
                )
                proc_events = [e for e in events if e.get("event") != "hook_installed"]
                for ev in proc_events:
                    self.assertEqual(
                        ev.get("status"),
                        "allowed",
                        f"Unexpected non-allowed process event: {ev}",
                    )
                    argv = ev["argv"]
                    self.assertIsInstance(argv, list, f"Unexpected argv: {ev}")
                    self.assertEqual(
                        os.path.basename(argv[0]),
                        "git",
                        f"Disallowed command executed during --print-config: {argv}",
                    )
                    self.assertEqual(
                        argv[1:],
                        ["version"],
                        f"Disallowed git subcommand during --print-config: {argv}",
                    )

                # Compare file trees before and after: temp HOME must be completely untouched,
                # and only __pycache__ directories/files may appear under clean_repo.
                after_repo = _snapshot_tree(clean_repo)
                after_home = _snapshot_tree(temp_home)
                self.assertEqual(
                    after_home,
                    before_home,
                    f"--print-config modified temp HOME: {set(after_home) ^ set(before_home)}",
                )

                removed = set(before_repo) - set(after_repo)
                self.assertEqual(removed, set(), f"Unexpectedly removed paths: {removed}")

                modified = {
                    p for p in (set(before_repo) & set(after_repo))
                    if before_repo[p] != after_repo[p]
                }
                self.assertEqual(modified, set(), f"Unexpectedly modified paths: {modified}")

                added = set(after_repo) - set(before_repo)
                non_pycache = [
                    p for p in sorted(added)
                    if "__pycache__" not in p.split(os.sep)
                ]
                self.assertEqual(
                    non_pycache,
                    [],
                    f"--print-config created non-__pycache__ paths: {non_pycache}",
                )

    def test_audit_hook_blocks_unexpected_subprocess_before_execution(self):
        """Self-test the blocking audit hook: disallowed calls fail before running."""
        with tempfile.TemporaryDirectory() as tmp:
            hook_dir = os.path.join(tmp, "hook")
            os.makedirs(hook_dir)
            _write_blocking_audit_sitecustomize(hook_dir)

            def _run_under_hook(code, log_name):
                audit_log = os.path.join(tmp, log_name)
                env = os.environ.copy()
                env["PYTHONPATH"] = hook_dir
                env["CI_PRINT_CONFIG_AUDIT_LOG"] = audit_log
                res = subprocess.run(
                    [sys.executable, "-c", code],
                    env=env,
                    capture_output=True,
                    text=True,
                )
                with open(audit_log, encoding="utf-8") as f:
                    events = [json.loads(line) for line in f if line.strip()]
                return res, events

            # 1) git ls-remote is blocked before execution and logged.
            with self.subTest(case="git-ls-remote-blocked"):
                res, events = _run_under_hook(
                    "import subprocess; subprocess.run(['git', 'ls-remote', 'x'])",
                    "audit_ls_remote.jsonl",
                )
                self.assertNotEqual(res.returncode, 0)
                self.assertIn("Blocked unexpected subprocess", res.stderr)
                blocked = [e for e in events if e.get("status") == "blocked"]
                self.assertEqual(len(blocked), 1)
                self.assertEqual(blocked[0]["event"], "subprocess.Popen")
                self.assertEqual(blocked[0]["argv"], ["git", "ls-remote", "x"])

            # 2) Side-effecting subprocess never executes (marker file not created).
            with self.subTest(case="side-effect-prevented-popen"):
                marker = os.path.join(tmp, "should_not_exist_popen")
                res, events = _run_under_hook(
                    f"import subprocess, sys; subprocess.run([sys.executable, '-c', "
                    f"\"open({marker!r}, 'w').write('ran')\"])",
                    "audit_marker_popen.jsonl",
                )
                self.assertNotEqual(res.returncode, 0)
                self.assertFalse(
                    os.path.exists(marker),
                    "Disallowed subprocess executed despite blocking audit hook",
                )
                blocked = [e for e in events if e.get("status") == "blocked"]
                self.assertEqual(len(blocked), 1)
                self.assertEqual(blocked[0]["event"], "subprocess.Popen")

            # 3) os.system is also blocked before execution.
            with self.subTest(case="side-effect-prevented-os-system"):
                marker = os.path.join(tmp, "should_not_exist_system")
                res, events = _run_under_hook(
                    f"import os; os.system('touch ' + {marker!r})",
                    "audit_marker_system.jsonl",
                )
                self.assertNotEqual(res.returncode, 0)
                self.assertFalse(
                    os.path.exists(marker),
                    "Disallowed os.system executed despite blocking audit hook",
                )
                blocked = [e for e in events if e.get("status") == "blocked"]
                self.assertEqual(len(blocked), 1)
                self.assertEqual(blocked[0]["event"], "os.system")

            # 4) git version is explicitly allowed.
            with self.subTest(case="git-version-allowed"):
                res, events = _run_under_hook(
                    "import subprocess; subprocess.run(['git', 'version'], check=True, capture_output=True)",
                    "audit_git_version.jsonl",
                )
                self.assertEqual(res.returncode, 0, res.stderr)
                blocked = [e for e in events if e.get("status") == "blocked"]
                self.assertEqual(blocked, [])
                allowed = [e for e in events if e.get("status") == "allowed"]
                self.assertTrue(allowed)
                self.assertEqual(allowed[0]["argv"], ["git", "version"])


# ---------------------------------------------------------------------------
# (9) Legacy-head regression
# ---------------------------------------------------------------------------

class TestLegacyHeadRegression(unittest.TestCase):
    """Workflow fallback for preset, pre-preset, and mixed-layout PR heads."""

    def _assert_config_test_step_skipped(self, driver, layout):
        step = _get_workflow_step(driver, "Run CI config tests")
        self.assertEqual(step.get("if"), "env.CI_CONFIG_LAYOUT == 'layered'")
        self.assertNotEqual(layout, "layered")

    def test_preset_head_matches_e7aec5d_rendered_snapshots(self):
        with tempfile.TemporaryDirectory() as tmp:
            workspace = os.path.join(tmp, "preset_ws")
            for driver in ("host", "docker"):
                cfg_dir = os.path.join(workspace, "scripts", "ci", f"{driver}_ci", "config")
                os.makedirs(cfg_dir, exist_ok=True)
                for cycle in ("48r1", "49r1"):
                    shutil.copyfile(
                        os.path.join(FIXTURES_DIR, f"legacy_{driver}_{cycle}.yml"),
                        os.path.join(cfg_dir, f"ci_test_{driver}_{cycle}.yml"),
                    )

            for driver in ("host", "docker"):
                env_file = os.path.join(tmp, f"github_env_{driver}")
                det_res, det_env = _run_detect_layout_step(driver, workspace, env_file)
                self.assertEqual(det_res.returncode, 0, det_res.stderr)
                self.assertEqual(det_env.get("CI_CONFIG_LAYOUT"), "preset")
                self.assertIn("::notice::", det_res.stdout)
                self._assert_config_test_step_skipped(driver, det_env["CI_CONFIG_LAYOUT"])

                for oifs_version, snap_suffix in (
                    ("48r1", "48r1"),
                    ("49r1", "49r1"),
                    ("50r1", "50r1_fallback"),
                ):
                    with self.subTest(driver=driver, oifs_version=oifs_version):
                        work_dir = os.path.join(tmp, f"work_{driver}_{oifs_version}")
                        res, out_path = _run_render_step(
                            driver,
                            workspace,
                            work_dir,
                            oifs_version,
                            layout="preset",
                        )
                        self.assertEqual(res.returncode, 0, res.stderr)
                        self.assertNotIn("::error::", res.stdout + res.stderr)
                        if oifs_version == "50r1":
                            self.assertIn("::warning::", res.stdout)

                        with open(out_path, encoding="utf-8") as f:
                            rendered = yaml.safe_load(f)
                        build_key = f"openifs_build_{driver}_dir"
                        self.assertEqual(rendered[build_key], work_dir)
                        rendered[build_key] = WORK_DIR_SENTINEL

                        snap_path = os.path.join(
                            RENDERED_DIR, f"e7aec5d_{driver}_{snap_suffix}.yml"
                        )
                        with open(snap_path, encoding="utf-8") as f:
                            expected = yaml.safe_load(f)
                        self.assertEqual(rendered, expected)

    def test_pre_preset_head_matches_ab39ccd_inline_plus_pinned_switches_and_j4(self):
        with tempfile.TemporaryDirectory() as tmp:
            workspace = os.path.join(tmp, "pre_preset_ws")
            for driver in ("host", "docker"):
                cfg_dir = os.path.join(workspace, "scripts", "ci", f"{driver}_ci", "config")
                os.makedirs(cfg_dir, exist_ok=True)
                shutil.copyfile(
                    os.path.join(
                        HEADS_DIR,
                        "ab39ccd",
                        "scripts",
                        "ci",
                        f"{driver}_ci",
                        "config",
                        f"ci_test_{driver}.yml",
                    ),
                    os.path.join(cfg_dir, f"ci_test_{driver}.yml"),
                )

            for driver in ("host", "docker"):
                with self.subTest(driver=driver):
                    env_file = os.path.join(tmp, f"github_env_{driver}")
                    det_res, det_env = _run_detect_layout_step(driver, workspace, env_file)
                    self.assertEqual(det_res.returncode, 0, det_res.stderr)
                    self.assertEqual(det_env.get("CI_CONFIG_LAYOUT"), "pre-preset")
                    self.assertIn("::notice::", det_res.stdout)
                    self._assert_config_test_step_skipped(
                        driver, det_env["CI_CONFIG_LAYOUT"]
                    )

                    work_dir = os.path.join(tmp, f"work_{driver}")
                    res, out_path = _run_render_step(
                        driver,
                        workspace,
                        work_dir,
                        "49r1",
                        layout="pre-preset",
                    )
                    self.assertEqual(res.returncode, 0, res.stderr)
                    self.assertNotIn("::error::", res.stdout + res.stderr)

                    with open(out_path, encoding="utf-8") as f:
                        rendered = yaml.safe_load(f)
                    build_key = f"openifs_build_{driver}_dir"
                    self.assertEqual(rendered[build_key], work_dir)
                    rendered[build_key] = WORK_DIR_SENTINEL

                    snap_path = os.path.join(
                        RENDERED_DIR, f"ab39ccd_inline_{driver}_49r1.yml"
                    )
                    with open(snap_path, encoding="utf-8") as f:
                        ab39 = yaml.safe_load(f)
                    expected = dict(ab39)
                    expected["openifs_test_extra_flags"] = (
                        f"-j 4 {ab39['openifs_test_extra_flags']}"
                    )
                    expected.update(PRE_PRESET_EXTRA_SWITCHES[driver])
                    self.assertEqual(rendered, expected)

    def test_mixed_layout_heads_ab39ccd_and_cy50r1(self):
        cases = [
            (
                "ab39ccd",
                "49r1",
                "e7aec5d_docker_head_ab39ccd_49r1.yml",
                "--without-single-precision --cmake=BUILD_ifsbench=OFF --clean",
                None,
            ),
            (
                "cy50r1-3fc19c7",
                "50r1",
                "e7aec5d_docker_head_cy50r1_50r1.yml",
                "-j 4 --ninja --without-double-precision --cmake=BUILD_ifsbench=OFF",
                65536,
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for head_name, oifs_version, docker_snap_name, expected_docker_flags, expected_stack in cases:
                head_workspace = os.path.join(HEADS_DIR, head_name)

                # Host takes pre-preset (minimal) path.
                with self.subTest(head=head_name, driver="host"):
                    env_file = os.path.join(tmp, f"env_{head_name}_host")
                    det_res, det_env = _run_detect_layout_step(
                        "host", head_workspace, env_file
                    )
                    self.assertEqual(det_res.returncode, 0, det_res.stderr)
                    self.assertEqual(det_env.get("CI_CONFIG_LAYOUT"), "pre-preset")
                    self.assertIn("::notice::", det_res.stdout)
                    self._assert_config_test_step_skipped(
                        "host", det_env["CI_CONFIG_LAYOUT"]
                    )

                    work_dir = os.path.join(tmp, f"work_{head_name}_host")
                    # Also exercise Render CI config without CI_CONFIG_LAYOUT pre-set
                    res, out_path = _run_render_step(
                        "host",
                        head_workspace,
                        work_dir,
                        oifs_version,
                        layout=None,
                    )
                    self.assertEqual(res.returncode, 0, res.stderr)
                    self.assertNotIn("::error::", res.stdout + res.stderr)
                    self.assertIn("::notice::", res.stdout)

                    with open(out_path, encoding="utf-8") as f:
                        rendered = yaml.safe_load(f)
                    self.assertEqual(rendered["openifs_build_host_dir"], work_dir)
                    rendered["openifs_build_host_dir"] = WORK_DIR_SENTINEL

                    with open(
                        os.path.join(RENDERED_DIR, "ab39ccd_inline_host_49r1.yml"),
                        encoding="utf-8",
                    ) as f:
                        ab39_host = yaml.safe_load(f)
                    expected_host = dict(ab39_host)
                    expected_host["openifs_version"] = oifs_version
                    expected_host["openifs_test_extra_flags"] = (
                        f"-j 4 {ab39_host['openifs_test_extra_flags']}"
                    )
                    expected_host.update(PRE_PRESET_EXTRA_SWITCHES["host"])
                    self.assertEqual(rendered, expected_host)

                # Docker takes preset path and equals e7aec5d's Docker render snapshot.
                with self.subTest(head=head_name, driver="docker"):
                    env_file = os.path.join(tmp, f"env_{head_name}_docker")
                    det_res, det_env = _run_detect_layout_step(
                        "docker", head_workspace, env_file
                    )
                    self.assertEqual(det_res.returncode, 0, det_res.stderr)
                    self.assertEqual(det_env.get("CI_CONFIG_LAYOUT"), "preset")
                    self.assertIn("::notice::", det_res.stdout)
                    self._assert_config_test_step_skipped(
                        "docker", det_env["CI_CONFIG_LAYOUT"]
                    )

                    work_dir = os.path.join(tmp, f"work_{head_name}_docker")
                    res, out_path = _run_render_step(
                        "docker",
                        head_workspace,
                        work_dir,
                        oifs_version,
                        layout="preset",
                    )
                    self.assertEqual(res.returncode, 0, res.stderr)
                    self.assertNotIn("::error::", res.stdout + res.stderr)

                    with open(out_path, encoding="utf-8") as f:
                        rendered = yaml.safe_load(f)
                    self.assertEqual(rendered["openifs_build_docker_dir"], work_dir)
                    rendered["openifs_build_docker_dir"] = WORK_DIR_SENTINEL

                    with open(
                        os.path.join(RENDERED_DIR, docker_snap_name),
                        encoding="utf-8",
                    ) as f:
                        expected_docker = yaml.safe_load(f)
                    self.assertEqual(rendered, expected_docker)
                    self.assertEqual(
                        rendered["openifs_test_extra_flags"], expected_docker_flags
                    )
                    if expected_stack is not None:
                        self.assertEqual(rendered.get("test_stack_kib"), expected_stack)
                    else:
                        self.assertNotIn("test_stack_kib", rendered)


if __name__ == "__main__":
    unittest.main()
