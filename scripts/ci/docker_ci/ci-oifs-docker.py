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
Docker-based CI test for OpenIFS — control branch vs test branch.

Per branch:
  1. Source the branch into a per-label build directory (clone or local copy)
  2. Build a Docker image from Dockerfile.ci (no SCM / experiment data)
  3. Configure + build with ``openifs-test.sh -cb``, then run ctest with
     ``-t``. Both calls set IFS_TEST_BITIDENTICAL=init IFS_TEST_LEGACY=1 so
     the framework drops a SAVED_NORMS file in every test*/ subdir. The
    ctest stage's stdout/stderr is tee'd to a file inside the container
    and ``docker cp``'d out as a separate uploaded artifact.

The control branch is run first and its SAVED_NORMS tree is bundled out as
``<control_saved_norms_dir>/control_saved_norms_<openifs_version>_gcc<base_image>.tgz``
(intermediate blob — kept for debugging, never read by host code). The
name is keyed on the OpenIFS version and GCC base image so different
(version, compiler) combinations cache independently. When
``reuse_control_if_present`` is set in the config and the matching tarball
already exists, the entire control phase is skipped.

Control failure is tolerated. If the control build/ctest fails (e.g. main
doesn't compile and the test branch is the fix), the script:
  - logs the failure, cleans up the control container
  - continues to the test phase (which is still strict — test failures abort)
  - skips the bit-comparison
  - writes a synthetic report explaining the situation
  - exits with code 2 (INCONCLUSIVE) so a CI gate can distinguish from a
    clean PASS (0) or clean FAIL (1)

Then the test branch is built and run. If the control side succeeded:
  4. ``docker cp`` the control tarball INTO the test container
  5. ``docker cp`` openifs_branch_bitcompare.py INTO the test container
  6. ``docker exec`` the comparator inside the test container with --report —
     it untars the control tree, compares each test*/SAVED_NORMS pair, and
     writes a self-contained text report
  7. ``docker cp`` ONLY the report out to
     ``<ci_reports>/<control>-<sha7>__<test|dir>.txt``

The host never reads NORMS data. A final CI summary is appended to the report
file. Captured build and ctest outputs remain separate files in the uploaded
artifact. The script's exit code drives PASS / FAIL / INCONCLUSIVE.

Usage:
    python3 ci-oifs-docker.py --cycle 49r1
    python3 ci-oifs-docker.py --cycle 49r1 -c local_override.yml
    python3 ci-oifs-docker.py -c standalone_config.yml
    python3 ci-oifs-docker.py --cycle 49r1 --print-config
"""

import argparse
import logging
import os
import shutil
import subprocess
import sys
import time

# Generic helpers (YAML loader, logger setup, module checker, shared_helpers)
# and Docker-specific helpers (docker_lib) all live in scripts/shared/.
_SHARED_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "shared")
if _SHARED_DIR not in sys.path:
    sys.path.insert(0, _SHARED_DIR)

import ci_lib
import docker_lib
import find_py_packages
import setup_logging
import shared_helpers


# Filename of this script's local comparator — copied INTO the test container.
BITCOMPARE_SCRIPT = "openifs_branch_bitcompare.py"

# Inside-container paths used by the containerised comparison step.
INCONTAINER_CONTROL_TGZ = "/tmp/control_saved_norms.tgz"
INCONTAINER_CONTROL_DIR = "/tmp/control_saved_norms"
INCONTAINER_BITCOMPARE = f"/tmp/{BITCOMPARE_SCRIPT}"
INCONTAINER_REPORT = "/tmp/norms_report.txt"

# Inside-container paths that capture each stage's stdout/stderr. Copied
# out per-branch by export_build_output() / export_test_output() so the
# uploaded artifact includes them even when the stage failed.
INCONTAINER_BUILD_OUTPUT = "/tmp/openifs_build_output.txt"
INCONTAINER_TEST_OUTPUT  = "/tmp/openifs_test_output.txt"

STATUS_PASS = "PASS - Complete and Successful"
STATUS_BUILD_FAILED = "FAILED - Build did not complete"
STATUS_TEST_FAILED = "FAILED - Test did not complete"
STATUS_NO_NORMS = "FAILED - No NORMS produced"
STATUS_NOT_RUN = "SKIPPED - Not run"
STATUS_REUSED_NORMS = "SKIPPED - Reused cached NORMS"

# In-container location of the optional host initial-data cache, copied in by
# Dockerfile.ci. Only the test image is told to use it (via the named
# --test-data-path option, which openifs-test resolves to
# IFS_TEST_CUSTOM_DATA_SOURCE before the file/download sources).
INCONTAINER_INIDATA_CACHE = "/home/openifs/ifs-test-inidata-cache"
# Name of the runner-owned directory staged inside each per-label Docker build
# context. Dockerfile.ci COPYs it unconditionally, so it must always exist.
STAGED_INIDATA_CACHE_DIR = "ci_local_inidata_cache"


def _fresh_stage_statuses():
    return {"build": STATUS_NOT_RUN, "test": STATUS_NOT_RUN}


def _stages_passed(stage_statuses):
    return (
        stage_statuses["build"] == STATUS_PASS and
        stage_statuses["test"] == STATUS_PASS
    )


def _control_cache_key(config):
    """Cache-key suffix for the control SAVED_NORMS tarball (e.g. ``gcc14``).

    Keys the cache on the GCC base image so that different compilers don't
    silently share the previous run's NORMS.
    """
    return f"gcc{config['base_docker_image']}"


def parse_arguments():
    parser = argparse.ArgumentParser(
        description=(
            "CI test for OpenIFS: build control + test branches in Docker, "
            "run openifs-test.sh -cbt in each, and bit-compare SAVED_NORMS "
            "INSIDE the test container. Only a small text report is exported "
            "to the host."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--cycle", type=str, default=None,
        help="OpenIFS cycle preset (e.g. 49r1, 48r1) layered over shared and Docker defaults",
    )
    parser.add_argument(
        "--config", "-c", type=str, default=None,
        help=(
            "YAML configuration file: local override when combined with --cycle, "
            "or standalone config when used without --cycle (e.g. --cycle 49r1)"
        ),
    )
    parser.add_argument(
        "--print-config", action="store_true",
        help=(
            "Print merged config sources, resolved YAML, and openifs-test.sh "
            "commands, then exit 0 without running git, Docker, or creating directories"
        ),
    )
    args = parser.parse_args()
    if args.cycle is not None and not args.cycle.strip():
        parser.error("--cycle must be a non-empty string")
    if args.config is not None and not args.config.strip():
        parser.error("-c/--config must be a non-empty string")
    if not args.cycle and not args.config:
        parser.error("at least one of --cycle or -c/--config is required")
    return args


def ensure_base_image(config):
    """Validate + pull the GCC base image. Mirrors create-oifs-docker.py."""
    logger = logging.getLogger(__name__)
    base_image = f"gcc:{config['base_docker_image']}"

    logger.info(f"Validating base Docker image {base_image}...")
    if not docker_lib.is_official_docker_image(base_image):
        logger.error(f"Security check failed: '{base_image}' is not an approved official image")
        sys.exit(1)

    if not docker_lib.check_docker_image_exists(base_image):
        logger.info(f"Base image {base_image} not present locally, pulling...")
        if not docker_lib.pull_docker_image(base_image):
            logger.error(f"Failed to pull {base_image}")
            sys.exit(1)


def _inidata_cache_overlaps(cache_dir, staged_cache_dir):
    """Return True if the source cache and the staged dir are the same or nested.

    Compared on real paths so a symlinked alias of either path is caught.
    Copying an ancestor into a descendant would recurse, and refreshing a
    staged dir that contains (or is) the source would delete real host data,
    so any overlap is refused.
    """
    src = os.path.realpath(cache_dir)
    dst = os.path.realpath(staged_cache_dir)
    if src == dst:
        return True
    return os.path.commonpath([src, dst]) in (src, dst)


def stage_local_inidata_cache(config, label, branch_build_dir):
    """Stage the optional host initial-data cache into the Docker build context.

    Dockerfile.ci always COPYs ``STAGED_INIDATA_CACHE_DIR`` from the build
    context, so that directory is (re)created on every call even when the
    cache is disabled or omitted. It is the runner's own reserved staging
    directory under ``branch_build_dir`` — refreshed before use so data from
    an earlier run (or a previous cache) can never leak into a later build.

    Only the test image is populated and only when
    ``use_local_inidata_cache`` is True. The configured
    ``local_inidata_cache_dir`` is validated (non-blank, existing directory,
    no overlap with the staging dir) BEFORE the staging dir is refreshed, so a
    bad path never touches real host data. Returns the staged directory path.
    """
    logger = logging.getLogger(__name__)
    staged_cache_dir = os.path.join(branch_build_dir, STAGED_INIDATA_CACHE_DIR)

    enabled = label == "test" and bool(config.get("use_local_inidata_cache", False))
    cache_dir = None
    if enabled:
        raw = config.get("local_inidata_cache_dir", "")
        if raw is None or not str(raw).strip():
            raise ValueError(
                "local_inidata_cache_dir must be set to the host initial-data "
                "cache path when use_local_inidata_cache is True"
            )
        cache_dir = os.path.abspath(
            os.path.expanduser(os.path.expandvars(str(raw).strip()))
        )
        if not os.path.isdir(cache_dir):
            raise FileNotFoundError(
                "local_inidata_cache_dir must name an existing directory when "
                f"use_local_inidata_cache is True: {cache_dir}"
            )
        if _inidata_cache_overlaps(cache_dir, staged_cache_dir):
            raise ValueError(
                "local_inidata_cache_dir must not be the runner's staging "
                f"directory or a parent/child of it: {cache_dir} vs "
                f"{staged_cache_dir}"
            )

    # Refresh the runner-owned staging directory. Done last (after validation)
    # so a misconfigured path is rejected before anything is deleted.
    if os.path.exists(staged_cache_dir):
        shutil.rmtree(staged_cache_dir)
    os.makedirs(staged_cache_dir)

    if not enabled:
        return staged_cache_dir

    logger.info(f"Staging local initial-data cache {cache_dir} into Docker context")
    shutil.copytree(cache_dir, staged_cache_dir, dirs_exist_ok=True)
    return staged_cache_dir


def _test_command_config(config, label):
    """Return the config used to build the openifs-test command strings.

    Only the test image with the local initial-data cache enabled gets an
    extra ``--test-data-path`` flag (a named openifs-test option that sets
    ``IFS_TEST_CUSTOM_DATA_SOURCE``); it is appended to the existing
    ``openifs_test_extra_flags`` without mutating the caller's config. Every
    other case (reference image, disabled or omitted cache) returns the input
    config unchanged. The flag lands on the configure/build command only,
    because ``ci_lib.build_test_commands`` forwards extra flags to ``-cb``
    alone.
    """
    if label != "test" or not config.get("use_local_inidata_cache", False):
        return config
    runtime_config = dict(config)
    test_override = str(runtime_config.get("test_openifs_test_extra_flags") or "").strip()
    flag_key = "test_openifs_test_extra_flags" if test_override else "openifs_test_extra_flags"
    extra_flags = str(runtime_config.get(flag_key, "") or "").strip()
    runtime_config[flag_key] = (
        f"{extra_flags} --test-data-path={INCONTAINER_INIDATA_CACHE}".strip()
    )
    return runtime_config


def build_branch_image(config, label, branch, build_dir):
    """Stage the source for ``label`` into a per-label build dir and build the image.

    Source staging (clone vs. local copy, force_reclone, tag-suffix
    derivation) is delegated to ``shared_helpers.stage_branch_source`` —
    same routine used by ``ci-oifs-host.py``. Each branch needs its own
    Docker build dir because Dockerfile.ci uses
    ``COPY ${OPENIFS_DIR} ...`` and ``docker build`` ships the entire
    build dir to the daemon.

    Returns the image tag.
    """
    logger = logging.getLogger(__name__)

    try:
        clone_dir, tag_suffix = shared_helpers.stage_branch_source(
            config, label, build_dir, __file__,
        )
    except FileNotFoundError as e:
        logger.error(str(e))
        sys.exit(1)

    branch_build_dir = os.path.dirname(clone_dir)
    stage_local_inidata_cache(config, label, branch_build_dir)
    branch_dockerfile = os.path.join(
        branch_build_dir,
        f"Dockerfile_ci_{config['openifs_version']}_{config['base_docker_image']}",
    )

    shutil.copyfile(config['docker_template'], branch_dockerfile)
    branch_config = dict(
        config,
        openifs_branch=tag_suffix,
        include_openifs_data_downloads=False,
    )
    docker_lib.modify_dockerfile(branch_dockerfile, branch_config)

    image_tag = (
        f"openifs-{config['openifs_version']}-gcc{config['base_docker_image']}"
        f":ci-{label}-{tag_suffix}"
    )
    logger.info(f"Building image {image_tag} for {label} branch '{branch}'...")
    docker_lib.build_docker_image(
        branch_dockerfile,
        image_tag,
        branch_build_dir,
        no_cache=config.get('force_rebuild', False),
    )
    return image_tag


def start_container(label, image_tag, config):
    """Start a detached bash container; return its name.

    By default, removes any pre-existing container with the same name first
    (e.g. from a prior failed run). This behaviour is controlled by
    ``remove_existing_container_before_run`` in the YAML and defaults to True.
    """
    logger = logging.getLogger(__name__)

    container = f"oifs-ci-{label}"
    if config.get('remove_existing_container_before_run', True):
        subprocess.run(
            ["docker", "rm", "-f", container],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        logger.info(f"Removed any pre-existing container named '{container}' before run")

    logger.info(f"Starting container '{container}' from {image_tag}")
    subprocess.run(
        ["docker", "run", "-dit", "--name", container, image_tag, "/bin/bash"],
        check=True,
    )
    return container


def _build_stage_commands(config, label):
    """Build the ``(cb_cmd, t_cmd)`` pair for ``label`` inside the container."""
    runtime_config = _test_command_config(config, label)
    src = f"source ~/{config['openifs_version']}/oifs-config.edit_me.sh"
    cb_cmd, t_cmd = ci_lib.build_test_commands(
        runtime_config, src, INCONTAINER_BUILD_OUTPUT, INCONTAINER_TEST_OUTPUT,
        label=label,
    )
    if 'test_stack_kib' in config:
        stack_kib = config['test_stack_kib']
        if type(stack_kib) is not int or stack_kib <= 0:
            raise ValueError("test_stack_kib must be a positive integer")
        t_cmd = f"ulimit -Ss {stack_kib} && {{ {t_cmd}; }}"
    return cb_cmd, t_cmd


def run_openifs_tests(container, config, ci_reports, label):
    """Configure + build with ``openifs-test.sh -cb``, then run ctest with ``-t``.

    Both stages are tee'd to per-stage files inside the container. The
    finally block always copies those files out to ``ci_reports`` — even
    when one of the stages exited non-zero — so the failure cause is
    visible in the uploaded artifact.
    """
    logger = logging.getLogger(__name__)
    stage_statuses = _fresh_stage_statuses()

    try:
        cb_cmd, t_cmd = _build_stage_commands(config, label)
    except ValueError as e:
        logger.error(f"Cannot build openifs-test command for {label}: {e}")
        stage_statuses["build"] = STATUS_BUILD_FAILED
        stage_statuses["test"] = "SKIPPED - Build failed"
        return stage_statuses

    try:
        logger.info(f"Configure + build in '{container}'")
        try:
            subprocess.run(
                ["docker", "exec", container, "bash", "-lc", cb_cmd],
                check=True,
            )
            stage_statuses["build"] = STATUS_PASS
        except subprocess.CalledProcessError:
            stage_statuses["build"] = STATUS_BUILD_FAILED
            stage_statuses["test"] = "SKIPPED - Build failed"
            return stage_statuses

        logger.info(f"Running ctest in '{container}'")
        try:
            subprocess.run(
                ["docker", "exec", container, "bash", "-lc", t_cmd],
                check=True,
            )
            stage_statuses["test"] = STATUS_PASS
        except subprocess.CalledProcessError:
            stage_statuses["test"] = STATUS_TEST_FAILED
    finally:
        export_build_output(container, ci_reports, label)
        export_test_output(container, ci_reports, label)
        export_lasttest_log(container, config, ci_reports, label)

    return stage_statuses


def _export_stage_output(container, ci_reports, label, in_container_path, kind):
    """Copy a per-stage output file from ``container`` into ``ci_reports``.

    ``kind`` is ``"build"`` or ``"test"``. The host-side filename is
    ``openifs_<kind>_output_<label>.txt``. Returns the host path on
    success, or None if the in-container file is missing (e.g. the stage
    never ran because an earlier stage failed).
    """
    logger = logging.getLogger(__name__)

    os.makedirs(ci_reports, exist_ok=True)
    host_path = os.path.join(ci_reports, f"openifs_{kind}_output_{label}.txt")
    try:
        subprocess.run(
            ["docker", "cp", f"{container}:{in_container_path}", host_path],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        logger.info(f"Captured {label} {kind} output -> {host_path}")
        return host_path
    except subprocess.CalledProcessError:
        logger.warning(f"No {kind} output captured for {label} (file missing in container)")
        return None


def export_build_output(container, ci_reports, label):
    """Copy the captured configure+build output out of ``container``."""
    return _export_stage_output(container, ci_reports, label,
                                INCONTAINER_BUILD_OUTPUT, "build")


def export_test_output(container, ci_reports, label):
    """Copy the captured ctest output out of ``container``."""
    return _export_stage_output(container, ci_reports, label,
                                INCONTAINER_TEST_OUTPUT, "test")


def export_lasttest_log(container, config, ci_reports, label):
    """Copy ctest's per-test detail log out of ``container``.

    Located at ``OIFS_HOME/build/Testing/Temporary/LastTest.log`` inside the
    container, where ``OIFS_HOME = /home/openifs/<openifs_version>`` per
    Dockerfile.ci. This file is ctest-generated and contains the full
    stdout/stderr of every individual test — much richer than the
    wrapper-level ctest output, and the right place to look when a test
    fails.
    """
    in_container_path = (
        f"/home/openifs/{config['openifs_version']}"
        f"/build/Testing/Temporary/LastTest.log"
    )
    return _export_stage_output(container, ci_reports, label,
                                in_container_path, "lasttest")


def find_saved_norms_root(container):
    """Return the in-container directory whose children are test*/ dirs.

    Located by finding any SAVED_NORMS file and going up two levels
    (test*/SAVED_NORMS -> test_dir -> shared parent). Aborts the run if
    nothing is found, since that means the bit-identical step never wrote
    references.
    """
    logger = logging.getLogger(__name__)

    locate_cmd = (
        "set -e && cd $OIFS_HOME && "
        "TEST_ROOT=$(find . -type f -name SAVED_NORMS -print -quit | xargs -n1 dirname | xargs -n1 dirname) && "
        "[ -n \"$TEST_ROOT\" ] || { echo 'No SAVED_NORMS found - tests did not produce reference NORMS' >&2; exit 1; } && "
        "(cd \"$TEST_ROOT\" && pwd)"
    )
    result = subprocess.run(
        ["docker", "exec", container, "bash", "-lc", locate_cmd],
        check=True, capture_output=True, text=True,
    )
    test_root = result.stdout.strip().splitlines()[-1]
    logger.info(f"SAVED_NORMS root inside '{container}': {test_root}")
    return test_root


def export_control_norms(container, test_root, control_tarball):
    """Tar the control SAVED_NORMS tree and copy the tarball out to the host.

    This is the only intermediate that touches the host filesystem — it's an
    opaque blob that gets shipped INTO the test container later for
    comparison. The host never reads it. Its presence on disk is also the
    "successful control run" signal for ``reuse_control_if_present``.
    """
    logger = logging.getLogger(__name__)

    bundle_cmd = f"tar czf /tmp/saved_norms.tgz -C \"{test_root}\" ."
    subprocess.run(
        ["docker", "exec", container, "bash", "-lc", bundle_cmd],
        check=True,
    )

    os.makedirs(os.path.dirname(control_tarball), exist_ok=True)
    logger.info(f"Copying control SAVED_NORMS tarball to {control_tarball}")
    subprocess.run(
        ["docker", "cp", f"{container}:/tmp/saved_norms.tgz", control_tarball],
        check=True,
    )


def remove_container_if_requested(container, config):
    """Honour ``remove_test_container`` from the YAML."""
    logger = logging.getLogger(__name__)
    if config.get('remove_test_container', True):
        subprocess.run(["docker", "rm", "-f", container], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        logger.info(f"Removed container '{container}'")
    else:
        logger.info(f"Container '{container}' left running for inspection")


def cleanup_control_artifacts(build_dir, image_tag, protected_paths=(), prune_build_cache=False):
    """Remove control build dir and Docker image before the test build.

    Safe to run once ``export_control_norms`` and log exports have finished:
    ``compare_norms`` copies ``control_tarball`` (stored outside
    ``build_dir_control``) into ``oifs-ci-test`` and never reads the control
    image or source tree again. Skips deleting ``build_dir_control`` if any
    path in ``protected_paths`` resolves inside it. Runs
    ``docker builder prune -f`` only when ``prune_build_cache`` is True so
    local developer runs do not wipe unrelated Docker build caches.
    """
    logger = logging.getLogger(__name__)
    if image_tag is not None:
        res = subprocess.run(
            ["docker", "rmi", "-f", image_tag],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
        )
        if res.returncode == 0:
            logger.info(f"Removed control Docker image '{image_tag}'")
        else:
            logger.warning(f"Could not remove control image '{image_tag}': {res.stderr.strip()}")

    control_build_dir = os.path.join(build_dir, "build_dir_control")
    if os.path.exists(control_build_dir):
        overlap = next(
            (p for p in protected_paths if ci_lib.path_within_dir(p, control_build_dir)),
            None,
        )
        if overlap is not None:
            logger.warning(
                f"Skipping cleanup of {control_build_dir}: protected output "
                f"path {overlap} lies inside it"
            )
        else:
            logger.info(f"Cleaning up control build directory: {control_build_dir}")
            shutil.rmtree(control_build_dir, ignore_errors=True)

    if prune_build_cache:
        prune = subprocess.run(
            ["docker", "builder", "prune", "-f"],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
        )
        if prune.returncode != 0:
            logger.warning(f"docker builder prune failed: {prune.stderr.strip()}")


def run_control_phase(config, build_dir, control_tarball, ci_reports):
    """Build the control branch, run tests, export SAVED_NORMS tarball.

    Tolerates failure: if the clone/build/ctest steps raise (a docker exec
    returned non-zero), we log it, clean up the container, and return
    ``'failed'`` — the caller should then skip the bit-comparison and run
    in INCONCLUSIVE mode rather than aborting.

    Returns one of:
            - ``('reused', statuses)`` — short-circuited via cache
            - ``('ok', statuses)``     — built + tested + exported successfully
            - ``('failed', statuses)`` — a step failed; tarball was NOT written
    """
    logger = logging.getLogger(__name__)

    if config.get('reuse_control_if_present', False) and os.path.exists(control_tarball):
        logger.info("=" * 70)
        logger.info(f"Reusing existing control tarball: {control_tarball}")
        logger.info("(reuse_control_if_present=True; delete the tarball or set the flag")
        logger.info(" to False to force a fresh control run)")
        logger.info("=" * 70)
        return 'reused', {"build": STATUS_REUSED_NORMS, "test": STATUS_REUSED_NORMS}

    branch = config['control_branch']
    image_tag = None
    container = None
    stage_statuses = _fresh_stage_statuses()
    try:
        image_tag = build_branch_image(config, "control", branch, build_dir)
        container = start_container("control", image_tag, config)
        stage_statuses = run_openifs_tests(container, config, ci_reports, "control")
        if not _stages_passed(stage_statuses):
            return 'failed', stage_statuses
        test_root = find_saved_norms_root(container)
        export_control_norms(container, test_root, control_tarball)
        return 'ok', stage_statuses
    except subprocess.CalledProcessError as e:
        logger.error(f"Control phase FAILED: {e}")
        # run_openifs_tests' finally block already exported whatever build /
        # ctest output exists, even on failure. Nothing more to do here.
        if stage_statuses["build"] == STATUS_NOT_RUN:
            stage_statuses["build"] = STATUS_BUILD_FAILED
        if _stages_passed(stage_statuses):
            stage_statuses["test"] = STATUS_NO_NORMS
        return 'failed', stage_statuses
    finally:
        cleanup_control = config.get('cleanup_control_build', False)
        if container is not None:
            if cleanup_control:
                subprocess.run(["docker", "rm", "-f", container], check=False,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                logger.info(f"Removed container '{container}'")
            else:
                remove_container_if_requested(container, config)
        if cleanup_control:
            cleanup_control_artifacts(
                build_dir,
                image_tag,
                protected_paths=(control_tarball, ci_reports),
                prune_build_cache=bool(config.get('prune_docker_build_cache', False)),
            )


def run_test_phase(config, build_dir, ci_reports):
    """Build the test branch, run tests, capture ctest output, locate SAVED_NORMS.

    Symmetric to ``run_control_phase`` but does NOT tolerate failures — a
    test-side build/ctest failure is a hard error and aborts the script.
    The container is deliberately left RUNNING so the subsequent
    in-container bit-comparison step can copy the control tarball and the
    comparator script into it. The caller is responsible for removing the
    container afterwards.

    Returns ``(container, test_root, statuses)``.
    """
    branch = config['test_branch']
    image_tag = build_branch_image(config, "test", branch, build_dir)
    container = start_container("test", image_tag, config)
    stage_statuses = run_openifs_tests(container, config, ci_reports, "test")
    if not _stages_passed(stage_statuses):
        return container, None, stage_statuses
    try:
        test_root = find_saved_norms_root(container)
    except subprocess.CalledProcessError:
        stage_statuses["test"] = STATUS_NO_NORMS
        return container, None, stage_statuses
    return container, test_root, stage_statuses


def compare_norms_in_container(test_container, test_root, control_tarball, report_path):
    """Run the bit-comparison INSIDE ``test_container`` and copy the report out.

    Ships the control tarball + the comparator script into the test
    container's /tmp, runs ``openifs_branch_bitcompare.py --report``, and
    copies the small text report back to the host at the caller-provided
    ``report_path``.

    Returns True iff the comparator exited 0.
    """
    logger = logging.getLogger(__name__)

    # Ship the control SAVED_NORMS blob + the comparator into the test
    # container. Both go to /tmp because that's writable for the openifs user.
    logger.info(f"Copying {control_tarball} into '{test_container}':{INCONTAINER_CONTROL_TGZ}")
    subprocess.run(
        ["docker", "cp", control_tarball, f"{test_container}:{INCONTAINER_CONTROL_TGZ}"],
        check=True,
    )

    bitcompare_src = os.path.join(os.path.dirname(os.path.abspath(__file__)), BITCOMPARE_SCRIPT)
    logger.info(f"Copying {bitcompare_src} into '{test_container}':{INCONTAINER_BITCOMPARE}")
    subprocess.run(
        ["docker", "cp", bitcompare_src, f"{test_container}:{INCONTAINER_BITCOMPARE}"],
        check=True,
    )

    # Run the comparator inside the test container. We DON'T pass check=True
    # — a non-zero exit code is the comparator's way of saying "tests
    # disagree", which is a normal CI outcome, not an orchestration error.
    compare_cmd = (
        f"set -e && "
        f"rm -rf {INCONTAINER_CONTROL_DIR} && mkdir -p {INCONTAINER_CONTROL_DIR} && "
        f"tar xzf {INCONTAINER_CONTROL_TGZ} -C {INCONTAINER_CONTROL_DIR} && "
        # The bitcompare script returns non-zero on FAIL — let that bubble up.
        f"set +e && python3 {INCONTAINER_BITCOMPARE} "
        f"{INCONTAINER_CONTROL_DIR} \"{test_root}\" --report {INCONTAINER_REPORT}"
    )
    logger.info(f"Running comparator in '{test_container}'")
    result = subprocess.run(
        ["docker", "exec", test_container, "bash", "-lc", compare_cmd],
    )
    passed = (result.returncode == 0)

    # Always pull the report — even on failure, the user wants to see why.
    os.makedirs(os.path.dirname(report_path), exist_ok=True)
    logger.info(f"Copying report to {report_path}")
    subprocess.run(
        ["docker", "cp", f"{test_container}:{INCONTAINER_REPORT}", report_path],
        check=True,
    )

    return passed


def main():
    script_start = time.time()
    timings = {}

    cli_args = parse_arguments()

    # pyyaml is lazy-imported by ci_lib, so check it here for an
    # early-fail with a friendly message. (gitpython is already enforced by
    # the top-level `import shared_helpers`, which imports git itself.)
    if not cli_args.print_config:
        find_py_packages.main(["yaml"])

    try:
        config, sources = ci_lib.load_ci_config_with_sources(
            "docker",
            cycle=cli_args.cycle,
            config_path=cli_args.config,
        )
    except (FileNotFoundError, ValueError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)

    build_dir = config['openifs_build_docker_dir']
    ci_reports = config['ci_reports']
    control_dir = config['control_saved_norms_dir']
    control_tarball = os.path.join(
        control_dir,
        ci_lib.control_tarball_name(config, _control_cache_key(config)),
    )

    if cli_args.print_config:
        try:
            control_cmds = _build_stage_commands(config, "control")
            test_cmds = _build_stage_commands(config, "test")
        except ValueError as e:
            print(f"ERROR: {e}", file=sys.stderr)
            sys.exit(1)
        print(
            ci_lib.format_print_config(
                "docker", config, sources, control_cmds, test_cmds,
                control_tarball=control_tarball,
            )
        )
        sys.exit(0)

    os.makedirs(build_dir, exist_ok=True)

    log_dir = os.path.join(build_dir, "docker_ci_logfiles")
    os.makedirs(log_dir, exist_ok=True)
    log_path = os.path.join(
        log_dir,
        f"log_ci_{config['openifs_version']}_{config['base_docker_image']}.log",
    )
    setup_logging.main(log_path)
    logger = logging.getLogger(__name__)

    report_path = os.path.join(ci_reports, ci_lib.report_filename(config, __file__))

    # Resolve docker_template relative to this file so the YAML can use a
    # short "./Dockerfile.ci" without depending on the user's CWD.
    if not os.path.isabs(config['docker_template']):
        config['docker_template'] = os.path.normpath(
            os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         config['docker_template'])
        )

    # Pre-flight: base image security check + pull
    with shared_helpers.timer("Base image validation", timings, 'base_image'):
        ensure_base_image(config)

    # --- Control phase (skipped if tarball already exists and reuse=True) ------
    # Returns 'ok', 'reused', or 'failed'. A 'failed' control still lets the
    # rest of the script run — we just skip the bit-comparison and report
    # INCONCLUSIVE. Useful when the test branch is the fix for a broken main.
    with shared_helpers.timer(f"Control phase ({config['control_branch']})", timings, 'control-branch'):
        control_status, control_stage_statuses = run_control_phase(
            config, build_dir, control_tarball, ci_reports,
        )

    # --- Test phase: always runs, even if the control phase failed ------------
    # A build/ctest failure here is a real CI failure, but we catch it so
    # the captured outputs still land in the uploaded artifact.
    test_branch = config['test_branch']
    test_label = test_branch or "auto-resolved local source"
    test_container = None
    test_root = None
    test_stage_statuses = _fresh_stage_statuses()
    test_phase_failed = False
    try:
        with shared_helpers.timer(f"Test phase ({test_label})", timings, 'test-branch'):
            test_container, test_root, test_stage_statuses = run_test_phase(
                config, build_dir, ci_reports,
            )
            test_phase_failed = not _stages_passed(test_stage_statuses)
    except subprocess.CalledProcessError as e:
        logger.error(f"Test phase FAILED: {e}")
        test_phase_failed = True
        test_stage_statuses["build"] = STATUS_BUILD_FAILED

    # --- Bit-comparison: only if both phases produced SAVED_NORMS -------------
    if test_phase_failed:
        ci_lib.write_synthetic_report(
            report_path,
            "Test phase FAILED during configure+build or ctest. "
            "See the uploaded BUILD OUTPUT and CTEST OUTPUT artifacts for the cause.",
        )
        bit_compare_status = 'SKIPPED'
        bit_compare_skip_reason = 'No test NORMS'
        timings['norms_compare'] = 0
        if test_container is not None:
            remove_container_if_requested(test_container, config)
    elif control_status == 'failed':
        logger.warning("Skipping bit-comparison — control phase did not produce SAVED_NORMS")
        ci_lib.write_synthetic_report(
            report_path,
            "Control phase FAILED — no SAVED_NORMS to compare against. "
            "Test phase ran to completion; see uploaded artifacts for details.",
        )
        bit_compare_status = 'SKIPPED'
        bit_compare_skip_reason = 'No control NORMS'
        timings['norms_compare'] = 0
        remove_container_if_requested(test_container, config)
    else:
        with shared_helpers.timer("NORMS comparison (in container)", timings, 'norms_compare'):
            passed = compare_norms_in_container(
                test_container, test_root, control_tarball, report_path,
            )
            remove_container_if_requested(test_container, config)
        bit_compare_status = 'PASS' if passed else 'FAIL'
        bit_compare_skip_reason = None

    total = time.time() - script_start

    # Final result classification:
    #   PASS         control produced NORMS, test bit-matched control
    #   FAIL         control produced NORMS, test bit-DIFFERED, OR test phase failed
    #   INCONCLUSIVE control failed; comparison skipped (test ran fine on its own)
    if test_phase_failed:
        final_status, exit_code = 'FAIL', 1
    elif control_status == 'failed':
        final_status, exit_code = 'INCONCLUSIVE', 2
    elif bit_compare_status == 'PASS':
        final_status, exit_code = 'PASS', 0
    else:
        final_status, exit_code = 'FAIL', 1

    # Build the summary once so we can both log it and append it to the report.
    summary_lines = ci_lib.build_ci_summary(
        control_branch=config['control_branch'],
        test_branch=ci_lib.resolve_test_branch_label(config, __file__),
        control_status=control_status,
        control_build_status=control_stage_statuses["build"],
        control_test_status=control_stage_statuses["test"],
        test_build_status=test_stage_statuses["build"],
        test_test_status=test_stage_statuses["test"],
        control_tarball=control_tarball,
        bit_compare_status=bit_compare_status,
        bit_compare_skip_reason=bit_compare_skip_reason,
        final_status=final_status,
        report_path=report_path,
        timings=timings,
        total=total,
        timing_keys=('base_image', 'control-branch', 'test-branch', 'norms_compare'),
    )

    for line in summary_lines:
        logger.info(line)

    # Append the summary to the report so it is fully self-contained. Earlier
    # content (bitcompare body or synthetic header) is preserved.
    try:
        with open(report_path, "a", encoding="utf-8") as f:
            f.write("\n")
            for line in summary_lines:
                f.write(line + "\n")
    except OSError as e:
        logger.warning(f"Could not append CI summary to {report_path}: {e}")

    sys.exit(exit_code)


if __name__ == "__main__":
    main()
