#!/usr/bin/env python3
"""scripts/output_cleanup.py - Auditable MetaNexus F-09C Ownership-Aware Executable Cleanup & Safe Restart.

MetaNexus 0.3.2 (development)

Implements the F-09C executable cleanup and safe restart contract:
  acquire F-06 ownership
  -> inspect F-09B recovery state (read-only)
  -> derive F-08 stage closure
  -> build canonical immutable cleanup manifest
  -> validate the complete manifest (Phase 1 preflight)
  -> persist cleanup intent and canonical manifest (.cleanup/<run_id>/<cleanup_id>/)
  -> invalidate reuse (remove .done + fsync .checkpoints)
  -> execute immutable manifest operations (os.unlink / os.rmdir + fsync affected parents)
  -> verify product cleanup
  -> remove .config + fsync .checkpoints
  -> revalidate F-06 ownership
  -> persist cleanup-result.json (COMPLETE)
  -> restart only after COMPLETE

Authoritative sources:
  - F-09A output registry, ownership, path expressions, and cleanup scopes (scripts/execution_plan.py)
  - F-08 stage graph and descendant closures (scripts/execution_plan.py)
  - F-06 run ownership and locking (scripts/output_publication.py)
  - F-09B publication intent, frozen membership, generation, staging, backups, and recovery states

Strictly out of scope:
  - F-09D persistent product inventories or valid-empty markers
  - Speculative publication recovery (owned by F-09B)
  - Arbitrary filesystem cleanup, glob deletion, or recursive rm -rf / shutil.rmtree
"""

from __future__ import annotations

import argparse
import contextlib
import copy
import dataclasses
import errno
import hashlib
import json
import os
import secrets
import stat
import sys
import time
from typing import Any, Callable, Dict, Iterator, List, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

try:
    from scripts import execution_plan as ep
    from scripts import output_publication as op
except ImportError:
    import execution_plan as ep  # type: ignore[no-redef]
    import output_publication as op  # type: ignore[no-redef]


PIPELINE_NAME = ep.PIPELINE_NAME
PIPELINE_VERSION = ep.PIPELINE_VERSION
PIPELINE_RELEASE_STATUS = ep.PIPELINE_RELEASE_STATUS
CLEANUP_SCHEMA_VERSION = ep.CLEANUP_SCHEMA_VERSION

F06RunLock = op.F06RunLock
verify_f06_ownership = op.verify_f06_ownership


# ==============================================================================
# Injectable Hooks (for deterministic fault injection, TOCTOU, crash & race tests)
# ==============================================================================


@dataclasses.dataclass
class CleanupHooks:
    """Injectable filesystem and lifecycle hooks for auditable F-09C fault injection."""

    unlink_fn: Callable[..., None] = os.unlink
    rmdir_fn: Callable[..., None] = os.rmdir
    fsync_fn: Callable[[int], None] = os.fsync
    lstat_fn: Callable[[str], os.stat_result] = os.lstat
    stat_fn: Callable[[str], os.stat_result] = os.stat
    readlink_fn: Callable[..., str] = os.readlink
    ismount_fn: Callable[[str], bool] = os.path.ismount
    ownership_verifier: Optional[Callable[[str, str, str], None]] = None
    before_step_hook: Optional[Callable[[str, Dict[str, Any]], None]] = None
    after_step_hook: Optional[Callable[[str, Dict[str, Any]], None]] = None


def _default_hooks(hooks: Optional[CleanupHooks]) -> CleanupHooks:
    return hooks if hooks is not None else CleanupHooks()


def _to_pub_hooks(hk: CleanupHooks) -> op.PublicationHooks:
    return op.PublicationHooks(
        fsync_fn=hk.fsync_fn,
        stat_fn=hk.stat_fn,
        lstat_fn=hk.lstat_fn,
        ownership_verifier=hk.ownership_verifier,
    )


# ==============================================================================
# Request Model & Closed Enums (Section 3)
# ==============================================================================


def generate_cleanup_id(requested_stage: str, cleanup_mode: str) -> str:
    """Generate a deterministic-safe single-component cleanup_id."""
    ts_ms = int(time.time() * 1000)
    token = secrets.token_hex(4)
    mode_tag = cleanup_mode.replace("-", "_")
    raw = f"cln_{requested_stage}_{mode_tag}_{ts_ms}_{token}"
    return ep.validate_cleanup_id(raw[:120], internal=True)


def build_cleanup_request(
    run_id: str,
    execution_mode: str,
    cleanup_mode: str,
    requested_stage: str,
    *,
    reason: str = "explicit-cleanup",
    expected_graph_fingerprint: Optional[str] = None,
    expected_registry_fingerprint: Optional[str] = None,
    expected_publication_generation: Optional[Any] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Build and validate a canonical F-09C cleanup request."""
    rid = ep.validate_run_id(run_id, internal=False)
    emode = ep.validate_cleanup_execution_mode(execution_mode, internal=False)
    cmode = ep.validate_cleanup_mode(cleanup_mode, internal=False)
    sid = ep.validate_cleanup_stage_id(
        requested_stage,
        stage_registry=stage_registry,
        allow_alias=True,
        internal=False,
    )
    if not isinstance(reason, str) or not reason.strip():
        ep.fail_validation("Cleanup request 'reason' must be a non-empty string")
    for ch in ("\x00", "\n", "\r"):
        if ch in reason:
            ep.fail_validation("Cleanup request 'reason' contains forbidden control characters")

    graph_fp = (
        expected_graph_fingerprint
        if expected_graph_fingerprint is not None
        else ep.compute_stage_graph_fingerprint(stage_registry)
    )
    reg_fp = (
        expected_registry_fingerprint
        if expected_registry_fingerprint is not None
        else ep.compute_output_registry_fingerprint(output_registry, stage_registry=stage_registry)
    )

    req = {
        "run_id": rid,
        "execution_mode": emode,
        "cleanup_mode": cmode,
        "requested_stage": sid,
        "reason": reason.strip(),
        "expected_graph_fingerprint": graph_fp,
        "expected_registry_fingerprint": reg_fp,
        "expected_publication_generation": expected_publication_generation,
    }
    return validate_cleanup_request(
        req,
        stage_registry=stage_registry,
        output_registry=output_registry,
        internal=False,
    )


def validate_cleanup_request(
    request: Any,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    internal: bool = False,
) -> Dict[str, Any]:
    """Validate an F-09C cleanup request object.

    Raises ExecutionPlanValidationError (exit 2) when internal=False,
    or ExecutionPlanInternalError (exit 3) when internal=True.
    """
    err_fn = ep.fail_invariant if internal else ep.fail_validation
    if not isinstance(request, dict):
        err_fn("Cleanup request must be a dictionary")

    allowed_fields = set(ep.REQUIRED_CLEANUP_REQUEST_FIELDS)
    keys = set(request.keys())
    if "include_descendants" in keys:
        err_fn("Separate 'include_descendants' flag is forbidden in F-09C requests; use cleanup_mode enum")
    for forbidden_key in ("path", "paths", "target_path", "arbitrary_path", "files"):
        if forbidden_key in keys:
            err_fn(f"Arbitrary path field {forbidden_key!r} is forbidden in F-09C cleanup requests")

    missing = [k for k in ep.REQUIRED_CLEANUP_REQUEST_FIELDS if k not in keys]
    if missing:
        err_fn(f"Cleanup request missing required field(s): {missing}")
    unknown = sorted(keys - allowed_fields)
    if unknown:
        err_fn(f"Cleanup request contains unknown field(s): {unknown}")

    rid = ep.validate_run_id(request["run_id"], internal=internal)
    emode = ep.validate_cleanup_execution_mode(request["execution_mode"], internal=internal)
    cmode = ep.validate_cleanup_mode(request["cleanup_mode"], internal=internal)
    sid = ep.validate_cleanup_stage_id(
        request["requested_stage"],
        stage_registry=stage_registry,
        allow_alias=not internal,
        internal=internal,
    )

    reason = request["reason"]
    if not isinstance(reason, str) or not reason.strip():
        err_fn("Cleanup request 'reason' must be a non-empty string")
    for ch in ("\x00", "\n", "\r"):
        if ch in reason:
            err_fn("Cleanup request 'reason' contains forbidden control character")

    for fp_field in ("expected_graph_fingerprint", "expected_registry_fingerprint"):
        fp_val = request[fp_field]
        if not isinstance(fp_val, str) or not fp_val.strip():
            err_fn(f"Cleanup request '{fp_field}' must be a non-empty string")
        for ch in ("\x00", "\n", "\r"):
            if ch in fp_val:
                err_fn(f"Cleanup request '{fp_field}' contains forbidden control character")

    exp_gen = request["expected_publication_generation"]
    if exp_gen is not None:
        if isinstance(exp_gen, str):
            if not exp_gen.strip() or any(c in exp_gen for c in ("\x00", "\n", "\r", "/", "\\")):
                err_fn(f"Invalid expected_publication_generation {exp_gen!r}")
        elif isinstance(exp_gen, dict):
            for k, v in exp_gen.items():
                ep.validate_cleanup_stage_id(
                    k, stage_registry=stage_registry, allow_alias=False, internal=internal
                )
                if v is not None and (
                    not isinstance(v, str)
                    or not v.strip()
                    or any(c in v for c in ("\x00", "\n", "\r", "/", "\\"))
                ):
                    err_fn(f"Invalid expected_publication_generation value {v!r} for stage {k!r}")
        else:
            err_fn(
                "expected_publication_generation must be None, a string, or a stage->generation dict"
            )

    return {
        "run_id": rid,
        "execution_mode": emode,
        "cleanup_mode": cmode,
        "requested_stage": sid,
        "reason": reason.strip(),
        "expected_graph_fingerprint": request["expected_graph_fingerprint"],
        "expected_registry_fingerprint": request["expected_registry_fingerprint"],
        "expected_publication_generation": copy.deepcopy(exp_gen),
    }


# ==============================================================================
# Protected Paths & Containment Rules (Section 4 & Section 12)
# ==============================================================================


def _validate_rel_path_strict(rel_path: Any, *, internal: bool = False) -> str:
    """Validate relative path without traversal, absolute prefixes, wildcards, or control chars."""
    err_fn = ep.fail_invariant if internal else ep.fail_validation
    if not isinstance(rel_path, str) or not rel_path:
        err_fn(f"Relative path must be a non-empty string, got {rel_path!r}")
    for ch in ep._FORBIDDEN_PATH_CHARS:
        if ch in rel_path:
            err_fn(f"Relative path contains forbidden control character {ch!r}: {rel_path!r}")
    if any(ord(c) < 32 or ord(c) == 127 for c in rel_path):
        err_fn(f"Relative path contains ASCII control character: {rel_path!r}")
    if rel_path.startswith("/") or rel_path.startswith("\\") or "\\" in rel_path:
        err_fn(f"Absolute or backslash path is forbidden in cleanup manifest: {rel_path!r}")
    if "//" in rel_path or rel_path.endswith("/"):
        err_fn(f"Non-canonical relative path (empty segment or trailing slash): {rel_path!r}")
    parts = rel_path.split("/")
    for seg in parts:
        if not seg or seg in (".", ".."):
            err_fn(f"Dot or parent traversal segment is forbidden in cleanup path: {rel_path!r}")
    return rel_path


_DECLARATIVE_PLACEHOLDER_TOKENS: Tuple[str, ...] = tuple(
    f"<{ph}>" for ph in sorted(ep.ALLOWED_TEMPLATE_PLACEHOLDERS)
)


def validate_literal_frozen_member_name(name: Any, *, internal: bool = False) -> str:
    """Validate a single literal frozen member filename component.

    Supports literal names containing '[', ']', '<', '>', '{', '}', spaces, Unicode, and leading
    hyphens (e.g., 'sample[1].fa', 'sample<1>.fa', 'sample{1}.fa', 'muestra ñ.fa', '-leading.fa'),
    while rejecting NUL, '/', '\\', '.', '..', control characters, and unresolved glob/placeholder syntax.
    """
    err_fn = ep.fail_invariant if internal else ep.fail_validation
    if not isinstance(name, str) or not name:
        err_fn(f"Literal frozen member name must be a non-empty string, got {name!r}")
    if name in (".", ".."):
        err_fn(f"Dot or parent traversal segment is forbidden in literal member name: {name!r}")
    if "/" in name or "\\" in name:
        err_fn(f"Path separator is forbidden in literal member filename: {name!r}")
    for ch in ep._FORBIDDEN_PATH_CHARS:
        if ch in name:
            err_fn(f"Forbidden control character {ch!r} in literal member name: {name!r}")
    if any(ord(c) < 32 or ord(c) == 127 for c in name):
        err_fn(f"ASCII control character is forbidden in literal member name: {name!r}")
    if _has_unresolved_declarative_syntax(name):
        err_fn(f"Unresolved glob or declarative placeholder syntax in literal member name: {name!r}")
    return name


def _has_unresolved_declarative_syntax(rel_path: str) -> bool:
    """Distinguish unresolved declarative glob/placeholder syntax from validated literal member names."""
    if "*" in rel_path or "?" in rel_path:
        return True
    return any(tok in rel_path for tok in _DECLARATIVE_PLACEHOLDER_TOKENS)


def _has_wildcard_or_placeholder(rel_path: str) -> bool:
    return _has_unresolved_declarative_syntax(rel_path)


def is_protected_cleanup_path(
    relative_path: str,
    *,
    run_id: Optional[str] = None,
) -> Tuple[bool, Optional[str]]:
    """Determine if a path is protected from executable deletion under Section 4."""
    if not relative_path or relative_path in (".", "/"):
        return True, "protected-outdir-root"

    norm = relative_path.strip("/")
    parts = norm.split("/")
    top = parts[0]

    # Never delete shared roots themselves
    if norm in ep.SHARED_NEVER_DELETE_ROOTS:
        return True, f"protected-shared-root:{norm}"

    # Never delete protected pipeline infrastructure, inputs, databases, containers, logs, lock, evidence
    if top in {"00_inputs", "db", "containers", "Prueba", "logs", ".cleanup"}:
        return True, f"protected-root:{top}"

    if norm in {".metanexus-run.lock", "resume_plan.tsv", "run_status.tsv", ".checkpoints/12_summary.legacy"}:
        return True, f"protected-file:{norm}"

    # Under .staging: never delete .staging root, .staging/<run_id> root, or foreign-run staging/backups
    if top == ".staging":
        if len(parts) < 3:
            return True, "protected-staging-root"
        stg_run_id = parts[1]
        if run_id is not None and stg_run_id != run_id:
            return True, f"protected-foreign-run-staging:{stg_run_id}"

    return False, None


def _is_within_authorized_root(relative_path: str, authorized_root: str) -> bool:
    """Return True iff relative_path equals authorized_root or is a strict descendant component."""
    if not relative_path or not authorized_root:
        return False
    if relative_path == authorized_root:
        return True
    r_parts = tuple(relative_path.split("/"))
    a_parts = tuple(authorized_root.split("/"))
    return len(r_parts) > len(a_parts) and r_parts[: len(a_parts)] == a_parts


def _compute_authorized_root_for_product(stage_id: str, rendered_rel: str, ownership: str) -> str:
    """Derive the stage-owned authorized root for a product without ever authorizing shared roots."""
    if stage_id == ep.PIPELINE_SCOPE_ID:
        return rendered_rel.split("/")[0]
    if ownership == "checkpoint-metadata":
        return rendered_rel
    parts = rendered_rel.split("/")
    if parts[0] in {"05_binning", "12_summary", ".checkpoints", ".staging"}:
        if len(parts) >= 2:
            return f"{parts[0]}/{parts[1]}"
        return rendered_rel
    stage_root = ep._STAGE_OUTPUT_ROOTS.get(stage_id)
    if stage_root and stage_root not in ep.SHARED_NEVER_DELETE_ROOTS:
        return stage_root
    return parts[0]


# ==============================================================================
# Filesystem Inspection & Descriptor-Anchored Helpers (Strictly dir_fd / O_NOFOLLOW)
# ==============================================================================


def _check_hardlink_safety(rel_path: str, nlink: int) -> Tuple[bool, Optional[str]]:
    """M3 Guard: Reject regular files with unexpected hard links (st_nlink > 1)."""
    if int(nlink) != 1:
        return False, f"unexpected-hard-link-count:{int(nlink)}:{rel_path}"
    return True, None


def _verify_symlink_target_contained(
    outdir_real: str,
    rel_path: str,
    raw_target: str,
) -> Tuple[bool, Optional[str]]:
    """M11 Guard: Verify a symlink's target resolves strictly within outdir_real."""
    if not isinstance(raw_target, str) or not raw_target or "\x00" in raw_target:
        return False, f"invalid-symlink-target:{rel_path}"
    link_abs = os.path.join(outdir_real, *rel_path.split("/"))
    link_parent_abs = os.path.dirname(link_abs)
    if os.path.isabs(raw_target):
        lex_target = os.path.normpath(raw_target)
    else:
        lex_target = os.path.normpath(os.path.join(link_parent_abs, raw_target))
    if not (lex_target == outdir_real or lex_target.startswith(outdir_real + "/")):
        return False, f"external-symlink-target-rejected:{rel_path}"
    real_target = os.path.realpath(lex_target)
    if not (real_target == outdir_real or real_target.startswith(outdir_real + "/")):
        return False, f"external-symlink-realpath-rejected:{rel_path}"
    return True, None


def _open_trusted_outdir_fd(
    outdir_real: str,
    *,
    expected_dev: int,
    expected_ino: Optional[int] = None,
    hooks: CleanupHooks,
) -> int:
    """Open trusted OUTDIR anchor descriptor with O_RDONLY | O_DIRECTORY | O_NOFOLLOW and verify fstat."""
    st_before = hooks.lstat_fn(outdir_real)
    if stat.S_ISLNK(st_before.st_mode) or not stat.S_ISDIR(st_before.st_mode):
        raise OSError(errno.ENOTDIR, f"OUTDIR is a symlink or non-directory: {outdir_real!r}")
    if st_before.st_dev != expected_dev:
        raise OSError(errno.EXDEV, f"OUTDIR st_dev changed: expected={expected_dev}, actual={st_before.st_dev}")
    if expected_ino is not None and st_before.st_ino != expected_ino:
        raise OSError(errno.EINVAL, f"OUTDIR st_ino changed: expected={expected_ino}, actual={st_before.st_ino}")
    flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(outdir_real, flags)
    try:
        st_fd = os.fstat(fd)
        if not stat.S_ISDIR(st_fd.st_mode) or stat.S_ISLNK(st_fd.st_mode):
            raise OSError(errno.ENOTDIR, f"Opened OUTDIR fd is not a directory: {outdir_real!r}")
        if (st_fd.st_dev, st_fd.st_ino) != (st_before.st_dev, st_before.st_ino):
            raise OSError(errno.EINVAL, f"OUTDIR identity changed during open: {outdir_real!r}")
        return fd
    except Exception:
        os.close(fd)
        raise


@contextlib.contextmanager
def _open_verified_parent_dir_fd(
    outdir_real: str,
    outdir_fd: int,
    rel_path: str,
    *,
    outdir_dev: int,
    outdir_ino: Optional[int] = None,
    expected_parent_inodes: Optional[Dict[str, Tuple[int, int]]] = None,
    hooks: CleanupHooks,
) -> Iterator[Tuple[int, str, str, Dict[str, Tuple[int, int]]]]:
    """M12 Guard: Open each parent component step-by-step relative to outdir_fd using
    O_RDONLY | O_DIRECTORY | O_NOFOLLOW, verifying every component with stat(..., dir_fd=...)
    and fstat(child_fd), rejecting symlink parents, mount points, device changes, and inode replacement.
    Closes all intermediate descriptors via ExitStack.
    """
    st_root_fd = os.fstat(outdir_fd)
    if not stat.S_ISDIR(st_root_fd.st_mode) or st_root_fd.st_dev != outdir_dev:
        raise OSError(errno.ENOTDIR, "OUTDIR anchor descriptor invalid or device changed")
    if outdir_ino is not None and st_root_fd.st_ino != outdir_ino:
        raise OSError(errno.EINVAL, "OUTDIR anchor descriptor inode mismatch")
    st_root_path = hooks.lstat_fn(outdir_real)
    if (
        stat.S_ISLNK(st_root_path.st_mode)
        or not stat.S_ISDIR(st_root_path.st_mode)
        or (st_root_path.st_dev, st_root_path.st_ino) != (st_root_fd.st_dev, st_root_fd.st_ino)
    ):
        raise OSError(errno.EINVAL, "OUTDIR path identity diverged from anchor descriptor")

    parts = [p for p in rel_path.split("/") if p]
    if not parts:
        raise OSError(errno.EINVAL, f"Empty relative path: {rel_path!r}")
    parent_parts = parts[:-1]
    leaf = parts[-1]
    if leaf in (".", "..") or "\x00" in leaf or "/" in leaf:
        raise OSError(errno.EINVAL, f"Invalid leaf component {leaf!r}")

    dir_flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
    observed_parents: Dict[str, Tuple[int, int]] = {}

    with contextlib.ExitStack() as stack:
        cur_fd = outdir_fd
        cur_rel = ""
        cur_abs = outdir_real
        for seg in parent_parts:
            if seg in (".", "..") or "\x00" in seg or "/" in seg:
                raise OSError(errno.EINVAL, f"Invalid parent segment {seg!r}")
            cur_rel = f"{cur_rel}/{seg}" if cur_rel else seg
            cur_abs = os.path.join(cur_abs, seg)

            st_at = os.stat(seg, dir_fd=cur_fd, follow_symlinks=False)
            if hooks.lstat_fn is not os.lstat:
                st_hook = hooks.lstat_fn(cur_abs)
                if stat.S_ISLNK(st_hook.st_mode):
                    raise OSError(errno.ELOOP, f"symlink-parent-component:{seg}")
                if not stat.S_ISDIR(st_hook.st_mode):
                    raise OSError(errno.ENOTDIR, f"non-directory-parent-component:{seg}")
                if st_hook.st_dev != outdir_dev:
                    raise OSError(errno.EXDEV, f"cross-device-parent:{seg}")
            if stat.S_ISLNK(st_at.st_mode):
                raise OSError(errno.ELOOP, f"symlink-parent-component:{seg}")
            if not stat.S_ISDIR(st_at.st_mode):
                raise OSError(errno.ENOTDIR, f"non-directory-parent-component:{seg}")
            if hooks.ismount_fn(cur_abs):
                raise OSError(errno.EXDEV, f"mount-point-in-parent:{seg}")
            if st_at.st_dev != outdir_dev:
                raise OSError(errno.EXDEV, f"cross-device-parent:{seg}")

            child_fd = os.open(seg, dir_flags, dir_fd=cur_fd)
            stack.callback(os.close, child_fd)
            st_child = os.fstat(child_fd)
            if not stat.S_ISDIR(st_child.st_mode) or stat.S_ISLNK(st_child.st_mode):
                raise OSError(errno.ENOTDIR, f"non-directory-fd-parent:{seg}")
            if (st_child.st_dev, st_child.st_ino) != (st_at.st_dev, st_at.st_ino):
                raise OSError(errno.EINVAL, f"parent-inode-race-during-open:{seg}")
            if st_child.st_dev != outdir_dev:
                raise OSError(errno.EXDEV, f"cross-device-fd-parent:{seg}")
            if expected_parent_inodes is not None and cur_rel in expected_parent_inodes:
                exp_dev, exp_ino = expected_parent_inodes[cur_rel]
                if (int(st_child.st_dev), int(st_child.st_ino)) != (int(exp_dev), int(exp_ino)):
                    raise OSError(
                        errno.EINVAL,
                        f"parent-inode-replaced:{cur_rel}:expected={(exp_dev, exp_ino)},actual={(st_child.st_dev, st_child.st_ino)}",
                    )
            observed_parents[cur_rel] = (int(st_child.st_dev), int(st_child.st_ino))
            cur_fd = child_fd

        parent_rel = cur_rel if cur_rel else "."
        yield cur_fd, leaf, parent_rel, observed_parents


def _sha256_regular_file_at_dirfd(
    parent_fd: int,
    leaf: str,
    *,
    expected_dev: int,
    expected_ino: int,
    rel_path: str = "",
) -> str:
    """Compute SHA-256 of a regular file opened relative to verified parent_fd with O_NOFOLLOW."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(leaf, flags, dir_fd=parent_fd)
    try:
        st_fd = os.fstat(fd)
        if not stat.S_ISREG(st_fd.st_mode) or stat.S_ISLNK(st_fd.st_mode):
            raise OSError(errno.EINVAL, f"Not a regular file: {rel_path or leaf}")
        if (int(st_fd.st_dev), int(st_fd.st_ino)) != (int(expected_dev), int(expected_ino)):
            raise OSError(errno.EINVAL, f"File identity changed during dir_fd open: {rel_path or leaf}")
        ok_hl, hl_err = _check_hardlink_safety(rel_path or leaf, int(st_fd.st_nlink))
        if not ok_hl:
            raise OSError(errno.EMLINK, hl_err or "unexpected-hard-link-count")
        h = hashlib.sha256()
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            h.update(chunk)
        return h.hexdigest()
    finally:
        os.close(fd)


def _sha256_regular_file_nofollow(path_abs: str, *, hooks: CleanupHooks) -> str:
    """Compute SHA-256 of a regular file without following symlinks."""
    st_before = hooks.lstat_fn(path_abs)
    if stat.S_ISLNK(st_before.st_mode) or not stat.S_ISREG(st_before.st_mode):
        raise OSError(errno.EINVAL, f"Not a regular file: {path_abs}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(path_abs, flags)
    try:
        st_fd = os.fstat(fd)
        if not stat.S_ISREG(st_fd.st_mode) or (st_fd.st_dev, st_fd.st_ino) != (
            st_before.st_dev,
            st_before.st_ino,
        ):
            raise OSError(errno.EINVAL, f"File identity changed during open: {path_abs}")
        h = hashlib.sha256()
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            h.update(chunk)
        return h.hexdigest()
    finally:
        os.close(fd)


def _sha256_symlink_target(target_raw: str) -> str:
    return hashlib.sha256(target_raw.encode("utf-8", errors="surrogateescape")).hexdigest()


def _sha256_directory_entry(rel_path: str) -> str:
    return hashlib.sha256(f"dir:{rel_path}".encode("utf-8")).hexdigest()


def _verify_parent_chain_nofollow(
    outdir_real: str,
    rel_path: str,
    *,
    outdir_dev: int,
    hooks: CleanupHooks,
) -> Tuple[bool, Optional[str], str]:
    """Verify every existing ancestor from outdir_real to parent of rel_path is a real non-symlink,
    non-mount directory on the same device inside outdir_real using dir_fd traversal.
    """
    parts = [p for p in rel_path.split("/") if p]
    target_abs = os.path.join(outdir_real, *parts)
    if not os.path.lexists(outdir_real):
        return True, None, target_abs
    try:
        outdir_fd = _open_trusted_outdir_fd(outdir_real, expected_dev=outdir_dev, hooks=hooks)
    except OSError as exc:
        return False, f"outdir-anchor-open-failed:{exc}", outdir_real
    try:
        dir_flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
        with contextlib.ExitStack() as stack:
            cur_fd = outdir_fd
            cur_abs = outdir_real
            for seg in parts[:-1]:
                cur_abs = os.path.join(cur_abs, seg)
                try:
                    st_at = os.stat(seg, dir_fd=cur_fd, follow_symlinks=False)
                except FileNotFoundError:
                    break
                except OSError as exc:
                    return False, f"parent-lstat-failed:{exc}", cur_abs
                if hooks.lstat_fn is not os.lstat:
                    try:
                        st_at = hooks.lstat_fn(cur_abs)
                    except OSError as exc:
                        return False, f"parent-lstat-failed:{exc}", cur_abs
                if stat.S_ISLNK(st_at.st_mode):
                    return False, f"symlink-parent-component:{seg}", cur_abs
                if not stat.S_ISDIR(st_at.st_mode):
                    return False, f"non-directory-parent-component:{seg}", cur_abs
                if hooks.ismount_fn(cur_abs):
                    return False, f"mount-point-in-parent:{seg}", cur_abs
                if st_at.st_dev != outdir_dev:
                    return False, f"cross-device-parent:{seg}", cur_abs
                try:
                    child_fd = os.open(seg, dir_flags, dir_fd=cur_fd)
                except OSError as exc:
                    return False, f"parent-dirfd-open-failed:{seg}:{exc}", cur_abs
                stack.callback(os.close, child_fd)
                st_child = os.fstat(child_fd)
                if not stat.S_ISDIR(st_child.st_mode) or stat.S_ISLNK(st_child.st_mode):
                    return False, f"non-directory-parent-component:{seg}", cur_abs
                if (st_child.st_dev, st_child.st_ino) != (st_at.st_dev, st_at.st_ino):
                    return False, f"parent-inode-race:{seg}", cur_abs
                if st_child.st_dev != outdir_dev:
                    return False, f"cross-device-parent:{seg}", cur_abs
                cur_fd = child_fd
    finally:
        os.close(outdir_fd)
    return True, None, target_abs


def _inspect_disk_object_nofollow(
    outdir_real: str,
    rel_path: str,
    *,
    outdir_dev: int,
    hooks: CleanupHooks,
) -> Dict[str, Any]:
    """Inspect a single relative path under outdir_real using dir_fd-anchored stat(..., follow_symlinks=False)."""
    ok_parent, parent_err, target_abs = _verify_parent_chain_nofollow(
        outdir_real, rel_path, outdir_dev=outdir_dev, hooks=hooks
    )
    if not ok_parent:
        return {
            "exists": False,
            "conflict": True,
            "conflict_reason": parent_err or "parent-containment-violation",
            "expected_type": "invalid",
            "expected_fingerprint": None,
            "expected_symlink_target": None,
            "expected_link_count": None,
            "st_dev": None,
            "st_ino": None,
            "parent_inodes": {},
        }

    if not os.path.lexists(outdir_real):
        return {
            "exists": False,
            "conflict": False,
            "conflict_reason": None,
            "expected_type": "absent",
            "expected_fingerprint": None,
            "expected_symlink_target": None,
            "expected_link_count": None,
            "st_dev": None,
            "st_ino": None,
            "parent_inodes": {},
        }

    try:
        outdir_fd = _open_trusted_outdir_fd(outdir_real, expected_dev=outdir_dev, hooks=hooks)
    except OSError as exc:
        return {
            "exists": False,
            "conflict": True,
            "conflict_reason": f"outdir-open-error:{exc}",
            "expected_type": "invalid",
            "expected_fingerprint": None,
            "expected_symlink_target": None,
            "expected_link_count": None,
            "st_dev": None,
            "st_ino": None,
            "parent_inodes": {},
        }

    try:
        try:
            with _open_verified_parent_dir_fd(
                outdir_real,
                outdir_fd,
                rel_path,
                outdir_dev=outdir_dev,
                hooks=hooks,
            ) as (parent_fd, leaf, _parent_rel, observed_parents):
                try:
                    st_dirfd = os.stat(leaf, dir_fd=parent_fd, follow_symlinks=False)
                except FileNotFoundError:
                    return {
                        "exists": False,
                        "conflict": False,
                        "conflict_reason": None,
                        "expected_type": "absent",
                        "expected_fingerprint": None,
                        "expected_symlink_target": None,
                        "expected_link_count": None,
                        "st_dev": None,
                        "st_ino": None,
                        "parent_inodes": observed_parents,
                    }
                except OSError as exc:
                    return {
                        "exists": True,
                        "conflict": True,
                        "conflict_reason": f"lstat-error:{exc}",
                        "expected_type": "invalid",
                        "expected_fingerprint": None,
                        "expected_symlink_target": None,
                        "expected_link_count": None,
                        "st_dev": None,
                        "st_ino": None,
                        "parent_inodes": observed_parents,
                    }

                st = st_dirfd
                if hooks.lstat_fn is not os.lstat:
                    try:
                        st = hooks.lstat_fn(target_abs)
                    except OSError as exc:
                        return {
                            "exists": True,
                            "conflict": True,
                            "conflict_reason": f"lstat-error:{exc}",
                            "expected_type": "invalid",
                            "expected_fingerprint": None,
                            "expected_symlink_target": None,
                            "expected_link_count": None,
                            "st_dev": None,
                            "st_ino": None,
                            "parent_inodes": observed_parents,
                        }

                if hooks.ismount_fn(target_abs):
                    return {
                        "exists": True,
                        "conflict": True,
                        "conflict_reason": f"mount-point-rejected:{rel_path}",
                        "expected_type": "mount",
                        "expected_fingerprint": None,
                        "expected_symlink_target": None,
                        "expected_link_count": int(st.st_nlink),
                        "st_dev": int(st.st_dev),
                        "st_ino": int(st.st_ino),
                        "parent_inodes": observed_parents,
                    }

                if st.st_dev != outdir_dev:
                    return {
                        "exists": True,
                        "conflict": True,
                        "conflict_reason": f"cross-device-object:{rel_path}",
                        "expected_type": "cross-device",
                        "expected_fingerprint": None,
                        "expected_symlink_target": None,
                        "expected_link_count": int(st.st_nlink),
                        "st_dev": int(st.st_dev),
                        "st_ino": int(st.st_ino),
                        "parent_inodes": observed_parents,
                    }

                mode = st.st_mode
                if stat.S_ISLNK(mode):
                    try:
                        if hooks.readlink_fn is os.readlink:
                            raw_target = os.readlink(leaf, dir_fd=parent_fd)
                        else:
                            raw_target = hooks.readlink_fn(target_abs)
                    except OSError as exc:
                        return {
                            "exists": True,
                            "conflict": True,
                            "conflict_reason": f"readlink-error:{exc}",
                            "expected_type": "symlink",
                            "expected_fingerprint": None,
                            "expected_symlink_target": None,
                            "expected_link_count": int(st.st_nlink),
                            "st_dev": int(st.st_dev),
                            "st_ino": int(st.st_ino),
                            "parent_inodes": observed_parents,
                        }
                    ok_sym, sym_err = _verify_symlink_target_contained(outdir_real, rel_path, raw_target)
                    if not ok_sym:
                        return {
                            "exists": True,
                            "conflict": True,
                            "conflict_reason": sym_err or f"external-symlink-target-rejected:{rel_path}",
                            "expected_type": "symlink",
                            "expected_fingerprint": _sha256_symlink_target(raw_target),
                            "expected_symlink_target": raw_target,
                            "expected_link_count": int(st.st_nlink),
                            "st_dev": int(st.st_dev),
                            "st_ino": int(st.st_ino),
                            "parent_inodes": observed_parents,
                        }
                    return {
                        "exists": True,
                        "conflict": False,
                        "conflict_reason": None,
                        "expected_type": "symlink",
                        "expected_fingerprint": _sha256_symlink_target(raw_target),
                        "expected_symlink_target": raw_target,
                        "expected_link_count": int(st.st_nlink),
                        "st_dev": int(st.st_dev),
                        "st_ino": int(st.st_ino),
                        "parent_inodes": observed_parents,
                    }

                if stat.S_ISREG(mode):
                    ok_hl, hl_err = _check_hardlink_safety(rel_path, int(st.st_nlink))
                    if not ok_hl:
                        return {
                            "exists": True,
                            "conflict": True,
                            "conflict_reason": hl_err or f"unexpected-hard-link-count:{st.st_nlink}",
                            "expected_type": "file",
                            "expected_fingerprint": None,
                            "expected_symlink_target": None,
                            "expected_link_count": int(st.st_nlink),
                            "st_dev": int(st.st_dev),
                            "st_ino": int(st.st_ino),
                            "parent_inodes": observed_parents,
                        }
                    try:
                        fp = _sha256_regular_file_at_dirfd(
                            parent_fd,
                            leaf,
                            expected_dev=int(st_dirfd.st_dev),
                            expected_ino=int(st_dirfd.st_ino),
                            rel_path=rel_path,
                        )
                    except OSError as exc:
                        return {
                            "exists": True,
                            "conflict": True,
                            "conflict_reason": f"file-hash-error:{exc}",
                            "expected_type": "file",
                            "expected_fingerprint": None,
                            "expected_symlink_target": None,
                            "expected_link_count": int(st.st_nlink),
                            "st_dev": int(st.st_dev),
                            "st_ino": int(st.st_ino),
                            "parent_inodes": observed_parents,
                        }
                    return {
                        "exists": True,
                        "conflict": False,
                        "conflict_reason": None,
                        "expected_type": "file",
                        "expected_fingerprint": fp,
                        "expected_symlink_target": None,
                        "expected_link_count": int(st.st_nlink),
                        "st_dev": int(st.st_dev),
                        "st_ino": int(st.st_ino),
                        "parent_inodes": observed_parents,
                    }

                if stat.S_ISDIR(mode):
                    dir_flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
                    try:
                        dfd = os.open(leaf, dir_flags, dir_fd=parent_fd)
                    except OSError as exc:
                        return {
                            "exists": True,
                            "conflict": True,
                            "conflict_reason": f"directory-open-error:{exc}",
                            "expected_type": "invalid",
                            "expected_fingerprint": None,
                            "expected_symlink_target": None,
                            "expected_link_count": int(st.st_nlink),
                            "st_dev": int(st.st_dev),
                            "st_ino": int(st.st_ino),
                            "parent_inodes": observed_parents,
                        }
                    try:
                        st_dfd = os.fstat(dfd)
                        if (int(st_dfd.st_dev), int(st_dfd.st_ino)) != (int(st_dirfd.st_dev), int(st_dirfd.st_ino)):
                            return {
                                "exists": True,
                                "conflict": True,
                                "conflict_reason": f"directory-inode-race:{rel_path}",
                                "expected_type": "invalid",
                                "expected_fingerprint": None,
                                "expected_symlink_target": None,
                                "expected_link_count": int(st.st_nlink),
                                "st_dev": int(st.st_dev),
                                "st_ino": int(st.st_ino),
                                "parent_inodes": observed_parents,
                            }
                    finally:
                        os.close(dfd)
                    return {
                        "exists": True,
                        "conflict": False,
                        "conflict_reason": None,
                        "expected_type": "directory",
                        "expected_fingerprint": _sha256_directory_entry(rel_path),
                        "expected_symlink_target": None,
                        "expected_link_count": int(st.st_nlink),
                        "st_dev": int(st.st_dev),
                        "st_ino": int(st.st_ino),
                        "parent_inodes": observed_parents,
                    }

                # Special files (FIFO, socket, block/char device, unknown)
                kind_name = "special"
                if stat.S_ISFIFO(mode):
                    kind_name = "fifo"
                elif stat.S_ISSOCK(mode):
                    kind_name = "socket"
                elif stat.S_ISBLK(mode) or stat.S_ISCHR(mode):
                    kind_name = "device"
                return {
                    "exists": True,
                    "conflict": True,
                    "conflict_reason": f"forbidden-special-file:{kind_name}:{rel_path}",
                    "expected_type": kind_name,
                    "expected_fingerprint": None,
                    "expected_symlink_target": None,
                    "expected_link_count": int(st.st_nlink),
                    "st_dev": int(st.st_dev),
                    "st_ino": int(st.st_ino),
                    "parent_inodes": observed_parents,
                }
        except FileNotFoundError:
            return {
                "exists": False,
                "conflict": False,
                "conflict_reason": None,
                "expected_type": "absent",
                "expected_fingerprint": None,
                "expected_symlink_target": None,
                "expected_link_count": None,
                "st_dev": None,
                "st_ino": None,
                "parent_inodes": {},
            }
        except OSError as exc:
            return {
                "exists": False,
                "conflict": True,
                "conflict_reason": f"parent-dirfd-error:{exc}",
                "expected_type": "invalid",
                "expected_fingerprint": None,
                "expected_symlink_target": None,
                "expected_link_count": None,
                "st_dev": None,
                "st_ino": None,
                "parent_inodes": {},
            }
    finally:
        os.close(outdir_fd)


def _enumerate_tree_lstat_nofollow(
    outdir_real: str,
    root_rel: str,
    *,
    outdir_dev: int,
    hooks: CleanupHooks,
) -> Tuple[List[Dict[str, Any]], List[Tuple[str, str]]]:
    """Explicit lstat-based traversal of a directory tree under outdir_real.

    Never follows directory symlinks (symlinks are returned as leaf 'symlink' entries).
    Never uses glob.glob or Path.glob.
    Returns (discovered_entries, conflicts).
    """
    discovered: List[Dict[str, Any]] = []
    conflicts: List[Tuple[str, str]] = []

    root_info = _inspect_disk_object_nofollow(
        outdir_real, root_rel, outdir_dev=outdir_dev, hooks=hooks
    )
    if not root_info["exists"]:
        return discovered, conflicts
    if root_info["conflict"]:
        conflicts.append((root_rel, root_info["conflict_reason"] or "root-conflict"))
        return discovered, conflicts

    discovered.append({"relative_path": root_rel, **root_info})
    if root_info["expected_type"] != "directory":
        return discovered, conflicts

    stack: List[str] = [root_rel]
    while stack:
        cur_rel = stack.pop()
        cur_abs = os.path.join(outdir_real, *cur_rel.split("/"))
        try:
            names = sorted(os.listdir(cur_abs))
        except OSError as exc:
            conflicts.append((cur_rel, f"listdir-failed:{exc}"))
            continue
        for name in names:
            if name in (".", "..") or any(c in name for c in ("\x00", "\n", "\r", "/")):
                conflicts.append((cur_rel, f"invalid-child-filename:{name!r}"))
                continue
            child_rel = f"{cur_rel}/{name}"
            c_info = _inspect_disk_object_nofollow(
                outdir_real, child_rel, outdir_dev=outdir_dev, hooks=hooks
            )
            if c_info["conflict"]:
                conflicts.append((child_rel, c_info["conflict_reason"] or "child-conflict"))
                continue
            if not c_info["exists"]:
                continue
            discovered.append({"relative_path": child_rel, **c_info})
            if c_info["expected_type"] == "directory":
                stack.append(child_rel)

    return discovered, conflicts


# ==============================================================================
# F-09B Frozen Membership & Recovery State Lookup (Sections 7 & 8)
# ==============================================================================


def _load_stage_f09b_authority_readonly(
    outdir_real: str,
    stage_id: str,
    *,
    run_id: Optional[str] = None,
    hooks: CleanupHooks,
) -> Dict[str, Any]:
    """Load F-09B frozen membership and generation authority for stage_id strictly read-only.

    Sources (in order):
      1. .staging/<run_id_or_any>/<stage_id>/publication-state.json (when state == 'checkpointed')
      2. .checkpoints/<stage_id>.config (f09b_frozen_membership_json embedded during checkpointing)
    """
    result: Dict[str, Any] = {
        "found": False,
        "source": None,
        "run_id": None,
        "generation": None,
        "units": [],
        "error": None,
    }

    # 1. Check .staging/<run>/<stage_id>/publication-state.json
    staging_root = os.path.join(outdir_real, ep.STAGING_DIR_NAME)
    if os.path.lexists(staging_root):
        try:
            st_stg = hooks.lstat_fn(staging_root)
            if stat.S_ISDIR(st_stg.st_mode) and not stat.S_ISLNK(st_stg.st_mode):
                run_names = sorted(os.listdir(staging_root))
                if run_id and run_id in run_names:
                    run_names = [run_id] + [r for r in run_names if r != run_id]
                for rname in run_names:
                    s_dir = os.path.join(staging_root, rname, stage_id)
                    if not os.path.lexists(s_dir):
                        continue
                    st_s = hooks.lstat_fn(s_dir)
                    if stat.S_ISLNK(st_s.st_mode) or not stat.S_ISDIR(st_s.st_mode):
                        continue
                    intent_abs = os.path.join(s_dir, ep.PUBLICATION_INTENT_FILENAME)
                    intent_data, intent_err = op._read_intent_readonly_safe(intent_abs)
                    if intent_err:
                        result["error"] = intent_err
                        return result
                    if intent_data and intent_data.get("state") == "checkpointed":
                        gen_val = intent_data.get("generation") or op.compute_publication_generation(
                            intent_data
                        )
                        try:
                            ep.validate_publication_generation(
                                gen_val, run_id=intent_data.get("run_id"), internal=True
                            )
                        except ep.ExecutionPlanError as exc:
                            result["error"] = f"invalid-f09b-intent-generation:{exc}"
                            return result
                        result["found"] = True
                        result["source"] = f".staging/{rname}/{stage_id}/{ep.PUBLICATION_INTENT_FILENAME}"
                        result["run_id"] = intent_data.get("run_id")
                        result["generation"] = gen_val
                        result["units"] = intent_data.get("units", [])
                        return result
        except OSError:
            pass

    # 2. Check .checkpoints/<stage_id>.config for f09b_frozen_membership_json
    cfg_abs = os.path.join(outdir_real, ".checkpoints", f"{stage_id}.config")
    if os.path.lexists(cfg_abs):
        try:
            st_cfg = hooks.lstat_fn(cfg_abs)
            if stat.S_ISREG(st_cfg.st_mode) and not stat.S_ISLNK(st_cfg.st_mode):
                flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
                fd = os.open(cfg_abs, flags)
                try:
                    raw_cfg = os.read(fd, 16 * 1024 * 1024).decode("utf-8", errors="replace")
                finally:
                    os.close(fd)
                for line in raw_cfg.splitlines():
                    if line.startswith("f09b_frozen_membership_json="):
                        raw_json = line.split("=", 1)[1].strip()
                        doc = json.loads(raw_json)
                        if isinstance(doc, dict) and isinstance(doc.get("units"), list):
                            gen_val = doc.get("generation")
                            ep.validate_publication_generation(
                                gen_val, run_id=doc.get("run_id"), internal=True
                            )
                            if "generation_schema_version" in doc:
                                if doc["generation_schema_version"] != ep.PUBLICATION_GENERATION_SCHEMA_VERSION:
                                    raise ValueError(
                                        f"Unsupported generation_schema_version: {doc['generation_schema_version']!r}"
                                    )
                            result["found"] = True
                            result["source"] = f".checkpoints/{stage_id}.config"
                            result["run_id"] = doc.get("run_id")
                            result["generation"] = gen_val
                            result["units"] = doc.get("units", [])
                            return result
        except Exception as exc:
            result["error"] = f"corrupt-f09b-config-metadata:{exc}"
            return result

    return result


# ==============================================================================
# Cleanup Evidence Inspection & Persistence (Section 5 & Section 11)
# ==============================================================================


def _read_json_file_nofollow(path_abs: str, *, hooks: CleanupHooks) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    if not os.path.lexists(path_abs):
        return None, None
    try:
        st = hooks.lstat_fn(path_abs)
    except OSError as exc:
        return None, f"lstat-error:{exc}"
    if stat.S_ISLNK(st.st_mode):
        return None, "symlink-rejected"
    if not stat.S_ISREG(st.st_mode):
        return None, "non-regular-file"
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path_abs, flags)
    except OSError as exc:
        return None, f"open-error:{exc}"
    try:
        raw = os.read(fd, 32 * 1024 * 1024)
    finally:
        os.close(fd)
    try:
        doc = json.loads(raw.decode("utf-8"))
    except Exception as exc:
        return None, f"json-decode-error:{exc}"
    if not isinstance(doc, dict):
        return None, "json-not-object"
    return doc, None


ALLOWED_CLEANUP_INTENT_INITIAL_STATES: Tuple[str, ...] = (
    "intent-persisted",
    "BLOCKED",
    "RECOVERY_REQUIRED",
    "COMPLETE",
)

ALLOWED_CLEANUP_INTENT_TRANSITIONS: Dict[str, Set[str]] = {
    "intent-persisted": {"executing", "COMPLETE", "FAILED", "FAILED_PARTIAL"},
    "executing": {"COMPLETE", "FAILED", "FAILED_PARTIAL"},
    "COMPLETE": set(),
    "BLOCKED": set(),
    "RECOVERY_REQUIRED": set(),
    "FAILED": set(),
    "FAILED_PARTIAL": set(),
}

EVIDENCE_BINDING_FIELDS: Tuple[str, ...] = (
    "run_id",
    "cleanup_id",
    "manifest_sha256",
    "lock_st_dev",
    "lock_st_ino",
    "owner_pid",
    "registry_fingerprint",
    "graph_fingerprint",
)


def _verify_record_internal_binding_consistency(
    rid: str,
    cid: str,
    intent_doc: Optional[Dict[str, Any]],
    manifest_doc: Optional[Dict[str, Any]],
    result_doc: Optional[Dict[str, Any]],
    *,
    internal: bool = True,
) -> None:
    """Verify identity and binding consistency across intent, manifest, and result within a record."""
    err_fn = ep.fail_invariant if internal else ep.fail_validation
    docs = [d for d in (intent_doc, manifest_doc, result_doc) if isinstance(d, dict)]
    if not docs:
        return
    for d in docs:
        if d.get("run_id") != rid:
            err_fn(f"Foreign or mismatched run_id {d.get('run_id')!r} inside .cleanup/{rid}/{cid}")
        d_cid = d.get("cleanup_id")
        if d_cid is not None and d_cid != cid:
            err_fn(f"Mismatched cleanup_id {d_cid!r} inside .cleanup/{rid}/{cid}")

    if manifest_doc is not None:
        validate_cleanup_manifest(manifest_doc, internal=internal)
        m_sha = manifest_doc.get("manifest_sha256")
        for d in (intent_doc, result_doc):
            if isinstance(d, dict) and d.get("manifest_sha256") != m_sha:
                err_fn(
                    f"Mismatched manifest_sha256 across evidence files in .cleanup/{rid}/{cid}: "
                    f"{d.get('manifest_sha256')!r} != {m_sha!r}"
                )

    ref = docs[0]
    for fld in ("lock_st_dev", "lock_st_ino", "owner_pid", "registry_fingerprint", "graph_fingerprint"):
        ref_val = ref.get(fld)
        if ref_val is None:
            continue
        for d in docs[1:]:
            d_val = d.get(fld)
            if d_val is not None and d_val != ref_val:
                err_fn(
                    f"Mismatched binding field {fld!r} across evidence files in .cleanup/{rid}/{cid}: "
                    f"{d_val!r} != {ref_val!r}"
                )


def inspect_cleanup_evidence_readonly(
    outdir: str,
    run_id: str,
    *,
    hooks: Optional[CleanupHooks] = None,
) -> Dict[str, Any]:
    """Read-only inspection of .cleanup/<run_id>/ and foreign run evidence roots."""
    hk = _default_hooks(hooks)
    rid = ep.validate_run_id(run_id, internal=False)
    norm_out = os.path.normpath(os.path.abspath(outdir))
    if not os.path.lexists(norm_out):
        return {
            "cleanup_root_exists": False,
            "owned_records": [],
            "foreign_runs": [],
            "corrupt_error": None,
            "writes_performed": False,
        }
    st_out = hk.lstat_fn(norm_out)
    if stat.S_ISLNK(st_out.st_mode) or not stat.S_ISDIR(st_out.st_mode):
        ep.fail_invariant("OUTDIR is a symlink or non-directory during cleanup evidence inspection")

    outdir_real = os.path.realpath(norm_out)
    cleanup_root = os.path.join(outdir_real, ep.CLEANUP_DIR_NAME)
    if not os.path.lexists(cleanup_root):
        return {
            "cleanup_root_exists": False,
            "owned_records": [],
            "foreign_runs": [],
            "corrupt_error": None,
            "writes_performed": False,
        }

    st_cr = hk.lstat_fn(cleanup_root)
    if stat.S_ISLNK(st_cr.st_mode) or not stat.S_ISDIR(st_cr.st_mode):
        ep.fail_invariant(".cleanup root is a symlink or non-directory")

    foreign_runs: List[str] = []
    owned_records: List[Dict[str, Any]] = []

    for rname in sorted(os.listdir(cleanup_root)):
        r_abs = os.path.join(cleanup_root, rname)
        st_r = hk.lstat_fn(r_abs)
        if stat.S_ISLNK(st_r.st_mode) or not stat.S_ISDIR(st_r.st_mode):
            ep.fail_invariant(f"Invalid symlink or non-directory under .cleanup: {rname!r}")
        if rname != rid:
            foreign_runs.append(rname)
            continue

        for cid in sorted(os.listdir(r_abs)):
            c_abs = os.path.join(r_abs, cid)
            st_c = hk.lstat_fn(c_abs)
            if stat.S_ISLNK(st_c.st_mode) or not stat.S_ISDIR(st_c.st_mode):
                ep.fail_invariant(f"Invalid symlink or non-directory cleanup record: {cid!r}")
            intent_doc, intent_err = _read_json_file_nofollow(
                os.path.join(c_abs, ep.CLEANUP_INTENT_FILENAME), hooks=hk
            )
            manifest_doc, manifest_err = _read_json_file_nofollow(
                os.path.join(c_abs, ep.CLEANUP_MANIFEST_FILENAME), hooks=hk
            )
            result_doc, result_err = _read_json_file_nofollow(
                os.path.join(c_abs, ep.CLEANUP_RESULT_FILENAME), hooks=hk
            )
            if intent_err or manifest_err or result_err:
                ep.fail_invariant(
                    f"Corrupt cleanup evidence in {cid!r}: intent={intent_err}, manifest={manifest_err}, result={result_err}"
                )
            _verify_record_internal_binding_consistency(
                rid, cid, intent_doc, manifest_doc, result_doc, internal=True
            )
            owned_records.append(
                {
                    "cleanup_id": cid,
                    "evidence_dir": f"{ep.CLEANUP_DIR_NAME}/{rid}/{cid}",
                    "intent": intent_doc,
                    "manifest": manifest_doc,
                    "result": result_doc,
                }
            )

    return {
        "cleanup_root_exists": True,
        "owned_records": owned_records,
        "foreign_runs": foreign_runs,
        "corrupt_error": None,
        "writes_performed": False,
    }


def _create_exclusive_cleanup_evidence_dir(
    outdir_real: str,
    run_id: str,
    cleanup_id: str,
    *,
    explicit_cleanup_id: bool,
    outdir_dev: int,
    outdir_ino: Optional[int] = None,
    hooks: CleanupHooks,
) -> str:
    """Create ${OUTDIR}/.cleanup/<run_id>/<cleanup_id>/ exclusively via dir_fd mkdir.

    Never reuses an existing directory or overwrites another cleanup operation.
    Collision rules:
      - explicit user cleanup_id exists -> exit 2 (ExecutionPlanValidationError)
      - generated cleanup_id collision  -> exit 3 (ExecutionPlanInternalError)
    """
    pub_hk = _to_pub_hooks(hooks)
    run_rel = f"{ep.CLEANUP_DIR_NAME}/{run_id}"
    op._mkdir_safe_inside_outdir(outdir_real, run_rel, after_mutation=True, hooks=pub_hk)

    evidence_rel = f"{run_rel}/{cleanup_id}"
    outdir_fd = _open_trusted_outdir_fd(
        outdir_real, expected_dev=outdir_dev, expected_ino=outdir_ino, hooks=hooks
    )
    try:
        with _open_verified_parent_dir_fd(
            outdir_real,
            outdir_fd,
            evidence_rel,
            outdir_dev=outdir_dev,
            outdir_ino=outdir_ino,
            hooks=hooks,
        ) as (run_dir_fd, leaf_cid, _parent_rel, _obs_parents):
            try:
                os.mkdir(leaf_cid, 0o755, dir_fd=run_dir_fd)
            except FileExistsError:
                if explicit_cleanup_id:
                    ep.fail_validation(
                        f"Explicit cleanup_id {cleanup_id!r} already exists at {evidence_rel!r}; "
                        "refusing to overwrite prior cleanup evidence"
                    )
                ep.fail_invariant(
                    f"Generated cleanup_id {cleanup_id!r} collided with existing directory {evidence_rel!r}"
                )
            hooks.fsync_fn(run_dir_fd)
    finally:
        os.close(outdir_fd)

    return op._assert_no_symlink_components(
        outdir_real, evidence_rel, allow_missing_tail=False, after_mutation=True, hooks=pub_hk
    )


def _atomic_persist_cleanup_json(
    outdir_real: str,
    rel_path: str,
    doc: Dict[str, Any],
    *,
    allow_overwrite: bool = False,
    hooks: CleanupHooks,
) -> str:
    """Atomically write JSON file inside an existing .cleanup/<run_id>/<cleanup_id>/ directory and fsync file + parent."""
    pub_hk = _to_pub_hooks(hooks)
    parent_rel = os.path.dirname(rel_path)
    parent_abs = op._assert_no_symlink_components(
        outdir_real, parent_rel, allow_missing_tail=False, after_mutation=True, hooks=pub_hk
    )
    st_parent = hooks.lstat_fn(parent_abs)
    if stat.S_ISLNK(st_parent.st_mode) or not stat.S_ISDIR(st_parent.st_mode):
        ep.fail_invariant(f"Cleanup evidence parent directory is invalid: {parent_rel!r}")
    target_abs = op._assert_no_symlink_components(
        outdir_real, rel_path, allow_missing_tail=True, after_mutation=True, hooks=pub_hk
    )
    if not allow_overwrite and os.path.lexists(target_abs):
        ep.fail_invariant(f"Refusing to overwrite immutable cleanup evidence file: {rel_path!r}")
    payload = (json.dumps(doc, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")
    op.atomic_write_bytes(
        target_abs, payload, outdir_real=outdir_real, after_mutation=True, hooks=pub_hk
    )
    return target_abs


def _verify_persisted_evidence_binding_on_disk(
    intent_abs: str,
    manifest_abs: str,
    expected_binding: Dict[str, Any],
    *,
    hooks: CleanupHooks,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Read and verify that persisted intent and manifest match expected identity, binding, and manifest_sha256."""
    on_disk_intent, i_err = _read_json_file_nofollow(intent_abs, hooks=hooks)
    if i_err or on_disk_intent is None:
        ep.fail_invariant(f"Failed to read persisted cleanup-intent.json for state update: {i_err}")
    on_disk_manifest, m_err = _read_json_file_nofollow(manifest_abs, hooks=hooks)
    if m_err or on_disk_manifest is None:
        ep.fail_invariant(f"Failed to read persisted cleanup-manifest.json for state update: {m_err}")

    exp_sha = expected_binding["manifest_sha256"]
    if (
        on_disk_manifest.get("manifest_sha256") != exp_sha
        or compute_manifest_sha256(on_disk_manifest) != exp_sha
        or on_disk_intent.get("manifest_sha256") != exp_sha
    ):
        ep.fail_invariant("Cleanup manifest_sha256 mismatch detected during state update")

    for fld in EVIDENCE_BINDING_FIELDS:
        exp_val = expected_binding.get(fld)
        if on_disk_intent.get(fld) != exp_val:
            ep.fail_invariant(
                f"Cleanup intent binding mismatch on {fld!r}: expected={exp_val!r}, actual={on_disk_intent.get(fld)!r}"
            )
        if on_disk_manifest.get(fld) != exp_val:
            ep.fail_invariant(
                f"Cleanup manifest binding mismatch on {fld!r}: expected={exp_val!r}, actual={on_disk_manifest.get(fld)!r}"
            )

    return on_disk_intent, on_disk_manifest


def _update_cleanup_intent_state(
    outdir_real: str,
    intent_rel: str,
    manifest_abs: str,
    new_status: str,
    *,
    expected_binding: Dict[str, Any],
    hooks: CleanupHooks,
) -> Dict[str, Any]:
    """Transition cleanup-intent.json state after verifying identity, manifest hash, binding, and allowed transition."""
    intent_abs = os.path.join(outdir_real, *intent_rel.split("/"))
    on_disk_intent, _on_disk_manifest = _verify_persisted_evidence_binding_on_disk(
        intent_abs, manifest_abs, expected_binding, hooks=hooks
    )
    old_status = str(on_disk_intent.get("status") or "")
    allowed_next = ALLOWED_CLEANUP_INTENT_TRANSITIONS.get(old_status, set())
    if new_status not in allowed_next:
        ep.fail_invariant(
            f"Disallowed cleanup intent state transition from {old_status!r} to {new_status!r}"
        )
    updated_intent = dict(on_disk_intent)
    updated_intent["status"] = new_status
    _atomic_persist_cleanup_json(
        outdir_real, intent_rel, updated_intent, allow_overwrite=True, hooks=hooks
    )
    return updated_intent


# ==============================================================================
# Canonical Immutable Manifest Construction & Validation (Section 6)
# ==============================================================================


def _compute_operation_id(
    operation: str,
    stage_id: str,
    product_id: str,
    relative_path: str,
) -> str:
    raw = f"{operation}|{stage_id}|{product_id}|{relative_path}"
    digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()[:16]
    return f"op_{stage_id}_{digest}"


def _canonical_entry_sort_key(entry: Dict[str, Any]) -> Tuple[int, int, int, int, str, str]:
    """Deterministic canonical ordering key:
      Phase 0: remove-checkpoint for .done (ordered by stage display order)
      Phase 1: owned product / staging / backup removals (children strictly before parents: -depth, non-dir before dir)
      Phase 2: remove-checkpoint for .config (ordered by stage display order)
      Phase 3: block entries
      Phase 4: preserve entries
    """
    op_name = entry["operation"]
    rel = entry["relative_path"]
    sid = entry["stage_id"]
    stg_order = ep.STAGE_DISPLAY_ORDER.get(sid, 999)
    depth = len(rel.split("/"))
    is_dir = 1 if (entry["expected_type"] == "directory" or op_name == "remove-empty-directory") else 0

    if op_name == "remove-checkpoint" and rel.endswith(".done"):
        return (0, stg_order, 0, 0, rel, entry["product_id"])
    if op_name in {
        "unlink-file",
        "unlink-symlink",
        "remove-empty-directory",
        "remove-staging-unit",
        "remove-backup-unit",
    }:
        return (1, -depth, is_dir, stg_order, rel, entry["product_id"])
    if op_name == "remove-checkpoint" and rel.endswith(".config"):
        return (2, stg_order, 0, 0, rel, entry["product_id"])
    if op_name == "block":
        return (3, stg_order, -depth, is_dir, rel, entry["product_id"])
    return (4, stg_order, depth, is_dir, rel, entry["product_id"])


def _canonical_manifest_payload_for_hash(manifest: Dict[str, Any]) -> Dict[str, Any]:
    """Extract canonical hashable structure of a cleanup manifest."""
    return {
        "schema_version": manifest["schema_version"],
        "pipeline": manifest["pipeline"],
        "run_id": manifest["run_id"],
        "cleanup_mode": manifest["cleanup_mode"],
        "requested_stage": manifest["requested_stage"],
        "affected_stages": list(manifest["affected_stages"]),
        "expected_graph_fingerprint": manifest["expected_graph_fingerprint"],
        "expected_registry_fingerprint": manifest["expected_registry_fingerprint"],
        "expected_publication_generation": manifest["expected_publication_generation"],
        "entries": [
            {k: entry[k] for k in ep.REQUIRED_CLEANUP_MANIFEST_ENTRY_FIELDS}
            for entry in manifest["entries"]
        ],
    }


def serialize_canonical_manifest_json(manifest: Dict[str, Any]) -> str:
    """Serialize canonical JSON for manifest_sha256 calculation."""
    payload = _canonical_manifest_payload_for_hash(manifest)
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def compute_manifest_sha256(manifest: Dict[str, Any]) -> str:
    """Compute SHA-256 over the canonical JSON serialization of the manifest."""
    canonical_str = serialize_canonical_manifest_json(manifest)
    return hashlib.sha256(canonical_str.encode("utf-8")).hexdigest()


def validate_cleanup_manifest(
    manifest: Any,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    internal: bool = True,
) -> None:
    """Validate every invariant of an F-09C canonical cleanup manifest (Section 6).

    Raises ExecutionPlanInternalError (exit 3) when internal=True,
    or ExecutionPlanValidationError (exit 2) when internal=False.
    """
    err_fn = ep.fail_invariant if internal else ep.fail_validation
    if stage_registry is None:
        stage_registry = ep.AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = ep.AUTHORITATIVE_OUTPUT_REGISTRY

    if not isinstance(manifest, dict):
        err_fn("Cleanup manifest must be a dict")

    if manifest.get("schema_version") != CLEANUP_SCHEMA_VERSION:
        err_fn(
            f"Invalid cleanup manifest schema_version: {manifest.get('schema_version')!r}"
        )

    pipeline = manifest.get("pipeline")
    if not isinstance(pipeline, dict) or (
        pipeline.get("name") != PIPELINE_NAME
        or pipeline.get("version") != PIPELINE_VERSION
        or pipeline.get("release_status") != PIPELINE_RELEASE_STATUS
    ):
        err_fn("Invalid pipeline identity in cleanup manifest")

    rid = ep.validate_run_id(manifest.get("run_id"), internal=internal)
    cmode = ep.validate_cleanup_mode(manifest.get("cleanup_mode"), internal=internal)
    req_sid = ep.validate_cleanup_stage_id(
        manifest.get("requested_stage"),
        stage_registry=stage_registry,
        allow_alias=False,
        internal=internal,
    )

    expected_closure = ep.derive_cleanup_stage_closure(
        req_sid, cmode, stage_registry=stage_registry, internal=internal
    )
    affected = manifest.get("affected_stages")
    if not isinstance(affected, list) or affected != expected_closure:
        err_fn(
            f"Cleanup manifest affected_stages {affected!r} does not match F-08 closure {expected_closure!r}"
        )

    entries = manifest.get("entries")
    if not isinstance(entries, list):
        err_fn("Cleanup manifest 'entries' must be a list")

    valid_stage_ids = {s["stage_id"] for s in stage_registry} | {ep.PIPELINE_SCOPE_ID}
    required_entry_keys = set(ep.REQUIRED_CLEANUP_MANIFEST_ENTRY_FIELDS)
    seen_op_ids: Set[str] = set()
    seen_exec_paths: Dict[str, str] = {}
    exec_dir_paths: Set[str] = set()
    exec_all_paths: List[Tuple[int, str, str]] = []

    for idx, entry in enumerate(entries):
        if not isinstance(entry, dict):
            err_fn(f"Manifest entry at index {idx} must be a dict")
        ekeys = set(entry.keys())
        if ekeys != required_entry_keys:
            err_fn(
                f"Manifest entry at index {idx} must have exact keys {sorted(required_entry_keys)}, got {sorted(ekeys)}"
            )

        op_id = entry["operation_id"]
        if not isinstance(op_id, str) or not op_id.strip():
            err_fn(f"Manifest entry at index {idx} has empty operation_id")
        if op_id in seen_op_ids:
            err_fn(f"Duplicate operation_id {op_id!r} in cleanup manifest")
        seen_op_ids.add(op_id)

        op_name = entry["operation"]
        if op_name in ep.CLEANUP_FORBIDDEN_OPERATIONS or op_name == "remove-owned-tree":
            err_fn(f"Forbidden operation {op_name!r} in cleanup manifest")
        if not isinstance(op_name, str) or op_name not in ep.CLEANUP_ALL_OPERATIONS:
            err_fn(f"Unknown operation {op_name!r} in cleanup manifest")

        esid = entry["stage_id"]
        if not isinstance(esid, str) or esid not in valid_stage_ids:
            err_fn(f"Unknown stage_id {esid!r} in cleanup manifest entry {op_id!r}")
        if op_name in ep.CLEANUP_EXECUTABLE_OPERATIONS and esid == ep.PIPELINE_SCOPE_ID:
            err_fn(f"Executable operation {op_id!r} cannot target synthetic 'pipeline' stage")
        if op_name in ep.CLEANUP_EXECUTABLE_OPERATIONS and esid not in affected:
            err_fn(
                f"Executable operation {op_id!r} targets stage {esid!r} outside affected closure {affected!r}"
            )

        pid = entry["product_id"]
        if not isinstance(pid, str) or not pid.strip():
            err_fn(f"Invalid product_id {pid!r} in cleanup manifest entry {op_id!r}")

        rel = _validate_rel_path_strict(entry["relative_path"], internal=internal)
        auth_root = _validate_rel_path_strict(entry["authorized_root"], internal=internal)

        if op_name in ep.CLEANUP_EXECUTABLE_OPERATIONS:
            if _has_wildcard_or_placeholder(rel) or _has_wildcard_or_placeholder(auth_root):
                err_fn(
                    f"Wildcard or unresolved placeholder in executable manifest entry {op_id!r}: {rel!r}"
                )
            if not _is_within_authorized_root(rel, auth_root):
                err_fn(
                    f"Executable path {rel!r} lies outside authorized_root {auth_root!r} in entry {op_id!r}"
                )
            if auth_root in ep.SHARED_NEVER_DELETE_ROOTS:
                err_fn(
                    f"Shared root {auth_root!r} cannot be an executable authorized_root in entry {op_id!r}"
                )

        ownership = entry["ownership"]
        if not isinstance(ownership, str) or ownership not in ep.OUTPUT_OWNERSHIP_VALUES:
            err_fn(f"Invalid ownership {ownership!r} in manifest entry {op_id!r}")

        c_scope = entry["cleanup_scope"]
        if not isinstance(c_scope, str) or c_scope not in ep.CLEANUP_SCOPES:
            err_fn(f"Invalid cleanup_scope {c_scope!r} in manifest entry {op_id!r}")

        if op_name in ep.CLEANUP_EXECUTABLE_OPERATIONS:
            if c_scope in {"never", "shared"}:
                err_fn(
                    f"Executable operation {op_id!r} has non-deletable cleanup_scope={c_scope!r}"
                )
            if ownership not in {"pipeline-owned", "pipeline-temporary", "checkpoint-metadata"}:
                err_fn(
                    f"Executable operation {op_id!r} has non-deletable ownership={ownership!r}"
                )

        exp_type = entry["expected_type"]
        if exp_type not in {"file", "symlink", "directory", "absent", "invalid", "mount", "fifo", "socket", "device", "special", "cross-device"}:
            err_fn(f"Invalid expected_type {exp_type!r} in manifest entry {op_id!r}")

        if op_name in ep.CLEANUP_EXECUTABLE_OPERATIONS:
            if op_name == "unlink-file" and exp_type != "file":
                err_fn(f"unlink-file requires expected_type='file', got {exp_type!r}")
            if op_name == "unlink-symlink" and exp_type != "symlink":
                err_fn(f"unlink-symlink requires expected_type='symlink', got {exp_type!r}")
            if op_name == "remove-empty-directory" and exp_type != "directory":
                err_fn(f"remove-empty-directory requires expected_type='directory', got {exp_type!r}")
            if op_name == "remove-checkpoint" and exp_type != "file":
                err_fn(f"remove-checkpoint requires expected_type='file', got {exp_type!r}")

            if rel in seen_exec_paths:
                err_fn(
                    f"Duplicate or contradictory executable operation on path {rel!r}: {seen_exec_paths[rel]} vs {op_name}"
                )
            seen_exec_paths[rel] = op_name
            if exp_type == "directory" or op_name == "remove-empty-directory":
                exec_dir_paths.add(rel)
            exec_all_paths.append((idx, rel, op_name))

    # Enforce children strictly before parents for all executable operations
    dir_index_map: Dict[str, int] = {}
    for idx, rel, op_name in exec_all_paths:
        if rel in exec_dir_paths:
            dir_index_map[rel] = idx
    for idx, rel, _op_name in exec_all_paths:
        parts = rel.split("/")
        for k in range(1, len(parts)):
            ancestor = "/".join(parts[:k])
            if ancestor in dir_index_map and dir_index_map[ancestor] < idx:
                err_fn(
                    f"Parent directory {ancestor!r} (index {dir_index_map[ancestor]}) scheduled before child {rel!r} (index {idx})"
                )

    # Validate optional live-ownership binding fields when present in manifest
    if manifest.get("cleanup_id") is not None:
        ep.validate_cleanup_id(manifest["cleanup_id"], internal=internal)
    for int_fld in ("lock_st_dev", "lock_st_ino"):
        val = manifest.get(int_fld)
        if val is not None and (not isinstance(val, int) or isinstance(val, bool) or val < 0):
            err_fn(f"Invalid {int_fld}={val!r} in cleanup manifest")
    if manifest.get("owner_pid") is not None:
        opid = manifest["owner_pid"]
        if not isinstance(opid, int) or isinstance(opid, bool) or opid <= 0:
            err_fn(f"Invalid owner_pid={opid!r} in cleanup manifest")
    if manifest.get("registry_fingerprint") is not None:
        if manifest["registry_fingerprint"] != manifest.get("expected_registry_fingerprint"):
            err_fn("Manifest registry_fingerprint does not match expected_registry_fingerprint")
    if manifest.get("graph_fingerprint") is not None:
        if manifest["graph_fingerprint"] != manifest.get("expected_graph_fingerprint"):
            err_fn("Manifest graph_fingerprint does not match expected_graph_fingerprint")

    # Verify manifest_sha256 matches canonical serialization
    rec_sha = manifest.get("manifest_sha256")
    comp_sha = compute_manifest_sha256(manifest)
    if not isinstance(rec_sha, str) or rec_sha != comp_sha:
        err_fn(
            f"Cleanup manifest_sha256 mismatch: recorded={rec_sha!r}, computed={comp_sha!r}"
        )


# ==============================================================================
# Phase 1: Closure Derivation, F-09B Gate, Expansion & Preflight (Sections 6-10)
# ==============================================================================


def _verify_record_matches_live_ownership(
    rec: Dict[str, Any],
    *,
    run_id: str,
    live_ownership: Optional[Dict[str, Any]],
    allow_terminated_crash_owner: bool = False,
) -> Tuple[bool, Optional[str]]:
    """Verify a persisted cleanup record is bound to the active live F-06 ownership and run_id.

    Rewriting run_id and recomputing hashes cannot bypass live ownership because:
      1. intent, manifest, and result must all carry matching lock_st_dev, lock_st_ino, owner_pid,
         registry_fingerprint, graph_fingerprint, and manifest_sha256;
      2. lock_st_dev and lock_st_ino must match the live held F-06 lock inode;
      3. owner_pid must match the live lock owner_pid (or, for crash reconciliation of an interrupted
         attempt, the crashed process must no longer be alive while lock inode and generation match);
      4. any entry publication_generation must belong to run_id (never a foreign run_id prefix).
    """
    m = rec.get("manifest")
    i = rec.get("intent")
    r = rec.get("result")
    if not isinstance(m, dict) or not isinstance(i, dict):
        return False, "missing-intent-or-manifest"

    rec_sha = m.get("manifest_sha256")
    if not isinstance(rec_sha, str) or compute_manifest_sha256(m) != rec_sha:
        return False, "manifest-sha256-mismatch"
    if i.get("manifest_sha256") != rec_sha:
        return False, "intent-manifest-sha256-mismatch"
    if isinstance(r, dict) and r.get("manifest_sha256") != rec_sha:
        return False, "result-manifest-sha256-mismatch"

    for ent in m.get("entries", []):
        if not isinstance(ent, dict):
            continue
        pgen = ent.get("publication_generation")
        if isinstance(pgen, str) and pgen.startswith("gen_"):
            if not pgen.startswith(f"gen_{run_id}_"):
                return False, f"entry-publication-generation-run-id-mismatch:{pgen}"

    if live_ownership is None:
        return True, None

    live_dev = int(live_ownership["lock_st_dev"])
    live_ino = int(live_ownership["lock_st_ino"])
    live_pid = int(live_ownership["owner_pid"])

    docs_to_check = [i, m] + ([r] if isinstance(r, dict) else [])
    for doc in docs_to_check:
        doc_dev = doc.get("lock_st_dev")
        doc_ino = doc.get("lock_st_ino")
        doc_pid = doc.get("owner_pid")
        if doc_dev is None or doc_ino is None or doc_pid is None:
            return False, "evidence-missing-live-ownership-binding"
        if (int(doc_dev), int(doc_ino)) != (live_dev, live_ino):
            return False, f"evidence-lock-inode-mismatch:recorded={(doc_dev, doc_ino)},live={(live_dev, live_ino)}"
        if int(doc_pid) != live_pid:
            if not allow_terminated_crash_owner:
                return False, f"evidence-owner-pid-mismatch:recorded={doc_pid},live={live_pid}"
            # For crash reconciliation across subprocess restart: crashed PID must no longer hold the lock / be alive
            if op._process_holds_lock_inode(int(doc_pid), live_dev, live_ino):
                return False, f"evidence-owner-pid-still-active:{doc_pid}"

    return True, None


def _find_matching_prior_cleanup_records(
    owned_records: List[Dict[str, Any]],
    *,
    run_id: str,
    requested_stage: str,
    cleanup_mode: str,
    affected_stages: List[str],
    live_ownership: Optional[Dict[str, Any]] = None,
) -> Tuple[Optional[Dict[str, Any]], List[Dict[str, Any]], List[str]]:
    """Identify prior COMPLETE record and prior FAILED_PARTIAL / in-progress records for this closure."""
    latest_complete: Optional[Dict[str, Any]] = None
    partial_records: List[Dict[str, Any]] = []
    binding_rejections: List[str] = []

    for rec in owned_records:
        m = rec.get("manifest")
        r = rec.get("result")
        i = rec.get("intent")
        if not isinstance(m, dict):
            continue
        if (
            m.get("requested_stage") == requested_stage
            and m.get("cleanup_mode") == cleanup_mode
            and m.get("affected_stages") == affected_stages
        ):
            if isinstance(r, dict) and r.get("status") == "COMPLETE":
                ok_bind, bind_err = _verify_record_matches_live_ownership(
                    rec,
                    run_id=run_id,
                    live_ownership=live_ownership,
                    allow_terminated_crash_owner=False,
                )
                if ok_bind:
                    latest_complete = rec
                else:
                    binding_rejections.append(f"rejected-complete-evidence:{rec.get('cleanup_id')}:{bind_err}")
            elif isinstance(r, dict) and r.get("status") == "FAILED_PARTIAL":
                ok_bind, bind_err = _verify_record_matches_live_ownership(
                    rec,
                    run_id=run_id,
                    live_ownership=live_ownership,
                    allow_terminated_crash_owner=True,
                )
                if ok_bind:
                    partial_records.append(rec)
                else:
                    binding_rejections.append(f"rejected-partial-evidence:{rec.get('cleanup_id')}:{bind_err}")
            elif isinstance(r, dict) and r.get("status") == "FAILED":
                binding_rejections.append(f"prior-failed-cleanup-record:{rec.get('cleanup_id')}")
            elif r is None and isinstance(i, dict) and i.get("status") in {"intent-persisted", "executing", "COMPLETE"}:
                ok_bind, bind_err = _verify_record_matches_live_ownership(
                    rec,
                    run_id=run_id,
                    live_ownership=live_ownership,
                    allow_terminated_crash_owner=True,
                )
                if ok_bind:
                    partial_records.append(rec)
                else:
                    binding_rejections.append(f"rejected-inprogress-evidence:{rec.get('cleanup_id')}:{bind_err}")

    return latest_complete, partial_records, binding_rejections


def _build_phase1_plan_and_manifest(
    outdir: str,
    request: Dict[str, Any],
    *,
    live_ownership: Optional[Dict[str, Any]] = None,
    template_values: Optional[Dict[str, str]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[CleanupHooks] = None,
) -> Dict[str, Any]:
    """Execute Phase-1 read-only inspection, F-09B gate, frozen-membership check, and manifest construction."""
    hk = _default_hooks(hooks)
    if stage_registry is None:
        stage_registry = ep.AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = ep.AUTHORITATIVE_OUTPUT_REGISTRY

    req = validate_cleanup_request(
        request,
        stage_registry=stage_registry,
        output_registry=output_registry,
        internal=False,
    )
    rid = req["run_id"]
    emode = req["execution_mode"]
    cmode = req["cleanup_mode"]
    req_sid = req["requested_stage"]

    if hk.before_step_hook is not None:
        hk.before_step_hook("before-manifest-generation", {"request": req})

    # Verify graph and registry fingerprints against authoritative sources
    actual_graph_fp = ep.compute_stage_graph_fingerprint(stage_registry)
    actual_reg_fp = ep.compute_output_registry_fingerprint(
        output_registry, stage_registry=stage_registry
    )
    fingerprint_conflicts: List[str] = []
    if req["expected_graph_fingerprint"] != actual_graph_fp:
        fingerprint_conflicts.append(
            f"graph-fingerprint-drift:expected={req['expected_graph_fingerprint']},actual={actual_graph_fp}"
        )
    if req["expected_registry_fingerprint"] != actual_reg_fp:
        fingerprint_conflicts.append(
            f"registry-fingerprint-drift:expected={req['expected_registry_fingerprint']},actual={actual_reg_fp}"
        )

    affected_stages = ep.derive_cleanup_stage_closure(
        req_sid, cmode, stage_registry=stage_registry, internal=False
    )
    affected_set = set(affected_stages)

    norm_out = os.path.normpath(os.path.abspath(outdir))
    outdir_exists = os.path.lexists(norm_out)
    outdir_real = norm_out
    outdir_dev = 0
    outdir_ino = 0
    if outdir_exists:
        st_out = hk.lstat_fn(norm_out)
        if stat.S_ISLNK(st_out.st_mode) or not stat.S_ISDIR(st_out.st_mode):
            ep.fail_invariant(f"OUTDIR is a symlink or non-directory: {norm_out!r}")
        outdir_real = os.path.realpath(norm_out)
        st_real = hk.lstat_fn(outdir_real)
        outdir_dev = int(st_real.st_dev)
        outdir_ino = int(st_real.st_ino)

    # Read-only inspection of prior cleanup evidence for idempotence / partial retry
    ev_info = inspect_cleanup_evidence_readonly(outdir_real, rid, hooks=hk)
    latest_complete_rec, partial_records, evidence_binding_rejections = _find_matching_prior_cleanup_records(
        ev_info["owned_records"],
        run_id=rid,
        requested_stage=req_sid,
        cleanup_mode=cmode,
        affected_stages=affected_stages,
        live_ownership=live_ownership,
    )

    # Paths already deleted in prior FAILED_PARTIAL / interrupted attempts of the SAME run_id
    prior_partial_deleted_paths: Set[str] = set()
    for prec in partial_records:
        pm = prec.get("manifest")
        if isinstance(pm, dict):
            for pentry in pm.get("entries", []):
                if pentry.get("operation") in ep.CLEANUP_EXECUTABLE_OPERATIONS:
                    p_rel = pentry.get("relative_path")
                    if isinstance(p_rel, str) and not os.path.lexists(
                        os.path.join(outdir_real, *p_rel.split("/"))
                    ):
                        prior_partial_deleted_paths.add(p_rel)

    # Inspect F-09B recovery state for all affected stages (strictly read-only)
    pub_hk = _to_pub_hooks(hk)
    stage_recovery: Dict[str, Dict[str, Any]] = {}
    recovery_required_reasons: List[str] = list(evidence_binding_rejections)
    phase1_block_reasons: List[str] = list(fingerprint_conflicts)

    for sid in affected_stages:
        insp = op.inspect_stage_recovery(
            outdir_real,
            sid,
            run_id=rid,
            template_values=template_values,
            output_registry=output_registry,
            stage_registry=stage_registry,
            hooks=pub_hk,
        )
        cls = insp["classification"]
        rsn = insp["reason"]

        # Account for state-aware retry after FAILED_PARTIAL where F-09C itself already unlinked .done
        # and/or a subset of finals while preserving .config as diagnostic metadata (Section 11 & 13)
        if partial_records and cls in {"config-no-done", "invalid-state"}:
            done_rel = f".checkpoints/{sid}.done"
            if done_rel in prior_partial_deleted_paths and rsn in {
                "config-present-without-done",
                "config-without-valid-publication",
                "checkpoint-present-with-invalid-finals",
            }:
                insp = dict(insp)
                insp["classification"] = "clean"
                insp["reason"] = "partial-cleanup-retry-in-progress"
                cls = "clean"

        stage_recovery[sid] = insp

        if cls == "invalid-state":
            ep.fail_invariant(
                f"F-09B recovery inspection reported invalid-state for stage '{sid}': {rsn}"
            )
        elif cls in {
            "backup-only",
            "published-unverified",
            "verified-no-config",
            "config-no-done",
            "recovery-required",
        }:
            recovery_required_reasons.append(f"{sid}:{cls}:{rsn}")
        elif cls == "checkpointed-backup-residual":
            if not insp.get("automatic_recovery_allowed", False):
                recovery_required_reasons.append(
                    f"{sid}:checkpointed-backup-residual-unverified-or-foreign:{rsn}"
                )
        elif cls == "staging-residual":
            # Check if the residual staging belongs to this run_id with a valid intent
            runs_found = insp.get("runs_found", [])
            for rf in runs_found:
                if rf["run_id"] == rid:
                    if rf.get("state") is None:
                        recovery_required_reasons.append(
                            f"{sid}:staging-residual-without-intent:{rid}"
                        )

    entries: List[Dict[str, Any]] = []
    seen_exec_paths: Set[str] = set()
    preserved_products: List[Dict[str, Any]] = []
    phase1_parent_inodes: Dict[str, Tuple[int, int]] = {}
    phase1_leaf_inodes: Dict[str, Tuple[int, int]] = {}

    def _record_phase1_inodes(rel_path: str, info_obj: Dict[str, Any]) -> None:
        p_inodes = info_obj.get("parent_inodes")
        if isinstance(p_inodes, dict):
            for k_rel, v_id in p_inodes.items():
                if isinstance(v_id, tuple) and len(v_id) == 2:
                    phase1_parent_inodes[k_rel] = (int(v_id[0]), int(v_id[1]))
        s_dev = info_obj.get("st_dev")
        s_ino = info_obj.get("st_ino")
        if s_dev is not None and s_ino is not None:
            ident = (int(s_dev), int(s_ino))
            phase1_leaf_inodes[rel_path] = ident
            if info_obj.get("expected_type") == "directory":
                phase1_parent_inodes[rel_path] = ident

    def _add_entry(
        *,
        product_id: str,
        stage_id: str,
        relative_path: str,
        authorized_root: str,
        ownership: str,
        cleanup_scope: str,
        expected_type: str,
        expected_fingerprint: Optional[str],
        expected_symlink_target: Optional[str],
        expected_link_count: Optional[int],
        publication_generation: Optional[str],
        operation: str,
        reason: str,
    ) -> None:
        if operation in ep.CLEANUP_EXECUTABLE_OPERATIONS:
            if relative_path in seen_exec_paths:
                return
            seen_exec_paths.add(relative_path)
        op_id = _compute_operation_id(operation, stage_id, product_id, relative_path)
        ent = {
            "operation_id": op_id,
            "product_id": product_id,
            "stage_id": stage_id,
            "relative_path": relative_path,
            "authorized_root": authorized_root,
            "ownership": ownership,
            "cleanup_scope": cleanup_scope,
            "expected_type": expected_type,
            "expected_fingerprint": expected_fingerprint,
            "expected_symlink_target": expected_symlink_target,
            "expected_link_count": expected_link_count,
            "publication_generation": publication_generation,
            "operation": operation,
            "reason": reason,
        }
        entries.append(ent)
        if operation == "preserve":
            preserved_products.append(ent)

    # 1. Process all products in AUTHORITATIVE_OUTPUT_REGISTRY
    products_by_stage: Dict[str, List[Dict[str, Any]]] = {}
    for prod in output_registry:
        psid = prod["stage_id"]
        products_by_stage.setdefault(psid, []).append(prod)

    # Preserve all pipeline-scoped, unaffected-stage, shared, and never products
    for prod in output_registry:
        psid = prod["stage_id"]
        pid = prod["product_id"]
        raw_rel = prod["relative_path"]
        ownership = prod["ownership"]
        c_scope = prod["cleanup_scope"]

        try:
            rendered_rel = ep.render_output_path(
                prod, template_values, allow_unresolved=(psid not in affected_set)
            )
        except ep.ExecutionPlanError:
            rendered_rel = raw_rel

        auth_root = _compute_authorized_root_for_product(psid, rendered_rel, ownership)

        if psid == ep.PIPELINE_SCOPE_ID or psid not in affected_set:
            _add_entry(
                product_id=pid,
                stage_id=psid,
                relative_path=rendered_rel,
                authorized_root=auth_root,
                ownership=ownership,
                cleanup_scope=c_scope,
                expected_type="absent",
                expected_fingerprint=None,
                expected_symlink_target=None,
                expected_link_count=None,
                publication_generation=None,
                operation="preserve",
                reason="pipeline-infrastructure-preserved"
                if psid == ep.PIPELINE_SCOPE_ID
                else "unaffected-stage-preserved",
            )
            continue

        if c_scope in {"never", "shared"}:
            _add_entry(
                product_id=pid,
                stage_id=psid,
                relative_path=rendered_rel,
                authorized_root=auth_root,
                ownership=ownership,
                cleanup_scope=c_scope,
                expected_type="absent",
                expected_fingerprint=None,
                expected_symlink_target=None,
                expected_link_count=None,
                publication_generation=None,
                operation="preserve",
                reason=f"cleanup-scope-{c_scope}-preserved",
            )
            continue

        # Product is an eligible executable delete candidate for an affected stage:
        # Check if it targets a protected path (Section 4)
        is_prot, prot_reason = is_protected_cleanup_path(rendered_rel, run_id=rid)
        if is_prot or ownership not in {"pipeline-owned", "pipeline-temporary", "checkpoint-metadata"}:
            blk_rsn = prot_reason or f"protected-ownership:{ownership}"
            phase1_block_reasons.append(f"protected-delete-candidate:{pid}:{rendered_rel}:{blk_rsn}")
            _add_entry(
                product_id=pid,
                stage_id=psid,
                relative_path=rendered_rel,
                authorized_root=auth_root,
                ownership=ownership,
                cleanup_scope=c_scope,
                expected_type="absent",
                expected_fingerprint=None,
                expected_symlink_target=None,
                expected_link_count=None,
                publication_generation=None,
                operation="block",
                reason=blk_rsn,
            )

    # Preserve any foreign-run staging, backups, or foreign cleanup evidence found on disk
    has_foreign_staging = False
    if outdir_exists:
        stg_root_abs = os.path.join(outdir_real, ep.STAGING_DIR_NAME)
        if os.path.lexists(stg_root_abs) and stat.S_ISDIR(hk.lstat_fn(stg_root_abs).st_mode):
            for rname in sorted(os.listdir(stg_root_abs)):
                if rname != rid:
                    has_foreign_staging = True
                    _add_entry(
                        product_id="foreign_run_staging",
                        stage_id=ep.PIPELINE_SCOPE_ID,
                        relative_path=f"{ep.STAGING_DIR_NAME}/{rname}",
                        authorized_root=ep.STAGING_DIR_NAME,
                        ownership="pipeline-temporary",
                        cleanup_scope="never",
                        expected_type="directory",
                        expected_fingerprint=None,
                        expected_symlink_target=None,
                        expected_link_count=None,
                        publication_generation=None,
                        operation="preserve",
                        reason=f"foreign-run-staging-preserved:{rname}",
                    )
        for frun in ev_info["foreign_runs"]:
            _add_entry(
                product_id="foreign_run_cleanup_evidence",
                stage_id=ep.PIPELINE_SCOPE_ID,
                relative_path=f"{ep.CLEANUP_DIR_NAME}/{frun}",
                authorized_root=ep.CLEANUP_DIR_NAME,
                ownership="log-status",
                cleanup_scope="never",
                expected_type="directory",
                expected_fingerprint=None,
                expected_symlink_target=None,
                expected_link_count=None,
                publication_generation=None,
                operation="preserve",
                reason=f"foreign-cleanup-evidence-preserved:{frun}",
            )

    # 2. Expand eligible products and authorized residuals for each affected stage
    exp_gen_req = req["expected_publication_generation"]
    resolved_stage_generations: Dict[str, str] = {}

    for sid in affected_stages:
        if not outdir_exists:
            continue

        f09b_auth = _load_stage_f09b_authority_readonly(
            outdir_real, sid, run_id=rid, hooks=hk
        )
        if f09b_auth["error"]:
            ep.fail_invariant(
                f"Corrupt F-09B authority metadata for stage '{sid}': {f09b_auth['error']}"
            )
        pub_gen = f09b_auth["generation"]
        if pub_gen is None and stage_recovery[sid]["classification"] == "staging-residual":
            stg_intent_abs = os.path.join(
                outdir_real, ep.STAGING_DIR_NAME, rid, sid, ep.PUBLICATION_INTENT_FILENAME
            )
            if os.path.lexists(stg_intent_abs):
                stg_data, stg_err = op._read_intent_readonly_safe(stg_intent_abs)
                if stg_err:
                    ep.fail_invariant(f"Invalid staging intent at {stg_intent_abs}: {stg_err}")
                if isinstance(stg_data, dict) and stg_data.get("run_id") == rid:
                    raw_sgen = stg_data.get("generation")
                    ep.validate_publication_generation(raw_sgen, run_id=rid, internal=True)
                    pub_gen = raw_sgen
        if isinstance(pub_gen, str) and pub_gen:
            resolved_stage_generations[sid] = pub_gen

        # Verify expected_publication_generation strictly (including for staging-residual)
        expected_sid_gen: Optional[str] = None
        if isinstance(exp_gen_req, str):
            expected_sid_gen = exp_gen_req
        elif isinstance(exp_gen_req, dict) and sid in exp_gen_req:
            expected_sid_gen = exp_gen_req[sid]

        if expected_sid_gen is not None and pub_gen != expected_sid_gen:
            phase1_block_reasons.append(
                f"publication-generation-mismatch:{sid}:expected={expected_sid_gen},actual={pub_gen}"
            )
            _add_entry(
                product_id=f"{sid}_generation_gate",
                stage_id=sid,
                relative_path=f".checkpoints/{sid}.config",
                authorized_root=f".checkpoints/{sid}.config",
                ownership="checkpoint-metadata",
                cleanup_scope="stage-and-descendants",
                expected_type="file",
                expected_fingerprint=None,
                expected_symlink_target=None,
                expected_link_count=None,
                publication_generation=pub_gen,
                operation="block",
                reason=f"publication-generation-mismatch:expected={expected_sid_gen},actual={pub_gen}",
            )

        # Build frozen membership lookup for this stage: {outdir_rel_path: member_record}
        frozen_by_rel: Dict[str, Dict[str, Any]] = {}
        unit_finals: List[str] = []
        if f09b_auth["found"]:
            for u_rec in f09b_auth["units"]:
                u_final = u_rec["final_path"]
                u_type = u_rec.get("unit_type", "")
                unit_finals.append(u_final)
                if u_type == "single-file":
                    # Single-file unit: its sole frozen member maps directly to u_final
                    f_members = u_rec.get("frozen_membership", [])
                    if f_members:
                        frozen_by_rel[u_final] = f_members[0]
                    # If u_final lives under a stage-owned directory (not a shared root), record ancestor dir(s)
                    if "/" in u_final:
                        parts_uf = u_final.split("/")
                        for k in range(1, len(parts_uf)):
                            anc_dir = "/".join(parts_uf[:k])
                            if anc_dir not in ep.SHARED_NEVER_DELETE_ROOTS:
                                frozen_by_rel.setdefault(
                                    anc_dir,
                                    {
                                        "relative_path": ".",
                                        "type": "directory",
                                        "fingerprint": _sha256_directory_entry(anc_dir),
                                    },
                                )
                else:
                    # Directory-root or rooted-file-set unit: u_final itself is the unit root directory
                    if u_final not in ep.SHARED_NEVER_DELETE_ROOTS:
                        frozen_by_rel.setdefault(
                            u_final,
                            {
                                "relative_path": ".",
                                "type": "directory",
                                "fingerprint": _sha256_directory_entry(u_final),
                            },
                        )
                    for m_rec in u_rec.get("frozen_membership", []):
                        m_rel = m_rec["relative_path"]
                        full_rel = u_final if m_rel == "." else f"{u_final}/{m_rel}"
                        frozen_by_rel[full_rel] = m_rec

        stage_prods = products_by_stage.get(sid, [])
        eligible_prods = [
            p
            for p in stage_prods
            if p["cleanup_scope"] in {"stage-only", "stage-and-descendants"}
            and p["ownership"] in {"pipeline-owned", "pipeline-temporary", "checkpoint-metadata"}
            and not is_protected_cleanup_path(
                ep.render_output_path(p, template_values, allow_unresolved=True), run_id=rid
            )[0]
        ]

        # Separate checkpoints from analytical/temporary stage products
        ckpt_prods = [p for p in eligible_prods if p["ownership"] == "checkpoint-metadata"]
        data_prods = [p for p in eligible_prods if p["ownership"] != "checkpoint-metadata"]
        has_fileset_prod = any(p["path_kind"] == "file-set" for p in data_prods)

        # Evaluate checkpoints on disk
        for cprod in ckpt_prods:
            c_rel = cprod["relative_path"]
            c_info = _inspect_disk_object_nofollow(
                outdir_real, c_rel, outdir_dev=outdir_dev, hooks=hk
            )
            if not c_info["exists"]:
                continue
            if c_info["conflict"] or c_info["expected_type"] != "file":
                rsn = c_info["conflict_reason"] or f"invalid-checkpoint-type:{c_info['expected_type']}"
                phase1_block_reasons.append(f"checkpoint-conflict:{c_rel}:{rsn}")
                _add_entry(
                    product_id=cprod["product_id"],
                    stage_id=sid,
                    relative_path=c_rel,
                    authorized_root=c_rel,
                    ownership="checkpoint-metadata",
                    cleanup_scope=cprod["cleanup_scope"],
                    expected_type=c_info["expected_type"],
                    expected_fingerprint=c_info["expected_fingerprint"],
                    expected_symlink_target=c_info["expected_symlink_target"],
                    expected_link_count=c_info["expected_link_count"],
                    publication_generation=pub_gen,
                    operation="block",
                    reason=rsn,
                )
            else:
                _record_phase1_inodes(c_rel, c_info)
                _add_entry(
                    product_id=cprod["product_id"],
                    stage_id=sid,
                    relative_path=c_rel,
                    authorized_root=c_rel,
                    ownership="checkpoint-metadata",
                    cleanup_scope=cprod["cleanup_scope"],
                    expected_type="file",
                    expected_fingerprint=c_info["expected_fingerprint"],
                    expected_symlink_target=None,
                    expected_link_count=c_info["expected_link_count"],
                    publication_generation=pub_gen,
                    operation="remove-checkpoint",
                    reason=f"invalidate-checkpoint:{c_rel}",
                )

        # Determine stage owned top-level roots on disk (never shared roots)
        owned_roots: List[Tuple[str, Dict[str, Any]]] = []
        seen_roots: Set[str] = set()
        for dprod in data_prods:
            try:
                rendered = ep.render_output_path(dprod, template_values, allow_unresolved=False)
            except ep.ExecutionPlanError:
                rendered = ep.render_output_path(dprod, template_values, allow_unresolved=True)
            auth_root = _compute_authorized_root_for_product(sid, rendered, dprod["ownership"])
            if auth_root not in seen_roots and auth_root not in ep.SHARED_NEVER_DELETE_ROOTS:
                seen_roots.add(auth_root)
                owned_roots.append((auth_root, dprod))

        # Build index of literal/template registered product paths for this stage
        literal_prod_by_rel: Dict[str, Dict[str, Any]] = {}
        tree_prod_by_rel: Dict[str, Dict[str, Any]] = {}
        fileset_prods: List[Tuple[str, Dict[str, Any]]] = []
        for dprod in data_prods:
            try:
                rendered = ep.render_output_path(dprod, template_values, allow_unresolved=False)
            except ep.ExecutionPlanError:
                rendered = ep.render_output_path(dprod, template_values, allow_unresolved=True)
            if dprod["path_kind"] == "file-set":
                parent_dir = rendered.rsplit("/", 1)[0] if "/" in rendered else "."
                fileset_prods.append((parent_dir, dprod))
            elif dprod["path_kind"] == "directory-tree":
                tree_prod_by_rel[rendered] = dprod
                literal_prod_by_rel[rendered] = dprod
            else:
                literal_prod_by_rel[rendered] = dprod

        def _match_product_for_rel(rel_p: str, default_prod: Dict[str, Any]) -> Dict[str, Any]:
            if os.path.basename(rel_p) == ep.EMPTY_RESULT_MARKER_FILENAME:
                for dprod in data_prods:
                    if dprod.get("empty_policy") == "valid-empty-with-marker":
                        return dprod
                return default_prod
            if rel_p in literal_prod_by_rel:
                return literal_prod_by_rel[rel_p]
            # Check if under a registered directory-tree product
            best_len = -1
            best_p: Optional[Dict[str, Any]] = None
            for t_rel, t_prod in tree_prod_by_rel.items():
                if _is_within_authorized_root(rel_p, t_rel) and len(t_rel) > best_len:
                    best_len = len(t_rel)
                    best_p = t_prod
            if best_p is not None:
                return best_p
            # Check if direct member of a registered file-set parent
            rel_parent = rel_p.rsplit("/", 1)[0] if "/" in rel_p else "."
            for fs_parent, fs_prod in fileset_prods:
                if rel_parent == fs_parent:
                    return fs_prod
            return default_prod

        # Enumerate live disk objects under owned roots and cross-check against F-09B frozen membership
        live_seen_under_stage: Set[str] = set()
        any_live_data_exists = False

        for auth_root, root_prod in owned_roots:
            discovered, conflicts = _enumerate_tree_lstat_nofollow(
                outdir_real, auth_root, outdir_dev=outdir_dev, hooks=hk
            )
            for c_path, c_rsn in conflicts:
                phase1_block_reasons.append(f"filesystem-conflict:{sid}:{c_path}:{c_rsn}")
                _add_entry(
                    product_id=root_prod["product_id"],
                    stage_id=sid,
                    relative_path=c_path,
                    authorized_root=auth_root,
                    ownership=root_prod["ownership"],
                    cleanup_scope=root_prod["cleanup_scope"],
                    expected_type="invalid",
                    expected_fingerprint=None,
                    expected_symlink_target=None,
                    expected_link_count=None,
                    publication_generation=pub_gen,
                    operation="block",
                    reason=c_rsn,
                )

            if discovered:
                any_live_data_exists = True

            for item in discovered:
                rel_p = item["relative_path"]
                live_seen_under_stage.add(rel_p)
                matched_prod = _match_product_for_rel(rel_p, root_prod)
                obj_type = item["expected_type"]
                is_validated_empty_marker = False

                # Section 10 (F-09D): Empty-result marker ownership, foreign-run protection, & schema validation
                if os.path.basename(rel_p) == ep.EMPTY_RESULT_MARKER_FILENAME:
                    exp_marker_rel = ep.resolve_stage_empty_marker_rel_path(sid)
                    if rel_p != exp_marker_rel or obj_type != "file":
                        rsn = f"invalid-or-misplaced-empty-result-marker:{rel_p}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue
                    m_abs = os.path.join(outdir_real, *rel_p.split("/"))
                    m_doc, m_err = _read_json_file_nofollow(m_abs, hooks=hk)
                    if m_err is not None or m_doc is None:
                        rsn = f"corrupt-empty-result-marker:{m_err or 'invalid-json'}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue
                    if m_doc.get("run_id") != rid:
                        rsn = f"foreign-run-empty-result-marker:{m_doc.get('run_id')}!={rid}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue
                    try:
                        ep.validate_empty_result_marker(
                            m_doc,
                            expected_run_id=rid,
                            expected_stage_id=sid,
                            output_registry=output_registry,
                            stage_registry=stage_registry,
                        )
                    except ep.ExecutionPlanError as exc:
                        rsn = f"invalid-empty-result-marker:{exc}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue
                    m_gen = m_doc.get("publication_generation")
                    if expected_sid_gen is not None and m_gen != expected_sid_gen:
                        rsn = f"marker-publication-generation-mismatch:expected={expected_sid_gen},actual={m_gen}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue
                    if pub_gen is None and isinstance(m_gen, str) and m_gen:
                        pub_gen = m_gen
                        resolved_stage_generations[sid] = pub_gen
                    is_validated_empty_marker = True

                # Section 7: File-set authority check
                if f09b_auth["found"]:
                    # Must either be in frozen_by_rel OR be a registered pipeline-temporary path
                    if rel_p in frozen_by_rel:
                        f_rec = frozen_by_rel[rel_p]
                        f_type = f_rec.get("type") or f_rec.get("object_type")
                        f_fp = f_rec.get("fingerprint") or f_rec.get("sha256")
                        if f_type != obj_type:
                            rsn = f"frozen-membership-type-drift:expected={f_type},actual={obj_type}"
                            phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                            _add_entry(
                                product_id=matched_prod["product_id"],
                                stage_id=sid,
                                relative_path=rel_p,
                                authorized_root=auth_root,
                                ownership=matched_prod["ownership"],
                                cleanup_scope=matched_prod["cleanup_scope"],
                                expected_type=obj_type,
                                expected_fingerprint=item["expected_fingerprint"],
                                expected_symlink_target=item["expected_symlink_target"],
                                expected_link_count=item["expected_link_count"],
                                publication_generation=pub_gen,
                                operation="block",
                                reason=rsn,
                            )
                            continue
                        if obj_type == "file" and f_fp != item["expected_fingerprint"]:
                            rsn = "frozen-membership-fingerprint-drift"
                            phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                            _add_entry(
                                product_id=matched_prod["product_id"],
                                stage_id=sid,
                                relative_path=rel_p,
                                authorized_root=auth_root,
                                ownership=matched_prod["ownership"],
                                cleanup_scope=matched_prod["cleanup_scope"],
                                expected_type=obj_type,
                                expected_fingerprint=item["expected_fingerprint"],
                                expected_symlink_target=item["expected_symlink_target"],
                                expected_link_count=item["expected_link_count"],
                                publication_generation=pub_gen,
                                operation="block",
                                reason=rsn,
                            )
                            continue
                        if obj_type == "symlink" and f_rec.get("symlink_target") != item["expected_symlink_target"]:
                            rsn = "frozen-membership-symlink-target-drift"
                            phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                            _add_entry(
                                product_id=matched_prod["product_id"],
                                stage_id=sid,
                                relative_path=rel_p,
                                authorized_root=auth_root,
                                ownership=matched_prod["ownership"],
                                cleanup_scope=matched_prod["cleanup_scope"],
                                expected_type=obj_type,
                                expected_fingerprint=item["expected_fingerprint"],
                                expected_symlink_target=item["expected_symlink_target"],
                                expected_link_count=item["expected_link_count"],
                                publication_generation=pub_gen,
                                operation="block",
                                reason=rsn,
                            )
                            continue
                    else:
                        # Not in frozen_by_rel: check if it is an explicitly registered temporary product
                        if matched_prod["ownership"] != "pipeline-temporary":
                            rsn = f"unregistered-member-outside-frozen-membership:{rel_p}"
                            phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                            _add_entry(
                                product_id=matched_prod["product_id"],
                                stage_id=sid,
                                relative_path=rel_p,
                                authorized_root=auth_root,
                                ownership=matched_prod["ownership"],
                                cleanup_scope=matched_prod["cleanup_scope"],
                                expected_type=obj_type,
                                expected_fingerprint=item["expected_fingerprint"],
                                expected_symlink_target=item["expected_symlink_target"],
                                expected_link_count=item["expected_link_count"],
                                publication_generation=pub_gen,
                                operation="block",
                                reason=rsn,
                            )
                            continue
                elif not is_validated_empty_marker:
                    # F-09B frozen membership authority is NOT present for this stage
                    if has_fileset_prod and matched_prod["path_kind"] == "file-set":
                        rsn = f"missing-f09b-frozen-membership-authority:{sid}:{rel_p}"
                        phase1_block_reasons.append(rsn)
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue
                    # Even for non-fileset stages without frozen membership, reject unregistered files
                    if rel_p not in literal_prod_by_rel and not any(
                        _is_within_authorized_root(rel_p, t_rel) for t_rel in tree_prod_by_rel
                    ):
                        rsn = f"unregistered-member-in-owned-root:{rel_p}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue

                # Never allow unlinking a symlink whose target resolves outside outdir_real (M11 Guard)
                if obj_type == "symlink":
                    raw_sym_t = item["expected_symlink_target"] or ""
                    ok_sym, sym_err = _verify_symlink_target_contained(outdir_real, rel_p, raw_sym_t)
                    if not ok_sym:
                        rsn = sym_err or f"external-symlink-target-rejected:{rel_p}"
                        phase1_block_reasons.append(f"{sid}:{rel_p}:{rsn}")
                        _add_entry(
                            product_id=matched_prod["product_id"],
                            stage_id=sid,
                            relative_path=rel_p,
                            authorized_root=auth_root,
                            ownership=matched_prod["ownership"],
                            cleanup_scope=matched_prod["cleanup_scope"],
                            expected_type=obj_type,
                            expected_fingerprint=item["expected_fingerprint"],
                            expected_symlink_target=item["expected_symlink_target"],
                            expected_link_count=item["expected_link_count"],
                            publication_generation=pub_gen,
                            operation="block",
                            reason=rsn,
                        )
                        continue

                # Validated executable entry
                if obj_type == "file":
                    op_kind = "unlink-file"
                elif obj_type == "symlink":
                    op_kind = "unlink-symlink"
                elif obj_type == "directory":
                    op_kind = "remove-empty-directory"
                else:
                    continue

                _record_phase1_inodes(rel_p, item)
                _add_entry(
                    product_id=matched_prod["product_id"],
                    stage_id=sid,
                    relative_path=rel_p,
                    authorized_root=auth_root,
                    ownership=matched_prod["ownership"],
                    cleanup_scope=matched_prod["cleanup_scope"],
                    expected_type=obj_type,
                    expected_fingerprint=item["expected_fingerprint"],
                    expected_symlink_target=item["expected_symlink_target"],
                    expected_link_count=item["expected_link_count"],
                    publication_generation=pub_gen,
                    operation=op_kind,
                    reason=f"remove-owned-{obj_type}:{matched_prod['product_id']}",
                )

        # Check if any member recorded in frozen_membership is missing on disk
        if f09b_auth["found"] and any_live_data_exists:
            for f_rel, f_rec in sorted(frozen_by_rel.items()):
                if f_rel not in live_seen_under_stage and f_rel not in prior_partial_deleted_paths:
                    rsn = f"frozen-membership-missing-member:{f_rel}"
                    phase1_block_reasons.append(f"{sid}:{f_rel}:{rsn}")
                    auth_r = _compute_authorized_root_for_product(sid, f_rel, "pipeline-owned")
                    _add_entry(
                        product_id=f"{sid}_frozen_member",
                        stage_id=sid,
                        relative_path=f_rel,
                        authorized_root=auth_r,
                        ownership="pipeline-owned",
                        cleanup_scope="stage-and-descendants",
                        expected_type="absent",
                        expected_fingerprint=f_rec.get("sha256"),
                        expected_symlink_target=f_rec.get("symlink_target"),
                        expected_link_count=None,
                        publication_generation=pub_gen,
                        operation="block",
                        reason=rsn,
                    )

        # 3. Handle authorized F-09B staging residuals and checkpointed backup residuals for this run_id
        stg_stage_rel = f"{ep.STAGING_DIR_NAME}/{rid}/{sid}"
        stg_stage_abs = os.path.join(outdir_real, *stg_stage_rel.split("/"))
        rec_cls = stage_recovery[sid]["classification"]
        if os.path.lexists(stg_stage_abs) and rec_cls in {
            "clean",
            "staging-residual",
            "checkpointed-backup-residual",
        }:
            intent_abs = os.path.join(stg_stage_abs, ep.PUBLICATION_INTENT_FILENAME)
            stg_intent, stg_err = op._read_intent_readonly_safe(intent_abs)
            if stg_err:
                ep.fail_invariant(f"Invalid staging intent at {intent_abs}: {stg_err}")
            if stg_intent is not None and stg_intent.get("run_id") == rid:
                stg_gen = stg_intent.get("generation")
                if expected_sid_gen is not None and stg_gen != expected_sid_gen:
                    rsn = f"staging-residual-generation-mismatch:expected={expected_sid_gen},actual={stg_gen}"
                    phase1_block_reasons.append(f"{sid}:{stg_stage_rel}:{rsn}")
                    _add_entry(
                        product_id=f"{sid}_staging_residual",
                        stage_id=sid,
                        relative_path=stg_stage_rel,
                        authorized_root=stg_stage_rel,
                        ownership="pipeline-temporary",
                        cleanup_scope="stage-only",
                        expected_type="directory",
                        expected_fingerprint=None,
                        expected_symlink_target=None,
                        expected_link_count=None,
                        publication_generation=stg_gen,
                        operation="block",
                        reason=rsn,
                    )
                else:
                    stg_items, stg_conflicts = _enumerate_tree_lstat_nofollow(
                        outdir_real, stg_stage_rel, outdir_dev=outdir_dev, hooks=hk
                    )
                    for c_path, c_rsn in stg_conflicts:
                        phase1_block_reasons.append(f"staging-conflict:{sid}:{c_path}:{c_rsn}")
                        _add_entry(
                            product_id=f"{sid}_staging_residual",
                            stage_id=sid,
                            relative_path=c_path,
                            authorized_root=stg_stage_rel,
                            ownership="pipeline-temporary",
                            cleanup_scope="stage-only",
                            expected_type="invalid",
                            expected_fingerprint=None,
                            expected_symlink_target=None,
                            expected_link_count=None,
                            publication_generation=stg_gen,
                            operation="block",
                            reason=c_rsn,
                        )
                    bkp_prefix = f"{stg_stage_rel}/{ep.BACKUP_DIR_NAME}"
                    has_bkp_children = any(
                        x["relative_path"].startswith(bkp_prefix + "/") for x in stg_items
                    )
                    for s_item in stg_items:
                        s_rel = s_item["relative_path"]
                        is_bkp_unit = s_rel.startswith(bkp_prefix + "/") or (
                            s_rel == bkp_prefix and has_bkp_children
                        )
                        if is_bkp_unit:
                            if rec_cls != "checkpointed-backup-residual" or not stage_recovery[sid].get(
                                "automatic_recovery_allowed", False
                            ):
                                continue
                            op_kind = "remove-backup-unit"
                            prod_id = f"{sid}_backup_unit"
                            op_rsn = "remove-verified-checkpointed-backup-residual"
                        else:
                            op_kind = "remove-staging-unit"
                            prod_id = f"{sid}_staging_unit"
                            op_rsn = "remove-owned-staging-residual"
                        if s_item["expected_type"] == "symlink":
                            ok_sym, sym_err = _verify_symlink_target_contained(
                                outdir_real, s_rel, s_item["expected_symlink_target"] or ""
                            )
                            if not ok_sym:
                                rsn = sym_err or f"external-symlink-target-rejected:{s_rel}"
                                phase1_block_reasons.append(f"staging-conflict:{sid}:{s_rel}:{rsn}")
                                _add_entry(
                                    product_id=f"{sid}_staging_residual",
                                    stage_id=sid,
                                    relative_path=s_rel,
                                    authorized_root=stg_stage_rel,
                                    ownership="pipeline-temporary",
                                    cleanup_scope="stage-only",
                                    expected_type="symlink",
                                    expected_fingerprint=s_item["expected_fingerprint"],
                                    expected_symlink_target=s_item["expected_symlink_target"],
                                    expected_link_count=s_item["expected_link_count"],
                                    publication_generation=stg_gen,
                                    operation="block",
                                    reason=rsn,
                                )
                                continue
                        _record_phase1_inodes(s_rel, s_item)
                        _add_entry(
                            product_id=prod_id,
                            stage_id=sid,
                            relative_path=s_rel,
                            authorized_root=stg_stage_rel,
                            ownership="pipeline-temporary",
                            cleanup_scope="stage-only",
                            expected_type=s_item["expected_type"],
                            expected_fingerprint=s_item["expected_fingerprint"],
                            expected_symlink_target=s_item["expected_symlink_target"],
                            expected_link_count=s_item["expected_link_count"],
                            publication_generation=stg_gen,
                            operation=op_kind,
                            reason=op_rsn,
                        )

    # Sort all entries in deterministic canonical order
    entries.sort(key=_canonical_entry_sort_key)

    resolved_pub_gen: Optional[Any] = copy.deepcopy(req["expected_publication_generation"])
    if resolved_pub_gen is None and resolved_stage_generations:
        if len(affected_stages) == 1:
            resolved_pub_gen = resolved_stage_generations.get(affected_stages[0])
        else:
            resolved_pub_gen = dict(resolved_stage_generations)

    manifest: Dict[str, Any] = {
        "schema_version": CLEANUP_SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "run_id": rid,
        "cleanup_mode": cmode,
        "requested_stage": req_sid,
        "affected_stages": affected_stages,
        "expected_graph_fingerprint": req["expected_graph_fingerprint"],
        "expected_registry_fingerprint": req["expected_registry_fingerprint"],
        "expected_publication_generation": copy.deepcopy(req["expected_publication_generation"]),
        "graph_fingerprint": req["expected_graph_fingerprint"],
        "registry_fingerprint": req["expected_registry_fingerprint"],
        "publication_generation": resolved_pub_gen,
        "entries": entries,
    }
    manifest["manifest_sha256"] = compute_manifest_sha256(manifest)
    validate_cleanup_manifest(
        manifest,
        stage_registry=stage_registry,
        output_registry=output_registry,
        internal=True,
    )

    executable_ops = [
        e for e in entries if e["operation"] in ep.CLEANUP_EXECUTABLE_OPERATIONS
    ]
    blocked_ops = [e for e in entries if e["operation"] == "block"]

    # Determine overall F-09B recovery classification summary
    overall_recovery_cls = "clean"
    for sid in affected_stages:
        s_cls = stage_recovery[sid]["classification"]
        if s_cls in {
            "backup-only",
            "published-unverified",
            "verified-no-config",
            "config-no-done",
            "recovery-required",
        }:
            overall_recovery_cls = s_cls
            break
        if s_cls == "checkpointed-backup-residual":
            overall_recovery_cls = s_cls
        elif s_cls == "staging-residual" and overall_recovery_cls == "clean":
            overall_recovery_cls = s_cls

    # Check idempotence, crash reconciliation, or clean empty closure vs ambiguous absence
    # when executable_ops is empty (Section 5 & Section 11)
    is_idempotent = False
    is_reconciled = False
    clean_empty_closure = False
    reconciled_from_cleanup_id: Optional[str] = None
    idempotent_manifest: Optional[Dict[str, Any]] = None
    reconciled_manifest: Optional[Dict[str, Any]] = None

    if not recovery_required_reasons and not phase1_block_reasons and not blocked_ops:
        if len(executable_ops) == 0:
            if latest_complete_rec is not None:
                prev_m = latest_complete_rec["manifest"]
                prev_r = latest_complete_rec["result"]
                prev_sha = prev_m.get("manifest_sha256")
                if (
                    isinstance(prev_m, dict)
                    and isinstance(prev_r, dict)
                    and prev_r.get("status") == "COMPLETE"
                    and prev_r.get("manifest_sha256") == prev_sha
                    and compute_manifest_sha256(prev_m) == prev_sha
                ):
                    all_still_absent = True
                    for p_ent in prev_m.get("entries", []):
                        if p_ent.get("operation") in ep.CLEANUP_EXECUTABLE_OPERATIONS:
                            p_abs = os.path.join(outdir_real, *p_ent["relative_path"].split("/"))
                            if os.path.lexists(p_abs):
                                all_still_absent = False
                                break
                    if all_still_absent:
                        is_idempotent = True
                        idempotent_manifest = prev_m
                    else:
                        recovery_required_reasons.append(
                            "idempotent-verification-failed:objects-reappeared-without-new-publication"
                        )
                else:
                    recovery_required_reasons.append(
                        "objects-absent-with-mismatched-complete-evidence"
                    )
            elif partial_records:
                # Attempt crash reconciliation: prove physical completion from valid partial record
                # Only allowed when matching intent + canonical manifest + valid hash + live ownership
                # + every manifest op in expected final state + checkpoints absent + no foreign/F09B ambiguity.
                cand_rec = partial_records[-1]
                pi = cand_rec.get("intent")
                pm = cand_rec.get("manifest")
                pr = cand_rec.get("result")
                reconcile_ok = False
                if (
                    pr is None
                    and isinstance(pi, dict)
                    and isinstance(pm, dict)
                    and pi.get("status") in {"intent-persisted", "executing", "COMPLETE"}
                    and not ev_info["foreign_runs"]
                    and not has_foreign_staging
                    and not evidence_binding_rejections
                ):
                    pm_sha = pm.get("manifest_sha256")
                    pm_exec_ops = [
                        e
                        for e in pm.get("entries", [])
                        if isinstance(e, dict) and e.get("operation") in ep.CLEANUP_EXECUTABLE_OPERATIONS
                    ]
                    pm_blk_ops = [
                        e
                        for e in pm.get("entries", [])
                        if isinstance(e, dict) and e.get("operation") == "block"
                    ]
                    ok_live, _live_err = _verify_record_matches_live_ownership(
                        cand_rec,
                        run_id=rid,
                        live_ownership=live_ownership,
                        allow_terminated_crash_owner=True,
                    )
                    if (
                        ok_live
                        and len(pm_exec_ops) > 0
                        and len(pm_blk_ops) == 0
                        and isinstance(pm_sha, str)
                        and compute_manifest_sha256(pm) == pm_sha
                        and pi.get("manifest_sha256") == pm_sha
                        and pm.get("expected_graph_fingerprint") == actual_graph_fp
                        and pm.get("expected_registry_fingerprint") == actual_reg_fp
                    ):
                        all_ops_final = True
                        for p_ent in pm_exec_ops:
                            p_abs = os.path.join(outdir_real, *p_ent["relative_path"].split("/"))
                            if os.path.lexists(p_abs):
                                all_ops_final = False
                                break
                        ckpts_absent = True
                        no_f09b_ambiguity = True
                        for sid in affected_stages:
                            s_rec = stage_recovery[sid]
                            if s_rec["classification"] != "clean":
                                no_f09b_ambiguity = False
                                break
                            if s_rec["checkpoints"]["done_exists"] or s_rec["checkpoints"]["config_exists"]:
                                ckpts_absent = False
                                break
                            done_abs = os.path.join(outdir_real, ".checkpoints", f"{sid}.done")
                            cfg_abs = os.path.join(outdir_real, ".checkpoints", f"{sid}.config")
                            if os.path.lexists(done_abs) or os.path.lexists(cfg_abs):
                                ckpts_absent = False
                                break
                        if all_ops_final and ckpts_absent and no_f09b_ambiguity:
                            reconcile_ok = True
                            is_reconciled = True
                            is_idempotent = False
                            reconciled_manifest = pm
                            reconciled_from_cleanup_id = str(cand_rec.get("cleanup_id"))
                if not reconcile_ok:
                    recovery_required_reasons.append(
                        f"incomplete-cleanup-cannot-reconcile:{req_sid}"
                    )
            else:
                # No prior COMPLETE record and no partial records for this closure:
                # Distinguish unambiguous clean empty closure from ambiguous absence.
                no_f09b_ambiguity = True
                ckpts_absent = True
                for sid in affected_stages:
                    s_rec = stage_recovery[sid]
                    if s_rec["classification"] != "clean":
                        no_f09b_ambiguity = False
                        break
                    if s_rec["checkpoints"]["done_exists"] or s_rec["checkpoints"]["config_exists"]:
                        ckpts_absent = False
                        break
                    if s_rec.get("runs_found"):
                        no_f09b_ambiguity = False
                        break
                    if outdir_exists:
                        done_abs = os.path.join(outdir_real, ".checkpoints", f"{sid}.done")
                        cfg_abs = os.path.join(outdir_real, ".checkpoints", f"{sid}.config")
                        stg_abs = os.path.join(outdir_real, ep.STAGING_DIR_NAME, rid, sid)
                        if os.path.lexists(done_abs) or os.path.lexists(cfg_abs) or os.path.lexists(stg_abs):
                            ckpts_absent = False
                            break

                if (
                    no_f09b_ambiguity
                    and ckpts_absent
                    and not ev_info["foreign_runs"]
                    and not has_foreign_staging
                    and not evidence_binding_rejections
                    and req["expected_publication_generation"] is None
                    and (emode == "plan" or live_ownership is not None)
                ):
                    is_idempotent = True
                    is_reconciled = False
                    clean_empty_closure = True
                else:
                    recovery_required_reasons.append(
                        f"objects-absent-without-matching-complete-evidence:{req_sid}"
                    )

    active_manifest = manifest
    if is_idempotent and idempotent_manifest is not None:
        active_manifest = idempotent_manifest
    elif is_reconciled and reconciled_manifest is not None:
        active_manifest = reconciled_manifest

    return {
        "request": req,
        "outdir_exists": outdir_exists,
        "outdir_real": outdir_real,
        "outdir_dev": outdir_dev,
        "outdir_ino": outdir_ino,
        "affected_stages": affected_stages,
        "stage_recovery": stage_recovery,
        "overall_recovery_classification": overall_recovery_cls,
        "recovery_required_reasons": recovery_required_reasons,
        "phase1_block_reasons": phase1_block_reasons,
        "manifest": active_manifest,
        "executable_operations": executable_ops,
        "preserved_products": preserved_products,
        "blocked_operations": blocked_ops,
        "is_idempotent": is_idempotent,
        "is_reconciled": is_reconciled,
        "clean_empty_closure": clean_empty_closure,
        "reconciled_from_cleanup_id": reconciled_from_cleanup_id,
        "latest_complete_record": latest_complete_rec,
        "partial_records": partial_records,
        "phase1_parent_inodes": phase1_parent_inodes,
        "phase1_leaf_inodes": phase1_leaf_inodes,
        "resolved_publication_generation": resolved_pub_gen,
        "foreign_runs": ev_info["foreign_runs"],
        "owned_records": ev_info["owned_records"],
    }


# ==============================================================================
# Read-Only Plan Mode & Two-Phase Execute Mode (Sections 9-16)
# ==============================================================================


def plan_cleanup(
    outdir: str,
    request: Dict[str, Any],
    *,
    template_values: Optional[Dict[str, str]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[CleanupHooks] = None,
) -> Dict[str, Any]:
    """Strictly read-only cleanup planning (zero writes, never creates .cleanup or lock)."""
    hk = _default_hooks(hooks)
    req = validate_cleanup_request(
        request,
        stage_registry=stage_registry,
        output_registry=output_registry,
        internal=False,
    )
    if req["execution_mode"] != "plan":
        ep.fail_validation(
            f"plan_cleanup requires execution_mode='plan', got {req['execution_mode']!r}"
        )

    p1 = _build_phase1_plan_and_manifest(
        outdir,
        req,
        template_values=template_values,
        stage_registry=stage_registry,
        output_registry=output_registry,
        hooks=hk,
    )
    pub_hk = _to_pub_hooks(hk)
    lock_info = op._inspect_lock_readonly(outdir, hooks=pub_hk)

    if p1["recovery_required_reasons"]:
        status = "RECOVERY_REQUIRED"
    elif p1["phase1_block_reasons"] or p1["blocked_operations"]:
        status = "BLOCKED"
    else:
        status = "PLANNED"

    manifest = p1["manifest"]
    return {
        "schema_version": CLEANUP_SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "status": status,
        "run_id": req["run_id"],
        "execution_mode": "plan",
        "cleanup_mode": req["cleanup_mode"],
        "requested_stage": req["requested_stage"],
        "affected_stages": p1["affected_stages"],
        "executable_operations": p1["executable_operations"],
        "preserved_products": p1["preserved_products"],
        "blocked_operations": p1["blocked_operations"],
        "protected_roots": list(ep.PROTECTED_CLEANUP_ROOTS) + list(ep.SHARED_NEVER_DELETE_ROOTS),
        "recovery_classification": p1["overall_recovery_classification"],
        "stage_recovery": p1["stage_recovery"],
        "ownership_requirement": {
            "authority": "F-06",
            "lock_file": ".metanexus-run.lock",
            "required_for_execution": True,
            "revalidation_points": [
                "before-manifest-generation",
                "before-preflight",
                "before-intent-persistence",
                "before-phase-2",
                "before-every-destructive-operation",
                "before-complete",
            ],
            "observed_lock": lock_info,
        },
        "manifest_sha256": manifest["manifest_sha256"],
        "manifest": manifest,
        "idempotent": p1["is_idempotent"],
        "is_partial": False,
        "operations_applied": [],
        "reasons": p1["recovery_required_reasons"] or p1["phase1_block_reasons"],
        "writes_performed": False,
    }


def _revalidate_f06_ownership_cleanup(
    outdir_real: str,
    run_id: str,
    *,
    lock_fd: Optional[int],
    lock_obj: Optional[F06RunLock],
    phase: str,
    hooks: CleanupHooks,
) -> Dict[str, Any]:
    """Revalidate F-06 exclusive run-lock ownership for F-09C and return live ownership binding."""
    pub_hk = _to_pub_hooks(hooks)
    return verify_f06_ownership(
        outdir_real,
        run_id,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        phase=phase,
        after_mutation=False,
        hooks=pub_hk,
    )


def _verify_persisted_manifest_integrity_before_op(
    manifest_abs: str,
    expected_manifest_sha256: str,
    *,
    expected_binding: Optional[Dict[str, Any]] = None,
    hooks: CleanupHooks,
) -> Dict[str, Any]:
    """M2 Guard: Re-read and re-hash persisted cleanup-manifest.json before every Phase-2 operation."""
    cur_m, cur_m_err = _read_json_file_nofollow(manifest_abs, hooks=hooks)
    if (
        cur_m_err
        or cur_m is None
        or cur_m.get("manifest_sha256") != expected_manifest_sha256
        or compute_manifest_sha256(cur_m) != expected_manifest_sha256
    ):
        raise RuntimeError("manifest-hash-drift-before-operation")
    if expected_binding is not None:
        for fld in EVIDENCE_BINDING_FIELDS:
            if cur_m.get(fld) != expected_binding.get(fld):
                raise RuntimeError(f"manifest-binding-drift-before-operation:{fld}")
    return cur_m


def _verify_phase2_entry_ownership(
    outdir_real: str,
    run_id: str,
    *,
    lock_fd: Optional[int],
    lock_obj: Optional[F06RunLock],
    hooks: CleanupHooks,
) -> None:
    """M5 Guard: Verify F-06 ownership immediately before entering Phase 2 destructive execution."""
    _revalidate_f06_ownership_cleanup(
        outdir_real,
        run_id,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        phase="before-phase-2",
        hooks=hooks,
    )


def _fsync_dir_rel_from_outdir_fd(
    outdir_real: str,
    outdir_fd: int,
    dir_rel: str,
    *,
    outdir_dev: int,
    outdir_ino: Optional[int] = None,
    expected_parent_inodes: Optional[Dict[str, Tuple[int, int]]] = None,
    hooks: CleanupHooks,
) -> None:
    """Fsync a directory opened via dir_fd traversal from outdir_fd with O_NOFOLLOW."""
    if not dir_rel or dir_rel == ".":
        st_root = os.fstat(outdir_fd)
        if not stat.S_ISDIR(st_root.st_mode) or st_root.st_dev != outdir_dev:
            raise OSError(errno.ENOTDIR, "Invalid OUTDIR fd during fsync")
        hooks.fsync_fn(outdir_fd)
        return
    with _open_verified_parent_dir_fd(
        outdir_real,
        outdir_fd,
        f"{dir_rel}/__fsync_leaf__",
        outdir_dev=outdir_dev,
        outdir_ino=outdir_ino,
        expected_parent_inodes=expected_parent_inodes,
        hooks=hooks,
    ) as (target_dir_fd, _leaf, _parent_rel, _obs_parents):
        hooks.fsync_fn(target_dir_fd)


def _fsync_checkpoint_parent_after_done_removal(
    outdir_real: str,
    outdir_fd: int,
    *,
    outdir_dev: int,
    outdir_ino: Optional[int] = None,
    expected_parent_inodes: Optional[Dict[str, Tuple[int, int]]] = None,
    hooks: CleanupHooks,
) -> None:
    """M6 Guard: Fsync .checkpoints directory descriptor immediately after .done removal."""
    _fsync_dir_rel_from_outdir_fd(
        outdir_real,
        outdir_fd,
        ".checkpoints",
        outdir_dev=outdir_dev,
        outdir_ino=outdir_ino,
        expected_parent_inodes=expected_parent_inodes,
        hooks=hooks,
    )


def _verify_absent_at_outdir_fd(
    outdir_real: str,
    outdir_fd: int,
    rel_path: str,
    *,
    outdir_dev: int,
    outdir_ino: Optional[int] = None,
    hooks: CleanupHooks,
) -> Tuple[bool, Optional[str]]:
    """Verify via dir_fd traversal from outdir_fd that rel_path no longer exists on disk."""
    try:
        with _open_verified_parent_dir_fd(
            outdir_real,
            outdir_fd,
            rel_path,
            outdir_dev=outdir_dev,
            outdir_ino=outdir_ino,
            hooks=hooks,
        ) as (parent_fd, leaf, _parent_rel, _obs_parents):
            try:
                os.stat(leaf, dir_fd=parent_fd, follow_symlinks=False)
                return False, f"still-exists:{rel_path}"
            except FileNotFoundError:
                return True, None
            except OSError as exc:
                return False, f"stat-error:{rel_path}:{exc}"
    except FileNotFoundError:
        return True, None
    except OSError as exc:
        return False, f"parent-conflict:{rel_path}:{exc}"


def _verify_post_cleanup_absence_and_preservation(
    outdir_real: str,
    outdir_fd: int,
    entries: Sequence[Dict[str, Any]],
    *,
    outdir_dev: int,
    outdir_ino: Optional[int] = None,
    phase_label: str = "final-cleanup-verification",
    hooks: CleanupHooks,
) -> Optional[str]:
    """M10 Guard: Post-cleanup verification that every deleted object is absent via dir_fd."""
    for e_entry in entries:
        ok_abs, err_abs = _verify_absent_at_outdir_fd(
            outdir_real,
            outdir_fd,
            e_entry["relative_path"],
            outdir_dev=outdir_dev,
            outdir_ino=outdir_ino,
            hooks=hooks,
        )
        if not ok_abs:
            return f"{phase_label}-failed:{err_abs}"
    return None


def _revalidate_entry_at_dirfd(
    outdir_real: str,
    outdir_dev: int,
    parent_fd: int,
    leaf: str,
    entry: Dict[str, Any],
    *,
    expected_leaf_identity: Optional[Tuple[int, int]] = None,
    run_id: str,
    hooks: CleanupHooks,
) -> None:
    """Revalidate leaf containment, type, inode, device, fingerprint, symlink target, link count,
    and mount status relative to verified parent_fd immediately before unlink/rmdir.
    """
    rel = _validate_rel_path_strict(entry["relative_path"], internal=True)
    auth_root = _validate_rel_path_strict(entry["authorized_root"], internal=True)

    if _has_wildcard_or_placeholder(rel):
        raise RuntimeError(f"Wildcard or placeholder reached Phase-2 execution: {rel!r}")
    if not _is_within_authorized_root(rel, auth_root):
        raise RuntimeError(f"Path {rel!r} outside authorized_root {auth_root!r}")

    is_prot, prot_rsn = is_protected_cleanup_path(rel, run_id=run_id)
    if is_prot:
        raise RuntimeError(f"Protected path reached Phase-2 execution: {rel!r} ({prot_rsn})")

    target_abs = os.path.join(outdir_real, *rel.split("/"))
    try:
        st_dirfd = os.stat(leaf, dir_fd=parent_fd, follow_symlinks=False)
    except FileNotFoundError as exc:
        raise RuntimeError(f"Target object disappeared before operation (TOCTOU drift): {rel!r}") from exc
    except OSError as exc:
        raise RuntimeError(f"Pre-operation stat(..., dir_fd) failed for {rel!r}: {exc}") from exc

    st = st_dirfd
    if hooks.lstat_fn is not os.lstat:
        try:
            st = hooks.lstat_fn(target_abs)
        except OSError as exc:
            raise RuntimeError(f"Pre-operation lstat failed for {rel!r}: {exc}") from exc

    if hooks.ismount_fn(target_abs):
        raise RuntimeError(f"Pre-operation mount-point rejected for {rel!r}")
    if st.st_dev != outdir_dev or st_dirfd.st_dev != outdir_dev:
        raise RuntimeError(f"Pre-operation cross-device drift on {rel!r}")
    if expected_leaf_identity is not None:
        exp_dev, exp_ino = expected_leaf_identity
        if (int(st_dirfd.st_dev), int(st_dirfd.st_ino)) != (int(exp_dev), int(exp_ino)):
            raise RuntimeError(
                f"Object inode drift on {rel!r}: expected={(exp_dev, exp_ino)}, actual={(st_dirfd.st_dev, st_dirfd.st_ino)}"
            )

    mode = st.st_mode
    if stat.S_ISLNK(mode):
        actual_type = "symlink"
    elif stat.S_ISREG(mode):
        actual_type = "file"
    elif stat.S_ISDIR(mode):
        actual_type = "directory"
    else:
        raise RuntimeError(f"Pre-operation forbidden special file on {rel!r} (mode={oct(mode)})")

    if actual_type != entry["expected_type"]:
        raise RuntimeError(
            f"Object type drift on {rel!r}: expected={entry['expected_type']!r}, actual={actual_type!r}"
        )

    if entry["expected_type"] == "file":
        ok_hl, hl_err = _check_hardlink_safety(rel, int(st.st_nlink))
        if not ok_hl or int(st.st_nlink) != entry["expected_link_count"]:
            raise RuntimeError(
                f"Hard-link count drift on {rel!r}: expected={entry['expected_link_count']}, actual={int(st.st_nlink)} ({hl_err})"
            )
        actual_fp = _sha256_regular_file_at_dirfd(
            parent_fd,
            leaf,
            expected_dev=int(st_dirfd.st_dev),
            expected_ino=int(st_dirfd.st_ino),
            rel_path=rel,
        )
        if actual_fp != entry["expected_fingerprint"]:
            raise RuntimeError(
                f"File fingerprint drift on {rel!r}: expected={entry['expected_fingerprint']}, actual={actual_fp}"
            )
    elif entry["expected_type"] == "symlink":
        if hooks.readlink_fn is os.readlink:
            raw_target = os.readlink(leaf, dir_fd=parent_fd)
        else:
            raw_target = hooks.readlink_fn(target_abs)
        ok_sym, sym_err = _verify_symlink_target_contained(outdir_real, rel, raw_target)
        if not ok_sym:
            raise RuntimeError(f"Symlink containment violation on {rel!r}: {sym_err}")
        if raw_target != entry["expected_symlink_target"]:
            raise RuntimeError(
                f"Symlink target drift on {rel!r}: expected={entry['expected_symlink_target']!r}, actual={raw_target!r}"
            )
        if _sha256_symlink_target(raw_target) != entry["expected_fingerprint"]:
            raise RuntimeError(f"Symlink fingerprint drift on {rel!r}")
    elif entry["expected_type"] == "directory":
        dir_flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
        dfd = os.open(leaf, dir_flags, dir_fd=parent_fd)
        try:
            st_dfd = os.fstat(dfd)
            if (int(st_dfd.st_dev), int(st_dfd.st_ino)) != (int(st_dirfd.st_dev), int(st_dirfd.st_ino)):
                raise RuntimeError(f"Directory inode changed during open on {rel!r}")
            if st_dfd.st_dev != outdir_dev:
                raise RuntimeError(f"Directory device changed during open on {rel!r}")
            remaining_children = os.listdir(dfd)
        finally:
            os.close(dfd)
        if remaining_children:
            raise RuntimeError(
                f"Directory {rel!r} is not empty before rmdir (unexpected members: {sorted(remaining_children)})"
            )
    else:
        raise RuntimeError(f"Unsupported executable object type {entry['expected_type']!r} on {rel!r}")


def _revalidate_entry_before_phase2_operation(
    outdir_real: str,
    outdir_dev: int,
    entry: Dict[str, Any],
    *,
    run_id: str,
    hooks: CleanupHooks,
) -> None:
    """Revalidate containment, type, fingerprint, symlink target, link count, and mount status
    via dir_fd traversal from outdir_real (Section 12).
    """
    rel = _validate_rel_path_strict(entry["relative_path"], internal=True)
    outdir_fd = _open_trusted_outdir_fd(outdir_real, expected_dev=outdir_dev, hooks=hooks)
    try:
        with _open_verified_parent_dir_fd(
            outdir_real,
            outdir_fd,
            rel,
            outdir_dev=outdir_dev,
            hooks=hooks,
        ) as (parent_fd, leaf, _parent_rel, _obs_parents):
            _revalidate_entry_at_dirfd(
                outdir_real,
                outdir_dev,
                parent_fd,
                leaf,
                entry,
                run_id=run_id,
                hooks=hooks,
            )
    finally:
        os.close(outdir_fd)


def execute_cleanup(
    outdir: str,
    request: Dict[str, Any],
    *,
    cleanup_id: Optional[str] = None,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    acquire_lock_if_needed: bool = False,
    template_values: Optional[Dict[str, str]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[CleanupHooks] = None,
) -> Dict[str, Any]:
    """Execute F-09C strict two-phase ownership-aware cleanup (Sections 5-13)."""
    hk = _default_hooks(hooks)
    if stage_registry is None:
        stage_registry = ep.AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = ep.AUTHORITATIVE_OUTPUT_REGISTRY

    req = validate_cleanup_request(
        request,
        stage_registry=stage_registry,
        output_registry=output_registry,
        internal=False,
    )
    if req["execution_mode"] != "execute":
        ep.fail_validation(
            f"execute_cleanup requires execution_mode='execute', got {req['execution_mode']!r}"
        )

    rid = req["run_id"]
    cmode = req["cleanup_mode"]
    req_sid = req["requested_stage"]
    explicit_cleanup_id = cleanup_id is not None
    cid = (
        ep.validate_cleanup_id(cleanup_id, internal=False)
        if explicit_cleanup_id
        else generate_cleanup_id(req_sid, cmode)
    )

    norm_out = os.path.normpath(os.path.abspath(outdir))
    if os.path.lexists(norm_out):
        st_out = hk.lstat_fn(norm_out)
        if stat.S_ISLNK(st_out.st_mode) or not stat.S_ISDIR(st_out.st_mode):
            ep.fail_invariant(f"OUTDIR is a symlink or non-directory: {norm_out!r}")
    else:
        os.makedirs(norm_out, exist_ok=True)
    outdir_real = os.path.realpath(norm_out)
    st_outdir_real = hk.lstat_fn(outdir_real)
    outdir_dev = int(st_outdir_real.st_dev)
    outdir_ino = int(st_outdir_real.st_ino)

    # Fail closed immediately on cleanup_id collision before any lock or evidence mutation
    candidate_ev_abs = os.path.join(outdir_real, ep.CLEANUP_DIR_NAME, rid, cid)
    if os.path.lexists(candidate_ev_abs):
        if explicit_cleanup_id:
            ep.fail_validation(
                f"Explicit cleanup_id {cid!r} already exists under .cleanup/{rid}/{cid}; "
                "refusing to reuse or overwrite prior cleanup evidence"
            )
        ep.fail_invariant(
            f"Generated cleanup_id {cid!r} collided with existing .cleanup/{rid}/{cid}"
        )

    owned_lock: Optional[F06RunLock] = None
    active_lock_obj = lock_obj
    if active_lock_obj is None and lock_fd is None and acquire_lock_if_needed:
        try:
            owned_lock = F06RunLock(outdir_real, rid).acquire()
            active_lock_obj = owned_lock
        except op.PublicationError as exc:
            # Phase-1 lock acquisition contention -> BLOCKED with zero writes to foreign-owned outdir
            affected = ep.derive_cleanup_stage_closure(
                req_sid, cmode, stage_registry=stage_registry, internal=False
            )
            return {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": {
                    "name": PIPELINE_NAME,
                    "version": PIPELINE_VERSION,
                    "release_status": PIPELINE_RELEASE_STATUS,
                },
                "status": "BLOCKED",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": affected,
                "manifest_sha256": None,
                "operations_applied": [],
                "is_partial": False,
                "idempotent": False,
                "reasons": [f"ownership-acquisition-failed:{exc}"],
                "evidence_dir": None,
                "writes_performed": False,
            }

    try:
        # ----------------------------------------------------------------------
        # PHASE 1: PREFLIGHT (Zero deletions)
        # ----------------------------------------------------------------------
        # Ownership Revalidation Point 1: before executable manifest generation
        try:
            live_ownership = _revalidate_f06_ownership_cleanup(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=active_lock_obj,
                phase="before-manifest-generation",
                hooks=hk,
            )
        except op.PublicationError as exc:
            affected = ep.derive_cleanup_stage_closure(
                req_sid, cmode, stage_registry=stage_registry, internal=False
            )
            return {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": {
                    "name": PIPELINE_NAME,
                    "version": PIPELINE_VERSION,
                    "release_status": PIPELINE_RELEASE_STATUS,
                },
                "status": "BLOCKED",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": affected,
                "manifest_sha256": None,
                "operations_applied": [],
                "is_partial": False,
                "idempotent": False,
                "reasons": [f"phase1-ownership-failed:before-manifest-generation:{exc}"],
                "evidence_dir": None,
                "writes_performed": False,
            }

        p1 = _build_phase1_plan_and_manifest(
            outdir_real,
            req,
            live_ownership=live_ownership,
            template_values=template_values,
            stage_registry=stage_registry,
            output_registry=output_registry,
            hooks=hk,
        )
        manifest = copy.deepcopy(p1["manifest"])
        manifest_sha256 = manifest["manifest_sha256"]

        # Ownership Revalidation Point 2: before preflight validation
        if hk.before_step_hook is not None:
            hk.before_step_hook("before-preflight", {"request": req, "manifest": manifest})
        try:
            _revalidate_f06_ownership_cleanup(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=active_lock_obj,
                phase="before-preflight",
                hooks=hk,
            )
        except op.PublicationError as exc:
            p1["phase1_block_reasons"].append(f"phase1-ownership-failed:before-preflight:{exc}")

        # Re-verify every executable entry on disk during Phase-1 preflight
        if (
            not p1["recovery_required_reasons"]
            and not p1["phase1_block_reasons"]
            and not p1["is_idempotent"]
            and not p1.get("is_reconciled")
        ):
            actual_graph_fp = ep.compute_stage_graph_fingerprint(stage_registry)
            actual_reg_fp = ep.compute_output_registry_fingerprint(
                output_registry, stage_registry=stage_registry
            )
            if actual_graph_fp != req["expected_graph_fingerprint"]:
                p1["phase1_block_reasons"].append("phase1-preflight-graph-fingerprint-drift")
            if actual_reg_fp != req["expected_registry_fingerprint"]:
                p1["phase1_block_reasons"].append("phase1-preflight-registry-fingerprint-drift")

            p1_parents = p1.get("phase1_parent_inodes", {})
            p1_leaves = p1.get("phase1_leaf_inodes", {})
            for entry in p1["executable_operations"]:
                rel = entry["relative_path"]
                info = _inspect_disk_object_nofollow(
                    outdir_real, rel, outdir_dev=outdir_dev, hooks=hk
                )
                if info["conflict"] or not info["exists"]:
                    p1["phase1_block_reasons"].append(
                        f"phase1-preflight-conflict:{rel}:{info['conflict_reason'] or 'missing'}"
                    )
                    break
                if rel in p1_leaves and (info.get("st_dev"), info.get("st_ino")) != p1_leaves[rel]:
                    p1["phase1_block_reasons"].append(f"phase1-preflight-inode-drift:{rel}")
                    break
                obs_p = info.get("parent_inodes") or {}
                parent_drift = False
                for p_rel, p_ident in obs_p.items():
                    if p_rel in p1_parents and p_ident != p1_parents[p_rel]:
                        p1["phase1_block_reasons"].append(f"phase1-preflight-parent-inode-drift:{p_rel}")
                        parent_drift = True
                        break
                if parent_drift:
                    break
                if info["expected_type"] != entry["expected_type"]:
                    p1["phase1_block_reasons"].append(
                        f"phase1-preflight-type-drift:{rel}:expected={entry['expected_type']},actual={info['expected_type']}"
                    )
                    break
                if entry["expected_type"] == "file":
                    if (
                        info["expected_fingerprint"] != entry["expected_fingerprint"]
                        or info["expected_link_count"] != 1
                    ):
                        p1["phase1_block_reasons"].append(f"phase1-preflight-file-drift:{rel}")
                        break
                elif entry["expected_type"] == "symlink":
                    if info["expected_symlink_target"] != entry["expected_symlink_target"]:
                        p1["phase1_block_reasons"].append(f"phase1-preflight-symlink-drift:{rel}")
                        break

        # Ownership Revalidation Point 3: before cleanup intent persistence
        if hk.before_step_hook is not None:
            hk.before_step_hook("before-intent-persistence", {"request": req, "manifest": manifest})
        try:
            live_ownership = _revalidate_f06_ownership_cleanup(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=active_lock_obj,
                phase="before-intent-persistence",
                hooks=hk,
            )
        except op.PublicationError as exc:
            return {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": {
                    "name": PIPELINE_NAME,
                    "version": PIPELINE_VERSION,
                    "release_status": PIPELINE_RELEASE_STATUS,
                },
                "status": "BLOCKED",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": p1["affected_stages"],
                "manifest_sha256": manifest_sha256,
                "operations_applied": [],
                "is_partial": False,
                "idempotent": False,
                "reasons": [f"phase1-ownership-failed:before-intent-persistence:{exc}"],
                "evidence_dir": None,
                "writes_performed": False,
            }

        evidence_dir_rel = f"{ep.CLEANUP_DIR_NAME}/{rid}/{cid}"
        intent_rel = f"{evidence_dir_rel}/{ep.CLEANUP_INTENT_FILENAME}"
        manifest_rel = f"{evidence_dir_rel}/{ep.CLEANUP_MANIFEST_FILENAME}"
        result_rel = f"{evidence_dir_rel}/{ep.CLEANUP_RESULT_FILENAME}"

        # Exclusively create .cleanup/<run_id>/<cleanup_id>/ (never reuses or overwrites)
        _create_exclusive_cleanup_evidence_dir(
            outdir_real,
            rid,
            cid,
            explicit_cleanup_id=explicit_cleanup_id,
            outdir_dev=outdir_dev,
            outdir_ino=outdir_ino,
            hooks=hk,
        )

        resolved_pub_gen = p1.get("resolved_publication_generation")
        expected_binding: Dict[str, Any] = {
            "run_id": rid,
            "cleanup_id": cid,
            "manifest_sha256": manifest_sha256,
            "lock_st_dev": int(live_ownership["lock_st_dev"]),
            "lock_st_ino": int(live_ownership["lock_st_ino"]),
            "owner_pid": int(live_ownership["owner_pid"]),
            "registry_fingerprint": req["expected_registry_fingerprint"],
            "graph_fingerprint": req["expected_graph_fingerprint"],
            "publication_generation": resolved_pub_gen,
        }

        manifest.update(expected_binding)
        validate_cleanup_manifest(
            manifest,
            stage_registry=stage_registry,
            output_registry=output_registry,
            internal=True,
        )

        initial_intent_status = "intent-persisted"
        if p1["recovery_required_reasons"]:
            initial_intent_status = "RECOVERY_REQUIRED"
        elif p1["phase1_block_reasons"] or p1["blocked_operations"]:
            initial_intent_status = "BLOCKED"
        elif p1["is_idempotent"] or p1.get("is_reconciled"):
            initial_intent_status = "COMPLETE"

        intent_doc: Dict[str, Any] = {
            "schema_version": CLEANUP_SCHEMA_VERSION,
            "pipeline": {
                "name": PIPELINE_NAME,
                "version": PIPELINE_VERSION,
                "release_status": PIPELINE_RELEASE_STATUS,
            },
            "run_id": rid,
            "cleanup_id": cid,
            "status": initial_intent_status,
            "request": req,
            "affected_stages": p1["affected_stages"],
            "manifest_sha256": manifest_sha256,
            "lock_st_dev": expected_binding["lock_st_dev"],
            "lock_st_ino": expected_binding["lock_st_ino"],
            "owner_pid": expected_binding["owner_pid"],
            "registry_fingerprint": expected_binding["registry_fingerprint"],
            "graph_fingerprint": expected_binding["graph_fingerprint"],
            "publication_generation": expected_binding["publication_generation"],
            "recovery_classification": p1["overall_recovery_classification"],
        }

        _atomic_persist_cleanup_json(outdir_real, intent_rel, intent_doc, allow_overwrite=False, hooks=hk)
        manifest_abs = _atomic_persist_cleanup_json(
            outdir_real, manifest_rel, manifest, allow_overwrite=False, hooks=hk
        )

        if hk.after_step_hook is not None:
            hk.after_step_hook("after-intent-persistence", {"intent": intent_doc, "manifest": manifest})
            hk.after_step_hook("after-intent", {"intent": intent_doc, "manifest": manifest})

        # Handle Phase-1 terminal states: RECOVERY_REQUIRED, BLOCKED, or Idempotent COMPLETE
        if p1["recovery_required_reasons"]:
            res_doc = {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": intent_doc["pipeline"],
                "status": "RECOVERY_REQUIRED",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": p1["affected_stages"],
                "manifest_sha256": manifest_sha256,
                "lock_st_dev": expected_binding["lock_st_dev"],
                "lock_st_ino": expected_binding["lock_st_ino"],
                "owner_pid": expected_binding["owner_pid"],
                "registry_fingerprint": expected_binding["registry_fingerprint"],
                "graph_fingerprint": expected_binding["graph_fingerprint"],
                "publication_generation": expected_binding["publication_generation"],
                "operations_applied": [],
                "is_partial": False,
                "idempotent": False,
                "reconciled": False,
                "recovery_classification": p1["overall_recovery_classification"],
                "reasons": p1["recovery_required_reasons"],
                "evidence_dir": evidence_dir_rel,
                "writes_performed": True,
            }
            _atomic_persist_cleanup_json(outdir_real, result_rel, res_doc, allow_overwrite=False, hooks=hk)
            return res_doc

        if p1["phase1_block_reasons"] or p1["blocked_operations"]:
            blk_reasons = list(p1["phase1_block_reasons"]) or [
                f"blocked-entry:{e['relative_path']}:{e['reason']}"
                for e in p1["blocked_operations"]
            ]
            res_doc = {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": intent_doc["pipeline"],
                "status": "BLOCKED",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": p1["affected_stages"],
                "manifest_sha256": manifest_sha256,
                "lock_st_dev": expected_binding["lock_st_dev"],
                "lock_st_ino": expected_binding["lock_st_ino"],
                "owner_pid": expected_binding["owner_pid"],
                "registry_fingerprint": expected_binding["registry_fingerprint"],
                "graph_fingerprint": expected_binding["graph_fingerprint"],
                "publication_generation": expected_binding["publication_generation"],
                "operations_applied": [],
                "is_partial": False,
                "idempotent": False,
                "reconciled": False,
                "recovery_classification": p1["overall_recovery_classification"],
                "reasons": blk_reasons,
                "evidence_dir": evidence_dir_rel,
                "writes_performed": True,
            }
            _atomic_persist_cleanup_json(outdir_real, result_rel, res_doc, allow_overwrite=False, hooks=hk)
            return res_doc

        if p1.get("is_reconciled"):
            rec_from = p1.get("reconciled_from_cleanup_id")
            res_doc = {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": intent_doc["pipeline"],
                "status": "COMPLETE",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": p1["affected_stages"],
                "manifest_sha256": manifest_sha256,
                "lock_st_dev": expected_binding["lock_st_dev"],
                "lock_st_ino": expected_binding["lock_st_ino"],
                "owner_pid": expected_binding["owner_pid"],
                "registry_fingerprint": expected_binding["registry_fingerprint"],
                "graph_fingerprint": expected_binding["graph_fingerprint"],
                "publication_generation": expected_binding["publication_generation"],
                "operations_applied": [],
                "is_partial": False,
                "idempotent": False,
                "reconciled": True,
                "reconciled_from_cleanup_id": rec_from,
                "recovery_classification": p1["overall_recovery_classification"],
                "reasons": [f"crash-reconciled-from:{rec_from}"],
                "evidence_dir": evidence_dir_rel,
                "writes_performed": True,
            }
            _atomic_persist_cleanup_json(outdir_real, result_rel, res_doc, allow_overwrite=False, hooks=hk)
            return res_doc

        if p1["is_idempotent"]:
            idem_reason = (
                "clean-empty-closure-verified"
                if p1.get("clean_empty_closure")
                else "idempotent-repeat-verified"
            )
            res_doc = {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": intent_doc["pipeline"],
                "status": "COMPLETE",
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": p1["affected_stages"],
                "manifest_sha256": manifest_sha256,
                "lock_st_dev": expected_binding["lock_st_dev"],
                "lock_st_ino": expected_binding["lock_st_ino"],
                "owner_pid": expected_binding["owner_pid"],
                "registry_fingerprint": expected_binding["registry_fingerprint"],
                "graph_fingerprint": expected_binding["graph_fingerprint"],
                "publication_generation": expected_binding["publication_generation"],
                "operations_applied": [],
                "is_partial": False,
                "idempotent": True,
                "reconciled": False,
                "recovery_classification": p1["overall_recovery_classification"],
                "reasons": [idem_reason],
                "evidence_dir": evidence_dir_rel,
                "writes_performed": True,
            }
            _atomic_persist_cleanup_json(outdir_real, result_rel, res_doc, allow_overwrite=False, hooks=hk)
            return res_doc

        # ----------------------------------------------------------------------
        # PHASE 2: EXECUTION (Reads persisted canonical manifest; never rebuilds)
        # ----------------------------------------------------------------------
        operations_applied: List[str] = []
        affected_parents_to_fsync: Set[str] = set()

        def _fail_phase2(reason_msg: str) -> Dict[str, Any]:
            is_partial = len(operations_applied) > 0
            st_name = "FAILED_PARTIAL" if is_partial else "FAILED"
            res_doc = {
                "schema_version": CLEANUP_SCHEMA_VERSION,
                "pipeline": intent_doc["pipeline"],
                "status": st_name,
                "run_id": rid,
                "cleanup_id": cid,
                "execution_mode": "execute",
                "cleanup_mode": cmode,
                "requested_stage": req_sid,
                "affected_stages": p1["affected_stages"],
                "manifest_sha256": manifest_sha256,
                "lock_st_dev": expected_binding["lock_st_dev"],
                "lock_st_ino": expected_binding["lock_st_ino"],
                "owner_pid": expected_binding["owner_pid"],
                "registry_fingerprint": expected_binding["registry_fingerprint"],
                "graph_fingerprint": expected_binding["graph_fingerprint"],
                "publication_generation": expected_binding["publication_generation"],
                "operations_applied": list(operations_applied),
                "is_partial": is_partial,
                "idempotent": False,
                "reconciled": False,
                "recovery_classification": p1["overall_recovery_classification"],
                "reasons": [reason_msg],
                "evidence_dir": evidence_dir_rel,
                "writes_performed": True,
            }
            try:
                _update_cleanup_intent_state(
                    outdir_real,
                    intent_rel,
                    manifest_abs,
                    st_name,
                    expected_binding=expected_binding,
                    hooks=hk,
                )
            except Exception:
                pass
            try:
                _atomic_persist_cleanup_json(
                    outdir_real, result_rel, res_doc, allow_overwrite=False, hooks=hk
                )
            except Exception:
                pass
            return res_doc

        if hk.before_step_hook is not None:
            try:
                hk.before_step_hook("before-phase-2", {"intent": intent_doc, "manifest": manifest})
            except Exception as exc:
                return _fail_phase2(f"phase2-precheck-failed:{exc}")

        # Re-read persisted canonical manifest from disk and verify manifest_sha256 before Phase 2
        persisted_manifest, m_err = _read_json_file_nofollow(manifest_abs, hooks=hk)
        if m_err or persisted_manifest is None:
            return _fail_phase2(f"persisted-manifest-unreadable:{m_err}")
        try:
            validate_cleanup_manifest(
                persisted_manifest,
                stage_registry=stage_registry,
                output_registry=output_registry,
                internal=True,
            )
        except ep.ExecutionPlanError as exc:
            return _fail_phase2(f"persisted-manifest-validation-failed:{exc}")

        if (
            persisted_manifest.get("manifest_sha256") != manifest_sha256
            or compute_manifest_sha256(persisted_manifest) != manifest_sha256
        ):
            return _fail_phase2("manifest-sha256-drift-before-phase-2")

        # Reverify graph and registry fingerprints before Phase 2
        if ep.compute_stage_graph_fingerprint(stage_registry) != req["expected_graph_fingerprint"]:
            return _fail_phase2("graph-fingerprint-drift-before-phase-2")
        if (
            ep.compute_output_registry_fingerprint(output_registry, stage_registry=stage_registry)
            != req["expected_registry_fingerprint"]
        ):
            return _fail_phase2("registry-fingerprint-drift-before-phase-2")

        # Ownership Revalidation Point 4 (M5 Guard): immediately before Phase 2
        try:
            _verify_phase2_entry_ownership(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=active_lock_obj,
                hooks=hk,
            )
        except op.PublicationError as exc:
            return _fail_phase2(f"phase2-ownership-failed:before-phase-2:{exc}")

        try:
            intent_doc = _update_cleanup_intent_state(
                outdir_real,
                intent_rel,
                manifest_abs,
                "executing",
                expected_binding=expected_binding,
                hooks=hk,
            )
        except ep.ExecutionPlanError as exc:
            return _fail_phase2(f"phase2-intent-transition-failed:{exc}")

        phase1_parent_inodes = dict(p1.get("phase1_parent_inodes", {}))
        phase1_leaf_inodes = dict(p1.get("phase1_leaf_inodes", {}))

        persisted_exec_ops = [
            e
            for e in persisted_manifest["entries"]
            if e["operation"] in ep.CLEANUP_EXECUTABLE_OPERATIONS
        ]

        # Partition persisted executable operations into the required Section 13 phases:
        # 1) .done removals
        # 2) product / staging / backup removals
        # 3) .config removals
        done_ops = [
            e
            for e in persisted_exec_ops
            if e["operation"] == "remove-checkpoint" and e["relative_path"].endswith(".done")
        ]
        product_ops = [
            e
            for e in persisted_exec_ops
            if e["operation"]
            in {
                "unlink-file",
                "unlink-symlink",
                "remove-empty-directory",
                "remove-staging-unit",
                "remove-backup-unit",
            }
        ]
        config_ops = [
            e
            for e in persisted_exec_ops
            if e["operation"] == "remove-checkpoint" and e["relative_path"].endswith(".config")
        ]

        try:
            outdir_fd = _open_trusted_outdir_fd(
                outdir_real, expected_dev=outdir_dev, expected_ino=outdir_ino, hooks=hk
            )
        except OSError as exc:
            return _fail_phase2(f"phase2-outdir-anchor-open-failed:{exc}")

        try:
            def _execute_single_manifest_op(entry: Dict[str, Any]) -> Optional[str]:
                op_id = entry["operation_id"]
                rel = entry["relative_path"]
                op_name = entry["operation"]
                exp_type = entry["expected_type"]

                if hk.before_step_hook is not None:
                    try:
                        hk.before_step_hook(f"before-operation:{op_id}", entry)
                        hk.before_step_hook(f"before-path:{rel}", entry)
                    except Exception as exc:
                        return f"hook-failure-before-operation:{op_id}:{exc}"

                # Ownership Revalidation Point 5: immediately before every destructive operation
                try:
                    _revalidate_f06_ownership_cleanup(
                        outdir_real,
                        rid,
                        lock_fd=lock_fd,
                        lock_obj=active_lock_obj,
                        phase=f"before-operation:{op_id}",
                        hooks=hk,
                    )
                except op.PublicationError as exc:
                    return f"ownership-lost-before-operation:{op_id}:{exc}"

                # M2 Guard: Reverify persisted manifest hash has not drifted before each operation
                try:
                    _verify_persisted_manifest_integrity_before_op(
                        manifest_abs, manifest_sha256, expected_binding=expected_binding, hooks=hk
                    )
                except Exception:
                    return f"manifest-hash-drift-before-operation:{op_id}"

                # M12 Guard: Open verified parent dir_fd step-by-step from outdir_fd with O_NOFOLLOW,
                # revalidate leaf via dir_fd, and execute unlink/rmdir relative to parent_fd.
                try:
                    with _open_verified_parent_dir_fd(
                        outdir_real,
                        outdir_fd,
                        rel,
                        outdir_dev=outdir_dev,
                        outdir_ino=outdir_ino,
                        expected_parent_inodes=phase1_parent_inodes,
                        hooks=hk,
                    ) as (parent_fd, leaf, parent_rel, _obs_parents):
                        try:
                            _revalidate_entry_at_dirfd(
                                outdir_real,
                                outdir_dev,
                                parent_fd,
                                leaf,
                                entry,
                                expected_leaf_identity=phase1_leaf_inodes.get(rel),
                                run_id=rid,
                                hooks=hk,
                            )
                        except Exception as exc:
                            return f"pre-operation-validation-failed:{op_id}:{exc}"

                        try:
                            if exp_type == "directory" or op_name == "remove-empty-directory":
                                hk.rmdir_fn(leaf, dir_fd=parent_fd)
                            else:
                                hk.unlink_fn(leaf, dir_fd=parent_fd)
                        except OSError as exc:
                            return f"os-operation-failed:{op_id}:{op_name}:{rel}:{exc}"

                        operations_applied.append(op_id)
                        affected_parents_to_fsync.add(parent_rel)
                        if exp_type == "directory" or op_name == "remove-empty-directory":
                            phase1_parent_inodes.pop(rel, None)
                            affected_parents_to_fsync.discard(rel)
                        phase1_leaf_inodes.pop(rel, None)
                except Exception as exc:
                    return f"pre-operation-validation-failed:{op_id}:{exc}"

                if hk.after_step_hook is not None:
                    try:
                        hk.after_step_hook(f"after-operation:{op_id}", entry)
                        hk.after_step_hook(f"after-path:{rel}", entry)
                        if op_name == "remove-checkpoint" and rel.endswith(".done"):
                            hk.after_step_hook(f"after-done-remove:{entry['stage_id']}", entry)
                            hk.after_step_hook("after-done", entry)
                        elif op_name == "remove-checkpoint" and rel.endswith(".config"):
                            hk.after_step_hook(f"after-config-remove:{entry['stage_id']}", entry)
                            hk.after_step_hook("after-config", entry)
                        elif op_name in {"unlink-file", "unlink-symlink"}:
                            hk.after_step_hook("after-product-remove", entry)
                        if len(operations_applied) == len(persisted_exec_ops):
                            hk.after_step_hook("after-last-operation", entry)
                    except Exception as exc:
                        return f"hook-failure-after-operation:{op_id}:{exc}"

                return None

            # Step 2a: Remove .done checkpoints first to invalidate reuse before product deletion
            for d_entry in done_ops:
                err_msg = _execute_single_manifest_op(d_entry)
                if err_msg is not None:
                    return _fail_phase2(err_msg)

            if done_ops:
                try:
                    _fsync_checkpoint_parent_after_done_removal(
                        outdir_real,
                        outdir_fd,
                        outdir_dev=outdir_dev,
                        outdir_ino=outdir_ino,
                        expected_parent_inodes=phase1_parent_inodes,
                        hooks=hk,
                    )
                except OSError as exc:
                    return _fail_phase2(f"fsync-checkpoints-after-done-failed:{exc}")

            # Step 2b: Execute owned product / staging / backup operations (children before parents)
            for p_idx, p_entry in enumerate(product_ops):
                err_msg = _execute_single_manifest_op(p_entry)
                if err_msg is not None:
                    return _fail_phase2(err_msg)
                if hk.after_step_hook is not None:
                    try:
                        if p_idx == 0:
                            hk.after_step_hook("after-first-product", p_entry)
                        if p_idx == len(product_ops) - 1:
                            hk.after_step_hook("after-last-product", p_entry)
                    except Exception as exc:
                        return _fail_phase2(f"hook-failure-after-product:{p_entry['operation_id']}:{exc}")

            # Fsync affected surviving parent directories via dir_fd after product removal
            for p_rel in sorted(affected_parents_to_fsync, key=lambda p: (0 if p == "." else -len(p.split("/")), p)):
                if p_rel == ".checkpoints":
                    continue
                try:
                    _fsync_dir_rel_from_outdir_fd(
                        outdir_real,
                        outdir_fd,
                        p_rel,
                        outdir_dev=outdir_dev,
                        outdir_ino=outdir_ino,
                        expected_parent_inodes=phase1_parent_inodes,
                        hooks=hk,
                    )
                except FileNotFoundError:
                    continue
                except OSError as exc:
                    return _fail_phase2(f"fsync-parent-failed:{p_rel}:{exc}")

            # Step 2c: Verify product cleanup via dir_fd before removing .config checkpoints (Section 13)
            prod_verify_err = _verify_post_cleanup_absence_and_preservation(
                outdir_real,
                outdir_fd,
                product_ops,
                outdir_dev=outdir_dev,
                outdir_ino=outdir_ino,
                phase_label="post-product-cleanup-verification",
                hooks=hk,
            )
            if prod_verify_err is not None:
                return _fail_phase2(prod_verify_err)

            # Step 2d: Remove .config checkpoints and fsync .checkpoints
            for c_entry in config_ops:
                err_msg = _execute_single_manifest_op(c_entry)
                if err_msg is not None:
                    return _fail_phase2(err_msg)

            if config_ops:
                try:
                    _fsync_dir_rel_from_outdir_fd(
                        outdir_real,
                        outdir_fd,
                        ".checkpoints",
                        outdir_dev=outdir_dev,
                        outdir_ino=outdir_ino,
                        expected_parent_inodes=phase1_parent_inodes,
                        hooks=hk,
                    )
                except OSError as exc:
                    return _fail_phase2(f"fsync-checkpoints-after-config-failed:{exc}")

            # M10 Guard: Final post-cleanup verification of all executable entries via dir_fd
            final_verify_err = _verify_post_cleanup_absence_and_preservation(
                outdir_real,
                outdir_fd,
                persisted_exec_ops,
                outdir_dev=outdir_dev,
                outdir_ino=outdir_ino,
                phase_label="final-cleanup-verification",
                hooks=hk,
            )
            if final_verify_err is not None:
                return _fail_phase2(final_verify_err)
        finally:
            os.close(outdir_fd)

        # Ownership Revalidation Point 6: before declaring COMPLETE
        if hk.before_step_hook is not None:
            try:
                hk.before_step_hook("before-complete", {"manifest": persisted_manifest})
            except Exception as exc:
                return _fail_phase2(f"before-complete-hook-failed:{exc}")
        try:
            _revalidate_f06_ownership_cleanup(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=active_lock_obj,
                phase="before-complete",
                hooks=hk,
            )
        except op.PublicationError as exc:
            return _fail_phase2(f"phase2-ownership-failed:before-complete:{exc}")

        # Update intent status and persist COMPLETE result after verifying identity, manifest hash, and transition
        try:
            intent_doc = _update_cleanup_intent_state(
                outdir_real,
                intent_rel,
                manifest_abs,
                "COMPLETE",
                expected_binding=expected_binding,
                hooks=hk,
            )
        except ep.ExecutionPlanError as exc:
            return _fail_phase2(f"complete-intent-transition-failed:{exc}")

        if hk.before_step_hook is not None:
            hk.before_step_hook("before-complete-result", {"intent": intent_doc, "manifest": persisted_manifest})
        if hk.after_step_hook is not None:
            hk.after_step_hook("before-complete-result", {"intent": intent_doc, "manifest": persisted_manifest})

        res_doc = {
            "schema_version": CLEANUP_SCHEMA_VERSION,
            "pipeline": intent_doc["pipeline"],
            "status": "COMPLETE",
            "run_id": rid,
            "cleanup_id": cid,
            "execution_mode": "execute",
            "cleanup_mode": cmode,
            "requested_stage": req_sid,
            "affected_stages": p1["affected_stages"],
            "manifest_sha256": manifest_sha256,
            "lock_st_dev": expected_binding["lock_st_dev"],
            "lock_st_ino": expected_binding["lock_st_ino"],
            "owner_pid": expected_binding["owner_pid"],
            "registry_fingerprint": expected_binding["registry_fingerprint"],
            "graph_fingerprint": expected_binding["graph_fingerprint"],
            "publication_generation": expected_binding["publication_generation"],
            "operations_applied": list(operations_applied),
            "is_partial": False,
            "idempotent": False,
            "reconciled": False,
            "recovery_classification": p1["overall_recovery_classification"],
            "reasons": ["cleanup-completed-and-verified"],
            "evidence_dir": evidence_dir_rel,
            "writes_performed": True,
        }

        orig_fsync_for_result = hk.fsync_fn
        fsync_result_triggered = False

        def _result_fsync_wrapper(fd_to_sync: int) -> None:
            nonlocal fsync_result_triggered
            if not fsync_result_triggered:
                fsync_result_triggered = True
                if hk.before_step_hook is not None:
                    hk.before_step_hook("during-complete-result-fsync", res_doc)
                if hk.after_step_hook is not None:
                    hk.after_step_hook("during-complete-result-fsync", res_doc)
            orig_fsync_for_result(fd_to_sync)

        hk_result = dataclasses.replace(hk, fsync_fn=_result_fsync_wrapper)
        _atomic_persist_cleanup_json(
            outdir_real, result_rel, res_doc, allow_overwrite=False, hooks=hk_result
        )

        if hk.after_step_hook is not None:
            hk.after_step_hook("after-complete", res_doc)

        return res_doc
    finally:
        if owned_lock is not None:
            owned_lock.release()


def run_cleanup(
    outdir: str,
    request: Dict[str, Any],
    *,
    cleanup_id: Optional[str] = None,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    acquire_lock_if_needed: bool = False,
    template_values: Optional[Dict[str, str]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[CleanupHooks] = None,
) -> Dict[str, Any]:
    """Dispatch cleanup request based on execution_mode ('plan' vs 'execute')."""
    req = validate_cleanup_request(
        request,
        stage_registry=stage_registry,
        output_registry=output_registry,
        internal=False,
    )
    if req["execution_mode"] == "plan":
        return plan_cleanup(
            outdir,
            req,
            template_values=template_values,
            stage_registry=stage_registry,
            output_registry=output_registry,
            hooks=hooks,
        )
    return execute_cleanup(
        outdir,
        req,
        cleanup_id=cleanup_id,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        acquire_lock_if_needed=acquire_lock_if_needed,
        template_values=template_values,
        stage_registry=stage_registry,
        output_registry=output_registry,
        hooks=hooks,
    )


def restart_from_stage(
    outdir: str,
    requested_stage: str,
    run_id: str,
    *,
    reason: str = "restart-from",
    cleanup_id: Optional[str] = None,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    acquire_lock_if_needed: bool = False,
    expected_graph_fingerprint: Optional[str] = None,
    expected_registry_fingerprint: Optional[str] = None,
    expected_publication_generation: Optional[Any] = None,
    template_values: Optional[Dict[str, str]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    execute_stage_fn: Optional[Callable[[str, List[str]], Any]] = None,
    hooks: Optional[CleanupHooks] = None,
) -> Dict[str, Any]:
    """Execute F-09C safe restart preparation and gate stage restart strictly on COMPLETE (Section 15)."""
    hk = _default_hooks(hooks)
    req = build_cleanup_request(
        run_id=run_id,
        execution_mode="execute",
        cleanup_mode="restart-preparation",
        requested_stage=requested_stage,
        reason=reason,
        expected_graph_fingerprint=expected_graph_fingerprint,
        expected_registry_fingerprint=expected_registry_fingerprint,
        expected_publication_generation=expected_publication_generation,
        stage_registry=stage_registry,
        output_registry=output_registry,
    )
    cleanup_res = execute_cleanup(
        outdir,
        req,
        cleanup_id=cleanup_id,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        acquire_lock_if_needed=acquire_lock_if_needed,
        template_values=template_values,
        stage_registry=stage_registry,
        output_registry=output_registry,
        hooks=hk,
    )

    if cleanup_res["status"] != "COMPLETE":
        return {
            "status": cleanup_res["status"],
            "restart_permitted": False,
            "restart_executed": False,
            "requested_stage": req["requested_stage"],
            "affected_stages": cleanup_res["affected_stages"],
            "cleanup_result": cleanup_res,
            "stage_execution_result": None,
        }

    if hk.before_step_hook is not None:
        hk.before_step_hook("before-restart-execution", cleanup_res)

    stage_exec_res = None
    restart_executed = False
    if execute_stage_fn is not None:
        stage_exec_res = execute_stage_fn(req["requested_stage"], cleanup_res["affected_stages"])
        restart_executed = True

    return {
        "status": "COMPLETE",
        "restart_permitted": True,
        "restart_executed": restart_executed,
        "requested_stage": req["requested_stage"],
        "affected_stages": cleanup_res["affected_stages"],
        "cleanup_result": cleanup_res,
        "stage_execution_result": stage_exec_res,
    }


# ==============================================================================
# CLI Entrypoint
# ==============================================================================


def _parse_template_values_arg(raw_json: Optional[str]) -> Optional[Dict[str, str]]:
    if not raw_json:
        return None
    try:
        parsed = json.loads(raw_json)
    except json.JSONDecodeError as exc:
        ep.fail_validation(f"Invalid --template-values JSON: {exc}")
    if not isinstance(parsed, dict):
        ep.fail_validation("--template-values must decode to a JSON object")
    return {str(k): str(v) for k, v in parsed.items()}


def _parse_expected_generation_arg(raw_val: Optional[str]) -> Optional[Any]:
    if not raw_val:
        return None
    stripped = raw_val.strip()
    if stripped.startswith("{"):
        try:
            parsed = json.loads(stripped)
        except json.JSONDecodeError as exc:
            ep.fail_validation(f"Invalid --expected-publication-generation JSON: {exc}")
        if not isinstance(parsed, dict):
            ep.fail_validation("--expected-publication-generation JSON must be an object")
        return parsed
    return stripped


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="output_cleanup.py",
        description="MetaNexus F-09C Ownership-Aware Executable Cleanup and Safe Restart.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # plan
    p_plan = sub.add_parser("plan", help="Read-only F-09C cleanup plan (zero writes).")
    p_plan.add_argument("--outdir", required=True)
    p_plan.add_argument("--stage", required=True)
    p_plan.add_argument("--run-id", required=True)
    p_plan.add_argument("--cleanup-mode", default="stage-only")
    p_plan.add_argument("--reason", default="plan-cleanup")
    p_plan.add_argument("--expected-graph-fingerprint", default=None)
    p_plan.add_argument("--expected-registry-fingerprint", default=None)
    p_plan.add_argument("--expected-publication-generation", default=None)
    p_plan.add_argument("--template-values", default=None)
    p_plan.add_argument("--strict", action="store_true", help="Exit 1 if status is not PLANNED.")

    # execute
    p_exec = sub.add_parser("execute", help="Execute F-09C two-phase ownership-aware cleanup.")
    p_exec.add_argument("--outdir", required=True)
    p_exec.add_argument("--stage", required=True)
    p_exec.add_argument("--run-id", required=True)
    p_exec.add_argument("--cleanup-mode", default="stage-only")
    p_exec.add_argument("--cleanup-id", default=None)
    p_exec.add_argument("--reason", default="execute-cleanup")
    p_exec.add_argument("--lock-fd", type=int, default=None)
    p_exec.add_argument("--acquire-lock", action="store_true")
    p_exec.add_argument("--expected-graph-fingerprint", default=None)
    p_exec.add_argument("--expected-registry-fingerprint", default=None)
    p_exec.add_argument("--expected-publication-generation", default=None)
    p_exec.add_argument("--template-values", default=None)

    # restart
    p_rst = sub.add_parser("restart", help="Execute F-09C restart-preparation cleanup gate.")
    p_rst.add_argument("--outdir", required=True)
    p_rst.add_argument("--stage", required=True)
    p_rst.add_argument("--run-id", required=True)
    p_rst.add_argument("--cleanup-id", default=None)
    p_rst.add_argument("--reason", default="restart-from")
    p_rst.add_argument("--lock-fd", type=int, default=None)
    p_rst.add_argument("--acquire-lock", action="store_true")
    p_rst.add_argument("--expected-graph-fingerprint", default=None)
    p_rst.add_argument("--expected-registry-fingerprint", default=None)
    p_rst.add_argument("--expected-publication-generation", default=None)
    p_rst.add_argument("--template-values", default=None)

    # inspect-evidence
    p_insp = sub.add_parser("inspect-evidence", help="Read-only inspection of .cleanup evidence.")
    p_insp.add_argument("--outdir", required=True)
    p_insp.add_argument("--run-id", required=True)

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code) if isinstance(exc.code, int) else 2

    try:
        if args.command == "inspect-evidence":
            doc = inspect_cleanup_evidence_readonly(args.outdir, args.run_id)
            sys.stdout.write(json.dumps(doc, indent=2, sort_keys=True) + "\n")
            return 0

        tpl_vals = _parse_template_values_arg(getattr(args, "template_values", None))
        exp_gen = _parse_expected_generation_arg(
            getattr(args, "expected_publication_generation", None)
        )

        if args.command == "plan":
            req = build_cleanup_request(
                run_id=args.run_id,
                execution_mode="plan",
                cleanup_mode=args.cleanup_mode,
                requested_stage=args.stage,
                reason=args.reason,
                expected_graph_fingerprint=args.expected_graph_fingerprint,
                expected_registry_fingerprint=args.expected_registry_fingerprint,
                expected_publication_generation=exp_gen,
            )
            doc = plan_cleanup(args.outdir, req, template_values=tpl_vals)
            sys.stdout.write(json.dumps(doc, indent=2, sort_keys=True) + "\n")
            if args.strict and doc["status"] != "PLANNED":
                return 1
            return 0

        if args.command == "execute":
            req = build_cleanup_request(
                run_id=args.run_id,
                execution_mode="execute",
                cleanup_mode=args.cleanup_mode,
                requested_stage=args.stage,
                reason=args.reason,
                expected_graph_fingerprint=args.expected_graph_fingerprint,
                expected_registry_fingerprint=args.expected_registry_fingerprint,
                expected_publication_generation=exp_gen,
            )
            doc = execute_cleanup(
                args.outdir,
                req,
                cleanup_id=args.cleanup_id,
                lock_fd=args.lock_fd,
                acquire_lock_if_needed=bool(args.acquire_lock),
                template_values=tpl_vals,
            )
            sys.stdout.write(json.dumps(doc, indent=2, sort_keys=True) + "\n")
            return 0 if doc["status"] == "COMPLETE" else 1

        if args.command == "restart":
            doc = restart_from_stage(
                args.outdir,
                args.stage,
                args.run_id,
                reason=args.reason,
                cleanup_id=args.cleanup_id,
                lock_fd=args.lock_fd,
                acquire_lock_if_needed=bool(args.acquire_lock),
                expected_graph_fingerprint=args.expected_graph_fingerprint,
                expected_registry_fingerprint=args.expected_registry_fingerprint,
                expected_publication_generation=exp_gen,
                template_values=tpl_vals,
            )
            sys.stdout.write(json.dumps(doc, indent=2, sort_keys=True) + "\n")
            return 0 if doc["status"] == "COMPLETE" and doc["restart_permitted"] else 1

        ep.fail_validation(f"Unknown command {args.command!r}")
        return 2
    except ep.ExecutionPlanValidationError as exc:
        sys.stderr.write(f"[ERROR] Cleanup validation error: {exc}\n")
        return 2
    except ep.ExecutionPlanInternalError as exc:
        # Exit 3 contract: empty stdout on internal invariant errors
        sys.stderr.write(f"[ERROR] Cleanup internal invariant failure: {exc}\n")
        return 3
    except Exception as exc:
        sys.stderr.write(f"[ERROR] Cleanup internal error ({type(exc).__name__}): {exc}\n")
        return 3


if __name__ == "__main__":
    sys.exit(main())
