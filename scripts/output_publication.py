#!/usr/bin/env python3
"""scripts/output_publication.py - Auditable MetaNexus F-09B Staging, Validation, Publication & Recovery.

MetaNexus 0.3.2 (development)

Implements the F-09B publication contract:
  prepare staging
  -> execute into staging
  -> freeze membership
  -> validate staged products
  -> persist publication intent
  -> publish units (one same-filesystem rename per unit; NO copy/EXDEV fallback)
  -> fsync
  -> verify published products
  -> publish .config (atomic + fsync)
  -> publish .done (atomic + fsync)
  -> remove private backup only after .done and ownership revalidation

Atomicity boundary:
  - Per publication unit only (one same-filesystem rename).
  - Multi-unit stages (04_mapping, 12a/12b/12c) never claim global atomicity;
    checkpoints are written only after all units verify, and partial publication
    returns recovery-required.

Strictly out of scope:
  - F-09C executable cleanup or restart/--force-stage cleanup
  - Persistent F-09D run-product inventories or empty-result markers
  - Cross-filesystem copy publication (shutil.move, copy+delete, rsync forbidden)
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import errno
import fcntl
import fnmatch
import hashlib
import json
import math
import os
import re
import secrets
import stat
import sys
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

try:
    from scripts import execution_plan as ep
except ImportError:
    import execution_plan as ep  # type: ignore[no-redef]


PIPELINE_NAME = ep.PIPELINE_NAME
PIPELINE_VERSION = ep.PIPELINE_VERSION
PIPELINE_RELEASE_STATUS = ep.PIPELINE_RELEASE_STATUS
PUBLICATION_SCHEMA_VERSION = ep.PUBLICATION_SCHEMA_VERSION

_UNRESOLVED_PLACEHOLDER_RE = re.compile(
    r"<(?:" + "|".join(re.escape(ph) for ph in sorted(ep.ALLOWED_TEMPLATE_PLACEHOLDERS)) + r")>"
)
_GLOB_WILDCARD_CHARS = ("*", "?")
_SAMPLE_ID_RE = re.compile(r"\A[A-Za-z0-9][A-Za-z0-9._-]*\Z", re.ASCII)
_NONNEG_NUM_RE = re.compile(r"\A[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z", re.ASCII)


# ==============================================================================
# Exceptions
# ==============================================================================


class PublicationError(Exception):
    """Base error for F-09B staging, validation, publication, and recovery."""

    def __init__(
        self,
        message: str,
        *,
        status: str = "failed",
        code: str = "publication-error",
        state: str = "failed",
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(message)
        self.status = status
        self.code = code
        self.state = state
        self.details: Dict[str, Any] = details or {}


class PublicationPreconditionError(PublicationError):
    """Raised when staged validation or preconditions fail before any rename."""

    def __init__(
        self,
        message: str,
        *,
        code: str = "validation-failed",
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(
            message,
            status="failed-before-publication",
            code=code,
            state="failed",
            details=details,
        )


class PublicationOwnershipError(PublicationError):
    """Raised when F-06 exclusive run-lock ownership cannot be verified."""

    def __init__(
        self,
        message: str,
        *,
        after_mutation: bool = False,
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(
            message,
            status="recovery-required" if after_mutation else "ownership-lost",
            code="ownership-verification-failed",
            state="recovery-required" if after_mutation else "failed",
            details=details,
        )


class PublicationCrossDeviceError(PublicationError):
    """Raised when staging and final destination are on different devices (EXDEV)."""

    def __init__(
        self,
        message: str,
        *,
        after_mutation: bool = False,
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(
            message,
            status="recovery-required" if after_mutation else "failed-before-publication",
            code="EXDEV",
            state="recovery-required" if after_mutation else "failed",
            details=details,
        )


class PublicationSymlinkError(PublicationError):
    """Raised when symlink safety or containment is violated."""

    def __init__(
        self,
        message: str,
        *,
        after_mutation: bool = False,
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(
            message,
            status="recovery-required" if after_mutation else "failed-before-publication",
            code="symlink-safety-violation",
            state="recovery-required" if after_mutation else "failed",
            details=details,
        )


class PublicationDriftError(PublicationError):
    """Raised when staged or published membership/fingerprints drift after freeze."""

    def __init__(
        self,
        message: str,
        *,
        after_mutation: bool = False,
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(
            message,
            status="recovery-required" if after_mutation else "failed-before-publication",
            code="membership-drift",
            state="recovery-required" if after_mutation else "failed",
            details=details,
        )


class PublicationRecoveryRequiredError(PublicationError):
    """Raised when publication fails after mutation or leaves recoverable/ambiguous state."""

    def __init__(
        self,
        message: str,
        *,
        code: str = "recovery-required",
        details: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__(
            message,
            status="recovery-required",
            code=code,
            state="recovery-required",
            details=details,
        )


# ==============================================================================
# Injectable Hooks (for deterministic fault injection, EXDEV, crash & TOCTOU tests)
# ==============================================================================


@dataclasses.dataclass
class PublicationHooks:
    """Injectable filesystem and lifecycle hooks for auditable fault injection."""

    rename_fn: Callable[[str, str], None] = os.rename
    replace_fn: Callable[[str, str], None] = os.replace
    fsync_fn: Callable[[int], None] = os.fsync
    stat_fn: Callable[[str], os.stat_result] = os.stat
    lstat_fn: Callable[[str], os.stat_result] = os.lstat
    ownership_verifier: Optional[Callable[[str, str, str], None]] = None
    after_step_hook: Optional[Callable[[str, Dict[str, Any]], None]] = None


def _default_hooks(hooks: Optional[PublicationHooks]) -> PublicationHooks:
    return hooks if hooks is not None else PublicationHooks()


# ==============================================================================
# F-06 Exclusive Run-Lock Ownership Management
# ==============================================================================


class F06RunLock:
    """Exclusive non-blocking flock on <OUTDIR>/.metanexus-run.lock (F-06 contract)."""

    def __init__(self, outdir: str | os.PathLike[str], run_id: str) -> None:
        self.outdir = os.fspath(outdir)
        self.run_id = ep.validate_run_id(run_id, internal=False)
        self.fd: Optional[int] = None
        self.lock_path: Optional[str] = None
        self.dev: Optional[int] = None
        self.ino: Optional[int] = None
        self.pid: Optional[int] = None

    def acquire(self) -> "F06RunLock":
        if self.fd is not None:
            return self
        norm_out = os.path.normpath(os.path.abspath(self.outdir))
        if os.path.lexists(norm_out):
            st_out = os.lstat(norm_out)
            if stat.S_ISLNK(st_out.st_mode):
                raise PublicationSymlinkError(
                    f"Refusing to acquire F-06 run lock on symlinked OUTDIR: {norm_out!r}"
                )
            if not stat.S_ISDIR(st_out.st_mode):
                raise PublicationOwnershipError(
                    f"OUTDIR exists and is not a directory: {norm_out!r}"
                )
        else:
            os.makedirs(norm_out, exist_ok=True)

        outdir_real = os.path.realpath(norm_out)
        lock_file = os.path.join(outdir_real, ".metanexus-run.lock")
        if os.path.lexists(lock_file):
            st_lk = os.lstat(lock_file)
            if stat.S_ISLNK(st_lk.st_mode):
                raise PublicationSymlinkError(
                    f"Refusing to acquire symlinked F-06 run lock: {lock_file!r}"
                )
            if not stat.S_ISREG(st_lk.st_mode):
                raise PublicationOwnershipError(
                    f"F-06 run lock path is not a regular file: {lock_file!r}"
                )

        flags = os.O_RDWR | os.O_CREAT | getattr(os, "O_NOFOLLOW", 0)
        try:
            fd = os.open(lock_file, flags, 0o644)
        except OSError as exc:
            raise PublicationOwnershipError(
                f"Failed to open F-06 run lock '{lock_file}': {exc}"
            ) from exc

        try:
            st_fd = os.fstat(fd)
            if not stat.S_ISREG(st_fd.st_mode):
                raise PublicationOwnershipError(f"Lock target is not a regular file: {lock_file!r}")
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise PublicationOwnershipError(
                    f"Contention on '{outdir_real}': another run holds F-06 lock '{lock_file}'"
                ) from exc

            # Re-check path inode after acquiring lock
            st_path = os.lstat(lock_file)
            if stat.S_ISLNK(st_path.st_mode) or (st_path.st_dev, st_path.st_ino) != (
                st_fd.st_dev,
                st_fd.st_ino,
            ):
                raise PublicationOwnershipError(
                    f"F-06 run lock file was replaced during acquisition: {lock_file!r}"
                )

            payload = f"run_id={self.run_id}\npid={os.getpid()}\n".encode("utf-8")
            os.ftruncate(fd, 0)
            os.lseek(fd, 0, os.SEEK_SET)
            os.write(fd, payload)
            os.fsync(fd)
        except Exception:
            try:
                os.close(fd)
            except OSError:
                pass
            raise

        self.fd = fd
        self.lock_path = lock_file
        self.dev = int(st_fd.st_dev)
        self.ino = int(st_fd.st_ino)
        self.pid = os.getpid()
        return self

    def release(self) -> None:
        if self.fd is not None:
            fd = self.fd
            self.fd = None
            try:
                fcntl.flock(fd, fcntl.LOCK_UN)
            except OSError:
                pass
            try:
                os.close(fd)
            except OSError:
                pass

    def __enter__(self) -> "F06RunLock":
        return self.acquire()

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.release()


def _parse_lock_metadata_readonly(lock_path: str) -> Dict[str, str]:
    """Read key=value metadata from an existing non-symlink lock file without locking."""
    meta: Dict[str, str] = {}
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(lock_path, flags)
    except OSError:
        return meta
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            return meta
        raw = os.read(fd, 4096)
    except OSError:
        return meta
    finally:
        try:
            os.close(fd)
        except OSError:
            pass
    for line in raw.decode("utf-8", errors="replace").splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            meta[k.strip()] = v.strip()
    return meta


def _inspect_lock_readonly(outdir: str, *, hooks: Optional[PublicationHooks] = None) -> Dict[str, Any]:
    """Inspect .metanexus-run.lock strictly read-only (never creates or acquires locks)."""
    hk = _default_hooks(hooks)
    norm_out = os.path.normpath(os.path.abspath(outdir))
    if not os.path.lexists(norm_out):
        return {"status": "absent", "owner_run_id": None, "owner_pid": None, "symlink": False}
    try:
        st_out = hk.lstat_fn(norm_out)
    except OSError:
        return {"status": "unavailable", "owner_run_id": None, "owner_pid": None, "symlink": False}
    if stat.S_ISLNK(st_out.st_mode):
        return {"status": "symlink-rejected", "owner_run_id": None, "owner_pid": None, "symlink": True}

    lock_path = os.path.join(os.path.realpath(norm_out), ".metanexus-run.lock")
    if not os.path.lexists(lock_path):
        return {"status": "absent", "owner_run_id": None, "owner_pid": None, "symlink": False}
    try:
        st_lk = hk.lstat_fn(lock_path)
    except OSError:
        return {"status": "unavailable", "owner_run_id": None, "owner_pid": None, "symlink": False}
    if stat.S_ISLNK(st_lk.st_mode):
        return {"status": "symlink-rejected", "owner_run_id": None, "owner_pid": None, "symlink": True}
    if not stat.S_ISREG(st_lk.st_mode):
        return {"status": "invalid-type", "owner_run_id": None, "owner_pid": None, "symlink": False}

    meta = _parse_lock_metadata_readonly(lock_path)
    return {
        "status": "present",
        "owner_run_id": meta.get("run_id") or None,
        "owner_pid": meta.get("pid") or None,
        "symlink": False,
        "dev": st_lk.st_dev,
        "ino": st_lk.st_ino,
    }


def _parent_pid_of(pid: int) -> Optional[int]:
    """Return parent PID of pid from /proc/<pid>/status when available."""
    try:
        with open(f"/proc/{int(pid)}/status", "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("PPid:"):
                    raw = line.split(":", 1)[1].strip()
                    if raw.isdigit():
                        return int(raw)
    except OSError:
        return None
    return None


def _process_holds_lock_inode(pid: int, expected_dev: int, expected_ino: int) -> bool:
    """Return True iff process `pid` is alive and holds an open fd to (expected_dev, expected_ino)."""
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return False
    fd_dir = f"/proc/{int(pid)}/fd"
    if not os.path.isdir(fd_dir):
        return True
    try:
        for entry in os.listdir(fd_dir):
            try:
                st = os.stat(os.path.join(fd_dir, entry))
                if (int(st.st_dev), int(st.st_ino)) == (int(expected_dev), int(expected_ino)):
                    return True
            except OSError:
                continue
    except OSError:
        return False
    return False


def verify_f06_ownership(
    outdir: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    owner_pid: Optional[int] = None,
    phase: str = "unspecified",
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Revalidate F-06 exclusive run-lock ownership before sensitive lifecycle steps.

    Requires mandatory `run_id` and `pid` in `.metanexus-run.lock`, matching open fd/path
    (st_dev, st_ino), regular non-symlink lock file, unreplaced lock inode, and active exclusive flock.
    Returns verified ownership binding metadata: {run_id, owner_pid, lock_st_dev, lock_st_ino}.
    """
    hk = _default_hooks(hooks)
    ep.validate_run_id(run_id, internal=True)

    if hk.ownership_verifier is not None:
        try:
            verdict = hk.ownership_verifier(outdir, run_id, phase)
        except PublicationError:
            raise
        except Exception as exc:
            raise PublicationOwnershipError(
                f"Ownership verification failed at phase '{phase}': {exc}",
                after_mutation=after_mutation,
                details={"phase": phase},
            ) from exc
        if verdict is False:
            raise PublicationOwnershipError(
                f"Ownership verification rejected at phase '{phase}'",
                after_mutation=after_mutation,
                details={"phase": phase},
            )
        norm_out_hk = os.path.normpath(os.path.abspath(outdir))
        lk_info = _inspect_lock_readonly(norm_out_hk, hooks=hk)
        hk_pid = int(lk_info["owner_pid"]) if str(lk_info.get("owner_pid") or "").isdigit() else os.getpid()
        return {
            "run_id": run_id,
            "owner_pid": hk_pid,
            "lock_st_dev": int(lk_info.get("dev") or 0),
            "lock_st_ino": int(lk_info.get("ino") or 0),
        }

    fd = lock_obj.fd if lock_obj is not None else lock_fd
    if fd is None or not isinstance(fd, int) or fd < 0:
        raise PublicationOwnershipError(
            f"Missing active F-06 run-lock file descriptor at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase},
        )

    norm_out = os.path.normpath(os.path.abspath(outdir))
    if not os.path.lexists(norm_out):
        raise PublicationOwnershipError(
            f"OUTDIR does not exist during ownership check at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase},
        )
    st_out = hk.lstat_fn(norm_out)
    if stat.S_ISLNK(st_out.st_mode) or not stat.S_ISDIR(st_out.st_mode):
        raise PublicationSymlinkError(
            f"OUTDIR is symlinked or non-directory during ownership check at phase '{phase}'",
            after_mutation=after_mutation,
        )

    lock_path = os.path.join(os.path.realpath(norm_out), ".metanexus-run.lock")
    if not os.path.lexists(lock_path):
        raise PublicationOwnershipError(
            f"F-06 run lock file missing at phase '{phase}': {lock_path!r}",
            after_mutation=after_mutation,
            details={"phase": phase},
        )
    st_lk = hk.lstat_fn(lock_path)
    if stat.S_ISLNK(st_lk.st_mode):
        raise PublicationSymlinkError(
            f"F-06 run lock replaced by symlink at phase '{phase}': {lock_path!r}",
            after_mutation=after_mutation,
        )
    if not stat.S_ISREG(st_lk.st_mode):
        raise PublicationOwnershipError(
            f"F-06 run lock is not a regular file at phase '{phase}': {lock_path!r}",
            after_mutation=after_mutation,
        )

    try:
        st_fd = os.fstat(fd)
    except OSError as exc:
        raise PublicationOwnershipError(
            f"Invalid or closed F-06 run-lock FD at phase '{phase}': {exc}",
            after_mutation=after_mutation,
            details={"phase": phase},
        ) from exc

    if not stat.S_ISREG(st_fd.st_mode):
        raise PublicationOwnershipError(
            f"F-06 run-lock FD is not a regular file at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase},
        )

    if (st_fd.st_dev, st_fd.st_ino) != (st_lk.st_dev, st_lk.st_ino):
        raise PublicationOwnershipError(
            f"F-06 run lock inode mismatch (unlinked/replaced) at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase},
        )

    if lock_obj is not None and lock_obj.dev is not None and lock_obj.ino is not None:
        if (int(st_fd.st_dev), int(st_fd.st_ino)) != (int(lock_obj.dev), int(lock_obj.ino)):
            raise PublicationOwnershipError(
                f"F-06 run lock inode was replaced after acquisition at phase '{phase}'",
                after_mutation=after_mutation,
                details={"phase": phase},
            )

    # Probe with independent open file description: MUST block if exclusive lock is held.
    probe_flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        probe_fd = os.open(lock_path, probe_flags)
    except OSError as exc:
        raise PublicationOwnershipError(
            f"Cannot probe F-06 run lock at phase '{phase}': {exc}",
            after_mutation=after_mutation,
        ) from exc

    lock_actively_held = False
    try:
        st_probe = os.fstat(probe_fd)
        if (st_probe.st_dev, st_probe.st_ino) != (st_fd.st_dev, st_fd.st_ino):
            raise PublicationOwnershipError(
                f"F-06 run lock inode changed during probe at phase '{phase}'",
                after_mutation=after_mutation,
                details={"phase": phase},
            )
        try:
            fcntl.flock(probe_fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            # Probe succeeded -> nobody held an exclusive flock!
            fcntl.flock(probe_fd, fcntl.LOCK_UN)
            lock_actively_held = False
        except BlockingIOError:
            lock_actively_held = True
    finally:
        try:
            os.close(probe_fd)
        except OSError:
            pass

    if not lock_actively_held:
        raise PublicationOwnershipError(
            f"F-06 exclusive lock is not actively held at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase},
        )

    # Confirm THIS fd is the exclusive lock holder (idempotent no-op when held by fd; EWOULDBLOCK if held by another process)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        raise PublicationOwnershipError(
            f"F-06 exclusive lock is owned by a different process at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase},
        ) from exc
    except OSError as exc:
        raise PublicationOwnershipError(
            f"F-06 lock verification error at phase '{phase}': {exc}",
            after_mutation=after_mutation,
            details={"phase": phase},
        ) from exc

    meta = _parse_lock_metadata_readonly(lock_path)
    recorded_run_id = meta.get("run_id")
    if not recorded_run_id:
        raise PublicationOwnershipError(
            f"F-06 run lock is missing mandatory 'run_id' metadata at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase, "run_id": run_id},
        )
    if recorded_run_id != run_id:
        raise PublicationOwnershipError(
            f"F-06 run lock belongs to run '{recorded_run_id}', not '{run_id}' at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase, "lock_run_id": recorded_run_id, "run_id": run_id},
        )

    recorded_pid_raw = meta.get("pid")
    if not recorded_pid_raw or not recorded_pid_raw.isdigit():
        raise PublicationOwnershipError(
            f"F-06 run lock is missing mandatory integer 'pid' metadata (got {recorded_pid_raw!r}) at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase, "lock_pid": recorded_pid_raw},
        )
    recorded_pid = int(recorded_pid_raw)
    if recorded_pid <= 0:
        raise PublicationOwnershipError(
            f"F-06 run lock contains invalid non-positive pid={recorded_pid} at phase '{phase}'",
            after_mutation=after_mutation,
            details={"phase": phase, "lock_pid": recorded_pid},
        )

    cur_pid = os.getpid()
    if lock_obj is not None:
        expected_pid = lock_obj.pid if lock_obj.pid is not None else cur_pid
        if recorded_pid != expected_pid:
            raise PublicationOwnershipError(
                f"F-06 run lock pid mismatch: recorded={recorded_pid}, expected={expected_pid} at phase '{phase}'",
                after_mutation=after_mutation,
                details={"phase": phase, "lock_pid": recorded_pid, "expected_pid": expected_pid},
            )
    elif owner_pid is not None:
        if recorded_pid != int(owner_pid):
            raise PublicationOwnershipError(
                f"F-06 run lock pid mismatch: recorded={recorded_pid}, expected={owner_pid} at phase '{phase}'",
                after_mutation=after_mutation,
                details={"phase": phase, "lock_pid": recorded_pid, "expected_pid": owner_pid},
            )
    else:
        # lock_fd mode: owner must be current process or live parent/subshell ancestor holding the exact lock inode
        ppid = os.getppid()
        gppid = _parent_pid_of(ppid) if ppid > 1 else None
        allowed_ancestors = {cur_pid}
        if ppid > 1:
            allowed_ancestors.add(ppid)
        if gppid is not None and gppid > 1:
            allowed_ancestors.add(gppid)
        if recorded_pid not in allowed_ancestors or not _process_holds_lock_inode(
            recorded_pid, int(st_fd.st_dev), int(st_fd.st_ino)
        ):
            raise PublicationOwnershipError(
                f"F-06 run lock pid={recorded_pid} does not match active cleanup owner (pid={cur_pid}) at phase '{phase}'",
                after_mutation=after_mutation,
                details={"phase": phase, "lock_pid": recorded_pid, "current_pid": cur_pid},
            )

    return {
        "run_id": run_id,
        "owner_pid": recorded_pid,
        "lock_st_dev": int(st_fd.st_dev),
        "lock_st_ino": int(st_fd.st_ino),
    }


# ==============================================================================
# Safe Filesystem, Symlink, Device-Identity, & Atomic Metadata Primitives
# ==============================================================================


def _assert_outdir_safe(outdir: str, *, after_mutation: bool = False, hooks: Optional[PublicationHooks] = None) -> str:
    hk = _default_hooks(hooks)
    if not isinstance(outdir, str) or not outdir.strip() or ep._has_forbidden_path_chars(outdir):
        ep.fail_invariant(f"Invalid OUTDIR: {outdir!r}")
    norm_out = os.path.normpath(os.path.abspath(outdir))
    if not os.path.lexists(norm_out):
        raise PublicationPreconditionError(f"OUTDIR does not exist: {norm_out!r}")
    st = hk.lstat_fn(norm_out)
    if stat.S_ISLNK(st.st_mode):
        raise PublicationSymlinkError(
            f"OUTDIR cannot be a symlink: {norm_out!r}", after_mutation=after_mutation
        )
    if not stat.S_ISDIR(st.st_mode):
        raise PublicationPreconditionError(f"OUTDIR is not a directory: {norm_out!r}")
    return os.path.realpath(norm_out)


def _assert_no_symlink_components(
    outdir_real: str,
    rel_path: str,
    *,
    allow_missing_tail: bool = True,
    allow_leaf_symlink: bool = False,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> str:
    """Verify every component from outdir_real down rel_path contains no symlink and stays inside outdir."""
    hk = _default_hooks(hooks)
    rel = ep.validate_declared_output_path(rel_path)
    st_root = hk.lstat_fn(outdir_real)
    if stat.S_ISLNK(st_root.st_mode) or not stat.S_ISDIR(st_root.st_mode):
        raise PublicationSymlinkError(
            f"OUTDIR root became symlink or non-directory: {outdir_real!r}",
            after_mutation=after_mutation,
        )

    parts = rel.split("/")
    cur = outdir_real
    for idx, seg in enumerate(parts):
        cur = os.path.join(cur, seg)
        is_leaf = idx == len(parts) - 1
        try:
            st = hk.lstat_fn(cur)
        except FileNotFoundError:
            if allow_missing_tail:
                cur = os.path.join(outdir_real, *parts)
                break
            raise PublicationPreconditionError(f"Expected path does not exist: {cur!r}")
        if stat.S_ISLNK(st.st_mode):
            if is_leaf and allow_leaf_symlink:
                continue
            raise PublicationSymlinkError(
                f"Symlink component rejected at '{cur}' while resolving '{rel}'",
                after_mutation=after_mutation,
                details={"path": cur, "relative_path": rel},
            )
        if not is_leaf and not stat.S_ISDIR(st.st_mode):
            raise PublicationPreconditionError(
                f"Non-directory intermediate component at '{cur}' while resolving '{rel}'"
            )

    if not ep.path_is_inside_outdir(outdir_real, cur):
        raise PublicationSymlinkError(
            f"Path '{cur}' escapes OUTDIR '{outdir_real}'",
            after_mutation=after_mutation,
        )
    return cur


def _nearest_existing_ancestor(path_abs: str, *, hooks: Optional[PublicationHooks] = None) -> str:
    hk = _default_hooks(hooks)
    cur = os.path.normpath(os.path.abspath(path_abs))
    while True:
        try:
            st = hk.lstat_fn(cur)
            if stat.S_ISLNK(st.st_mode):
                raise PublicationSymlinkError(f"Ancestor path is a symlink: {cur!r}")
            return cur
        except FileNotFoundError:
            parent = os.path.dirname(cur)
            if parent == cur:
                raise PublicationPreconditionError(f"No existing ancestor found for {path_abs!r}")
            cur = parent


def assert_same_filesystem(
    path_a: str,
    path_b: str,
    *,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> Tuple[int, int]:
    """Compare device identity (st_dev) of two paths; fail closed on mismatch (NO EXDEV fallback)."""
    hk = _default_hooks(hooks)
    anc_a = _nearest_existing_ancestor(path_a, hooks=hk)
    anc_b = _nearest_existing_ancestor(path_b, hooks=hk)
    st_a = hk.lstat_fn(anc_a)
    st_b = hk.lstat_fn(anc_b)
    if st_a.st_dev != st_b.st_dev:
        raise PublicationCrossDeviceError(
            f"Cross-filesystem publication rejected (st_dev {st_a.st_dev} != {st_b.st_dev}): "
            f"{path_a!r} -> {path_b!r}; copy fallback is forbidden",
            after_mutation=after_mutation,
            details={"src_dev": st_a.st_dev, "dst_dev": st_b.st_dev},
        )
    return st_a.st_dev, st_b.st_dev


def fsync_dir(dir_path: str, *, hooks: Optional[PublicationHooks] = None) -> None:
    """fsync a directory descriptor without following symlinks."""
    hk = _default_hooks(hooks)
    flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(dir_path, flags)
    try:
        hk.fsync_fn(fd)
    finally:
        os.close(fd)


def _mkdir_safe_inside_outdir(
    outdir_real: str,
    rel_dir: str,
    *,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> str:
    """Create directory components strictly inside outdir_real, rejecting any symlink component."""
    hk = _default_hooks(hooks)
    rel = ep.validate_declared_output_path(rel_dir)
    cur = outdir_real
    created_any = False
    for seg in rel.split("/"):
        nxt = os.path.join(cur, seg)
        try:
            st = hk.lstat_fn(nxt)
            if stat.S_ISLNK(st.st_mode):
                raise PublicationSymlinkError(
                    f"Symlink component rejected at '{nxt}' while creating '{rel}'",
                    after_mutation=after_mutation,
                )
            if not stat.S_ISDIR(st.st_mode):
                raise PublicationPreconditionError(
                    f"Non-directory exists where directory required: '{nxt}'"
                )
        except FileNotFoundError:
            os.mkdir(nxt, 0o755)
            fsync_dir(cur, hooks=hk)
            created_any = True
        cur = nxt
    if created_any:
        fsync_dir(cur, hooks=hk)
    return cur


def atomic_write_bytes(
    target_abs: str,
    data: bytes,
    *,
    outdir_real: Optional[str] = None,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> None:
    """Atomically persist bytes via write temp -> fsync -> rename -> fsync parent."""
    hk = _default_hooks(hooks)
    parent = os.path.dirname(target_abs)
    if outdir_real is not None:
        if not ep.path_is_inside_outdir(outdir_real, target_abs):
            raise PublicationSymlinkError(
                f"Refusing atomic write outside OUTDIR: {target_abs!r}",
                after_mutation=after_mutation,
            )
    if os.path.lexists(target_abs):
        st_t = hk.lstat_fn(target_abs)
        if stat.S_ISLNK(st_t.st_mode):
            raise PublicationSymlinkError(
                f"Refusing atomic write over symlink target: {target_abs!r}",
                after_mutation=after_mutation,
            )
        if stat.S_ISDIR(st_t.st_mode):
            raise PublicationPreconditionError(
                f"Refusing atomic file write over directory: {target_abs!r}"
            )
    st_p = hk.lstat_fn(parent)
    if stat.S_ISLNK(st_p.st_mode) or not stat.S_ISDIR(st_p.st_mode):
        raise PublicationSymlinkError(
            f"Parent directory for atomic write is symlink or non-directory: {parent!r}",
            after_mutation=after_mutation,
        )

    tmp_name = f".{os.path.basename(target_abs)}.tmp.{os.getpid()}.{secrets.token_hex(6)}"
    tmp_abs = os.path.join(parent, tmp_name)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(tmp_abs, flags, 0o644)
    try:
        view = memoryview(data)
        written = 0
        while written < len(view):
            n = os.write(fd, view[written:])
            if n <= 0:
                raise OSError("Short write during atomic_write_bytes")
            written += n
        hk.fsync_fn(fd)
        os.close(fd)
        fd = -1
        try:
            hk.replace_fn(tmp_abs, target_abs)
        except OSError as exc:
            if exc.errno == errno.EXDEV:
                raise PublicationCrossDeviceError(
                    f"EXDEV during atomic metadata write to {target_abs!r}",
                    after_mutation=after_mutation,
                ) from exc
            raise
        fsync_dir(parent, hooks=hk)
    except Exception:
        if fd >= 0:
            try:
                os.close(fd)
            except OSError:
                pass
        try:
            if os.path.lexists(tmp_abs):
                os.unlink(tmp_abs)
        except OSError:
            pass
        raise


def _safe_rename_same_fs(
    src_abs: str,
    dst_abs: str,
    *,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> None:
    """Execute one atomic same-filesystem rename; NEVER fall back to copy on EXDEV."""
    hk = _default_hooks(hooks)
    assert_same_filesystem(
        os.path.dirname(src_abs),
        os.path.dirname(dst_abs),
        after_mutation=after_mutation,
        hooks=hk,
    )
    try:
        hk.rename_fn(src_abs, dst_abs)
    except OSError as exc:
        if exc.errno == errno.EXDEV:
            raise PublicationCrossDeviceError(
                f"Same-filesystem rename failed with EXDEV ({src_abs!r} -> {dst_abs!r}); "
                "cross-filesystem copy fallback is forbidden",
                after_mutation=after_mutation,
                details={"src": src_abs, "dst": dst_abs},
            ) from exc
        raise


def _sha256_regular_file_nofollow(file_abs: str) -> Tuple[int, str]:
    """Hash a regular file strictly without following symlinks (O_NOFOLLOW)."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(file_abs, flags)
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            raise PublicationSymlinkError(
                f"TOCTOU symlink encountered opening regular file: {file_abs!r}"
            ) from exc
        raise
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise PublicationPreconditionError(
                f"Expected regular file for fingerprinting, got mode {oct(st.st_mode)}: {file_abs!r}"
            )
        h = hashlib.sha256()
        total = 0
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            h.update(chunk)
            total += len(chunk)
        return total, h.hexdigest()
    finally:
        os.close(fd)


def _safe_remove_tree_nofollow(root_abs: str, *, hooks: Optional[PublicationHooks] = None) -> None:
    """Remove a private backup/staging file or directory tree strictly via lstat/unlink/rmdir."""
    hk = _default_hooks(hooks)
    if not os.path.lexists(root_abs):
        return
    st = hk.lstat_fn(root_abs)
    if stat.S_ISLNK(st.st_mode):
        raise PublicationSymlinkError(f"Refusing to remove symlinked backup/staging root: {root_abs!r}")
    if stat.S_ISREG(st.st_mode):
        os.unlink(root_abs)
        return
    if not stat.S_ISDIR(st.st_mode):
        raise PublicationPreconditionError(f"Unsupported file type for removal: {root_abs!r}")

    for dirpath, dirnames, filenames in os.walk(root_abs, topdown=False, followlinks=False):
        for fname in filenames:
            fpath = os.path.join(dirpath, fname)
            os.unlink(fpath)
        for dname in dirnames:
            dpath = os.path.join(dirpath, dname)
            dst = hk.lstat_fn(dpath)
            if stat.S_ISLNK(dst.st_mode):
                os.unlink(dpath)
            else:
                os.rmdir(dpath)
    os.rmdir(root_abs)


def _safe_remove_private_backup(
    outdir_real: str,
    run_id: str,
    stage_id: str,
    unit_id: str,
    backup_rel: str,
    *,
    hooks: Optional[PublicationHooks] = None,
) -> None:
    """Remove a private backup strictly inside .staging/<run_id>/<stage_id>/.backup/<unit_id>."""
    hk = _default_hooks(hooks)
    expected_rel = f"{ep.STAGING_DIR_NAME}/{run_id}/{stage_id}/{ep.BACKUP_DIR_NAME}/{unit_id}"
    if backup_rel != expected_rel:
        ep.fail_invariant(f"Refusing to remove backup outside private backup path: {backup_rel!r}")
    backup_abs = _assert_no_symlink_components(
        outdir_real, backup_rel, allow_missing_tail=True, after_mutation=True, hooks=hk
    )
    if not os.path.lexists(backup_abs):
        return
    _safe_remove_tree_nofollow(backup_abs, hooks=hk)
    fsync_dir(os.path.dirname(backup_abs), hooks=hk)


# ==============================================================================
# Membership Freeze, Symlink Containment Inside Unit, & Drift Detection
# ==============================================================================


def _validate_member_rel_path(rel_path: str) -> str:
    """Validate frozen member relative path against traversal, templates, globs, and control chars."""
    if not isinstance(rel_path, str) or not rel_path:
        raise PublicationPreconditionError(f"Empty member relative path: {rel_path!r}")
    if ep._has_forbidden_path_chars(rel_path) or ep._has_control_chars(rel_path):
        raise PublicationPreconditionError(f"Member path contains control characters: {rel_path!r}")
    if rel_path.startswith("/") or rel_path.startswith("\\") or os.path.isabs(rel_path):
        raise PublicationPreconditionError(f"Absolute member path forbidden: {rel_path!r}")
    if "\\" in rel_path:
        raise PublicationPreconditionError(f"Backslash in member path forbidden: {rel_path!r}")
    for seg in rel_path.split("/"):
        if seg in ("", ".", "..", ".git"):
            raise PublicationPreconditionError(f"Unsafe member path segment {seg!r}: {rel_path!r}")
        if _UNRESOLVED_PLACEHOLDER_RE.search(seg):
            raise PublicationPreconditionError(
                f"Unresolved template placeholder in member path: {rel_path!r}"
            )
        if any(ch in seg for ch in _GLOB_WILDCARD_CHARS):
            raise PublicationPreconditionError(
                f"Glob wildcard character in member path: {rel_path!r}"
            )
    return rel_path


def _check_internal_symlink_in_unit(
    link_abs: str,
    unit_abs: str,
    outdir_real: str,
    *,
    after_mutation: bool = False,
) -> str:
    """Validate that a symlink inside a unit is internal to unit_abs (never external or broken)."""
    raw_target = os.readlink(link_abs)
    if not raw_target or ep._has_forbidden_path_chars(raw_target):
        raise PublicationSymlinkError(
            f"Malformed symlink target in unit: {link_abs!r}",
            after_mutation=after_mutation,
        )
    if os.path.isabs(raw_target):
        raise PublicationSymlinkError(
            f"External or absolute symlink forbidden inside staged/published unit: "
            f"{link_abs!r} -> {raw_target!r}",
            after_mutation=after_mutation,
        )

    unit_real = os.path.realpath(unit_abs)
    link_dir = os.path.dirname(link_abs)
    joined_norm = os.path.normpath(os.path.join(link_dir, raw_target))
    unit_parts = tuple(ep._split_clean_components(unit_real))
    joined_parts = tuple(ep._split_clean_components(joined_norm))
    if not ep._is_component_strict_ancestor(unit_parts, joined_parts):
        raise PublicationSymlinkError(
            f"Symlink escapes unit boundary: {link_abs!r} -> {raw_target!r}",
            after_mutation=after_mutation,
        )

    # Verify target exists inside unit without escaping outdir or chaining outside unit
    if not os.path.lexists(joined_norm):
        raise PublicationSymlinkError(
            f"Broken internal symlink inside unit: {link_abs!r} -> {raw_target!r}",
            after_mutation=after_mutation,
        )
    target_real = os.path.realpath(joined_norm)
    target_real_parts = tuple(ep._split_clean_components(target_real))
    if not ep._is_component_strict_ancestor(unit_parts, target_real_parts):
        raise PublicationSymlinkError(
            f"Resolved symlink target escapes unit boundary: {link_abs!r} -> {target_real!r}",
            after_mutation=after_mutation,
        )
    if not ep.path_is_inside_outdir(outdir_real, target_real):
        raise PublicationSymlinkError(
            f"Resolved symlink target escapes OUTDIR: {link_abs!r} -> {target_real!r}",
            after_mutation=after_mutation,
        )
    t_st = os.lstat(target_real)
    if not stat.S_ISREG(t_st.st_mode):
        raise PublicationSymlinkError(
            f"Internal symlink inside unit must target a regular file: {link_abs!r} -> {raw_target!r}",
            after_mutation=after_mutation,
        )
    return raw_target


def compute_membership_fingerprint(frozen_membership: Sequence[Dict[str, Any]]) -> str:
    """Compute canonical SHA-256 fingerprint over a frozen membership list."""
    canonical = json.dumps(list(frozen_membership), sort_keys=True, separators=(",", ":")).encode(
        "utf-8"
    )
    return hashlib.sha256(canonical).hexdigest()


def freeze_unit_membership(
    unit_abs: str,
    unit_type: str,
    *,
    outdir_real: str,
    after_mutation: bool = False,
    logical_name: Optional[str] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Tuple[List[Dict[str, Any]], str]:
    """Freeze membership (relative_path, type, size, fingerprint) in canonical lexical order.

    Never follows symlinks during traversal or hashing. Rejects external symlinks,
    broken symlinks, escaping paths, unresolved templates/globs, duplicates, and special files.
    """
    hk = _default_hooks(hooks)
    if not os.path.lexists(unit_abs):
        raise PublicationPreconditionError(f"Unit path does not exist: {unit_abs!r}")

    st_root = hk.lstat_fn(unit_abs)
    if stat.S_ISLNK(st_root.st_mode):
        raise PublicationSymlinkError(
            f"Unit root/file cannot be a symlink: {unit_abs!r}",
            after_mutation=after_mutation,
        )

    if unit_type == "single-file":
        if not stat.S_ISREG(st_root.st_mode):
            raise PublicationPreconditionError(
                f"Single-file unit must be a regular file: {unit_abs!r}"
            )
        fname = _validate_member_rel_path(
            logical_name if logical_name is not None else os.path.basename(unit_abs)
        )
        sz, fp = _sha256_regular_file_nofollow(unit_abs)
        members = [
            {
                "relative_path": fname,
                "type": "file",
                "size": sz,
                "fingerprint": fp,
            }
        ]
        return members, compute_membership_fingerprint(members)

    if unit_type not in {"directory-root", "rooted-file-set"}:
        ep.fail_invariant(f"Unknown leaf unit_type for freeze_unit_membership: {unit_type!r}")

    if not stat.S_ISDIR(st_root.st_mode):
        raise PublicationPreconditionError(
            f"Directory/file-set unit must be a directory: {unit_abs!r}"
        )

    members_list: List[Dict[str, Any]] = []
    seen_rels: Set[str] = set()

    for dirpath, dirnames, filenames in os.walk(unit_abs, topdown=True, followlinks=False):
        dirnames.sort(key=lambda s: s.encode("utf-8"))
        filenames.sort(key=lambda s: s.encode("utf-8"))

        # Inspect subdirectories via lstat (os.walk puts symlinked dirs in dirnames!)
        real_subdirs: List[str] = []
        for dname in dirnames:
            d_abs = os.path.join(dirpath, dname)
            d_rel = _validate_member_rel_path(
                os.path.relpath(d_abs, unit_abs).replace(os.sep, "/")
            )
            if d_rel in seen_rels:
                raise PublicationPreconditionError(f"Duplicate member path: {d_rel!r}")
            d_st = hk.lstat_fn(d_abs)
            if stat.S_ISLNK(d_st.st_mode):
                # Directory symlink inside unit is always rejected (external or directory-loop risk)
                raise PublicationSymlinkError(
                    f"Directory symlink rejected inside unit: {d_rel!r}",
                    after_mutation=after_mutation,
                )
            if not stat.S_ISDIR(d_st.st_mode):
                raise PublicationPreconditionError(f"Unexpected entry type for directory '{d_rel}'")
            seen_rels.add(d_rel)
            dir_fp = hashlib.sha256(f"directory:{d_rel}".encode("utf-8")).hexdigest()
            members_list.append(
                {
                    "relative_path": d_rel,
                    "type": "directory",
                    "size": 0,
                    "fingerprint": dir_fp,
                }
            )
            real_subdirs.append(dname)
        dirnames[:] = real_subdirs

        for fname in filenames:
            f_abs = os.path.join(dirpath, fname)
            f_rel = _validate_member_rel_path(
                os.path.relpath(f_abs, unit_abs).replace(os.sep, "/")
            )
            if f_rel in seen_rels:
                raise PublicationPreconditionError(f"Duplicate member path: {f_rel!r}")
            f_st = hk.lstat_fn(f_abs)
            if stat.S_ISLNK(f_st.st_mode):
                raw_target = _check_internal_symlink_in_unit(
                    f_abs, unit_abs, outdir_real, after_mutation=after_mutation
                )
                seen_rels.add(f_rel)
                target_bytes = raw_target.encode("utf-8", errors="surrogateescape")
                sym_fp = hashlib.sha256(b"symlink:" + target_bytes).hexdigest()
                members_list.append(
                    {
                        "relative_path": f_rel,
                        "type": "symlink",
                        "size": len(target_bytes),
                        "fingerprint": sym_fp,
                        "symlink_target": raw_target,
                    }
                )
            elif stat.S_ISREG(f_st.st_mode):
                sz, fp = _sha256_regular_file_nofollow(f_abs)
                seen_rels.add(f_rel)
                m_entry: Dict[str, Any] = {
                    "relative_path": f_rel,
                    "type": "file",
                    "size": sz,
                    "fingerprint": fp,
                }
                if f_rel == ep.EMPTY_RESULT_MARKER_FILENAME:
                    try:
                        with open(f_abs, "r", encoding="utf-8") as mfh:
                            m_obj = json.load(mfh)
                        if isinstance(m_obj, dict):
                            m_entry["marker_content_fingerprint"] = (
                                ep.compute_empty_marker_content_fingerprint(m_obj)
                            )
                    except (OSError, json.JSONDecodeError):
                        pass
                members_list.append(m_entry)
            else:
                raise PublicationPreconditionError(
                    f"Unsupported special file type in unit at '{f_rel}'"
                )

    members_list.sort(key=lambda m: m["relative_path"].encode("utf-8"))
    return members_list, compute_membership_fingerprint(members_list)


def verify_membership_unchanged(
    unit_abs: str,
    unit_type: str,
    expected_members: Sequence[Dict[str, Any]],
    expected_fingerprint: str,
    *,
    outdir_real: str,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> Tuple[List[Dict[str, Any]], str]:
    """Re-scan unit and prove zero drift relative to frozen membership and fingerprint."""
    cur_members, cur_fp = freeze_unit_membership(
        unit_abs,
        unit_type,
        outdir_real=outdir_real,
        after_mutation=after_mutation,
        hooks=hooks,
    )
    if cur_fp != expected_fingerprint or list(cur_members) != list(expected_members):
        exp_map = {m["relative_path"]: m for m in expected_members}
        cur_map = {m["relative_path"]: m for m in cur_members}
        added = sorted(set(cur_map) - set(exp_map))
        removed = sorted(set(exp_map) - set(cur_map))
        changed = sorted(
            k for k in (set(exp_map) & set(cur_map)) if exp_map[k] != cur_map[k]
        )
        raise PublicationDriftError(
            f"Membership/fingerprint drift detected at '{unit_abs}': "
            f"added={added}, removed={removed}, changed={changed}",
            after_mutation=after_mutation,
            details={
                "added": added,
                "removed": removed,
                "changed": changed,
                "expected_fingerprint": expected_fingerprint,
                "observed_fingerprint": cur_fp,
            },
        )
    return cur_members, cur_fp


# ==============================================================================
# F-09A Contractual Product Validators (Strictly Read-Only; Never Write Finals)
# ==============================================================================


def _validate_nonempty_regular_file(path: str) -> Tuple[bool, str]:
    if not os.path.lexists(path):
        return False, f"file missing: {path}"
    st = os.lstat(path)
    if stat.S_ISLNK(st.st_mode):
        return False, f"unexpected symlink where regular file required: {path}"
    if not stat.S_ISREG(st.st_mode):
        return False, f"not a regular file: {path}"
    if st.st_size <= 0:
        return False, f"file is empty (0 bytes): {path}"
    return True, ""


def _validate_fasta_member(path: str, *, allow_internal_symlink: bool = False) -> Tuple[bool, str]:
    if not os.path.lexists(path):
        return False, f"FASTA missing: {path}"
    st = os.lstat(path)
    if stat.S_ISLNK(st.st_mode):
        if not allow_internal_symlink:
            return False, f"FASTA cannot be a symlink: {path}"
        target = os.path.realpath(path)
        if not os.path.isfile(target):
            return False, f"broken FASTA symlink: {path}"
        read_path = target
    elif stat.S_ISREG(st.st_mode):
        read_path = path
    else:
        return False, f"FASTA is not a regular file: {path}"
    if os.stat(read_path).st_size <= 0:
        return False, f"FASTA file is empty: {path}"
    ok, _code, msg = ep.validate_bounded_fasta(read_path)
    return ok, msg


def _validate_sample_manifest_file(
    path: str,
    *,
    unit_abs: str,
    final_abs: str,
    is_staged: bool,
) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    expected_hdr = [
        "sample_id",
        "reads_layout",
        "reads_source",
        "read1_path",
        "read1_resolved_path",
        "read2_path",
        "read2_resolved_path",
        "read1_size_bytes",
        "read2_size_bytes",
        "read1_fingerprint",
        "read2_fingerprint",
        "fingerprint_method",
        "input_read1_name",
        "input_read2_name",
    ]
    try:
        with open(path, "r", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"cannot read sample manifest: {exc}"
    if len(lines) < 2:
        return False, "sample manifest contains no data rows"
    if lines[0].split("\t") != expected_hdr:
        return False, "sample manifest header mismatch"

    seen_samples: Set[str] = set()
    seen_case: Set[str] = set()
    seen_paths: Set[str] = set()
    row_count = 0
    unit_real = os.path.realpath(unit_abs)
    final_norm = os.path.normpath(os.path.abspath(final_abs))
    final_real = os.path.realpath(final_norm)

    for idx, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) != 14:
            return False, f"sample manifest row {idx} has {len(cols)} columns (expected 14)"
        (
            sid,
            layout,
            src,
            r1,
            r1_res,
            r2,
            r2_res,
            _s1,
            _s2,
            _fp1,
            _fp2,
            fp_method,
            in_r1,
            in_r2,
        ) = cols
        if not sid or not _SAMPLE_ID_RE.match(sid):
            return False, f"invalid sample_id {sid!r} in manifest row {idx}"
        if layout != "paired":
            return False, f"reads_layout must be 'paired' in manifest row {idx}"
        if src != "fastp-clean":
            return False, f"reads_source mismatch in manifest row {idx}: {src!r}"
        if fp_method != "size-mtime-ns":
            return False, f"unsupported fingerprint_method in manifest row {idx}: {fp_method!r}"
        if not in_r1 or not in_r2:
            return False, f"empty input read names in manifest row {idx}"
        if not r1.startswith("/") or not r2.startswith("/") or r1 == r2:
            return False, f"invalid read paths in manifest row {idx}"
        if sid in seen_samples or sid.lower() in seen_case:
            return False, f"duplicate sample_id {sid!r} in manifest"
        if r1_res in seen_paths or r2_res in seen_paths:
            return False, f"duplicate resolved read path in manifest row {idx}"
        seen_samples.add(sid)
        seen_case.add(sid.lower())
        seen_paths.add(r1_res)
        seen_paths.add(r2_res)

        # Verify read files exist inside current unit root (rebasing final prefix -> staged prefix if staged)
        for rp in (r1_res, r2_res):
            check_path = rp
            if is_staged:
                for pref in (final_real, final_norm):
                    if rp.startswith(pref + "/"):
                        rel_inside = rp[len(pref) + 1 :]
                        check_path = os.path.join(unit_real, rel_inside)
                        break
            if not os.path.isfile(check_path):
                return False, f"manifest read file missing at {check_path!r} (recorded {rp!r})"
        row_count += 1

    if row_count < 1:
        return False, "sample manifest contains no valid sample rows"
    return True, ""


def _validate_bins_dir_member(
    dir_abs: str, *, empty_policy: str, allow_raw_extensions: bool = False
) -> Tuple[bool, str]:
    if not os.path.lexists(dir_abs):
        return False, f"bins directory missing: {dir_abs}"
    st = os.lstat(dir_abs)
    if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
        return False, f"bins path is not a directory: {dir_abs}"
    valid_exts = (".fa", ".fna", ".fasta") if allow_raw_extensions else (".fa",)
    fa_files = sorted(
        name
        for name in os.listdir(dir_abs)
        if not name.startswith(".") and any(name.endswith(ext) for ext in valid_exts)
    )
    if not fa_files:
        if empty_policy == "unresolved":
            return False, f"empty-policy-unresolved-fail-closed: zero bins in {dir_abs}"
        return False, f"zero bins in {dir_abs}"
    for name in fa_files:
        ok, msg = _validate_fasta_member(os.path.join(dir_abs, name), allow_internal_symlink=True)
        if not ok:
            return False, f"invalid bin FASTA '{name}': {msg}"
    return True, ""


def _validate_vamb_abundance_tsv(path: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"cannot read vamb abundance TSV: {exc}"
    if len(lines) < 2:
        return False, "vamb abundance TSV missing data rows"
    hdr = lines[0].rstrip("\r").split("\t")
    if len(hdr) < 2 or hdr[0] != "contigname":
        return False, "vamb abundance TSV header must begin with 'contigname' and have >=2 columns"
    seen_contigs: Set[str] = set()
    rows = 0
    for idx, line in enumerate(lines[1:], start=2):
        stripped = line.rstrip("\r")
        if not stripped.strip():
            continue
        cols = stripped.split("\t")
        if len(cols) != len(hdr) or not cols[0]:
            return False, f"vamb abundance TSV column mismatch at line {idx}"
        if cols[0] in seen_contigs:
            return False, f"duplicate contig '{cols[0]}' in vamb abundance TSV at line {idx}"
        seen_contigs.add(cols[0])
        for tok in cols[1:]:
            if not _NONNEG_NUM_RE.match(tok):
                return False, f"invalid numeric value {tok!r} in vamb abundance TSV at line {idx}"
            val = float(tok)
            if not math.isfinite(val) or val < 0.0:
                return False, f"non-finite or negative value in vamb abundance TSV at line {idx}"
        rows += 1
    if rows < 1:
        return False, "vamb abundance TSV has no data rows"
    return True, ""


def _validate_checkm2_tsv(path: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", encoding="utf-8-sig") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"cannot read CheckM2 TSV: {exc}"
    if len(lines) < 2:
        return False, "CheckM2 TSV missing data rows"
    hdr = lines[0].rstrip("\r").split("\t")
    if len(hdr) < 3 or any(c not in hdr for c in ("Name", "Completeness", "Contamination")):
        return False, "CheckM2 TSV header missing Name/Completeness/Contamination"
    i_name = hdr.index("Name")
    i_comp = hdr.index("Completeness")
    i_cont = hdr.index("Contamination")
    rows = 0
    for idx, line in enumerate(lines[1:], start=2):
        stripped = line.rstrip("\r")
        if not stripped.strip():
            continue
        cols = stripped.split("\t")
        if len(cols) != len(hdr) or not cols[i_name]:
            return False, f"CheckM2 TSV malformed row at line {idx}"
        if not _NONNEG_NUM_RE.match(cols[i_comp]) or not _NONNEG_NUM_RE.match(cols[i_cont]):
            return False, f"CheckM2 TSV non-numeric score at line {idx}"
        rows += 1
    if rows < 1:
        return False, "CheckM2 TSV has no data rows"
    return True, ""


def _validate_mag_filter_manifest_tsv(path: str, mags_dir_abs: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", newline="", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if reader.fieldnames is None or len(set(reader.fieldnames)) != len(reader.fieldnames):
                return False, "MAG filter manifest has missing or duplicate header"
            if len(reader.fieldnames) < 9 or any(
                c not in reader.fieldnames
                for c in ("mag_id", "completeness", "contamination", "retained")
            ):
                return False, "MAG filter manifest missing required columns"
            seen_ids: Set[str] = set()
            seen_names: Set[str] = set()
            total_rows = 0
            retained_rows = 0
            for idx, row in enumerate(reader, start=2):
                if None in row or any(v is None for v in row.values()):
                    return False, f"MAG filter manifest malformed row at line {idx}"
                mag_id = (row.get("mag_id") or "").strip()
                ret = (row.get("retained") or "").strip()
                if not mag_id or mag_id in seen_ids:
                    return False, f"invalid or duplicate mag_id at line {idx}"
                if ret not in ("true", "false"):
                    return False, f"invalid retained flag {ret!r} at line {idx}"
                seen_ids.add(mag_id)
                total_rows += 1
                if ret == "true":
                    retained_rows += 1
                    out_p = (row.get("output_path") or "").strip()
                    exp_name = (
                        os.path.basename(out_p)
                        if out_p
                        else (mag_id if mag_id.endswith(".fa") else f"{mag_id}.fa")
                    )
                    if not exp_name or exp_name in seen_names:
                        return False, f"duplicate or empty retained MAG filename at line {idx}"
                    seen_names.add(exp_name)
                    cand = os.path.join(mags_dir_abs, exp_name)
                    if not os.path.isfile(cand):
                        return False, f"retained MAG listed in manifest missing: {exp_name!r}"
            if total_rows < 1 or retained_rows < 1:
                return False, "empty-policy-unresolved-fail-closed: zero retained MAGs in manifest"
    except (OSError, csv.Error) as exc:
        return False, f"MAG filter manifest parse error: {exc}"
    return True, ""


def _validate_gtdbtk_tsv(path: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"cannot read GTDB-Tk TSV: {exc}"
    if len(lines) < 2:
        return False, "GTDB-Tk TSV missing data rows"
    hdr = lines[0].rstrip("\r").split("\t")
    if len(hdr) < 2 or "user_genome" not in hdr or "classification" not in hdr:
        return False, "GTDB-Tk TSV header missing user_genome/classification"
    i_ug = hdr.index("user_genome")
    rows = 0
    for idx, line in enumerate(lines[1:], start=2):
        stripped = line.rstrip("\r")
        if not stripped.strip():
            continue
        cols = stripped.split("\t")
        if len(cols) != len(hdr) or not cols[i_ug]:
            return False, f"GTDB-Tk TSV malformed row at line {idx}"
        rows += 1
    if rows < 1:
        return False, "GTDB-Tk TSV has no data rows"
    return True, ""


def _validate_tsv_table_nonempty(path: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"cannot read TSV table: {exc}"
    if len(lines) < 2:
        return False, "TSV table missing data rows"
    hdr = lines[0].rstrip("\r").split("\t")
    if len(hdr) < 2:
        return False, "TSV table must have >=2 columns"
    rows = 0
    for idx, line in enumerate(lines[1:], start=2):
        stripped = line.rstrip("\r")
        if not stripped.strip():
            continue
        cols = stripped.split("\t")
        if len(cols) != len(hdr) or not cols[0]:
            return False, f"TSV table malformed row at line {idx}"
        rows += 1
    if rows < 1:
        return False, "TSV table has no data rows"
    return True, ""


def _validate_summary_tsv(path: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"cannot read summary TSV: {exc}"
    if len(lines) < 2:
        return False, "summary TSV has no data rows"
    if not any(ln.strip() for ln in lines[1:]):
        return False, "summary TSV has only blank lines after header"
    return True, ""


def _validate_json_object_file(path: str) -> Tuple[bool, str]:
    ok, msg = _validate_nonempty_regular_file(path)
    if not ok:
        return False, msg
    try:
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
    except (OSError, json.JSONDecodeError) as exc:
        return False, f"invalid JSON metadata file: {exc}"
    if not isinstance(obj, dict):
        return False, "JSON metadata must decode to a JSON object"
    return True, ""


def _run_contractual_validator(
    validator_id: str,
    target_abs: str,
    *,
    unit_abs: str,
    final_abs: str,
    is_staged: bool,
    empty_policy: str,
    product_id: str = "",
) -> Tuple[bool, str]:
    """Run the authoritative F-09A validator strictly read-only without writing final paths."""
    if validator_id == "none":
        return True, ""
    if validator_id in ep._PRODUCT_VALIDATOR_DISPATCH:
        rc, diag = ep.validate_product(validator_id, target_abs)
        if rc == 0:
            return True, ""
        return False, diag or f"F-08S validator '{validator_id}' failed (exit {rc})"
    if validator_id == "fasta":
        return _validate_fasta_member(target_abs, allow_internal_symlink=False)
    if validator_id == "sample-manifest":
        return _validate_sample_manifest_file(
            target_abs, unit_abs=unit_abs, final_abs=final_abs, is_staged=is_staged
        )
    if validator_id == "bins-dir":
        return _validate_bins_dir_member(
            target_abs,
            empty_policy=empty_policy,
            allow_raw_extensions=product_id.endswith("_raw_bins"),
        )
    if validator_id == "vamb-abundance-tsv":
        return _validate_vamb_abundance_tsv(target_abs)
    if validator_id == "nonempty-file":
        return _validate_nonempty_regular_file(target_abs)
    if validator_id == "checkm2-tsv":
        return _validate_checkm2_tsv(target_abs)
    if validator_id == "mag-filter-manifest":
        return _validate_mag_filter_manifest_tsv(target_abs, unit_abs)
    if validator_id == "retained-mags-dir":
        return _validate_bins_dir_member(target_abs, empty_policy=empty_policy)
    if validator_id == "gtdbtk-tsv":
        return _validate_gtdbtk_tsv(target_abs)
    if validator_id == "coverm-abundance-tsv":
        return _validate_tsv_table_nonempty(target_abs)
    if validator_id == "summary-tsv":
        return _validate_summary_tsv(target_abs)
    if validator_id in {"summary-meta-json", "json-metadata"}:
        return _validate_json_object_file(target_abs)
    ep.fail_invariant(f"Unsupported F-09A validator '{validator_id}' in output_publication")
    raise AssertionError("unreachable")


def _template_to_regex(rel_inside_unit: str) -> re.Pattern[str]:
    """Compile a template relative path (with <placeholder> tokens) into a safe anchored regex."""
    parts = re.split(r"(<[a-z][a-z0-9_]*>)", rel_inside_unit)
    out: List[str] = ["\\A"]
    for part in parts:
        if _UNRESOLVED_PLACEHOLDER_RE.fullmatch(part):
            ph = part[1:-1]
            if ph in {"completeness", "contamination", "min_contig_len"}:
                out.append(r"[0-9]+")
            else:
                out.append(r"[^/\x00\r\n]+")
        else:
            out.append(re.escape(part))
    out.append("\\Z")
    return re.compile("".join(out))


def _relative_inside_unit(unit_final_rel: str, product_rel: str) -> Optional[str]:
    if product_rel == unit_final_rel:
        return ""
    prefix = unit_final_rel + "/"
    if product_rel.startswith(prefix):
        return product_rel[len(prefix) :]
    return None


def _validate_unit_contract_on_disk(
    stage_id: str,
    unit_plan: Dict[str, Any],
    unit_abs: str,
    final_abs: str,
    frozen_members: Sequence[Dict[str, Any]],
    staged_temporaries: Sequence[Dict[str, Any]],
    *,
    is_staged: bool,
    template_values: Optional[Dict[str, str]] = None,
    expected_run_id: Optional[str] = None,
    expected_generation: Optional[str] = None,
    outdir_real: Optional[str] = None,
) -> None:
    """Validate all F-09A product contracts, empty policies, validators, and undeclared members."""
    unit_type = unit_plan["unit_type"]
    unit_final_rel = unit_plan["final_path"]

    if unit_type == "single-file":
        spec = unit_plan["members"][0]
        if len(frozen_members) != 1 or frozen_members[0]["type"] != "file":
            raise PublicationPreconditionError(
                f"Single-file unit '{unit_plan['unit_id']}' must contain exactly one regular file"
            )
        if spec["empty_policy"] in {"nonempty-required", "unresolved", "complete-empty-marker-required", "valid-empty-with-marker"}:
            if frozen_members[0]["size"] <= 0:
                raise PublicationPreconditionError(
                    f"Single-file unit '{unit_plan['unit_id']}' violates empty_policy='{spec['empty_policy']}'"
                )
        ok, msg = _run_contractual_validator(
            spec["validator"],
            unit_abs,
            unit_abs=os.path.dirname(unit_abs),
            final_abs=os.path.dirname(final_abs),
            is_staged=is_staged,
            empty_policy=spec["empty_policy"],
        )
        if not ok:
            raise PublicationPreconditionError(
                f"Validator '{spec['validator']}' failed for '{spec['product_id']}': {msg}",
                code="validator-failed",
            )
        return

    # Directory-root or rooted-file-set
    member_by_rel: Dict[str, Dict[str, Any]] = {m["relative_path"]: m for m in frozen_members}

    # 1. Reject any forbidden staged temporary inside the unit tree
    temp_prefixes: List[str] = []
    for tmp_ent in staged_temporaries:
        t_inside = _relative_inside_unit(unit_final_rel, tmp_ent["relative_path"])
        if t_inside:
            temp_prefixes.append(t_inside)
    for rel_m in member_by_rel:
        for tp in temp_prefixes:
            if rel_m == tp or rel_m.startswith(tp + "/"):
                raise PublicationPreconditionError(
                    f"Forbidden pipeline-temporary '{rel_m}' present inside publishable unit '{unit_plan['unit_id']}'",
                    code="temporary-in-unit",
                )

    # Check if an F-09D empty-result marker is present in this unit
    has_root_empty_marker = ep.EMPTY_RESULT_MARKER_FILENAME in member_by_rel
    for rel_m in member_by_rel:
        if rel_m != ep.EMPTY_RESULT_MARKER_FILENAME and os.path.basename(rel_m) == ep.EMPTY_RESULT_MARKER_FILENAME:
            raise PublicationPreconditionError(
                f"Nested empty-result marker '{rel_m}' forbidden inside unit '{unit_plan['unit_id']}'",
                code="empty-marker-misplaced",
            )

    validated_empty_marker: Optional[Dict[str, Any]] = None
    if has_root_empty_marker:
        expected_marker_rel = ep.resolve_stage_empty_marker_rel_path(stage_id)
        if expected_marker_rel != f"{unit_final_rel}/{ep.EMPTY_RESULT_MARKER_FILENAME}":
            raise PublicationPreconditionError(
                f"Empty-result marker is not allowed in unit '{unit_plan['unit_id']}' ('{unit_final_rel}')",
                code="empty-marker-forbidden",
            )
        m_meta = member_by_rel[ep.EMPTY_RESULT_MARKER_FILENAME]
        if m_meta["type"] != "file":
            raise PublicationPreconditionError(
                f"Empty-result marker must be a regular file, got '{m_meta['type']}'",
                code="empty-marker-invalid",
            )
        marker_abs = os.path.join(unit_abs, ep.EMPTY_RESULT_MARKER_FILENAME)
        ok_m, m_doc, _m_sha, m_err = ep.load_and_validate_empty_result_marker_file(
            marker_abs,
            expected_run_id=expected_run_id,
            expected_stage_id=stage_id,
            expected_publication_generation=expected_generation,
        )
        if not ok_m or m_doc is None:
            raise PublicationPreconditionError(
                f"Invalid F-09D empty-result marker in unit '{unit_plan['unit_id']}': {m_err}",
                code="empty-marker-invalid",
            )
        ok_disk, disk_err = ep.validate_stage_empty_result_on_disk(
            stage_id, unit_abs, m_doc, outdir_abs=outdir_real
        )
        if not ok_disk:
            err_code = (
                "empty-marker-coexistence"
                if "coexist" in disk_err
                else "empty-evidence-invalid"
            )
            raise PublicationPreconditionError(
                f"F-09D empty-result evidence validation failed for '{stage_id}': {disk_err}",
                code=err_code,
            )
        validated_empty_marker = m_doc

    # 2. Build allowed path matchers from declared F-09A products for this unit
    allowed_exact: Set[str] = set()
    if validated_empty_marker is not None:
        allowed_exact.add(ep.EMPTY_RESULT_MARKER_FILENAME)
    allowed_dir_trees: Set[str] = set()
    allowed_regexes: List[re.Pattern[str]] = []
    allowed_globs: List[str] = []
    allowed_ancestors: Set[str] = set()

    def _add_ancestors(rel_inside: str) -> None:
        parts = rel_inside.split("/")
        for idx in range(1, len(parts)):
            allowed_ancestors.add("/".join(parts[:idx]))

    for spec in unit_plan["members"]:
        p_rel = spec.get("resolved_relative_path") or spec["relative_path"]
        inside = _relative_inside_unit(unit_final_rel, p_rel)
        if inside is None or inside == "":
            continue
        pexpr = spec["path_expression"]
        pkind = spec["path_kind"]
        if pexpr == "literal" or spec.get("resolved_relative_path"):
            allowed_exact.add(inside)
            _add_ancestors(inside)
            if pkind in {"directory", "directory-tree"}:
                allowed_dir_trees.add(inside)
        elif pexpr == "template":
            _add_ancestors(inside)
            rx = _template_to_regex(inside)
            allowed_regexes.append(rx)
            if pkind in {"directory", "directory-tree"}:
                allowed_regexes.append(_template_to_regex(inside + "/<sample>"))
                # Also match arbitrary nested descendants inside a templated directory (e.g. 06_refinement refined bins)
                allowed_regexes.append(re.compile(rx.pattern[:-2] + r"/.+\Z"))
        elif pexpr == "glob":
            _add_ancestors(inside)
            allowed_globs.append(inside)

    def _member_is_declared(rel_m: str, m_type: str) -> bool:
        if rel_m in allowed_exact:
            return True
        if m_type == "directory" and rel_m in allowed_ancestors:
            return True
        for dt in allowed_dir_trees:
            if rel_m == dt or rel_m.startswith(dt + "/"):
                return True
        for rx in allowed_regexes:
            if rx.match(rel_m):
                return True
        for gp in allowed_globs:
            # Non-recursive single-level glob match under literal parent
            if os.path.dirname(rel_m) == os.path.dirname(gp) and fnmatch.fnmatchcase(
                os.path.basename(rel_m), os.path.basename(gp)
            ):
                return True
        return False

    for rel_m, m_ent in member_by_rel.items():
        if not _member_is_declared(rel_m, m_ent["type"]):
            raise PublicationPreconditionError(
                f"Undeclared member '{rel_m}' violates unit contract for '{unit_plan['unit_id']}'",
                code="undeclared-member",
            )

    if validated_empty_marker is not None:
        # For NOT_APPLICABLE, validate_not_applicable_empty_result already proved the marker is the sole entry.
        # For VALID_EMPTY, validate_stage_empty_result_on_disk already proved all stage-specific evidence,
        # preprocessing files, and zero final members.
        return

    # 3. Validate each declared product member against existence, path_kind, empty_policy, and validator
    gtdbtk_valid_summaries = 0
    mapping_bam_samples: Set[str] = set()
    mapping_indexed_samples: Set[str] = set()
    fastp_r1_samples: Set[str] = set()
    fastp_r2_samples: Set[str] = set()
    kraken_out_samples: Set[str] = set()
    kraken_rep_samples: Set[str] = set()
    kraken_brk_samples: Set[str] = set()

    for spec in unit_plan["members"]:
        pid = spec["product_id"]
        p_rel = spec.get("resolved_relative_path") or spec["relative_path"]
        inside = _relative_inside_unit(unit_final_rel, p_rel)
        if inside is None or inside == "":
            continue
        pexpr = spec["path_expression"]
        pkind = spec["path_kind"]
        required = bool(spec["required"])
        empty_pol = spec["empty_policy"]
        val_id = spec["validator"]

        # Fail closed on F-09D complete-empty-marker-required (out of scope in F-09B)
        if empty_pol == "complete-empty-marker-required":
            raise PublicationPreconditionError(
                f"Product '{pid}' requires F-09D empty-completion marker (out of scope in F-09B)",
                code="empty-marker-unsupported",
            )

        matched_rels: List[str] = []
        if pexpr == "literal" or spec.get("resolved_relative_path"):
            if inside in member_by_rel:
                matched_rels.append(inside)
        elif pexpr == "template":
            rx = _template_to_regex(inside)
            for rel_m in sorted(member_by_rel):
                if rx.match(rel_m):
                    matched_rels.append(rel_m)
        elif pexpr == "glob":
            for rel_m in sorted(member_by_rel):
                if os.path.dirname(rel_m) == os.path.dirname(inside) and fnmatch.fnmatchcase(
                    os.path.basename(rel_m), os.path.basename(inside)
                ):
                    matched_rels.append(rel_m)

        if not matched_rels:
            if required or empty_pol in {"unresolved", "valid-empty-with-marker"}:
                if empty_pol == "unresolved":
                    code = "empty-policy-unresolved-fail-closed"
                elif empty_pol == "valid-empty-with-marker":
                    code = "empty-marker-missing"
                else:
                    code = "required-product-missing"
                raise PublicationPreconditionError(
                    f"Required product '{pid}' ({p_rel}) missing or empty without F-09D marker in unit '{unit_plan['unit_id']}'",
                    code=code,
                )
            continue

        # Special handling for 09_filter_mags glob file-set
        if pkind == "file-set" and pexpr == "glob" and val_id == "retained-mags-dir":
            for rel_m in matched_rels:
                if member_by_rel[rel_m]["type"] != "file":
                    raise PublicationPreconditionError(
                        f"Expected regular file for '{pid}' member '{rel_m}'",
                        code="path-type-mismatch",
                    )
                ok, msg = _validate_fasta_member(os.path.join(unit_abs, rel_m))
                if not ok:
                    raise PublicationPreconditionError(
                        f"Validator '{val_id}' failed for '{rel_m}': {msg}",
                        code="validator-failed",
                    )
            continue

        for rel_m in matched_rels:
            m_type = member_by_rel[rel_m]["type"]
            full_m = os.path.join(unit_abs, rel_m)
            if pkind == "file" and m_type != "file":
                raise PublicationPreconditionError(
                    f"Product '{pid}' expected file at '{rel_m}', got '{m_type}'",
                    code="path-type-mismatch",
                )
            if pkind in {"directory", "directory-tree"} and m_type != "directory":
                raise PublicationPreconditionError(
                    f"Product '{pid}' expected directory at '{rel_m}', got '{m_type}'",
                    code="path-type-mismatch",
                )
            if pkind == "file-set" and m_type != "file":
                raise PublicationPreconditionError(
                    f"Product '{pid}' file-set member '{rel_m}' must be a regular file, got '{m_type}'",
                    code="path-type-mismatch",
                )
            if pkind == "symlink" and m_type != "symlink":
                raise PublicationPreconditionError(
                    f"Product '{pid}' expected symlink at '{rel_m}', got '{m_type}'",
                    code="path-type-mismatch",
                )

            if val_id != "none":
                ok, msg = _run_contractual_validator(
                    val_id,
                    full_m,
                    unit_abs=unit_abs,
                    final_abs=final_abs,
                    is_staged=is_staged,
                    empty_policy=empty_pol,
                    product_id=pid,
                )
                if not ok:
                    err_code = (
                        "empty-policy-unresolved-fail-closed"
                        if "empty-policy-unresolved-fail-closed" in msg
                        else "validator-failed"
                    )
                    raise PublicationPreconditionError(
                        f"Validator '{val_id}' failed for '{pid}' ('{rel_m}'): {msg}",
                        code=err_code,
                    )

            # Track cross-product pairing invariants
            if pid == "10_gtdbtk_bac120_summary" or pid == "10_gtdbtk_ar53_summary":
                gtdbtk_valid_summaries += 1
            elif pid == "04_mapping_sorted_bams":
                mapping_bam_samples.add(os.path.basename(rel_m).removesuffix("_sorted.bam"))
            elif pid == "04_mapping_bam_bai_indexes":
                mapping_indexed_samples.add(os.path.basename(rel_m).removesuffix("_sorted.bam.bai"))
            elif pid == "04_mapping_bam_csi_indexes":
                mapping_indexed_samples.add(os.path.basename(rel_m).removesuffix("_sorted.bam.csi"))
            elif pid == "01_fastp_clean_r1":
                fastp_r1_samples.add(os.path.basename(rel_m).removesuffix("_R1.fastq.gz"))
            elif pid == "01_fastp_clean_r2":
                fastp_r2_samples.add(os.path.basename(rel_m).removesuffix("_R2.fastq.gz"))
            elif pid == "03_kraken2_output":
                kraken_out_samples.add(
                    os.path.basename(rel_m).removeprefix("kraken_output_").removesuffix(".txt")
                )
            elif pid == "03_kraken2_report":
                kraken_rep_samples.add(
                    os.path.basename(rel_m).removeprefix("kraken_report_").removesuffix(".txt")
                )
            elif pid == "03_kraken2_bracken":
                kraken_brk_samples.add(
                    os.path.basename(rel_m).removeprefix("bracken_").removesuffix(".txt")
                )

    # 4. Cross-product stage consistency invariants
    if stage_id == "10_gtdbtk" and gtdbtk_valid_summaries < 1:
        raise PublicationPreconditionError(
            "10_gtdbtk requires at least one valid domain summary TSV (bac120 or ar53)",
            code="validator-failed",
        )
    if stage_id == "04_mapping" and unit_plan["unit_id"] == "04_mapping_root_dir":
        missing_idx = sorted(mapping_bam_samples - mapping_indexed_samples)
        if not mapping_bam_samples or missing_idx:
            raise PublicationPreconditionError(
                f"04_mapping BAM index (.bai or .csi) missing for sample(s): {missing_idx}",
                code="validator-failed",
            )
    if stage_id == "01_fastp":
        if not fastp_r1_samples or fastp_r1_samples != fastp_r2_samples:
            raise PublicationPreconditionError(
                f"01_fastp R1/R2 sample mismatch: R1={sorted(fastp_r1_samples)}, R2={sorted(fastp_r2_samples)}",
                code="validator-failed",
            )
    if stage_id == "03_kraken2":
        if not kraken_out_samples or not (
            kraken_out_samples == kraken_rep_samples == kraken_brk_samples
        ):
            raise PublicationPreconditionError(
                "03_kraken2 sample mismatch across output/report/bracken files",
                code="validator-failed",
            )


# ==============================================================================
# Publication Intent Schema, Persistence, & Transitions
# ==============================================================================


def compute_publication_generation(intent: Dict[str, Any]) -> str:
    """Compute a deterministic F-09B publication generation ID from schema_version, run_id,
    stage_id, and unit descriptors / staged fingerprints. Never produces placeholder suffixes.
    """
    rid = str(intent.get("run_id", ""))
    sid = str(intent.get("stage_id", ""))
    gen_schema = str(intent.get("generation_schema_version") or ep.PUBLICATION_GENERATION_SCHEMA_VERSION)
    unit_parts: List[str] = []
    for u in sorted(intent.get("units", []), key=lambda x: str(x.get("unit_id", ""))):
        frozen = u.get("frozen_membership")
        marker_entry = None
        if isinstance(frozen, list):
            for m in frozen:
                if (
                    isinstance(m, dict)
                    and m.get("relative_path") == ep.EMPTY_RESULT_MARKER_FILENAME
                    and m.get("marker_content_fingerprint")
                ):
                    marker_entry = m
                    break
        if marker_entry is not None and isinstance(frozen, list):
            non_marker = [
                m
                for m in frozen
                if isinstance(m, dict) and m.get("relative_path") != ep.EMPTY_RESULT_MARKER_FILENAME
            ]
            non_marker_fp = compute_membership_fingerprint(non_marker)
            fp_or_path = f"{non_marker_fp}:{marker_entry['marker_content_fingerprint']}"
        else:
            fp_or_path = u.get("staged_fingerprint") or u.get("final_path") or ""
        unit_parts.append(f"{u.get('unit_id', '')}:{u.get('unit_type', '')}:{fp_or_path}")
    raw = f"{gen_schema}|{rid}|{sid}|{'|'.join(unit_parts)}"
    digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()[:16]
    return f"gen_{rid}_{digest}"


def build_initial_intent(
    plan: Dict[str, Any],
    *,
    lock_pid: Optional[int] = None,
) -> Dict[str, Any]:
    """Create initial publication-state.json structure in state='not-prepared'."""
    units_state: List[Dict[str, Any]] = []
    for u in plan["units"]:
        units_state.append(
            {
                "unit_id": u["unit_id"],
                "unit_type": u["unit_type"],
                "staged_path": u["staged_path"],
                "final_path": u["final_path"],
                "backup_path": u["backup_path"],
                "staged_fingerprint": None,
                "previous_fingerprint": None,
                "had_previous_final": False,
                "frozen_membership": [],
                "publication_status": "pending",
            }
        )
    intent: Dict[str, Any] = {
        "schema_version": ep.PUBLICATION_SCHEMA_VERSION,
        "generation_schema_version": ep.PUBLICATION_GENERATION_SCHEMA_VERSION,
        "pipeline": {
            "name": ep.PIPELINE_NAME,
            "version": ep.PIPELINE_VERSION,
            "release_status": ep.PIPELINE_RELEASE_STATUS,
        },
        "run_id": plan["run_id"],
        "stage_id": plan["stage_id"],
        "generation": "",
        "state": "not-prepared",
        "stage_unit_model": plan["stage_unit_model"],
        "atomicity_boundary": "per-unit",
        "globally_atomic": plan["globally_atomic"],
        "lock_owner": {
            "run_id": plan["run_id"],
            "pid": lock_pid if lock_pid is not None else os.getpid(),
            "lock_path": ".metanexus-run.lock",
        },
        "units": units_state,
        "operation_sequence": [],
    }
    intent["generation"] = compute_publication_generation(intent)
    return intent


def validate_publication_intent(
    intent: Any,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Strictly validate publication-state.json structure and invariants (exit code 3 on error)."""
    if not isinstance(intent, dict):
        ep.fail_invariant("Publication intent must be a JSON object")
    for fld in ep.PUBLICATION_INTENT_REQUIRED_FIELDS:
        if fld not in intent:
            ep.fail_invariant(f"Publication intent missing required field '{fld}'")
    if intent["schema_version"] != ep.PUBLICATION_SCHEMA_VERSION:
        ep.fail_invariant(f"Invalid intent schema_version: {intent['schema_version']!r}")
    pipe = intent["pipeline"]
    if not isinstance(pipe, dict) or (
        pipe.get("name") != ep.PIPELINE_NAME
        or pipe.get("version") != ep.PIPELINE_VERSION
        or pipe.get("release_status") != ep.PIPELINE_RELEASE_STATUS
    ):
        ep.fail_invariant(f"Invalid pipeline identity in publication intent: {pipe!r}")

    rid = ep.validate_run_id(intent["run_id"], internal=True)
    sid = ep.validate_publication_stage_id(
        intent["stage_id"], stage_registry=stage_registry, allow_alias=False, internal=True
    )
    ep.validate_publication_generation(intent["generation"], run_id=rid, internal=True)
    if "generation_schema_version" in intent:
        if intent["generation_schema_version"] != ep.PUBLICATION_GENERATION_SCHEMA_VERSION:
            ep.fail_invariant(
                f"Invalid generation_schema_version in intent: {intent['generation_schema_version']!r}"
            )
    ep.validate_publication_state(intent["state"])
    if intent["stage_unit_model"] not in ep.PUBLICATION_UNIT_TYPES_SET:
        ep.fail_invariant(f"Invalid stage_unit_model in intent: {intent['stage_unit_model']!r}")
    if intent["atomicity_boundary"] != "per-unit":
        ep.fail_invariant(f"Invalid atomicity_boundary in intent: {intent['atomicity_boundary']!r}")
    if not isinstance(intent["globally_atomic"], bool):
        ep.fail_invariant("Intent globally_atomic must be boolean")

    units = intent["units"]
    if not isinstance(units, list) or not units:
        ep.fail_invariant("Publication intent units must be a non-empty list")
    if len(units) > 1 and (intent["stage_unit_model"] != "multi-unit-stage" or intent["globally_atomic"]):
        ep.fail_invariant("Multi-unit intent cannot claim global atomicity")

    seen_uids: Set[str] = set()
    final_paths: List[str] = []
    for u in units:
        if not isinstance(u, dict):
            ep.fail_invariant("Publication intent unit must be a dict")
        for ufld in ep.PUBLICATION_UNIT_RECORD_REQUIRED_FIELDS:
            if ufld not in u:
                ep.fail_invariant(f"Publication intent unit missing field '{ufld}'")
        uid = ep.validate_unit_id(u["unit_id"], internal=True)
        if uid in seen_uids:
            ep.fail_invariant(f"Duplicate unit_id '{uid}' in publication intent")
        seen_uids.add(uid)
        utype = u["unit_type"]
        if utype not in ep.LEAF_PUBLICATION_UNIT_TYPES:
            ep.fail_invariant(f"Invalid unit_type {utype!r} in intent unit '{uid}'")
        final_rel = ep.validate_declared_output_path(u["final_path"])
        if final_rel in ep.FORBIDDEN_SHARED_PUBLICATION_ROOTS:
            ep.fail_invariant(f"Forbidden shared root '{final_rel}' in intent unit '{uid}'")
        expected = ep.compute_stage_staging_paths(rid, sid, uid, final_rel, utype)
        if u["staged_path"] != expected["staged_path"]:
            ep.fail_invariant(f"Intent unit '{uid}' staged_path mismatch: {u['staged_path']!r}")
        if u["backup_path"] != expected["backup_path"]:
            ep.fail_invariant(f"Intent unit '{uid}' backup_path mismatch: {u['backup_path']!r}")
        if u["publication_status"] not in ep.UNIT_PUBLICATION_STATUSES_SET:
            ep.fail_invariant(
                f"Unknown publication_status {u['publication_status']!r} in intent unit '{uid}'"
            )
        if not isinstance(u["frozen_membership"], list):
            ep.fail_invariant(f"frozen_membership must be a list in intent unit '{uid}'")
        for prev_f in final_paths:
            if ep._path_overlaps(prev_f, final_rel):
                ep.fail_invariant(f"Overlapping destinations in intent: {prev_f!r} vs {final_rel!r}")
        final_paths.append(final_rel)

    op_seq = intent["operation_sequence"]
    if not isinstance(op_seq, list):
        ep.fail_invariant("operation_sequence must be a list")
    expected_seq = 1
    for item in op_seq:
        if not isinstance(item, dict) or item.get("seq") != expected_seq:
            ep.fail_invariant(f"Non-monotonic operation_sequence entry at seq={expected_seq}: {item!r}")
        if item.get("state") not in ep.PUBLICATION_STATES_SET:
            ep.fail_invariant(f"Unknown state in operation_sequence: {item.get('state')!r}")
        expected_seq += 1

    return intent


def transition_intent_state(
    intent: Dict[str, Any],
    to_state: str,
    *,
    op: str,
    unit_id: Optional[str] = None,
    detail: str = "",
) -> Dict[str, Any]:
    """Advance publication intent state after verifying the state-machine transition."""
    ep.validate_publication_state_transition(intent["state"], to_state)
    intent["state"] = to_state
    seq = len(intent["operation_sequence"]) + 1
    intent["operation_sequence"].append(
        {
            "seq": seq,
            "op": op,
            "unit_id": unit_id,
            "state": to_state,
            "detail": detail,
        }
    )
    return intent


def _append_intent_op(
    intent: Dict[str, Any],
    *,
    op: str,
    unit_id: Optional[str] = None,
    detail: str = "",
) -> None:
    seq = len(intent["operation_sequence"]) + 1
    intent["operation_sequence"].append(
        {
            "seq": seq,
            "op": op,
            "unit_id": unit_id,
            "state": intent["state"],
            "detail": detail,
        }
    )


def _intent_rel_path(run_id: str, stage_id: str) -> str:
    return f"{ep.STAGING_DIR_NAME}/{run_id}/{stage_id}/{ep.PUBLICATION_INTENT_FILENAME}"


def persist_publication_intent(
    outdir: str,
    intent: Dict[str, Any],
    *,
    after_mutation: bool = False,
    hooks: Optional[PublicationHooks] = None,
) -> str:
    """Atomically write publication-state.json via temp -> fsync -> rename -> fsync parent."""
    hk = _default_hooks(hooks)
    validate_publication_intent(intent)
    outdir_real = _assert_outdir_safe(outdir, after_mutation=after_mutation, hooks=hk)
    rel = _intent_rel_path(intent["run_id"], intent["stage_id"])
    intent_abs = _assert_no_symlink_components(
        outdir_real, rel, allow_missing_tail=True, after_mutation=after_mutation, hooks=hk
    )
    payload = (json.dumps(intent, indent=2, sort_keys=True) + "\n").encode("utf-8")
    atomic_write_bytes(
        intent_abs, payload, outdir_real=outdir_real, after_mutation=after_mutation, hooks=hk
    )
    return intent_abs


def load_publication_intent(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Load and strictly validate publication-state.json (read-only, no symlink following)."""
    hk = _default_hooks(hooks)
    rid = ep.validate_run_id(run_id, internal=True)
    sid = ep.validate_publication_stage_id(stage_id, allow_alias=False, internal=True)
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    rel = _intent_rel_path(rid, sid)
    intent_abs = _assert_no_symlink_components(
        outdir_real, rel, allow_missing_tail=False, hooks=hk
    )
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(intent_abs, flags)
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            raise PublicationSymlinkError(f"Intent file is a symlink: {intent_abs!r}") from exc
        raise PublicationPreconditionError(f"Cannot read publication intent '{intent_abs}': {exc}") from exc
    try:
        raw = os.read(fd, 16 * 1024 * 1024)
    finally:
        os.close(fd)
    try:
        parsed = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        ep.fail_invariant(f"Corrupt publication intent JSON at '{intent_abs}': {exc}")
    validate_publication_intent(parsed)
    if parsed["run_id"] != rid or parsed["stage_id"] != sid:
        ep.fail_invariant(
            f"Publication intent identity mismatch at '{intent_abs}': "
            f"expected ({rid}, {sid}), found ({parsed['run_id']}, {parsed['stage_id']})"
        )
    return parsed


# ==============================================================================
# Stage Preparation, Freezing, Staged Validation, Publication, Verification, & Checkpoints
# ==============================================================================


def _dir_is_nonempty(path_abs: str) -> bool:
    if not os.path.lexists(path_abs):
        return False
    st = os.lstat(path_abs)
    if stat.S_ISDIR(st.st_mode):
        return bool(os.listdir(path_abs))
    return True


def prepare_stage_staging(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Prepare isolated exclusive staging under ${OUTDIR}/.staging/<run_id>/<stage_id>/<unit_id>/."""
    hk = _default_hooks(hooks)
    plan = ep.plan_stage_publication(
        stage_id,
        run_id,
        outdir=outdir,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )
    sid = plan["stage_id"]
    rid = plan["run_id"]

    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    verify_f06_ownership(
        outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-staging", hooks=hk
    )

    # Check read-only recovery state BEFORE creating staging: never adopt or overwrite ambiguous/active state
    insp = inspect_stage_recovery(
        outdir_real,
        sid,
        run_id=rid,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        hooks=hk,
    )
    if insp["classification"] in {
        "backup-only",
        "published-unverified",
        "verified-no-config",
        "config-no-done",
        "checkpointed-backup-residual",
        "recovery-required",
        "invalid-state",
    } and not (
        insp["classification"] == "invalid-state"
        and insp.get("reason") == "checkpoint-present-with-invalid-finals"
        and not insp.get("runs_found")
    ):
        raise PublicationRecoveryRequiredError(
            f"Cannot prepare staging for stage '{sid}': existing recovery classification is "
            f"'{insp['classification']}' ({insp.get('reason', '')})",
            code=insp["classification"],
            details={"inspection": insp},
        )

    # Reject pre-existing nonempty staging for this run/stage
    stage_root_abs = _assert_no_symlink_components(
        outdir_real, plan["staging_root"], allow_missing_tail=True, hooks=hk
    )
    if _dir_is_nonempty(stage_root_abs):
        raise PublicationRecoveryRequiredError(
            f"Pre-existing nonempty staging directory cannot be reused: {stage_root_abs!r}",
            code="nonempty-staging-exists",
            details={"staging_root": plan["staging_root"]},
        )

    # Check same-filesystem between staging root and every final parent BEFORE creating staging
    for u in plan["units"]:
        final_abs = _assert_no_symlink_components(
            outdir_real, u["final_path"], allow_missing_tail=True, hooks=hk
        )
        assert_same_filesystem(outdir_real, os.path.dirname(final_abs), hooks=hk)

    # Materialize exclusive staging directories + .tmp + .backup
    _mkdir_safe_inside_outdir(outdir_real, plan["staging_root"], hooks=hk)
    _mkdir_safe_inside_outdir(outdir_real, plan["temp_root"], hooks=hk)
    _mkdir_safe_inside_outdir(
        outdir_real, f"{plan['staging_root']}/{ep.BACKUP_DIR_NAME}", hooks=hk
    )
    for u in plan["units"]:
        _mkdir_safe_inside_outdir(outdir_real, u["staged_unit_dir"], hooks=hk)

    intent = build_initial_intent(plan)
    transition_intent_state(intent, "prepared", op="prepare-staging", detail=f"prepared {len(plan['units'])} unit(s)")
    persist_publication_intent(outdir_real, intent, hooks=hk)
    transition_intent_state(intent, "executing", op="begin-execution", detail="tools executing into isolated staging")
    persist_publication_intent(outdir_real, intent, hooks=hk)

    return {
        "status": "executing",
        "state": intent["state"],
        "stage_id": sid,
        "run_id": rid,
        "plan": plan,
        "intent": intent,
    }


def freeze_stage_membership(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Freeze membership and cryptographic fingerprints for all staged units of a stage."""
    hk = _default_hooks(hooks)
    plan = ep.plan_stage_publication(
        stage_id,
        run_id,
        outdir=outdir,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )
    sid = plan["stage_id"]
    rid = plan["run_id"]
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    verify_f06_ownership(
        outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-validation", hooks=hk
    )
    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)

    if intent["state"] not in {"executing", "prepared"}:
        ep.validate_publication_state_transition(intent["state"], "staged")
    if intent["state"] == "prepared":
        transition_intent_state(intent, "executing", op="begin-execution", detail="entered execution")

    for u_state in intent["units"]:
        staged_abs = _assert_no_symlink_components(
            outdir_real, u_state["staged_path"], allow_missing_tail=False, hooks=hk
        )
        members, unit_fp = freeze_unit_membership(
            staged_abs, u_state["unit_type"], outdir_real=outdir_real, hooks=hk
        )
        u_state["frozen_membership"] = members
        u_state["staged_fingerprint"] = unit_fp
        u_state["publication_status"] = "staged"

    intent["generation"] = compute_publication_generation(intent)
    transition_intent_state(
        intent, "staged", op="freeze-membership", detail=f"froze {len(intent['units'])} unit(s)"
    )
    persist_publication_intent(outdir_real, intent, hooks=hk)
    return {
        "status": "staged",
        "state": intent["state"],
        "stage_id": sid,
        "run_id": rid,
        "intent": intent,
    }


def _snapshot_previous_final_fingerprint(
    outdir_real: str,
    final_rel: str,
    unit_type: str,
    *,
    hooks: Optional[PublicationHooks] = None,
) -> Tuple[bool, Optional[str]]:
    """Compute read-only fingerprint of an existing final destination without mutating it."""
    hk = _default_hooks(hooks)
    final_abs = _assert_no_symlink_components(
        outdir_real, final_rel, allow_missing_tail=True, hooks=hk
    )
    if not os.path.lexists(final_abs):
        return False, None
    st = hk.lstat_fn(final_abs)
    if stat.S_ISLNK(st.st_mode):
        raise PublicationSymlinkError(
            f"Final destination is an unexpected symlink: {final_abs!r}"
        )
    if unit_type == "single-file":
        if not stat.S_ISREG(st.st_mode):
            raise PublicationPreconditionError(
                f"Existing final destination for single-file unit is not a regular file: {final_abs!r}"
            )
    else:
        if not stat.S_ISDIR(st.st_mode):
            raise PublicationPreconditionError(
                f"Existing final destination for directory unit is not a directory: {final_abs!r}"
            )
    _members, prev_fp = freeze_unit_membership(
        final_abs, unit_type, outdir_real=outdir_real, hooks=hk
    )
    return True, prev_fp


def validate_staged_stage(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Validate all staged units before any rename; fail closed preserving previous finals."""
    hk = _default_hooks(hooks)
    plan = ep.plan_stage_publication(
        stage_id,
        run_id,
        outdir=None,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )
    sid = plan["stage_id"]
    rid = plan["run_id"]
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    verify_f06_ownership(
        outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-validation", hooks=hk
    )

    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)
    if intent["state"] in {"prepared", "executing"}:
        res_freeze = freeze_stage_membership(
            outdir_real,
            sid,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            template_values=template_values,
            output_registry=output_registry,
            stage_registry=stage_registry,
            hooks=hk,
        )
        intent = res_freeze["intent"]
    elif intent["state"] != "staged":
        ep.validate_publication_state_transition(intent["state"], "validated")

    plan_units_by_id = {u["unit_id"]: u for u in plan["units"]}

    try:
        for u_state in intent["units"]:
            uid = u_state["unit_id"]
            if uid not in plan_units_by_id:
                ep.fail_invariant(f"Intent unit '{uid}' missing from canonical F-09A plan")
            u_plan = plan_units_by_id[uid]
            staged_abs = _assert_no_symlink_components(
                outdir_real, u_state["staged_path"], allow_missing_tail=False, hooks=hk
            )
            final_abs = _assert_no_symlink_components(
                outdir_real, u_state["final_path"], allow_missing_tail=True, hooks=hk
            )
            backup_abs = _assert_no_symlink_components(
                outdir_real, u_state["backup_path"], allow_missing_tail=True, hooks=hk
            )
            if os.path.lexists(backup_abs):
                raise PublicationRecoveryRequiredError(
                    f"Ambiguous pre-existing private backup at '{backup_abs}'; refusing to overwrite or delete",
                    code="ambiguous-backup",
                )

            # Verify no drift occurred since membership freeze
            cur_members, cur_fp = verify_membership_unchanged(
                staged_abs,
                u_state["unit_type"],
                u_state["frozen_membership"],
                u_state["staged_fingerprint"] or "",
                outdir_real=outdir_real,
                hooks=hk,
            )

            # Validate F-09A contracts, validators, empty policies, and undeclared members
            _validate_unit_contract_on_disk(
                sid,
                u_plan,
                staged_abs,
                final_abs,
                cur_members,
                plan["staged_temporaries"],
                is_staged=True,
                template_values=template_values,
                expected_run_id=rid,
                expected_generation=intent.get("generation") or None,
                outdir_real=outdir_real,
            )

            # Re-verify membership stability AFTER validators (proves validators neither wrote nor drifted staging)
            verify_membership_unchanged(
                staged_abs,
                u_state["unit_type"],
                u_state["frozen_membership"],
                cur_fp,
                outdir_real=outdir_real,
                hooks=hk,
            )

            # Check device identity early
            assert_same_filesystem(
                os.path.dirname(staged_abs), os.path.dirname(final_abs), hooks=hk
            )

            # Snapshot previous final fingerprint if destination already exists (read-only)
            had_prev, prev_fp = _snapshot_previous_final_fingerprint(
                outdir_real, u_state["final_path"], u_state["unit_type"], hooks=hk
            )
            u_state["had_previous_final"] = had_prev
            u_state["previous_fingerprint"] = prev_fp
            u_state["publication_status"] = "validated"

        intent["generation"] = compute_publication_generation(intent)
        transition_intent_state(
            intent,
            "validated",
            op="validate-staged",
            detail=f"validated {len(intent['units'])} unit(s)",
        )
        persist_publication_intent(outdir_real, intent, hooks=hk)
    except PublicationRecoveryRequiredError:
        transition_intent_state(intent, "recovery-required", op="validation-ambiguous")
        persist_publication_intent(outdir_real, intent, hooks=hk)
        raise
    except PublicationError as exc:
        for u_state in intent["units"]:
            if u_state["publication_status"] != "validated":
                u_state["publication_status"] = "failed"
        transition_intent_state(intent, "failed", op="validate-staged-failed", detail=str(exc))
        persist_publication_intent(outdir_real, intent, hooks=hk)
        raise

    return {
        "status": "validated",
        "state": intent["state"],
        "stage_id": sid,
        "run_id": rid,
        "intent": intent,
    }


def verify_published_stage(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Post-publication verification: path/type, frozen membership, fingerprints, validators, ownership, TOCTOU."""
    hk = _default_hooks(hooks)
    plan = ep.plan_stage_publication(
        stage_id,
        run_id,
        outdir=None,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )
    sid = plan["stage_id"]
    rid = plan["run_id"]
    outdir_real = _assert_outdir_safe(outdir, after_mutation=True, hooks=hk)
    verify_f06_ownership(
        outdir_real,
        rid,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        phase="post-publication-verify",
        after_mutation=True,
        hooks=hk,
    )
    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)
    plan_units_by_id = {u["unit_id"]: u for u in plan["units"]}

    try:
        for u_state in intent["units"]:
            uid = u_state["unit_id"]
            u_plan = plan_units_by_id[uid]
            final_abs = _assert_no_symlink_components(
                outdir_real, u_state["final_path"], allow_missing_tail=False, after_mutation=True, hooks=hk
            )
            st_final = hk.lstat_fn(final_abs)
            if stat.S_ISLNK(st_final.st_mode):
                raise PublicationSymlinkError(
                    f"Published final replaced by symlink (TOCTOU): {final_abs!r}",
                    after_mutation=True,
                )
            if u_state["unit_type"] == "single-file" and not stat.S_ISREG(st_final.st_mode):
                raise PublicationRecoveryRequiredError(
                    f"Published single-file unit is not a regular file: {final_abs!r}"
                )
            if u_state["unit_type"] != "single-file" and not stat.S_ISDIR(st_final.st_mode):
                raise PublicationRecoveryRequiredError(
                    f"Published directory unit is not a directory: {final_abs!r}"
                )

            cur_members, cur_fp = verify_membership_unchanged(
                final_abs,
                u_state["unit_type"],
                u_state["frozen_membership"],
                u_state["staged_fingerprint"] or "",
                outdir_real=outdir_real,
                after_mutation=True,
                hooks=hk,
            )
            if cur_fp != u_state["staged_fingerprint"]:
                raise PublicationDriftError(
                    f"Published fingerprint mismatch for unit '{uid}'",
                    after_mutation=True,
                )
            _validate_unit_contract_on_disk(
                sid,
                u_plan,
                final_abs,
                final_abs,
                cur_members,
                plan["staged_temporaries"],
                is_staged=False,
                template_values=template_values,
                expected_run_id=rid,
                expected_generation=intent.get("generation") or None,
                outdir_real=outdir_real,
            )
            verify_f06_ownership(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=lock_obj,
                phase=f"after-verify:{uid}",
                after_mutation=True,
                hooks=hk,
            )
            u_state["publication_status"] = "verified"
            if hk.after_step_hook is not None:
                hk.after_step_hook(f"after-verify:{uid}", intent)

        if intent["state"] != "verified":
            transition_intent_state(
                intent,
                "verified",
                op="verify-published",
                detail=f"verified {len(intent['units'])} unit(s)",
            )
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        if hk.after_step_hook is not None:
            hk.after_step_hook("after-verify-all", intent)
    except Exception as exc:
        if intent["state"] != "recovery-required":
            transition_intent_state(
                intent, "recovery-required", op="verify-published-failed", detail=str(exc)
            )
        for u_state in intent["units"]:
            if u_state["publication_status"] != "verified":
                u_state["publication_status"] = "recovery-required"
        try:
            persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        except Exception:
            pass
        if isinstance(exc, PublicationRecoveryRequiredError):
            raise
        raise PublicationRecoveryRequiredError(
            f"Post-publication verification failed for stage '{sid}': {exc}",
            code=getattr(exc, "code", "verification-failed"),
            details={"cause": str(exc)},
        ) from exc

    return {
        "status": "verified",
        "state": intent["state"],
        "stage_id": sid,
        "run_id": rid,
        "intent": intent,
    }


def publish_stage_units(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Publish all validated units atomically per unit, fsync parents, and verify all units."""
    hk = _default_hooks(hooks)
    plan = ep.plan_stage_publication(
        stage_id,
        run_id,
        outdir=None,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )
    sid = plan["stage_id"]
    rid = plan["run_id"]
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    verify_f06_ownership(
        outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-rename", hooks=hk
    )
    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)

    if intent["state"] in {"prepared", "executing", "staged"}:
        val_res = validate_staged_stage(
            outdir_real,
            sid,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            template_values=template_values,
            output_registry=output_registry,
            stage_registry=stage_registry,
            hooks=hk,
        )
        intent = val_res["intent"]
    elif intent["state"] != "validated":
        ep.validate_publication_state_transition(intent["state"], "publishing")

    # Pre-rename checks across ALL units before ANY rename occurs
    verify_f06_ownership(
        outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-rename", hooks=hk
    )
    for u_state in intent["units"]:
        staged_abs = _assert_no_symlink_components(
            outdir_real, u_state["staged_path"], allow_missing_tail=False, hooks=hk
        )
        final_abs = _assert_no_symlink_components(
            outdir_real, u_state["final_path"], allow_missing_tail=True, hooks=hk
        )
        backup_abs = _assert_no_symlink_components(
            outdir_real, u_state["backup_path"], allow_missing_tail=True, hooks=hk
        )
        if os.path.lexists(backup_abs):
            transition_intent_state(
                intent,
                "recovery-required",
                op="reject-ambiguous-backup",
                unit_id=u_state["unit_id"],
                detail=f"backup already exists: {u_state['backup_path']}",
            )
            persist_publication_intent(outdir_real, intent, hooks=hk)
            raise PublicationRecoveryRequiredError(
                f"Ambiguous backup already exists at '{backup_abs}'; refusing publication",
                code="ambiguous-backup",
            )
        assert_same_filesystem(
            os.path.dirname(staged_abs), os.path.dirname(final_abs), hooks=hk
        )
        assert_same_filesystem(
            os.path.dirname(final_abs), os.path.dirname(backup_abs), hooks=hk
        )
        # Re-check late drift before entering publishing
        verify_membership_unchanged(
            staged_abs,
            u_state["unit_type"],
            u_state["frozen_membership"],
            u_state["staged_fingerprint"] or "",
            outdir_real=outdir_real,
            hooks=hk,
        )

    # Persist publication intent BEFORE the first rename
    transition_intent_state(
        intent, "publishing", op="persist-intent-before-rename", detail="starting unit renames"
    )
    persist_publication_intent(outdir_real, intent, hooks=hk)
    if hk.after_step_hook is not None:
        hk.after_step_hook("after-intent", intent)

    any_rename_done = False
    try:
        backup_root_rel = f"{plan['staging_root']}/{ep.BACKUP_DIR_NAME}"
        _mkdir_safe_inside_outdir(outdir_real, backup_root_rel, hooks=hk)

        for u_state in intent["units"]:
            uid = u_state["unit_id"]
            staged_abs = _assert_no_symlink_components(
                outdir_real,
                u_state["staged_path"],
                allow_missing_tail=False,
                after_mutation=any_rename_done,
                hooks=hk,
            )
            final_abs = _assert_no_symlink_components(
                outdir_real,
                u_state["final_path"],
                allow_missing_tail=True,
                after_mutation=any_rename_done,
                hooks=hk,
            )
            backup_abs = _assert_no_symlink_components(
                outdir_real,
                u_state["backup_path"],
                allow_missing_tail=True,
                after_mutation=any_rename_done,
                hooks=hk,
            )

            # Ensure final parent exists safely (e.g., 02_assembly, 05_binning, 12_summary)
            final_parent_rel = os.path.dirname(u_state["final_path"])
            if final_parent_rel:
                _mkdir_safe_inside_outdir(
                    outdir_real, final_parent_rel, after_mutation=any_rename_done, hooks=hk
                )
            final_parent_abs = os.path.dirname(final_abs)
            backup_parent_abs = os.path.dirname(backup_abs)

            # Re-verify symlink safety, device identity, membership drift, and ownership before rename
            assert_same_filesystem(
                os.path.dirname(staged_abs),
                final_parent_abs,
                after_mutation=any_rename_done,
                hooks=hk,
            )
            verify_membership_unchanged(
                staged_abs,
                u_state["unit_type"],
                u_state["frozen_membership"],
                u_state["staged_fingerprint"] or "",
                outdir_real=outdir_real,
                after_mutation=any_rename_done,
                hooks=hk,
            )
            verify_f06_ownership(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=lock_obj,
                phase=f"before-rename:{uid}",
                after_mutation=any_rename_done,
                hooks=hk,
            )

            if os.path.lexists(final_abs):
                st_fin = hk.lstat_fn(final_abs)
                if stat.S_ISLNK(st_fin.st_mode):
                    raise PublicationSymlinkError(
                        f"Final destination became a symlink before rename: {final_abs!r}",
                        after_mutation=any_rename_done,
                    )
                if os.path.lexists(backup_abs):
                    raise PublicationRecoveryRequiredError(
                        f"Ambiguous backup appeared at '{backup_abs}'", code="ambiguous-backup"
                    )
                # Replacement Step 5-7: final -> private backup, fsync parents, update intent
                _safe_rename_same_fs(
                    final_abs, backup_abs, after_mutation=any_rename_done, hooks=hk
                )
                any_rename_done = True
                fsync_dir(final_parent_abs, hooks=hk)
                fsync_dir(backup_parent_abs, hooks=hk)
                u_state["had_previous_final"] = True
                u_state["publication_status"] = "backed-up"
                _append_intent_op(
                    intent, op="rename-final-to-backup", unit_id=uid, detail=u_state["backup_path"]
                )
                persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
                if hk.after_step_hook is not None:
                    hk.after_step_hook(f"after-backup:{uid}", intent)

                # Revalidate ownership before second rename (staged -> final)
                verify_f06_ownership(
                    outdir_real,
                    rid,
                    lock_fd=lock_fd,
                    lock_obj=lock_obj,
                    phase=f"before-rename-staged:{uid}",
                    after_mutation=True,
                    hooks=hk,
                )

            # Step 8-10: staged -> final, fsync final parent, update intent
            _safe_rename_same_fs(
                staged_abs, final_abs, after_mutation=any_rename_done, hooks=hk
            )
            any_rename_done = True
            fsync_dir(final_parent_abs, hooks=hk)
            u_state["publication_status"] = "published"
            _append_intent_op(
                intent, op="rename-staged-to-final", unit_id=uid, detail=u_state["final_path"]
            )
            persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
            if hk.after_step_hook is not None:
                hk.after_step_hook(f"after-rename:{uid}", intent)

        transition_intent_state(
            intent, "published", op="all-units-published", detail=f"published {len(intent['units'])} unit(s)"
        )
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        if hk.after_step_hook is not None:
            hk.after_step_hook("after-publish-all", intent)
    except Exception as exc:
        if intent["state"] != "recovery-required":
            transition_intent_state(
                intent, "recovery-required", op="publication-interrupted", detail=str(exc)
            )
        try:
            persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        except Exception:
            pass
        if isinstance(exc, PublicationError):
            if any_rename_done and not isinstance(exc, PublicationRecoveryRequiredError):
                raise PublicationRecoveryRequiredError(
                    f"Partial or interrupted publication for stage '{sid}': {exc}",
                    code=exc.code,
                    details={"cause": str(exc), "partial_publication": True},
                ) from exc
            raise
        raise PublicationRecoveryRequiredError(
            f"Publication failed for stage '{sid}': {exc}",
            details={"cause": str(exc)},
        ) from exc

    # Step 11: Post-publication verification of ALL units before allowing checkpoints
    return verify_published_stage(
        outdir_real,
        sid,
        rid,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        hooks=hk,
    )


def publish_stage_checkpoints(
    outdir: str,
    stage_id: str,
    run_id: str,
    config_content: str | bytes,
    *,
    done_content: str | bytes = b"",
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    cleanup_completed_staging: bool = False,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Atomically publish .config then .done after verified publication, then remove private backups."""
    hk = _default_hooks(hooks)
    sid = ep.validate_publication_stage_id(stage_id, allow_alias=True, internal=False)
    rid = ep.validate_run_id(run_id, internal=False)
    outdir_real = _assert_outdir_safe(outdir, after_mutation=True, hooks=hk)

    cfg_bytes = (
        config_content.encode("utf-8")
        if isinstance(config_content, str)
        else bytes(config_content)
    )
    done_bytes = (
        done_content.encode("utf-8") if isinstance(done_content, str) else bytes(done_content)
    )
    if not cfg_bytes.strip():
        raise PublicationPreconditionError(
            f"Checkpoint .config content for stage '{sid}' cannot be empty",
            code="empty-checkpoint-config",
        )

    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)
    if intent["state"] != "verified":
        ep.validate_publication_state_transition(intent["state"], "checkpoint-configured")

    # Confirm every unit is still verified immediately prior to checkpointing
    for u_state in intent["units"]:
        if u_state["publication_status"] != "verified":
            raise PublicationRecoveryRequiredError(
                f"Unit '{u_state['unit_id']}' is not verified (status={u_state['publication_status']!r}); "
                "refusing to write checkpoint"
            )

    ckpt_dir_abs = _mkdir_safe_inside_outdir(
        outdir_real, ".checkpoints", after_mutation=True, hooks=hk
    )
    cfg_abs = _assert_no_symlink_components(
        outdir_real, f".checkpoints/{sid}.config", allow_missing_tail=True, after_mutation=True, hooks=hk
    )
    done_abs = _assert_no_symlink_components(
        outdir_real, f".checkpoints/{sid}.done", allow_missing_tail=True, after_mutation=True, hooks=hk
    )

    try:
        # 1. Revalidate ownership -> atomic .config -> fsync .checkpoints
        verify_f06_ownership(
            outdir_real,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            phase="before-config",
            after_mutation=True,
            hooks=hk,
        )
        gen_id = compute_publication_generation(intent)
        intent["generation"] = gen_id
        intent["generation_schema_version"] = ep.PUBLICATION_GENERATION_SCHEMA_VERSION
        if b"f09b_frozen_membership_json=" not in cfg_bytes:
            f09d_marker_info: Optional[Dict[str, str]] = None
            for u in intent["units"]:
                for m in u.get("frozen_membership", []):
                    if isinstance(m, dict) and m.get("relative_path") == ep.EMPTY_RESULT_MARKER_FILENAME:
                        marker_rel_p = f"{u['final_path']}/{ep.EMPTY_RESULT_MARKER_FILENAME}"
                        marker_abs_p = _assert_no_symlink_components(
                            outdir_real, marker_rel_p, allow_missing_tail=False, after_mutation=True, hooks=hk
                        )
                        ok_m, m_doc, m_sha, m_err = ep.load_and_validate_empty_result_marker_file(
                            marker_abs_p,
                            expected_run_id=rid,
                            expected_stage_id=sid,
                            expected_publication_generation=gen_id,
                            output_registry=output_registry,
                            stage_registry=stage_registry,
                        )
                        if not ok_m or m_doc is None or m_sha is None:
                            raise PublicationRecoveryRequiredError(
                                f"Cannot write checkpoint for '{sid}': published empty-result marker invalid ({m_err})"
                            )
                        f09d_marker_info = {
                            "marker_path": marker_rel_p,
                            "marker_fingerprint": m_sha,
                            "outcome": str(m_doc["outcome"]),
                            "reason_code": str(m_doc["reason_code"]),
                            "policy_id": str(m_doc["policy_id"]),
                            "registry_fingerprint": str(m_doc["registry_fingerprint"]),
                            "configuration_fingerprint": str(m_doc["configuration_fingerprint"]),
                            "publication_generation": str(m_doc["publication_generation"]),
                        }
                        break

            f09b_record: Dict[str, Any] = {
                "schema_version": ep.PUBLICATION_SCHEMA_VERSION,
                "generation_schema_version": ep.PUBLICATION_GENERATION_SCHEMA_VERSION,
                "run_id": intent["run_id"],
                "stage_id": intent["stage_id"],
                "generation": gen_id,
                "units": [
                    {
                        "unit_id": u["unit_id"],
                        "final_path": u["final_path"],
                        "unit_type": u["unit_type"],
                        "product_ids": u.get("product_ids", []),
                        "staged_fingerprint": u["staged_fingerprint"],
                        "frozen_membership": u["frozen_membership"],
                    }
                    for u in intent["units"]
                ],
            }
            if f09d_marker_info is not None:
                f09b_record["f09d_empty_result"] = f09d_marker_info
            sep = b"" if cfg_bytes.endswith(b"\n") else b"\n"
            f09b_json_bytes = json.dumps(
                f09b_record, sort_keys=True, separators=(",", ":")
            ).encode("utf-8")
            extra_f09d = b""
            if f09d_marker_info is not None:
                extra_f09d = (
                    f"f09d_empty_marker_path={f09d_marker_info['marker_path']}\n"
                    f"f09d_empty_marker_fingerprint={f09d_marker_info['marker_fingerprint']}\n"
                    f"f09d_empty_outcome={f09d_marker_info['outcome']}\n"
                    f"f09d_empty_reason_code={f09d_marker_info['reason_code']}\n"
                    f"f09d_empty_policy_id={f09d_marker_info['policy_id']}\n"
                    f"f09d_registry_fingerprint={f09d_marker_info['registry_fingerprint']}\n"
                    f"f09d_configuration_fingerprint={f09d_marker_info['configuration_fingerprint']}\n"
                    f"f09d_publication_generation={f09d_marker_info['publication_generation']}\n"
                ).encode("utf-8")
            cfg_bytes = (
                cfg_bytes
                + sep
                + f"f09b_publication_run_id={intent['run_id']}\n".encode("utf-8")
                + f"f09b_publication_generation={gen_id}\n".encode("utf-8")
                + f"f09b_generation_schema_version={ep.PUBLICATION_GENERATION_SCHEMA_VERSION}\n".encode("utf-8")
                + extra_f09d
                + b"f09b_frozen_membership_json="
                + f09b_json_bytes
                + b"\n"
            )
        atomic_write_bytes(
            cfg_abs, cfg_bytes, outdir_real=outdir_real, after_mutation=True, hooks=hk
        )
        transition_intent_state(
            intent,
            "checkpoint-configured",
            op="publish-config",
            detail=f".checkpoints/{sid}.config",
        )
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        if hk.after_step_hook is not None:
            hk.after_step_hook("after-config", intent)

        # 2. Revalidate ownership -> verify .config exists -> atomic .done -> fsync .checkpoints
        verify_f06_ownership(
            outdir_real,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            phase="before-done",
            after_mutation=True,
            hooks=hk,
        )
        st_cfg = hk.lstat_fn(cfg_abs)
        if stat.S_ISLNK(st_cfg.st_mode) or not stat.S_ISREG(st_cfg.st_mode) or st_cfg.st_size <= 0:
            raise PublicationRecoveryRequiredError(
                f"Cannot write .done for '{sid}': .config is missing, empty, or symlinked"
            )
        atomic_write_bytes(
            done_abs, done_bytes, outdir_real=outdir_real, after_mutation=True, hooks=hk
        )
        transition_intent_state(
            intent,
            "checkpointed",
            op="publish-done",
            detail=f".checkpoints/{sid}.done",
        )
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        if hk.after_step_hook is not None:
            hk.after_step_hook("after-done", intent)

        # 3. Remove private backups ONLY AFTER .done + fsync + ownership revalidation
        verify_f06_ownership(
            outdir_real,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            phase="before-backup-removal",
            after_mutation=True,
            hooks=hk,
        )
        st_done = hk.lstat_fn(done_abs)
        if stat.S_ISLNK(st_done.st_mode) or not stat.S_ISREG(st_done.st_mode):
            raise PublicationRecoveryRequiredError(
                f"Refusing backup removal for '{sid}': .done marker is missing or invalid"
            )

        for u_state in intent["units"]:
            uid = u_state["unit_id"]
            b_rel = u_state["backup_path"]
            b_abs = _assert_no_symlink_components(
                outdir_real, b_rel, allow_missing_tail=True, after_mutation=True, hooks=hk
            )
            if os.path.lexists(b_abs):
                if not u_state.get("had_previous_final") or not u_state.get("previous_fingerprint"):
                    raise PublicationRecoveryRequiredError(
                        f"Ambiguous backup found at '{b_abs}' without previous_fingerprint; preserving backup",
                        code="ambiguous-backup",
                    )
                _bm, obs_bfp = freeze_unit_membership(
                    b_abs,
                    u_state["unit_type"],
                    outdir_real=outdir_real,
                    after_mutation=True,
                    logical_name=os.path.basename(u_state["final_path"]),
                    hooks=hk,
                )
                if obs_bfp != u_state["previous_fingerprint"]:
                    raise PublicationRecoveryRequiredError(
                        f"Backup fingerprint mismatch at '{b_abs}'; preserving ambiguous backup",
                        code="ambiguous-backup",
                    )
                _safe_remove_private_backup(outdir_real, rid, sid, uid, b_rel, hooks=hk)
                u_state["publication_status"] = "backup-removed"
                _append_intent_op(intent, op="remove-backup", unit_id=uid, detail=b_rel)
                if hk.after_step_hook is not None:
                    hk.after_step_hook(f"after-backup-remove:{uid}", intent)

        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)

        if cleanup_completed_staging:
            stage_root_abs = _assert_no_symlink_components(
                outdir_real,
                f"{ep.STAGING_DIR_NAME}/{rid}/{sid}",
                allow_missing_tail=True,
                after_mutation=True,
                hooks=hk,
            )
            _safe_remove_tree_nofollow(stage_root_abs, hooks=hk)
            # Prune empty .staging/<run_id> and .staging only if completely empty
            run_root_abs = os.path.dirname(stage_root_abs)
            staging_abs = os.path.dirname(run_root_abs)
            for pdir in (run_root_abs, staging_abs):
                try:
                    if os.path.isdir(pdir) and not os.path.islink(pdir) and not os.listdir(pdir):
                        os.rmdir(pdir)
                except OSError:
                    pass
    except Exception as exc:
        if intent["state"] not in {"checkpointed", "recovery-required"}:
            try:
                transition_intent_state(
                    intent, "recovery-required", op="checkpoint-phase-failed", detail=str(exc)
                )
                persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
            except Exception:
                pass
        if isinstance(exc, PublicationError):
            raise
        raise PublicationRecoveryRequiredError(
            f"Checkpoint publication failed for stage '{sid}': {exc}",
            details={"cause": str(exc)},
        ) from exc

    return {
        "status": "checkpointed",
        "state": "checkpointed",
        "stage_id": sid,
        "run_id": rid,
        "checkpoint_config": f".checkpoints/{sid}.config",
        "checkpoint_done": f".checkpoints/{sid}.done",
        "checkpoint_dir": ckpt_dir_abs,
        "intent": intent,
    }


def publish_stage(
    outdir: str,
    stage_id: str,
    run_id: str,
    config_content: str | bytes,
    *,
    done_content: str | bytes = b"",
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    cleanup_completed_staging: bool = False,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Complete F-09B publication sequence: validate -> persist intent -> publish -> verify -> .config -> .done."""
    publish_stage_units(
        outdir,
        stage_id,
        run_id,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        hooks=hooks,
    )
    return publish_stage_checkpoints(
        outdir,
        stage_id,
        run_id,
        config_content,
        done_content=done_content,
        lock_fd=lock_fd,
        lock_obj=lock_obj,
        cleanup_completed_staging=cleanup_completed_staging,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        hooks=hooks,
    )


def abort_stage_staging(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    reason: str = "stage-execution-failed",
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Mark staging intent as failed after a tool/validation failure before publication."""
    hk = _default_hooks(hooks)
    sid = ep.validate_publication_stage_id(stage_id, allow_alias=True, internal=False)
    rid = ep.validate_run_id(run_id, internal=False)
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    rel = _intent_rel_path(rid, sid)
    intent_abs = _assert_no_symlink_components(
        outdir_real, rel, allow_missing_tail=True, hooks=hk
    )
    if not os.path.lexists(intent_abs):
        return {"status": "no-intent", "state": "not-prepared", "stage_id": sid, "run_id": rid}
    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)
    if intent["state"] in {"not-prepared", "prepared", "executing", "staged", "validated"}:
        transition_intent_state(intent, "failed", op="abort-before-publication", detail=reason)
        persist_publication_intent(outdir_real, intent, hooks=hk)
        return {"status": "failed-before-publication", "state": "failed", "intent": intent}
    return {"status": intent["state"], "state": intent["state"], "intent": intent}


# ==============================================================================
# Read-Only Recovery Inspection & Safe Automatic Recovery
# ==============================================================================


def _read_intent_readonly_safe(intent_abs: str) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    """Read and validate publication-state.json strictly read-only without following symlinks."""
    if not os.path.lexists(intent_abs):
        return None, None
    st = os.lstat(intent_abs)
    if stat.S_ISLNK(st.st_mode):
        return None, "intent-file-is-symlink"
    if not stat.S_ISREG(st.st_mode):
        return None, "intent-file-not-regular"
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(intent_abs, flags)
    except OSError as exc:
        return None, f"intent-unreadable:{exc}"
    try:
        raw = os.read(fd, 16 * 1024 * 1024)
    finally:
        os.close(fd)
    try:
        data = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        return None, f"intent-corrupt-json:{exc}"
    try:
        validate_publication_intent(data)
    except ep.ExecutionPlanError as exc:
        return None, f"intent-schema-invalid:{exc}"
    return data, None


def inspect_stage_recovery(
    outdir: str,
    stage_id: str,
    *,
    run_id: Optional[str] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Strictly read-only recovery inspection across staging, backup, intent, finals, checkpoints, lock, and fingerprints."""
    hk = _default_hooks(hooks)
    sid = ep.validate_publication_stage_id(
        stage_id, stage_registry=stage_registry, allow_alias=True, internal=False
    )
    probe_rid = ep.validate_run_id(run_id, internal=False) if run_id is not None else "inspect0"
    plan = ep.plan_stage_publication(
        sid,
        probe_rid,
        outdir=None,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )

    norm_out = os.path.normpath(os.path.abspath(outdir))
    if not os.path.lexists(norm_out):
        return {
            "schema_version": ep.PUBLICATION_SCHEMA_VERSION,
            "stage_id": sid,
            "run_id": run_id,
            "classification": "clean",
            "reason": "outdir-absent",
            "automatic_recovery_allowed": False,
            "checkpoints": {"config_exists": False, "done_exists": False},
            "lock": {"status": "absent", "owner_run_id": None, "owner_pid": None, "symlink": False},
            "runs_found": [],
            "finals": {},
            "writes_performed": False,
        }

    st_out = hk.lstat_fn(norm_out)
    if stat.S_ISLNK(st_out.st_mode) or not stat.S_ISDIR(st_out.st_mode):
        return {
            "schema_version": ep.PUBLICATION_SCHEMA_VERSION,
            "stage_id": sid,
            "run_id": run_id,
            "classification": "invalid-state",
            "reason": "outdir-symlink-or-non-directory",
            "automatic_recovery_allowed": False,
            "checkpoints": {"config_exists": False, "done_exists": False},
            "lock": _inspect_lock_readonly(norm_out, hooks=hk),
            "runs_found": [],
            "finals": {},
            "writes_performed": False,
        }

    outdir_real = os.path.realpath(norm_out)
    lock_info = _inspect_lock_readonly(outdir_real, hooks=hk)

    # Check checkpoints strictly read-only
    ckpt_dir = os.path.join(outdir_real, ".checkpoints")
    ckpt_dir_sym = os.path.lexists(ckpt_dir) and stat.S_ISLNK(hk.lstat_fn(ckpt_dir).st_mode)
    cfg_path = os.path.join(ckpt_dir, f"{sid}.config")
    done_path = os.path.join(ckpt_dir, f"{sid}.done")
    cfg_exists = (not ckpt_dir_sym) and os.path.lexists(cfg_path)
    done_exists = (not ckpt_dir_sym) and os.path.lexists(done_path)
    cfg_sym = cfg_exists and stat.S_ISLNK(hk.lstat_fn(cfg_path).st_mode)
    done_sym = done_exists and stat.S_ISLNK(hk.lstat_fn(done_path).st_mode)
    cfg_nonempty = (
        cfg_exists
        and not cfg_sym
        and stat.S_ISREG(hk.lstat_fn(cfg_path).st_mode)
        and hk.lstat_fn(cfg_path).st_size > 0
    )

    # Check final outputs strictly read-only
    finals_info: Dict[str, Dict[str, Any]] = {}
    all_finals_exist = True
    any_final_exists = False
    any_final_symlink = False
    all_finals_valid = True

    for u in plan["units"]:
        uid = u["unit_id"]
        f_rel = u["final_path"]
        f_abs = os.path.join(outdir_real, *f_rel.split("/"))
        # Check intermediate parents for symlinks
        parent_sym = False
        cur = outdir_real
        for seg in f_rel.split("/")[:-1]:
            cur = os.path.join(cur, seg)
            if os.path.lexists(cur) and stat.S_ISLNK(hk.lstat_fn(cur).st_mode):
                parent_sym = True
                break
        if parent_sym:
            any_final_symlink = True
            all_finals_exist = False
            all_finals_valid = False
            finals_info[uid] = {"exists": False, "symlink": True, "valid": False, "fingerprint": None}
            continue
        if not os.path.lexists(f_abs):
            all_finals_exist = False
            all_finals_valid = False
            finals_info[uid] = {"exists": False, "symlink": False, "valid": False, "fingerprint": None}
            continue
        any_final_exists = True
        st_f = hk.lstat_fn(f_abs)
        if stat.S_ISLNK(st_f.st_mode):
            any_final_symlink = True
            all_finals_valid = False
            finals_info[uid] = {"exists": True, "symlink": True, "valid": False, "fingerprint": None}
            continue
        try:
            f_members, f_fp = freeze_unit_membership(
                f_abs, u["unit_type"], outdir_real=outdir_real, hooks=hk
            )
            _validate_unit_contract_on_disk(
                sid,
                u,
                f_abs,
                f_abs,
                f_members,
                plan["staged_temporaries"],
                is_staged=False,
                template_values=template_values,
            )
            finals_info[uid] = {
                "exists": True,
                "symlink": False,
                "valid": True,
                "fingerprint": f_fp,
            }
        except Exception as exc:
            all_finals_valid = False
            finals_info[uid] = {
                "exists": True,
                "symlink": False,
                "valid": False,
                "fingerprint": None,
                "error": str(exc),
            }

    # Scan .staging/<any_run>/<stage_id>/ strictly read-only
    staging_root = os.path.join(outdir_real, ep.STAGING_DIR_NAME)
    staging_symlink = False
    runs_found: List[Dict[str, Any]] = []
    if os.path.lexists(staging_root):
        st_stg = hk.lstat_fn(staging_root)
        if stat.S_ISLNK(st_stg.st_mode) or not stat.S_ISDIR(st_stg.st_mode):
            staging_symlink = True
        else:
            for rname in sorted(os.listdir(staging_root)):
                r_abs = os.path.join(staging_root, rname)
                if stat.S_ISLNK(hk.lstat_fn(r_abs).st_mode) or not stat.S_ISDIR(
                    hk.lstat_fn(r_abs).st_mode
                ):
                    continue
                s_abs = os.path.join(r_abs, sid)
                if not os.path.lexists(s_abs):
                    continue
                st_s = hk.lstat_fn(s_abs)
                if stat.S_ISLNK(st_s.st_mode) or not stat.S_ISDIR(st_s.st_mode):
                    runs_found.append(
                        {
                            "run_id": rname,
                            "symlink_violation": True,
                            "intent": None,
                            "intent_error": "stage-staging-dir-is-symlink",
                            "backups": [],
                            "staged_units_present": [],
                        }
                    )
                    continue
                intent_abs = os.path.join(s_abs, ep.PUBLICATION_INTENT_FILENAME)
                intent_data, intent_err = _read_intent_readonly_safe(intent_abs)

                # Inspect backups under .backup/
                backup_dir = os.path.join(s_abs, ep.BACKUP_DIR_NAME)
                backups_present: List[Dict[str, Any]] = []
                backup_dir_sym = False
                if os.path.lexists(backup_dir):
                    if stat.S_ISLNK(hk.lstat_fn(backup_dir).st_mode) or not stat.S_ISDIR(
                        hk.lstat_fn(backup_dir).st_mode
                    ):
                        backup_dir_sym = True
                    else:
                        for bname in sorted(os.listdir(backup_dir)):
                            b_abs = os.path.join(backup_dir, bname)
                            b_st = hk.lstat_fn(b_abs)
                            b_sym = stat.S_ISLNK(b_st.st_mode)
                            b_fp = None
                            if not b_sym:
                                u_match = next(
                                    (u for u in plan["units"] if u["unit_id"] == bname), None
                                )
                                if u_match is not None:
                                    try:
                                        _, b_fp = freeze_unit_membership(
                                            b_abs,
                                            u_match["unit_type"],
                                            outdir_real=outdir_real,
                                            logical_name=os.path.basename(u_match["final_path"]),
                                            hooks=hk,
                                        )
                                    except Exception:
                                        b_fp = None
                            backups_present.append(
                                {"unit_id": bname, "symlink": b_sym, "fingerprint": b_fp}
                            )

                # Inspect staged unit payloads
                staged_present: List[str] = []
                for u in plan["units"]:
                    u_dir = os.path.join(s_abs, u["unit_id"])
                    if os.path.lexists(u_dir):
                        if u["unit_type"] == "single-file":
                            f_cand = os.path.join(u_dir, os.path.basename(u["final_path"]))
                            if os.path.lexists(f_cand):
                                staged_present.append(u["unit_id"])
                        elif _dir_is_nonempty(u_dir):
                            staged_present.append(u["unit_id"])

                runs_found.append(
                    {
                        "run_id": rname,
                        "symlink_violation": backup_dir_sym
                        or any(b["symlink"] for b in backups_present),
                        "intent": intent_data,
                        "intent_error": intent_err,
                        "backups": backups_present,
                        "staged_units_present": staged_present,
                    }
                )

    def _result(
        classification: str, reason: str, auto_ok: bool = False
    ) -> Dict[str, Any]:
        return {
            "schema_version": ep.PUBLICATION_SCHEMA_VERSION,
            "stage_id": sid,
            "run_id": run_id,
            "classification": classification,
            "reason": reason,
            "automatic_recovery_allowed": auto_ok,
            "checkpoints": {
                "config_exists": cfg_exists,
                "config_nonempty": cfg_nonempty,
                "done_exists": done_exists,
                "symlink_violation": ckpt_dir_sym or cfg_sym or done_sym,
            },
            "lock": lock_info,
            "runs_found": [
                {
                    "run_id": r["run_id"],
                    "state": r["intent"]["state"] if r["intent"] else None,
                    "intent_error": r["intent_error"],
                    "symlink_violation": r["symlink_violation"],
                    "backup_unit_ids": [b["unit_id"] for b in r["backups"]],
                    "staged_units_present": r["staged_units_present"],
                }
                for r in runs_found
            ],
            "finals": finals_info,
            "writes_performed": False,
        }

    # --- Classification precedence (strictly closed 9-state taxonomy) ---

    # 1. Invalid structural / symlink / checkpoint invariants
    if ckpt_dir_sym or cfg_sym or done_sym or staging_symlink or lock_info["status"] == "symlink-rejected":
        return _result("invalid-state", "symlink-violation-in-control-path", False)
    if any(r["symlink_violation"] or r["intent_error"] for r in runs_found):
        return _result("invalid-state", "corrupt-intent-or-staging-symlink", False)
    if done_exists and not cfg_nonempty:
        return _result("invalid-state", "done-without-valid-config", False)
    if cfg_exists and not cfg_nonempty:
        return _result("invalid-state", "empty-config-file", False)
    if any_final_symlink:
        return _result("recovery-required", "final-path-is-symlink", False)

    # 2. Evaluate discovered staging/backup/intent records
    active_runs = [
        r
        for r in runs_found
        if r["backups"]
        or r["staged_units_present"]
        or (r["intent"] is not None and r["intent"]["state"] != "checkpointed")
    ]
    if len(active_runs) > 1:
        return _result("recovery-required", "multiple-runs-residual-state", False)

    if len(active_runs) == 1:
        rec = active_runs[0]
        rec_rid = rec["run_id"]
        same_run = (run_id is not None) and (rec_rid == run_id)
        intent = rec["intent"]
        backups = rec["backups"]
        backup_by_uid = {b["unit_id"]: b for b in backups}

        if intent is None:
            if backups:
                return _result("recovery-required", "ambiguous-backup-without-intent", False)
            return _result("staging-residual", "staging-residual-without-intent", False)

        istate = intent["state"]
        if istate == "recovery-required":
            return _result("recovery-required", "intent-marked-recovery-required", False)

        # Backup-only: backup exists while final is missing
        backup_only_units = [
            u["unit_id"]
            for u in intent["units"]
            if u["unit_id"] in backup_by_uid and not finals_info[u["unit_id"]]["exists"]
        ]
        if backup_only_units:
            # Automatic recovery allowed ONLY if same run and every backup fingerprint matches previous_fingerprint
            auto_ok = same_run and all(
                backup_by_uid[uid]["fingerprint"] is not None
                and backup_by_uid[uid]["fingerprint"]
                == next(u for u in intent["units"] if u["unit_id"] == uid)["previous_fingerprint"]
                for uid in backup_only_units
            )
            return _result("backup-only", f"backup-only-units:{','.join(backup_only_units)}", auto_ok)

        # Checkpointed with residual backup
        if istate == "checkpointed" and backups:
            if cfg_nonempty and done_exists and all_finals_valid:
                fp_ok = all(
                    finals_info[u["unit_id"]]["fingerprint"] == u["staged_fingerprint"]
                    for u in intent["units"]
                ) and all(
                    backup_by_uid[b["unit_id"]]["fingerprint"]
                    == next(u for u in intent["units"] if u["unit_id"] == b["unit_id"])[
                        "previous_fingerprint"
                    ]
                    for b in backups
                )
                return _result(
                    "checkpointed-backup-residual",
                    "checkpointed-with-private-backup-remaining",
                    same_run and fp_ok,
                )
            return _result("recovery-required", "checkpointed-backup-mismatch", False)

        # Config written without .done
        if istate == "checkpoint-configured":
            if cfg_nonempty and not done_exists and all_finals_valid:
                fp_ok = all(
                    finals_info[u["unit_id"]]["fingerprint"] == u["staged_fingerprint"]
                    for u in intent["units"]
                )
                if fp_ok:
                    return _result("config-no-done", "checkpoint-configured-missing-done", same_run)
                return _result("recovery-required", "config-no-done-fingerprint-drift", False)
            if not cfg_exists:
                return _result("recovery-required", "intent-checkpoint-configured-but-config-missing", False)
            return _result("recovery-required", "checkpoint-configured-finals-invalid", False)

        # Verified without .config
        if istate == "verified":
            if not cfg_exists and not done_exists and all_finals_valid:
                fp_ok = all(
                    finals_info[u["unit_id"]]["fingerprint"] == u["staged_fingerprint"]
                    for u in intent["units"]
                )
                if fp_ok:
                    return _result("verified-no-config", "verified-publication-missing-config", same_run)
                return _result("recovery-required", "verified-finals-fingerprint-drift", False)
            return _result("recovery-required", "verified-unexpected-checkpoint-or-final-state", False)

        # Published but unverified
        if istate == "published":
            if all_finals_exist:
                return _result("published-unverified", "published-awaiting-verification", same_run)
            return _result("recovery-required", "published-intent-but-finals-missing", False)

        # Publishing interrupted (partial multi-unit or pre-backup/pre-rename crash)
        if istate == "publishing":
            pub_units = [u for u in intent["units"] if u["publication_status"] in {"published", "backed-up", "verified"}]
            if len(pub_units) == len(intent["units"]) and all(
                finals_info[u["unit_id"]]["exists"] for u in intent["units"]
            ):
                return _result("published-unverified", "all-units-renamed-before-state-update", same_run)
            if pub_units or backups:
                return _result("recovery-required", "partial-publication-interrupted", False)
            return _result("staging-residual", "publishing-interrupted-before-first-rename", same_run)

        # Pre-publication states with residual staging (no backups, no partial publication)
        if istate in {"not-prepared", "prepared", "executing", "staged", "validated", "failed"}:
            if backups:
                return _result("recovery-required", "unexpected-backup-in-prepublication-state", False)
            if cfg_exists and not all_finals_valid:
                return _result("invalid-state", "config-without-valid-publication", False)
            return _result("staging-residual", f"pre-publication-staging-state:{istate}", same_run)

    # 3. No active staging/backup residuals -> check checkpoint & final output coherence
    if cfg_exists and not done_exists:
        if all_finals_valid:
            return _result("config-no-done", "config-present-without-done", False)
        return _result("invalid-state", "config-without-valid-publication", False)
    if cfg_nonempty and done_exists:
        if all_finals_valid:
            return _result("clean", "valid-checkpoint-and-finals", False)
        return _result("invalid-state", "checkpoint-present-with-invalid-finals", False)
    if any_final_exists and not all_finals_valid and not cfg_exists and not done_exists:
        return _result("recovery-required", "uncheckpointed-partial-or-invalid-finals", False)
    return _result("clean", "clean-state", False)


def recover_stage(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    config_content: Optional[str | bytes] = None,
    done_content: str | bytes = b"",
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Perform safe automatic recovery ONLY when same run/stage/unit, valid intent, ownership,
    fingerprints, same-filesystem, and zero concurrent changes are all proven.

    Otherwise return recovery-required without any destructive action.
    """
    hk = _default_hooks(hooks)
    sid = ep.validate_publication_stage_id(
        stage_id, stage_registry=stage_registry, allow_alias=True, internal=False
    )
    rid = ep.validate_run_id(run_id, internal=False)
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)

    # Always inspect read-only first
    insp = inspect_stage_recovery(
        outdir_real,
        sid,
        run_id=rid,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        hooks=hk,
    )
    classification = insp["classification"]
    if classification == "clean":
        return {
            "status": "clean",
            "classification": "clean",
            "recovery_performed": False,
            "action": "none",
        }

    # Revalidate F-06 ownership strictly before ANY recovery mutation
    try:
        verify_f06_ownership(
            outdir_real,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            phase="before-recovery",
            after_mutation=True,
            hooks=hk,
        )
    except PublicationError as exc:
        return {
            "status": "recovery-required",
            "classification": classification,
            "recovery_performed": False,
            "reason": str(exc),
        }

    if not insp.get("automatic_recovery_allowed"):
        return {
            "status": "recovery-required",
            "classification": classification,
            "recovery_performed": False,
            "reason": f"automatic-recovery-prohibited:{insp.get('reason', '')}",
        }

    # Load and strictly validate matching run's intent
    try:
        intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)
    except Exception as exc:
        return {
            "status": "recovery-required",
            "classification": classification,
            "recovery_performed": False,
            "reason": f"intent-unavailable:{exc}",
        }

    if classification == "backup-only":
        # Prove every backup-only unit is safe to restore atomically back to final
        for u_state in intent["units"]:
            uid = u_state["unit_id"]
            b_abs = _assert_no_symlink_components(
                outdir_real, u_state["backup_path"], allow_missing_tail=True, after_mutation=True, hooks=hk
            )
            f_abs = _assert_no_symlink_components(
                outdir_real, u_state["final_path"], allow_missing_tail=True, after_mutation=True, hooks=hk
            )
            if not os.path.lexists(b_abs):
                continue
            if os.path.lexists(f_abs):
                return {
                    "status": "recovery-required",
                    "classification": classification,
                    "recovery_performed": False,
                    "reason": f"destination-concurrently-occupied:{u_state['final_path']}",
                }
            if not u_state.get("previous_fingerprint"):
                return {
                    "status": "recovery-required",
                    "classification": classification,
                    "recovery_performed": False,
                    "reason": f"missing-previous-fingerprint:{uid}",
                }
            _, b_fp = freeze_unit_membership(
                b_abs,
                u_state["unit_type"],
                outdir_real=outdir_real,
                after_mutation=True,
                logical_name=os.path.basename(u_state["final_path"]),
                hooks=hk,
            )
            if b_fp != u_state["previous_fingerprint"]:
                return {
                    "status": "recovery-required",
                    "classification": classification,
                    "recovery_performed": False,
                    "reason": f"backup-fingerprint-mismatch:{uid}",
                }
            assert_same_filesystem(
                os.path.dirname(b_abs), os.path.dirname(f_abs), after_mutation=True, hooks=hk
            )
            verify_f06_ownership(
                outdir_real,
                rid,
                lock_fd=lock_fd,
                lock_obj=lock_obj,
                phase=f"recovery-restore:{uid}",
                after_mutation=True,
                hooks=hk,
            )
            _safe_rename_same_fs(b_abs, f_abs, after_mutation=True, hooks=hk)
            fsync_dir(os.path.dirname(f_abs), hooks=hk)
            _, restored_fp = freeze_unit_membership(
                f_abs, u_state["unit_type"], outdir_real=outdir_real, after_mutation=True, hooks=hk
            )
            if restored_fp != u_state["previous_fingerprint"]:
                return {
                    "status": "recovery-required",
                    "classification": "recovery-required",
                    "recovery_performed": False,
                    "reason": f"restored-fingerprint-mismatch:{uid}",
                }
            u_state["publication_status"] = "restored"
            _append_intent_op(intent, op="recover-restore-backup", unit_id=uid, detail=u_state["final_path"])

        if intent["state"] == "publishing":
            transition_intent_state(intent, "recovery-required", op="enter-recovery")
        transition_intent_state(intent, "failed", op="recovery-restored-previous-final")
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        return {
            "status": "restored",
            "classification": "clean",
            "recovery_performed": True,
            "action": "restored-previous-final-from-backup",
            "intent": intent,
        }

    if classification == "published-unverified":
        if intent["state"] == "publishing":
            transition_intent_state(intent, "published", op="recover-mark-published")
            persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        ver_res = verify_published_stage(
            outdir_real,
            sid,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            template_values=template_values,
            output_registry=output_registry,
            stage_registry=stage_registry,
            hooks=hk,
        )
        if config_content is not None:
            ckpt_res = publish_stage_checkpoints(
                outdir_real,
                sid,
                rid,
                config_content,
                done_content=done_content,
                lock_fd=lock_fd,
                lock_obj=lock_obj,
                template_values=template_values,
                output_registry=output_registry,
                stage_registry=stage_registry,
                hooks=hk,
            )
            return {
                "status": "checkpointed",
                "classification": "clean",
                "recovery_performed": True,
                "action": "verified-and-checkpointed",
                "intent": ckpt_res["intent"],
            }
        return {
            "status": "verified",
            "classification": "verified-no-config",
            "recovery_performed": True,
            "action": "verified-published-units",
            "intent": ver_res["intent"],
        }

    if classification == "verified-no-config":
        if config_content is None:
            return {
                "status": "recovery-required",
                "classification": classification,
                "recovery_performed": False,
                "reason": "config-content-required-to-complete-checkpoint",
            }
        ckpt_res = publish_stage_checkpoints(
            outdir_real,
            sid,
            rid,
            config_content,
            done_content=done_content,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            template_values=template_values,
            output_registry=output_registry,
            stage_registry=stage_registry,
            hooks=hk,
        )
        return {
            "status": "checkpointed",
            "classification": "clean",
            "recovery_performed": True,
            "action": "completed-checkpoint-from-verified",
            "intent": ckpt_res["intent"],
        }

    if classification == "config-no-done":
        cfg_abs = _assert_no_symlink_components(
            outdir_real, f".checkpoints/{sid}.config", allow_missing_tail=False, after_mutation=True, hooks=hk
        )
        done_abs = _assert_no_symlink_components(
            outdir_real, f".checkpoints/{sid}.done", allow_missing_tail=True, after_mutation=True, hooks=hk
        )
        # Re-verify all finals match intent before writing .done
        for u_state in intent["units"]:
            f_abs = _assert_no_symlink_components(
                outdir_real, u_state["final_path"], allow_missing_tail=False, after_mutation=True, hooks=hk
            )
            verify_membership_unchanged(
                f_abs,
                u_state["unit_type"],
                u_state["frozen_membership"],
                u_state["staged_fingerprint"] or "",
                outdir_real=outdir_real,
                after_mutation=True,
                hooks=hk,
            )
        verify_f06_ownership(
            outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-done", after_mutation=True, hooks=hk
        )
        if config_content is not None:
            exp_cfg = config_content.encode("utf-8") if isinstance(config_content, str) else bytes(config_content)
            with open(cfg_abs, "rb") as fh:
                on_disk_cfg = fh.read()
            stripped_lines = [
                ln
                for ln in on_disk_cfg.splitlines(keepends=True)
                if not (
                    ln.startswith(b"f09b_publication_run_id=")
                    or ln.startswith(b"f09b_publication_generation=")
                    or ln.startswith(b"f09b_generation_schema_version=")
                    or ln.startswith(b"f09b_frozen_membership_json=")
                    or ln.startswith(b"f09d_")
                )
            ]
            stripped_cfg = b"".join(stripped_lines)
            if on_disk_cfg != exp_cfg and stripped_cfg != exp_cfg and stripped_cfg.rstrip(b"\n") != exp_cfg.rstrip(b"\n"):
                return {
                    "status": "recovery-required",
                    "classification": classification,
                    "recovery_performed": False,
                    "reason": "existing-config-content-mismatch",
                }
        done_bytes = done_content.encode("utf-8") if isinstance(done_content, str) else bytes(done_content)
        atomic_write_bytes(done_abs, done_bytes, outdir_real=outdir_real, after_mutation=True, hooks=hk)
        transition_intent_state(intent, "checkpointed", op="recover-publish-done", detail=f".checkpoints/{sid}.done")
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        # Remove verified backups after .done
        verify_f06_ownership(
            outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-backup-removal", after_mutation=True, hooks=hk
        )
        for u_state in intent["units"]:
            b_abs = _assert_no_symlink_components(
                outdir_real, u_state["backup_path"], allow_missing_tail=True, after_mutation=True, hooks=hk
            )
            if os.path.lexists(b_abs) and u_state.get("previous_fingerprint"):
                _, b_fp = freeze_unit_membership(
                    b_abs,
                    u_state["unit_type"],
                    outdir_real=outdir_real,
                    after_mutation=True,
                    logical_name=os.path.basename(u_state["final_path"]),
                    hooks=hk,
                )
                if b_fp == u_state["previous_fingerprint"]:
                    _safe_remove_private_backup(outdir_real, rid, sid, u_state["unit_id"], u_state["backup_path"], hooks=hk)
                    u_state["publication_status"] = "backup-removed"
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        return {
            "status": "checkpointed",
            "classification": "clean",
            "recovery_performed": True,
            "action": "completed-done-from-config",
            "intent": intent,
        }

    if classification == "checkpointed-backup-residual":
        verify_f06_ownership(
            outdir_real,
            rid,
            lock_fd=lock_fd,
            lock_obj=lock_obj,
            phase="before-backup-removal",
            after_mutation=True,
            hooks=hk,
        )
        for u_state in intent["units"]:
            b_abs = _assert_no_symlink_components(
                outdir_real, u_state["backup_path"], allow_missing_tail=True, after_mutation=True, hooks=hk
            )
            if not os.path.lexists(b_abs):
                continue
            _, b_fp = freeze_unit_membership(
                b_abs,
                u_state["unit_type"],
                outdir_real=outdir_real,
                after_mutation=True,
                logical_name=os.path.basename(u_state["final_path"]),
                hooks=hk,
            )
            if not u_state.get("previous_fingerprint") or b_fp != u_state["previous_fingerprint"]:
                return {
                    "status": "recovery-required",
                    "classification": "recovery-required",
                    "recovery_performed": False,
                    "reason": f"ambiguous-backup-fingerprint-mismatch:{u_state['unit_id']}",
                }
            _safe_remove_private_backup(
                outdir_real, rid, sid, u_state["unit_id"], u_state["backup_path"], hooks=hk
            )
            u_state["publication_status"] = "backup-removed"
            _append_intent_op(
                intent, op="recover-remove-backup", unit_id=u_state["unit_id"], detail=u_state["backup_path"]
            )
        persist_publication_intent(outdir_real, intent, after_mutation=True, hooks=hk)
        return {
            "status": "checkpointed",
            "classification": "clean",
            "recovery_performed": True,
            "action": "removed-verified-residual-backup",
            "intent": intent,
        }

    return {
        "status": "recovery-required",
        "classification": classification,
        "recovery_performed": False,
        "reason": f"unhandled-recovery-classification:{classification}",
    }


# ==============================================================================
# F-09D: Empty-Result Marker Staging, Publication, & Checkpoint Reuse Validation
# ==============================================================================


def stage_empty_result_marker(
    outdir: str,
    stage_id: str,
    run_id: str,
    *,
    outcome: str,
    reason_code: str,
    candidate_count: int,
    rejected_count: int,
    configuration_fingerprint: str,
    evidence: Dict[str, Any],
    product_id: Optional[str] = None,
    lock_fd: Optional[int] = None,
    lock_obj: Optional[F06RunLock] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Validate scientific evidence and atomically write + fsync .metanexus-empty-result.json in staging."""
    hk = _default_hooks(hooks)
    plan = ep.plan_stage_publication(
        stage_id,
        run_id,
        outdir=outdir,
        template_values=template_values,
        output_registry=output_registry,
        stage_registry=stage_registry,
        inspect_filesystem=False,
    )
    sid = plan["stage_id"]
    rid = plan["run_id"]
    outdir_real = _assert_outdir_safe(outdir, hooks=hk)
    verify_f06_ownership(
        outdir_real, rid, lock_fd=lock_fd, lock_obj=lock_obj, phase="before-staging-empty-marker", hooks=hk
    )
    intent = load_publication_intent(outdir_real, sid, rid, hooks=hk)
    if intent["state"] not in {"prepared", "executing"}:
        raise PublicationPreconditionError(
            f"Cannot stage empty-result marker in intent state {intent['state']!r} (expected 'prepared' or 'executing')"
        )
    if len(intent["units"]) != 1:
        raise PublicationPreconditionError(
            f"Empty-result marker staging requires a single exclusive stage root unit, got {len(intent['units'])} units for '{sid}'"
        )

    u_state = intent["units"][0]
    u_plan = plan["units"][0]
    expected_marker_rel = ep.resolve_stage_empty_marker_rel_path(sid)
    if expected_marker_rel != f"{u_state['final_path']}/{ep.EMPTY_RESULT_MARKER_FILENAME}":
        raise PublicationPreconditionError(
            f"Stage '{sid}' does not support an F-09D empty-result marker at '{u_state['final_path']}'",
            code="empty-marker-forbidden",
        )

    if product_id is not None:
        pid = product_id
    elif outcome == "VALID_EMPTY":
        marker_pids = u_plan.get("valid_empty_marker_product_ids", [])
        if not marker_pids:
            raise PublicationPreconditionError(
                f"Stage '{sid}' has no valid-empty-with-marker product for VALID_EMPTY outcome",
                code="empty-marker-forbidden",
            )
        pid = marker_pids[0]
    elif outcome == "NOT_APPLICABLE":
        na_spec = ep.STAGE_NOT_APPLICABLE_ALLOWLIST.get(sid)
        if na_spec is None:
            raise PublicationPreconditionError(
                f"Stage '{sid}' does not allow NOT_APPLICABLE marker publication",
                code="empty-marker-forbidden",
            )
        pid = na_spec["product_ids"][0]
    else:
        raise PublicationPreconditionError(
            f"Outcome {outcome!r} cannot be staged with an empty-result marker",
            code="empty-marker-forbidden",
        )

    staged_abs = _assert_no_symlink_components(
        outdir_real, u_state["staged_path"], allow_missing_tail=False, hooks=hk
    )
    marker_abs = os.path.join(staged_abs, ep.EMPTY_RESULT_MARKER_FILENAME)
    if os.path.lexists(marker_abs):
        st_m = hk.lstat_fn(marker_abs)
        if stat.S_ISLNK(st_m.st_mode):
            raise PublicationSymlinkError(f"Refusing to overwrite symlinked marker in staging: {marker_abs!r}")
        os.unlink(marker_abs)

    # Freeze non-marker membership first so publication_generation is deterministic and circularity-free
    non_marker_members, non_marker_fp = freeze_unit_membership(
        staged_abs, u_state["unit_type"], outdir_real=outdir_real, hooks=hk
    )
    placeholder_gen = f"gen_{rid}_{'0' * 16}"
    try:
        draft_marker = ep.build_empty_result_marker(
            run_id=rid,
            stage_id=sid,
            product_id=pid,
            outcome=outcome,
            reason_code=reason_code,
            member_count=0,
            candidate_count=candidate_count,
            rejected_count=rejected_count,
            configuration_fingerprint=configuration_fingerprint,
            publication_generation=placeholder_gen,
            evidence=evidence,
            output_registry=output_registry,
            stage_registry=stage_registry,
        )
    except ep.ExecutionPlanError as exc:
        raise PublicationPreconditionError(
            f"Invalid F-09D empty-result marker for '{sid}': {exc}",
            code="empty-marker-invalid",
        ) from exc

    marker_content_fp = ep.compute_empty_marker_content_fingerprint(draft_marker)
    gen_id = ep.compute_empty_marker_generation(
        rid,
        sid,
        marker_content_fp,
        unit_id=u_state["unit_id"],
        unit_type=u_state["unit_type"],
        non_marker_membership_fp=non_marker_fp,
    )
    marker = ep.build_empty_result_marker(
        run_id=rid,
        stage_id=sid,
        product_id=pid,
        outcome=outcome,
        reason_code=reason_code,
        member_count=0,
        candidate_count=candidate_count,
        rejected_count=rejected_count,
        configuration_fingerprint=configuration_fingerprint,
        publication_generation=gen_id,
        evidence=evidence,
        output_registry=output_registry,
        stage_registry=stage_registry,
    )
    marker_bytes = ep.serialize_empty_result_marker(marker).encode("utf-8")
    atomic_write_bytes(
        marker_abs, marker_bytes, outdir_real=outdir_real, after_mutation=False, hooks=hk
    )

    ok_disk, disk_err = ep.validate_stage_empty_result_on_disk(
        sid, staged_abs, marker, outdir_abs=outdir_real
    )
    if not ok_disk:
        try:
            if os.path.lexists(marker_abs):
                os.unlink(marker_abs)
                fsync_dir(staged_abs, hooks=hk)
        except OSError:
            pass
        err_code = "empty-marker-coexistence" if "coexist" in disk_err else "empty-evidence-invalid"
        raise PublicationPreconditionError(
            f"Cannot stage empty-result marker for '{sid}': {disk_err}",
            code=err_code,
        )

    return {
        "status": "marker-staged",
        "stage_id": sid,
        "run_id": rid,
        "product_id": pid,
        "outcome": outcome,
        "reason_code": reason_code,
        "marker_path": f"{u_state['staged_path']}/{ep.EMPTY_RESULT_MARKER_FILENAME}",
        "final_marker_path": expected_marker_rel,
        "marker_fingerprint": ep.compute_empty_result_marker_fingerprint(marker),
        "publication_generation": gen_id,
        "marker": marker,
    }


def validate_empty_stage_reuse(
    outdir: str,
    stage_id: str,
    *,
    expected_run_id: Optional[str] = None,
    expected_configuration_fingerprint: Optional[str] = None,
    expected_registry_fingerprint: Optional[str] = None,
    expected_outcome: Optional[str] = None,
    expected_reason_code: Optional[str] = None,
    upstream_outcomes: Optional[Dict[str, str]] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    hooks: Optional[PublicationHooks] = None,
) -> Dict[str, Any]:
    """Strictly read-only F-09D checkpoint reuse validator for VALID_EMPTY and NOT_APPLICABLE stages.

    Verifies valid final marker, matching marker fingerprint, matching .config, matching .done,
    matching publication generation, matching registry fingerprint, matching configuration fingerprint,
    matching upstream applicability, zero coexisting nonempty members, and compatible run identity.
    Classifies legacy empty directories without markers as INVALID_EMPTY / BLOCKED.
    """
    hk = _default_hooks(hooks)
    if output_registry is None:
        output_registry = ep.AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = ep.AUTHORITATIVE_STAGE_REGISTRY

    ep.validate_output_registry(output_registry, stage_registry=stage_registry)
    sid = ep.validate_publication_stage_id(
        stage_id, stage_registry=stage_registry, allow_alias=True, internal=False
    )
    if expected_run_id is not None:
        ep.validate_run_id(expected_run_id, internal=False)

    reg_fp = expected_registry_fingerprint or ep.compute_output_registry_fingerprint(
        output_registry, stage_registry=stage_registry
    )

    def _deny(classification: str, outcome: str, reason: str, diagnostic: str = "") -> Dict[str, Any]:
        return {
            "reusable": False,
            "classification": classification,
            "stage_id": sid,
            "outcome": outcome,
            "reason": reason,
            "diagnostic": diagnostic or reason,
            "writes_performed": False,
        }

    norm_out = os.path.normpath(os.path.abspath(outdir))
    if not os.path.lexists(norm_out):
        return _deny("RUN", "INVALID_EMPTY", "outdir-absent")
    st_out = hk.lstat_fn(norm_out)
    if stat.S_ISLNK(st_out.st_mode) or not stat.S_ISDIR(st_out.st_mode):
        return _deny("BLOCKED", "VALIDATION_FAILURE", "outdir-symlink-or-non-directory")
    outdir_real = os.path.realpath(norm_out)

    ckpt_dir = os.path.join(outdir_real, ".checkpoints")
    if not os.path.lexists(ckpt_dir) or stat.S_ISLNK(hk.lstat_fn(ckpt_dir).st_mode) or not stat.S_ISDIR(hk.lstat_fn(ckpt_dir).st_mode):
        return _deny("RUN", "INVALID_EMPTY", "checkpoint-dir-missing-or-invalid")

    cfg_path = os.path.join(ckpt_dir, f"{sid}.config")
    done_path = os.path.join(ckpt_dir, f"{sid}.done")
    has_cfg = os.path.lexists(cfg_path)
    has_done = os.path.lexists(done_path)
    if not has_cfg and not has_done:
        return _deny("RUN", "INVALID_EMPTY", "checkpoint-absent")
    if has_done and not has_cfg:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "done-without-config")
    if has_cfg and not has_done:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "config-without-done")

    st_cfg = hk.lstat_fn(cfg_path)
    st_done = hk.lstat_fn(done_path)
    if stat.S_ISLNK(st_cfg.st_mode) or not stat.S_ISREG(st_cfg.st_mode) or st_cfg.st_size <= 0:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "checkpoint-config-invalid")
    if stat.S_ISLNK(st_done.st_mode) or not stat.S_ISREG(st_done.st_mode):
        return _deny("BLOCKED", "VALIDATION_FAILURE", "checkpoint-done-invalid")

    marker_rel = ep.resolve_stage_empty_marker_rel_path(sid)
    if marker_rel is None:
        return _deny("BLOCKED", "INVALID_EMPTY", "stage-does-not-support-empty-marker")

    stage_root_rel = ep._STAGE_OUTPUT_ROOTS.get(sid, os.path.dirname(marker_rel))
    stage_root_abs = os.path.join(outdir_real, *stage_root_rel.split("/"))
    marker_abs = os.path.join(outdir_real, *marker_rel.split("/"))

    # Check if stage root or marker is missing while checkpoint exists (legacy empty output without marker!)
    if not os.path.lexists(stage_root_abs):
        return _deny(
            "BLOCKED",
            "INVALID_EMPTY",
            "legacy-absent-output-missing-f09d-marker",
            f"Stage '{sid}' has checkpoint (.done/.config) but stage directory '{stage_root_rel}' is absent and has no F-09D marker; use --force-stage {sid} or --restart-from {sid}",
        )
    st_sr = hk.lstat_fn(stage_root_abs)
    if stat.S_ISLNK(st_sr.st_mode) or not stat.S_ISDIR(st_sr.st_mode):
        return _deny("BLOCKED", "VALIDATION_FAILURE", "stage-root-is-symlink-or-non-directory")

    if not os.path.lexists(marker_abs):
        return _deny(
            "BLOCKED",
            "INVALID_EMPTY",
            "legacy-empty-output-missing-f09d-marker",
            f"Stage '{sid}' has checkpoint (.done/.config) without F-09D marker '{marker_rel}'; legacy empty outputs are not trusted—use --force-stage {sid} or --restart-from {sid}",
        )

    # Parse .checkpoints/<stage>.config
    try:
        with open(cfg_path, "r", encoding="utf-8") as fh:
            cfg_lines = fh.read().splitlines()
    except OSError as exc:
        return _deny("BLOCKED", "VALIDATION_FAILURE", f"cannot-read-checkpoint-config:{exc}")

    cfg_kv: Dict[str, str] = {}
    for ln in cfg_lines:
        if "=" in ln:
            k, v = ln.split("=", 1)
            cfg_kv[k.strip()] = v.strip()

    # Load and validate marker file
    ok_m, m_doc, m_sha, m_err = ep.load_and_validate_empty_result_marker_file(
        marker_abs,
        expected_run_id=expected_run_id,
        expected_stage_id=sid,
        expected_registry_fingerprint=reg_fp,
        expected_configuration_fingerprint=expected_configuration_fingerprint,
        output_registry=output_registry,
        stage_registry=stage_registry,
    )
    if not ok_m or m_doc is None or m_sha is None:
        return _deny("BLOCKED", "VALIDATION_FAILURE", f"invalid-marker:{m_err}")

    # Verify F-06 / F-09B run identity compatibility
    cfg_run_id = cfg_kv.get("f09b_publication_run_id")
    if not cfg_run_id or cfg_run_id != m_doc["run_id"]:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "marker-run-id-mismatch-with-checkpoint-config")
    lock_info = _inspect_lock_readonly(outdir_real, hooks=hk)
    if (
        lock_info["status"] == "present"
        and lock_info.get("owner_run_id")
        and expected_run_id is not None
        and lock_info["owner_run_id"] != expected_run_id
    ):
        return _deny("BLOCKED", "VALIDATION_FAILURE", "foreign-run-lock-owner-mismatch")

    # Verify marker fingerprint matches .config
    if cfg_kv.get("f09d_empty_marker_fingerprint") != m_sha:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "marker-fingerprint-mismatch-with-checkpoint-config")
    if cfg_kv.get("f09d_empty_marker_path") != marker_rel:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "marker-path-mismatch-with-checkpoint-config")

    # Verify publication generation matches .config and frozen membership
    cfg_gen = cfg_kv.get("f09b_publication_generation")
    cfg_gen_d = cfg_kv.get("f09d_publication_generation")
    if not cfg_gen or m_doc["publication_generation"] != cfg_gen or (cfg_gen_d and cfg_gen_d != cfg_gen):
        return _deny("BLOCKED", "VALIDATION_FAILURE", "publication-generation-mismatch-with-checkpoint-config")

    # Verify registry fingerprint and configuration fingerprint match .config
    if cfg_kv.get("f09d_registry_fingerprint") != m_doc["registry_fingerprint"] or m_doc["registry_fingerprint"] != reg_fp:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "registry-fingerprint-mismatch")
    if cfg_kv.get("f09d_configuration_fingerprint") != m_doc["configuration_fingerprint"]:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "configuration-fingerprint-mismatch-with-checkpoint-config")
    if expected_configuration_fingerprint is not None and m_doc["configuration_fingerprint"] != expected_configuration_fingerprint:
        return _deny("RUN", "INVALID_EMPTY", "configuration-fingerprint-changed")

    # Verify outcome and reason_code match .config and expectations
    if cfg_kv.get("f09d_empty_outcome") != m_doc["outcome"] or cfg_kv.get("f09d_empty_reason_code") != m_doc["reason_code"]:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "outcome-or-reason-mismatch-with-checkpoint-config")
    if expected_outcome is not None and m_doc["outcome"] != expected_outcome:
        return _deny("RUN", "INVALID_EMPTY", f"expected-outcome-mismatch:{m_doc['outcome']}!={expected_outcome}")
    if expected_reason_code is not None and m_doc["reason_code"] != expected_reason_code:
        return _deny("RUN", "INVALID_EMPTY", f"expected-reason-code-mismatch:{m_doc['reason_code']}!={expected_reason_code}")

    # Verify upstream applicability compatibility when upstream_outcomes is provided
    if upstream_outcomes is not None:
        probe_outcomes = dict(upstream_outcomes)
        probe_outcomes[sid] = m_doc["outcome"]
        prop = ep.propagate_empty_result_applicability(
            probe_outcomes, stage_registry=stage_registry, output_registry=output_registry
        )
        sid_prop = prop.get(sid, {})
        if sid_prop.get("planning_classification") == "BLOCKED":
            return _deny("BLOCKED", "INVALID_EMPTY", "upstream-dependency-blocked")
        if sid_prop.get("outcome") != m_doc["outcome"]:
            return _deny("RUN", "INVALID_EMPTY", "upstream-applicability-changed")
        if sid_prop.get("reason_code") is not None and sid_prop.get("reason_code") != m_doc["reason_code"]:
            return _deny("RUN", "INVALID_EMPTY", "upstream-applicability-reason-changed")

    # Verify frozen membership from .config matches live stage root (detects any file added/removed/modified)
    raw_f09b_json = cfg_kv.get("f09b_frozen_membership_json")
    if not raw_f09b_json:
        return _deny("BLOCKED", "VALIDATION_FAILURE", "missing-f09b-frozen-membership-in-checkpoint-config")
    try:
        f09b_rec = json.loads(raw_f09b_json)
        u_rec = f09b_rec["units"][0]
        verify_membership_unchanged(
            stage_root_abs,
            u_rec["unit_type"],
            u_rec["frozen_membership"],
            u_rec["staged_fingerprint"],
            outdir_real=outdir_real,
            hooks=hk,
        )
        if compute_publication_generation(f09b_rec) != m_doc["publication_generation"]:
            return _deny("BLOCKED", "VALIDATION_FAILURE", "recomputed-generation-mismatch")
    except Exception as exc:
        return _deny("BLOCKED", "VALIDATION_FAILURE", f"frozen-membership-drift:{exc}")

    # Validate on-disk stage empty result evidence & zero coexisting nonempty members
    ok_disk, disk_err = ep.validate_stage_empty_result_on_disk(
        sid, stage_root_abs, m_doc, outdir_abs=outdir_real
    )
    if not ok_disk:
        return _deny("BLOCKED", "VALIDATION_FAILURE", f"on-disk-empty-evidence-invalid:{disk_err}")

    return {
        "reusable": True,
        "classification": "REUSE",
        "stage_id": sid,
        "run_id": m_doc["run_id"],
        "outcome": m_doc["outcome"],
        "reason_code": m_doc["reason_code"],
        "policy_id": m_doc["policy_id"],
        "marker_path": marker_rel,
        "marker_fingerprint": m_sha,
        "publication_generation": m_doc["publication_generation"],
        "registry_fingerprint": m_doc["registry_fingerprint"],
        "configuration_fingerprint": m_doc["configuration_fingerprint"],
        "writes_performed": False,
    }


# ==============================================================================
# CLI Entry Point (Minimal Bash Integration Adapter)
# ==============================================================================


def _parse_optional_json_dict(raw: Optional[str], flag_name: str) -> Optional[Dict[str, str]]:
    if raw is None:
        return None
    try:
        parsed = json.loads(raw)
    except json.JSONDecodeError as exc:
        ep.fail_validation(f"Invalid {flag_name} JSON: {exc}")
    if not isinstance(parsed, dict):
        ep.fail_validation(f"{flag_name} must decode to a JSON object")
    return parsed


def main(argv: Optional[Sequence[str]] = None) -> None:
    parser = argparse.ArgumentParser(
        description="MetaNexus F-09B Isolated Staging, Publication, Verification, and Recovery"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_prep = sub.add_parser("prepare", help="Prepare isolated staging for a stage")
    p_prep.add_argument("--outdir", required=True)
    p_prep.add_argument("--stage", required=True)
    p_prep.add_argument("--run-id", required=True)
    p_prep.add_argument("--lock-fd", type=int, default=None)
    p_prep.add_argument("--template-values", default=None)

    p_pub = sub.add_parser("publish", help="Freeze, validate, publish units, and verify")
    p_pub.add_argument("--outdir", required=True)
    p_pub.add_argument("--stage", required=True)
    p_pub.add_argument("--run-id", required=True)
    p_pub.add_argument("--lock-fd", type=int, default=None)
    p_pub.add_argument("--template-values", default=None)

    p_ckpt = sub.add_parser("publish-checkpoints", help="Atomically publish .config, .done, and remove backup")
    p_ckpt.add_argument("--outdir", required=True)
    p_ckpt.add_argument("--stage", required=True)
    p_ckpt.add_argument("--run-id", required=True)
    p_ckpt.add_argument("--config-file", required=True, help="File path or '-' for stdin")
    p_ckpt.add_argument("--lock-fd", type=int, default=None)
    p_ckpt.add_argument("--cleanup-staging", action="store_true")

    p_abort = sub.add_parser("abort", help="Mark staging intent failed before publication")
    p_abort.add_argument("--outdir", required=True)
    p_abort.add_argument("--stage", required=True)
    p_abort.add_argument("--run-id", required=True)
    p_abort.add_argument("--reason", default="stage-execution-failed")

    p_insp = sub.add_parser("inspect", help="Read-only recovery inspection for a stage")
    p_insp.add_argument("--outdir", required=True)
    p_insp.add_argument("--stage", required=True)
    p_insp.add_argument("--run-id", default=None)
    p_insp.add_argument("--template-values", default=None)

    p_rec = sub.add_parser("recover", help="Safe automatic recovery for same run/stage")
    p_rec.add_argument("--outdir", required=True)
    p_rec.add_argument("--stage", required=True)
    p_rec.add_argument("--run-id", required=True)
    p_rec.add_argument("--lock-fd", type=int, default=None)
    p_rec.add_argument("--config-file", default=None)
    p_rec.add_argument("--template-values", default=None)

    p_empmk = sub.add_parser("stage-empty-marker", help="Stage and validate F-09D .metanexus-empty-result.json")
    p_empmk.add_argument("--outdir", required=True)
    p_empmk.add_argument("--stage", required=True)
    p_empmk.add_argument("--run-id", required=True)
    p_empmk.add_argument("--outcome", required=True)
    p_empmk.add_argument("--reason-code", required=True)
    p_empmk.add_argument("--candidate-count", required=True, type=int)
    p_empmk.add_argument("--rejected-count", required=True, type=int)
    p_empmk.add_argument("--config-fingerprint", required=True)
    p_empmk.add_argument("--evidence-json", required=True)
    p_empmk.add_argument("--product-id", default=None)
    p_empmk.add_argument("--lock-fd", type=int, default=None)
    p_empmk.add_argument("--template-values", default=None)

    p_empreuse = sub.add_parser("validate-empty-reuse", help="Read-only F-09D empty-stage checkpoint reuse check")
    p_empreuse.add_argument("--outdir", required=True)
    p_empreuse.add_argument("--stage", required=True)
    p_empreuse.add_argument("--run-id", default=None)
    p_empreuse.add_argument("--config-fingerprint", default=None)
    p_empreuse.add_argument("--registry-fingerprint", default=None)
    p_empreuse.add_argument("--expected-outcome", default=None)
    p_empreuse.add_argument("--expected-reason-code", default=None)
    p_empreuse.add_argument("--upstream-outcomes", default=None)
    p_empreuse.add_argument("--template-values", default=None)

    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        sys.exit(2 if exc.code != 0 else 0)

    try:
        if args.command == "prepare":
            tpl = _parse_optional_json_dict(args.template_values, "--template-values")
            res = prepare_stage_staging(
                args.outdir, args.stage, args.run_id, lock_fd=args.lock_fd, template_values=tpl
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0)

        if args.command == "publish":
            tpl = _parse_optional_json_dict(args.template_values, "--template-values")
            res = publish_stage_units(
                args.outdir, args.stage, args.run_id, lock_fd=args.lock_fd, template_values=tpl
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0)

        if args.command == "publish-checkpoints":
            if args.config_file == "-":
                cfg_text = sys.stdin.read()
            else:
                with open(args.config_file, "r", encoding="utf-8") as fh:
                    cfg_text = fh.read()
            res = publish_stage_checkpoints(
                args.outdir,
                args.stage,
                args.run_id,
                cfg_text,
                lock_fd=args.lock_fd,
                cleanup_completed_staging=bool(args.cleanup_staging),
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0)

        if args.command == "abort":
            res = abort_stage_staging(args.outdir, args.stage, args.run_id, reason=args.reason)
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0)

        if args.command == "inspect":
            tpl = _parse_optional_json_dict(args.template_values, "--template-values")
            res = inspect_stage_recovery(
                args.outdir, args.stage, run_id=args.run_id, template_values=tpl
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0)

        if args.command == "recover":
            tpl = _parse_optional_json_dict(args.template_values, "--template-values")
            cfg_text = None
            if args.config_file is not None:
                if args.config_file == "-":
                    cfg_text = sys.stdin.read()
                else:
                    with open(args.config_file, "r", encoding="utf-8") as fh:
                        cfg_text = fh.read()
            res = recover_stage(
                args.outdir,
                args.stage,
                args.run_id,
                lock_fd=args.lock_fd,
                config_content=cfg_text,
                template_values=tpl,
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0 if res["status"] != "recovery-required" else 1)

        if args.command == "stage-empty-marker":
            tpl = _parse_optional_json_dict(args.template_values, "--template-values")
            try:
                ev_obj = json.loads(args.evidence_json)
            except json.JSONDecodeError as exc:
                ep.fail_validation(f"Invalid --evidence-json: {exc}")
            if not isinstance(ev_obj, dict):
                ep.fail_validation("--evidence-json must decode to a JSON object")
            res = stage_empty_result_marker(
                args.outdir,
                args.stage,
                args.run_id,
                outcome=args.outcome,
                reason_code=args.reason_code,
                candidate_count=args.candidate_count,
                rejected_count=args.rejected_count,
                configuration_fingerprint=args.config_fingerprint,
                evidence=ev_obj,
                product_id=args.product_id,
                lock_fd=args.lock_fd,
                template_values=tpl,
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0)

        if args.command == "validate-empty-reuse":
            tpl = _parse_optional_json_dict(args.template_values, "--template-values")
            up_out = _parse_optional_json_dict(args.upstream_outcomes, "--upstream-outcomes")
            res = validate_empty_stage_reuse(
                args.outdir,
                args.stage,
                expected_run_id=args.run_id,
                expected_configuration_fingerprint=args.config_fingerprint,
                expected_registry_fingerprint=args.registry_fingerprint,
                expected_outcome=args.expected_outcome,
                expected_reason_code=args.expected_reason_code,
                upstream_outcomes=up_out,
                template_values=tpl,
            )
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
            sys.exit(0 if res["reusable"] else 1)

    except ep.ExecutionPlanValidationError as exc:
        msg = ep._sanitize_diag_message(str(exc), limit=512)
        sys.stderr.write(f"[ERROR] Publication argument error: {msg}\n")
        sys.exit(2)
    except ep.ExecutionPlanInternalError as exc:
        msg = ep._sanitize_diag_message(str(exc), limit=512)
        sys.stderr.write(f"[ERROR] Publication contract invariant failure: {msg}\n")
        sys.exit(3)
    except PublicationError as exc:
        msg = ep._sanitize_diag_message(str(exc), limit=512)
        sys.stderr.write(f"[ERROR] [{exc.status}] ({exc.code}) {msg}\n")
        sys.exit(1)
    except Exception as exc:
        msg = ep._sanitize_diag_message(f"{type(exc).__name__}: {exc}", limit=512)
        sys.stderr.write(f"[ERROR] Internal publication failure: {msg}\n")
        sys.exit(3)


if __name__ == "__main__":
    main()
