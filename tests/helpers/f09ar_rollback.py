#!/usr/bin/env python3
"""Conflict-aware, symlink-safe test-fixture rollback helper (F-09A-R2).

Strictly test/support infrastructure:
  - Operates ONLY inside an explicitly supplied temporary fixture root under /tmp.
  - Never touches the real repository, never invokes git, never restores from HEAD.
  - Validates manifest presence, traversal safety, protected paths, lstat types,
    current-state SHA-256 conflict checks, baseline source integrity, symlink safety,
    mode/type restoration, and explicit partial-rollback dependency coherence.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import os
from pathlib import Path
import stat
import sys
import tempfile
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

STATUS_COMPLETE = "COMPLETE"
STATUS_NOT_COMPLETE = "NOT COMPLETE"
STATUS_BLOCKED = "BLOCKED"
STATUS_FAILED = "FAILED"
STATUS_FAILED_PARTIAL = "FAILED_PARTIAL"

ROLLBACK_STATUSES: Tuple[str, ...] = (
    STATUS_COMPLETE,
    STATUS_BLOCKED,
    STATUS_FAILED,
    STATUS_FAILED_PARTIAL,
)

PROTECTED_TOP_LEVEL_NAMES: frozenset[str] = frozenset(
    {
        "db",
        "containers",
        "Prueba",
        "metagenomics_out",
    }
)

_FORBIDDEN_PATH_CHARS: Tuple[str, ...] = ("\x00", "\r", "\n", "\v", "\f", "\u0085", "\u2028", "\u2029")
_VALID_BASELINE_TYPES: frozenset[str] = frozenset({"file", "dir", "symlink"})
_VALID_CURRENT_TYPES: frozenset[str] = frozenset({"file", "dir", "symlink", "absent"})


def _normalize_entry_type(raw_type: Any) -> Optional[str]:
    if not isinstance(raw_type, str):
        return None
    val = raw_type.strip()
    if val == "directory":
        return "dir"
    return val

_REAL_REPO_ROOT = os.path.realpath(str(Path(__file__).resolve().parent.parent.parent))


@dataclass
class RollbackResult:
    status: str
    is_partial: bool
    reverted_blocks: List[str] = field(default_factory=list)
    retained_blocks: List[str] = field(default_factory=list)
    paths_restored: List[str] = field(default_factory=list)
    paths_removed: List[str] = field(default_factory=list)
    paths_preserved: List[str] = field(default_factory=list)
    conflicts: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    operations_applied: List[str] = field(default_factory=list)
    failed_operation: Optional[str] = None
    failed_path: Optional[str] = None
    exception_class: Optional[str] = None
    bounded_message: Optional[str] = None


def _sanitize_bounded_message(message: str, limit: int = 240) -> str:
    """Return a bounded, single-line printable-ASCII diagnostic string."""
    cleaned = "".join(ch if 0x20 <= ord(ch) <= 0x7E else " " for ch in str(message))
    collapsed = " ".join(cleaned.split())
    if len(collapsed) > limit:
        return collapsed[: limit - 3] + "..."
    return collapsed


def _split_clean_components(path_str: str) -> Tuple[str, ...]:
    norm = os.path.normpath(path_str)
    parts: List[str] = []
    while True:
        head, tail = os.path.split(norm)
        if tail:
            parts.append(tail)
            norm = head
        else:
            if head:
                parts.append(head)
            break
    parts.reverse()
    return tuple(parts)


def _is_strict_ancestor(ancestor: Tuple[str, ...], descendant: Tuple[str, ...]) -> bool:
    return len(descendant) > len(ancestor) and descendant[: len(ancestor)] == ancestor


def _lstat_type(path: str) -> Tuple[str, Optional[os.stat_result]]:
    """Inspect path without following symlinks."""
    try:
        st = os.lstat(path)
    except FileNotFoundError:
        return "absent", None
    mode = st.st_mode
    if stat.S_ISLNK(mode):
        return "symlink", st
    if stat.S_ISREG(mode):
        return "file", st
    if stat.S_ISDIR(mode):
        return "dir", st
    return "other", st


def _sha256_regular_file_nofollow(path: str) -> str:
    """Compute SHA-256 of a regular file without ever following a symlink."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(path, flags)
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise ValueError(f"Refusing to hash non-regular file: {path!r}")
        h = hashlib.sha256()
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            h.update(chunk)
        return h.hexdigest()
    finally:
        os.close(fd)


def _parse_mode(mode_val: Any) -> Optional[int]:
    if mode_val is None:
        return None
    if isinstance(mode_val, int):
        return mode_val & 0o7777
    if isinstance(mode_val, str) and mode_val.strip():
        return int(mode_val.strip(), 8) & 0o7777
    raise ValueError(f"Invalid mode specification: {mode_val!r}")


def _validate_fixture_root(fixture_root: Path | str) -> Tuple[Optional[str], Optional[str]]:
    """Ensure fixture_root is an explicit existing temporary directory under /tmp, never the real repo."""
    try:
        raw = os.fspath(fixture_root)
    except TypeError:
        return None, f"Invalid fixture_root type: {type(fixture_root).__name__}"
    if not isinstance(raw, str) or not raw.strip() or any(ch in raw for ch in _FORBIDDEN_PATH_CHARS):
        return None, f"Invalid fixture_root path: {raw!r}"

    root_type, _ = _lstat_type(raw)
    if root_type != "dir":
        return None, f"Fixture root must be an existing directory (not {root_type}): {raw!r}"

    root_real = os.path.realpath(raw)
    tmp_real = os.path.realpath("/tmp")
    sys_tmp_real = os.path.realpath(tempfile.gettempdir())

    root_parts = _split_clean_components(root_real)
    tmp_parts = _split_clean_components(tmp_real)
    sys_tmp_parts = _split_clean_components(sys_tmp_real)
    repo_parts = _split_clean_components(_REAL_REPO_ROOT)

    if root_parts == repo_parts or _is_strict_ancestor(repo_parts, root_parts) or _is_strict_ancestor(root_parts, repo_parts):
        return None, f"Refusing to run fixture rollback inside or overlapping real repository: {root_real!r}"

    inside_tmp = _is_strict_ancestor(tmp_parts, root_parts) or _is_strict_ancestor(sys_tmp_parts, root_parts)
    if not inside_tmp:
        return None, f"Fixture root must be strictly inside /tmp (got {root_real!r})"

    return root_real, None


def _validate_manifest_rel_path(rel_path: Any, fixture_root_real: str) -> Tuple[Optional[str], Optional[str]]:
    """Validate relative path against traversal, absolute paths, control chars, .git, and protected directories."""
    if not isinstance(rel_path, str) or not rel_path or not rel_path.strip():
        return None, f"Manifest path must be a non-empty string, got {rel_path!r}"
    if any(ch in rel_path for ch in _FORBIDDEN_PATH_CHARS):
        return None, f"Manifest path contains forbidden NUL/CR/LF characters: {rel_path!r}"
    if rel_path.startswith("/") or rel_path.startswith("\\") or os.path.isabs(rel_path):
        return None, f"Manifest path must be relative, not absolute: {rel_path!r}"
    if "\\" in rel_path:
        return None, f"Manifest path cannot contain backslashes: {rel_path!r}"

    parts = rel_path.split("/")
    for seg in parts:
        if seg == "":
            return None, f"Manifest path contains empty segment or trailing slash: {rel_path!r}"
        if seg == "." or seg == "..":
            return None, f"Manifest path contains traversal segment {seg!r}: {rel_path!r}"
        if seg == ".git":
            return None, f"Manifest path cannot reference '.git': {rel_path!r}"

    if parts[0] in PROTECTED_TOP_LEVEL_NAMES:
        return None, f"Manifest path targets protected directory '{parts[0]}/': {rel_path!r}"

    dest = os.path.normpath(os.path.join(fixture_root_real, *parts))
    root_parts = _split_clean_components(fixture_root_real)
    dest_parts = _split_clean_components(dest)
    if not _is_strict_ancestor(root_parts, dest_parts):
        return None, f"Canonical destination escapes fixture root: {rel_path!r}"

    # Verify no existing intermediate ancestor is a symlink
    cur = fixture_root_real
    for seg in parts[:-1]:
        cur = os.path.join(cur, seg)
        atype, _ = _lstat_type(cur)
        if atype == "symlink":
            return None, f"Intermediate ancestor '{cur}' is a symlink; refusing traversal for {rel_path!r}"
        if atype not in {"dir", "absent"}:
            return None, f"Intermediate ancestor '{cur}' is non-directory ({atype}) for {rel_path!r}"

    return dest, None


def snapshot_fixture(fixture_root: Path | str) -> Dict[str, Any]:
    """Capture an lstat-based snapshot of every entry inside fixture_root (excluding .git)."""
    root_str = os.fspath(fixture_root)
    snap: Dict[str, Any] = {}
    for dirpath, dirnames, filenames in os.walk(root_str, topdown=True, followlinks=False):
        dirnames[:] = sorted(d for d in dirnames if d != ".git")
        filenames.sort()

        rel_dir = os.path.relpath(dirpath, root_str)
        if rel_dir != ".":
            dtype, st = _lstat_type(dirpath)
            assert st is not None
            snap[rel_dir] = {
                "type": dtype,
                "mode": stat.S_IMODE(st.st_mode),
                "symlink_target": os.readlink(dirpath) if dtype == "symlink" else None,
                "size": None if dtype == "dir" else st.st_size,
                "sha256": None,
            }

        for name in filenames:
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, root_str)
            etype, st = _lstat_type(full)
            assert st is not None
            if etype == "symlink":
                snap[rel] = {
                    "type": "symlink",
                    "mode": None,
                    "symlink_target": os.readlink(full),
                    "size": None,
                    "sha256": None,
                }
            elif etype == "file":
                snap[rel] = {
                    "type": "file",
                    "mode": stat.S_IMODE(st.st_mode),
                    "symlink_target": None,
                    "size": st.st_size,
                    "sha256": _sha256_regular_file_nofollow(full),
                }
            else:
                snap[rel] = {
                    "type": etype,
                    "mode": stat.S_IMODE(st.st_mode),
                    "symlink_target": None,
                    "size": st.st_size,
                    "sha256": None,
                }
    return snap


def _transitive_dependencies(block: str, deps_map: Dict[str, Sequence[str]]) -> Set[str]:
    visited: Set[str] = set()
    stack = list(deps_map.get(block, ()))
    while stack:
        cur = stack.pop()
        if cur not in visited:
            visited.add(cur)
            stack.extend(deps_map.get(cur, ()))
    return visited


def _walk_lstat_descendants(dir_abs: str, fixture_root_real: str) -> List[Tuple[str, str, str]]:
    """Recursively inspect directory descendants via os.lstat without following symlinks.

    Returns sorted list of (rel_path, abs_path, lstat_type).
    """
    results: List[Tuple[str, str, str]] = []
    stack: List[str] = [dir_abs]
    while stack:
        cur_dir = stack.pop()
        try:
            names = sorted(os.listdir(cur_dir))
        except OSError:
            continue
        for name in names:
            child_abs = os.path.join(cur_dir, name)
            child_rel = os.path.relpath(child_abs, fixture_root_real).replace(os.sep, "/")
            ctype, _ = _lstat_type(child_abs)
            results.append((child_rel, child_abs, ctype))
            if ctype == "dir":
                stack.append(child_abs)
    results.sort(key=lambda item: item[0])
    return results


def _preflight_created_directory(
    rel_path: str,
    dest: str,
    root_real: str,
    by_path: Dict[str, Dict[str, Any]],
    selected_by_path: Dict[str, Dict[str, Any]],
    conflicts: List[str],
    errors: List[str],
) -> None:
    """Section 5: Preflight an iteration-created directory scheduled for removal using os.lstat."""
    prefix = rel_path + "/"
    descendants = _walk_lstat_descendants(dest, root_real)
    on_disk_rels: Set[str] = set()

    for desc_rel, desc_abs, desc_type in descendants:
        on_disk_rels.add(desc_rel)
        _, path_err = _validate_manifest_rel_path(desc_rel, root_real)
        if path_err is not None:
            conflicts.append(f"Invalid descendant '{desc_rel}' inside created directory '{rel_path}': {path_err}")
            continue
        if desc_rel not in by_path:
            if desc_type == "symlink":
                conflicts.append(
                    f"Unauthorized unlisted symlink descendant '{desc_rel}' inside iteration-created directory '{rel_path}'"
                )
            else:
                conflicts.append(
                    f"Unlisted descendant '{desc_rel}' inside iteration-created directory '{rel_path}'"
                )
            continue
        if desc_rel not in selected_by_path:
            conflicts.append(
                f"Retained descendant '{desc_rel}' inside iteration-created directory '{rel_path}' scheduled for removal"
            )
            continue
        d_ent = selected_by_path[desc_rel]
        d_created = bool(d_ent.get("created_by_iteration", False))
        d_existed = bool(d_ent.get("existed_before", False))
        if not d_created or d_existed:
            conflicts.append(
                f"Descendant '{desc_rel}' inside iteration-created directory '{rel_path}' is not marked iteration-created for removal"
            )
            continue
        d_exp_type = _normalize_entry_type(d_ent.get("current_type", "file"))
        if d_exp_type not in _VALID_CURRENT_TYPES or d_exp_type == "absent":
            errors.append(f"Invalid current_type {d_exp_type!r} for created descendant '{desc_rel}'")
            continue
        if desc_type != d_exp_type:
            conflicts.append(
                f"Type mismatch on descendant '{desc_rel}' inside created directory '{rel_path}': expected '{d_exp_type}', found '{desc_type}'"
            )
            continue
        if desc_type == "file":
            d_exp_sha = d_ent.get("current_sha256")
            if not isinstance(d_exp_sha, str) or not d_exp_sha:
                errors.append(f"Missing current_sha256 for created descendant file '{desc_rel}'")
                continue
            if _sha256_regular_file_nofollow(desc_abs) != d_exp_sha:
                conflicts.append(
                    f"Modified descendant '{desc_rel}' inside created directory '{rel_path}': sha256 mismatch"
                )
                continue
        elif desc_type == "symlink":
            d_exp_sym = d_ent.get("current_symlink_target")
            if d_exp_sym is not None and os.readlink(desc_abs) != d_exp_sym:
                conflicts.append(
                    f"Modified symlink descendant '{desc_rel}' inside created directory '{rel_path}'"
                )
                continue

    # Check if any manifest entry under rel_path/ was retained or missing from on-disk descendants
    for m_path in sorted(by_path.keys()):
        if not m_path.startswith(prefix):
            continue
        if m_path not in selected_by_path:
            conflicts.append(
                f"Manifest descendant '{m_path}' inside created directory '{rel_path}' is missing from selected rollback plan"
            )
        elif m_path not in on_disk_rels:
            conflicts.append(
                f"Selected descendant '{m_path}' inside created directory '{rel_path}' is absent on disk"
            )


def _preflight_preexisting_directory(
    ent: Dict[str, Any],
    rel_path: str,
    dest: str,
    root_real: str,
    by_path: Dict[str, Dict[str, Any]],
    selected_by_path: Dict[str, Dict[str, Any]],
    conflicts: List[str],
    errors: List[str],
) -> None:
    """Section 6: Preflight a pre-existing directory against baseline and manifest membership."""
    prefix = rel_path + "/"
    descendants = _walk_lstat_descendants(dest, root_real)
    on_disk: Dict[str, Tuple[str, str]] = {
        d_rel: (d_abs, d_type) for d_rel, d_abs, d_type in descendants
    }
    manifest_desc: Dict[str, Dict[str, Any]] = {
        p: e for p, e in by_path.items() if p.startswith(prefix)
    }

    # Check explicit baseline_members / expected_members when supplied on the directory entry
    raw_expected_members = ent.get("baseline_members", ent.get("expected_members"))
    if raw_expected_members is not None:
        if isinstance(raw_expected_members, (list, tuple, set, frozenset)):
            for bm in sorted(str(x) for x in raw_expected_members):
                bm_rel = bm if bm.startswith(prefix) else f"{rel_path}/{bm.lstrip('/')}"
                if bm_rel not in by_path:
                    conflicts.append(
                        f"Expected baseline member '{bm_rel}' of pre-existing directory '{rel_path}' is absent from manifest"
                    )
                elif bm_rel not in on_disk and not bool(by_path[bm_rel].get("deleted_by_iteration", False)):
                    conflicts.append(
                        f"Missing expected baseline member '{bm_rel}' inside pre-existing directory '{rel_path}'"
                    )

    # 1. Detect unlisted / manifest-absent descendants or unexpected symlinks currently on disk
    for desc_rel, (desc_abs, desc_type) in on_disk.items():
        if desc_rel not in manifest_desc:
            if desc_type == "symlink":
                conflicts.append(
                    f"Unexpected unlisted symlink '{desc_rel}' inside pre-existing directory '{rel_path}'"
                )
            else:
                conflicts.append(
                    f"Unlisted or manifest-absent descendant '{desc_rel}' inside pre-existing directory '{rel_path}'"
                )

    # 2. Verify every manifest-declared descendant under rel_path/
    for m_path, m_ent in sorted(manifest_desc.items()):
        m_del = bool(m_ent.get("deleted_by_iteration", False))
        m_created = bool(m_ent.get("created_by_iteration", False))
        m_existed = bool(m_ent.get("existed_before", False))
        m_base_type = _normalize_entry_type(m_ent.get("baseline_type"))
        default_cur = "absent" if m_del else (m_base_type or "file")
        m_exp_cur_type = _normalize_entry_type(m_ent.get("current_type", default_cur))

        if m_exp_cur_type not in _VALID_CURRENT_TYPES:
            errors.append(f"Invalid current_type {m_exp_cur_type!r} for descendant '{m_path}'")
            continue

        if m_exp_cur_type == "absent":
            if m_path in on_disk:
                conflicts.append(
                    f"Descendant '{m_path}' inside pre-existing directory '{rel_path}' expected absent, found '{on_disk[m_path][1]}'"
                )
            if m_del and m_path not in selected_by_path:
                conflicts.append(
                    f"Deleted baseline descendant '{m_path}' inside directory '{rel_path}' is missing from selected rollback plan"
                )
            continue

        if m_path not in on_disk:
            conflicts.append(
                f"Missing expected descendant '{m_path}' inside pre-existing directory '{rel_path}'"
            )
            continue

        d_abs, d_type = on_disk[m_path]
        if d_type != m_exp_cur_type:
            if d_type == "symlink":
                conflicts.append(
                    f"Unexpected symlink on descendant '{m_path}' inside pre-existing directory '{rel_path}' (expected '{m_exp_cur_type}')"
                )
            else:
                conflicts.append(
                    f"Type mismatch on descendant '{m_path}' inside pre-existing directory '{rel_path}': expected '{m_exp_cur_type}', found '{d_type}'"
                )
            continue

        if m_existed and not m_del and m_base_type is not None and d_type != m_base_type:
            conflicts.append(
                f"Type change on descendant '{m_path}' inside pre-existing directory '{rel_path}': baseline '{m_base_type}', found '{d_type}'"
            )
            continue

        if d_type == "file":
            exp_sha = m_ent.get("current_sha256")
            if not isinstance(exp_sha, str) or not exp_sha:
                errors.append(f"Missing current_sha256 for descendant file '{m_path}' inside '{rel_path}'")
                continue
            actual_sha = _sha256_regular_file_nofollow(d_abs)
            if actual_sha != exp_sha:
                conflicts.append(
                    f"Modified descendant '{m_path}' inside pre-existing directory '{rel_path}': expected sha256={exp_sha}, found {actual_sha}"
                )
                continue
            if m_existed and m_path not in selected_by_path:
                base_sha = m_ent.get("baseline_sha256")
                if isinstance(base_sha, str) and base_sha and actual_sha != base_sha:
                    conflicts.append(
                        f"Modified descendant '{m_path}' inside pre-existing directory '{rel_path}' is not selected for restoration"
                    )
                    continue
        elif d_type == "symlink":
            exp_sym = m_ent.get("current_symlink_target")
            if exp_sym is not None and os.readlink(d_abs) != exp_sym:
                conflicts.append(
                    f"Modified symlink target on descendant '{m_path}' inside pre-existing directory '{rel_path}'"
                )
                continue

        if m_created and not m_existed and m_path not in selected_by_path:
            conflicts.append(
                f"Iteration-created descendant '{m_path}' inside pre-existing directory '{rel_path}' is not selected for removal"
            )


def _atomic_restore_regular_file(src_path: str, dst_path: str, baseline_mode: Optional[int]) -> None:
    """Restore a regular file without ever opening or following a symlink at dst_path."""
    parent_dir = os.path.dirname(dst_path)
    os.makedirs(parent_dir, exist_ok=True)
    src_st = os.lstat(src_path)
    if not stat.S_ISREG(src_st.st_mode):
        raise RuntimeError(f"Rollback source is not a regular file: {src_path!r}")

    fd_tmp, tmp_path = tempfile.mkstemp(prefix=".f09ar_rb_", dir=parent_dir)
    try:
        src_fd = os.open(src_path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
        try:
            while True:
                chunk = os.read(src_fd, 65536)
                if not chunk:
                    break
                os.write(fd_tmp, chunk)
        finally:
            os.close(src_fd)
        os.fsync(fd_tmp)
        os.close(fd_tmp)
        fd_tmp = -1

        mode_to_set = baseline_mode if baseline_mode is not None else stat.S_IMODE(src_st.st_mode)
        os.chmod(tmp_path, mode_to_set)
        os.utime(tmp_path, ns=(src_st.st_atime_ns, src_st.st_mtime_ns))
        os.replace(tmp_path, dst_path)
    except Exception:
        if fd_tmp >= 0:
            try:
                os.close(fd_tmp)
            except OSError:
                pass
        try:
            if os.path.lexists(tmp_path):
                os.unlink(tmp_path)
        except OSError:
            pass
        raise


def execute_fixture_rollback(
    fixture_root: Path | str,
    manifest_entries: Sequence[Dict[str, Any]],
    *,
    requested_paths: Optional[Iterable[str]] = None,
    revert_blocks: Optional[Iterable[str]] = None,
    block_dependencies: Optional[Dict[str, Sequence[str]]] = None,
) -> RollbackResult:
    """Execute conflict-aware, symlink-safe rollback strictly inside fixture_root.

    Performs full two-phase validation BEFORE mutating any path on disk.
    Any validation failure, conflict, type mismatch, protected path, manifest-absent
    path, omitted iteration-created ancestor, or partial-rollback dependency violation
    returns STATUS_BLOCKED with is_partial=False, operations_applied=[], and zero writes.
    Phase-2 failures return STATUS_FAILED (before any mutation) or STATUS_FAILED_PARTIAL
    (after at least one mutation).
    """
    root_real, root_err = _validate_fixture_root(fixture_root)
    if root_err is not None or root_real is None:
        msg = root_err or "Invalid fixture root"
        return RollbackResult(
            status=STATUS_BLOCKED,
            is_partial=False,
            operations_applied=[],
            errors=[msg],
            bounded_message=_sanitize_bounded_message(msg),
        )

    if not isinstance(manifest_entries, (list, tuple)) or not manifest_entries:
        msg = "Authoritative manifest is empty"
        return RollbackResult(
            status=STATUS_BLOCKED,
            is_partial=False,
            operations_applied=[],
            errors=[msg],
            bounded_message=msg,
        )

    by_path: Dict[str, Dict[str, Any]] = {}
    all_blocks: Set[str] = set()
    for ent in manifest_entries:
        if not isinstance(ent, dict):
            msg = "Manifest entry must be a dict"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=msg,
            )
        p = ent.get("path")
        if not isinstance(p, str):
            msg = f"Invalid manifest entry path: {p!r}"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=_sanitize_bounded_message(msg),
            )
        if p in by_path:
            msg = f"Duplicate manifest path: {p!r}"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=_sanitize_bounded_message(msg),
            )
        blk = ent.get("implementation_block")
        if not isinstance(blk, str) or not blk.strip():
            msg = f"Manifest entry '{p}' missing implementation_block"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=_sanitize_bounded_message(msg),
            )
        by_path[p] = ent
        all_blocks.add(blk)

    # Check requested_paths are all authorized by the manifest
    selected_entries: List[Dict[str, Any]]
    retained_entries: List[Dict[str, Any]]
    explicit_block_partial = False
    if requested_paths is not None:
        req_list = list(requested_paths)
        if not req_list:
            msg = "requested_paths cannot be empty"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=msg,
            )
        for rp in req_list:
            if rp not in by_path:
                msg = f"Path {rp!r} is absent from authoritative rollback manifest"
                return RollbackResult(
                    status=STATUS_BLOCKED,
                    is_partial=False,
                    operations_applied=[],
                    errors=[msg],
                    bounded_message=_sanitize_bounded_message(msg),
                )
        selected_entries = [by_path[rp] for rp in req_list]
        selected_path_set = {e["path"] for e in selected_entries}
        retained_entries = [e for e in manifest_entries if e["path"] not in selected_path_set]
        selected_blocks = {e["implementation_block"] for e in selected_entries}
        retained_blocks = {e["implementation_block"] for e in retained_entries}
    elif revert_blocks is not None:
        req_blocks = set(revert_blocks)
        if not req_blocks:
            msg = "revert_blocks cannot be empty"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=msg,
            )
        unknown_blocks = sorted(req_blocks - all_blocks)
        if unknown_blocks:
            msg = f"Unknown rollback block(s): {unknown_blocks}"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                operations_applied=[],
                errors=[msg],
                bounded_message=_sanitize_bounded_message(msg),
            )
        selected_blocks = req_blocks
        retained_blocks = all_blocks - selected_blocks
        selected_entries = [e for e in manifest_entries if e["implementation_block"] in selected_blocks]
        retained_entries = [e for e in manifest_entries if e["implementation_block"] in retained_blocks]
        explicit_block_partial = any(
            not (
                bool(e.get("existed_before", False))
                and not bool(e.get("created_by_iteration", False))
                and _normalize_entry_type(e.get("baseline_type")) == "dir"
            )
            for e in retained_entries
        )
    else:
        selected_blocks = set(all_blocks)
        retained_blocks = set()
        selected_entries = list(manifest_entries)
        retained_entries = []

    # Partial rollback dependency & coherence validation
    deps_map = block_dependencies or {}
    if retained_blocks:
        dep_errors: List[str] = []
        for ret_blk in sorted(retained_blocks):
            trans_deps = _transitive_dependencies(ret_blk, deps_map)
            violated = sorted(trans_deps & selected_blocks)
            if violated:
                dep_errors.append(
                    f"Partial rollback dependency violation: retained block '{ret_blk}' depends on reverted block(s) {violated}"
                )
        if dep_errors:
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                reverted_blocks=[],
                retained_blocks=sorted(retained_blocks),
                errors=dep_errors,
                operations_applied=[],
                bounded_message=_sanitize_bounded_message(dep_errors[0]),
            )

    # Phase 1: Validate EVERY selected entry (paths, created-ancestor selection, types, hashes, rollback sources, and directory descendants) with zero disk writes
    selected_by_path: Dict[str, Dict[str, Any]] = {e["path"]: e for e in selected_entries}
    planned_ops_list: List[Tuple[str, Dict[str, Any], str, str, Optional[int]]] = []
    conflicts: List[str] = []
    errors: List[str] = []

    for ent in selected_entries:
        rel_path = ent["path"]
        dest, path_err = _validate_manifest_rel_path(rel_path, root_real)
        if path_err is not None or dest is None:
            errors.append(path_err or f"Invalid path {rel_path!r}")
            continue

        # Transitive created-ancestor check: every ancestor with created_by_iteration=True and existed_before=False must also be selected
        rel_parts = rel_path.split("/")
        for anc_idx in range(1, len(rel_parts)):
            anc_rel = "/".join(rel_parts[:anc_idx])
            anc_ent = by_path.get(anc_rel)
            if anc_ent is not None:
                anc_created = bool(anc_ent.get("created_by_iteration", False))
                anc_existed = bool(anc_ent.get("existed_before", False))
                if anc_created and not anc_existed and anc_rel not in selected_by_path:
                    conflicts.append(
                        f"Selected path '{rel_path}' has iteration-created ancestor '{anc_rel}' omitted from rollback selection"
                    )

        existed_before = bool(ent.get("existed_before"))
        created_by_iter = bool(ent.get("created_by_iteration", False))
        deleted_by_iter = bool(ent.get("deleted_by_iteration", False))
        actual_type, _ = _lstat_type(dest)

        if created_by_iter and not existed_before:
            # Must remove ONLY when current type and SHA-256/descendants match manifest iteration-created record
            expected_cur_type = _normalize_entry_type(ent.get("current_type", "file"))
            if expected_cur_type not in _VALID_CURRENT_TYPES or expected_cur_type == "absent":
                errors.append(f"Invalid current_type {expected_cur_type!r} for created entry '{rel_path}'")
                continue
            if actual_type != expected_cur_type:
                conflicts.append(
                    f"Type mismatch for iteration-created '{rel_path}': expected '{expected_cur_type}', found '{actual_type}'"
                )
                continue
            if actual_type == "file":
                expected_cur_sha = ent.get("current_sha256")
                if not isinstance(expected_cur_sha, str) or not expected_cur_sha:
                    errors.append(f"Missing current_sha256 for iteration-created file '{rel_path}'")
                    continue
                actual_sha = _sha256_regular_file_nofollow(dest)
                if actual_sha != expected_cur_sha:
                    conflicts.append(
                        f"Concurrent edit detected on iteration-created file '{rel_path}': expected sha256={expected_cur_sha}, found {actual_sha}"
                    )
                    continue
            elif actual_type == "symlink":
                expected_sym = ent.get("current_symlink_target")
                if expected_sym is not None and os.readlink(dest) != expected_sym:
                    conflicts.append(
                        f"Symlink target changed on iteration-created '{rel_path}'"
                    )
                    continue
            elif actual_type == "dir":
                _preflight_created_directory(
                    rel_path,
                    dest,
                    root_real,
                    by_path,
                    selected_by_path,
                    conflicts,
                    errors,
                )
            planned_ops_list.append(("remove", ent, dest, actual_type, None))
            continue

        if existed_before:
            baseline_type = _normalize_entry_type(ent.get("baseline_type"))
            if baseline_type not in _VALID_BASELINE_TYPES:
                errors.append(f"Invalid baseline_type {ent.get('baseline_type')!r} for '{rel_path}'")
                continue

            default_cur_type = "absent" if deleted_by_iter else baseline_type
            expected_cur_type = _normalize_entry_type(ent.get("current_type", default_cur_type))
            if expected_cur_type not in _VALID_CURRENT_TYPES:
                errors.append(f"Invalid current_type {ent.get('current_type')!r} for '{rel_path}'")
                continue

            if actual_type != expected_cur_type:
                conflicts.append(
                    f"Path-type mismatch for '{rel_path}': expected current type '{expected_cur_type}', found '{actual_type}'"
                )
                continue

            # Never silently replace one existing type with a different baseline type
            if actual_type != "absent" and actual_type != baseline_type:
                conflicts.append(
                    f"Path-type mismatch for '{rel_path}': cannot replace current '{actual_type}' with baseline '{baseline_type}'"
                )
                continue

            # Conflict check on currently existing object
            if actual_type == "file":
                expected_cur_sha = ent.get("current_sha256")
                if not isinstance(expected_cur_sha, str) or not expected_cur_sha:
                    errors.append(f"Missing current_sha256 for pre-existing file '{rel_path}'")
                    continue
                actual_sha = _sha256_regular_file_nofollow(dest)
                if actual_sha != expected_cur_sha:
                    conflicts.append(
                        f"Concurrent modification conflict on '{rel_path}': expected current_sha256={expected_cur_sha}, found {actual_sha}"
                    )
                    continue
            elif actual_type == "symlink":
                expected_cur_sym = ent.get("current_symlink_target")
                if expected_cur_sym is not None and os.readlink(dest) != expected_cur_sym:
                    conflicts.append(
                        f"Concurrent symlink modification on '{rel_path}': expected target {expected_cur_sym!r}, found {os.readlink(dest)!r}"
                    )
                    continue
            elif actual_type == "dir":
                _preflight_preexisting_directory(
                    ent,
                    rel_path,
                    dest,
                    root_real,
                    by_path,
                    selected_by_path,
                    conflicts,
                    errors,
                )

            # Validate baseline restoration source & mode
            try:
                parsed_mode = _parse_mode(ent.get("baseline_mode"))
            except ValueError as exc:
                errors.append(str(exc))
                continue

            if baseline_type == "file":
                src = ent.get("rollback_source")
                expected_base_sha = ent.get("baseline_sha256")
                if not isinstance(src, str) or not src:
                    errors.append(f"Missing rollback_source for baseline file '{rel_path}'")
                    continue
                src_type, _ = _lstat_type(src)
                if src_type != "file":
                    errors.append(f"Rollback source for '{rel_path}' must be a regular file, got '{src_type}': {src!r}")
                    continue
                if not isinstance(expected_base_sha, str) or not expected_base_sha:
                    errors.append(f"Missing baseline_sha256 for '{rel_path}'")
                    continue
                if _sha256_regular_file_nofollow(src) != expected_base_sha:
                    errors.append(f"Baseline rollback source hash mismatch for '{rel_path}' ({src!r})")
                    continue
                planned_ops_list.append(("restore_file", ent, dest, actual_type, parsed_mode))
            elif baseline_type == "symlink":
                sym_target = ent.get("baseline_symlink_target")
                if not isinstance(sym_target, str) or not sym_target or "\x00" in sym_target:
                    errors.append(f"Invalid baseline_symlink_target for '{rel_path}': {sym_target!r}")
                    continue
                planned_ops_list.append(("restore_symlink", ent, dest, actual_type, None))
            elif baseline_type == "dir":
                planned_ops_list.append(("restore_dir", ent, dest, actual_type, parsed_mode))
        else:
            errors.append(
                f"Manifest entry '{rel_path}' has existed_before=False and created_by_iteration=False (unauthorized action)"
            )

    if conflicts or errors:
        preserved = [e["path"] for e in selected_entries]
        first_msg = conflicts[0] if conflicts else errors[0]
        return RollbackResult(
            status=STATUS_BLOCKED,
            is_partial=False,
            reverted_blocks=[],
            retained_blocks=sorted(all_blocks),
            paths_preserved=preserved,
            conflicts=conflicts,
            errors=errors,
            operations_applied=[],
            bounded_message=_sanitize_bounded_message(first_msg),
        )

    # Also verify retained entries are coherent before executing partial rollback
    for ret_ent in retained_entries:
        ret_path = ret_ent["path"]
        ret_dest, ret_err = _validate_manifest_rel_path(ret_path, root_real)
        if ret_err is not None or ret_dest is None:
            msg = f"Retained entry validation failed: {ret_err}"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                retained_blocks=sorted(all_blocks),
                errors=[msg],
                operations_applied=[],
                bounded_message=_sanitize_bounded_message(msg),
            )
        ret_actual_type, _ = _lstat_type(ret_dest)
        ret_exp_type = _normalize_entry_type(
            ret_ent.get(
                "current_type",
                "absent" if ret_ent.get("deleted_by_iteration") else ret_ent.get("baseline_type", "file"),
            )
        )
        if ret_actual_type != ret_exp_type:
            msg = f"Retained entry '{ret_path}' incoherent before partial rollback: expected '{ret_exp_type}', found '{ret_actual_type}'"
            return RollbackResult(
                status=STATUS_BLOCKED,
                is_partial=False,
                retained_blocks=sorted(all_blocks),
                conflicts=[msg],
                operations_applied=[],
                bounded_message=_sanitize_bounded_message(msg),
            )

    # Freeze immutable ordered operation tuple before Phase 2 begins
    dir_ops = sorted(
        (op for op in planned_ops_list if op[0] == "restore_dir"),
        key=lambda op: (op[1]["path"].count("/"), op[1]["path"]),
    )
    file_sym_ops = [op for op in planned_ops_list if op[0] in {"restore_file", "restore_symlink"}]
    rem_ops = sorted(
        (op for op in planned_ops_list if op[0] == "remove"),
        key=lambda op: (op[1]["path"].count("/"), len(op[1]["path"]), op[1]["path"]),
        reverse=True,
    )
    immutable_ops: Tuple[Tuple[str, Dict[str, Any], str, str, Optional[int]], ...] = tuple(
        dir_ops + file_sym_ops + rem_ops
    )

    # Phase 2: Execute prevalidated immutable rollback operations
    paths_restored: List[str] = []
    paths_removed: List[str] = []
    paths_preserved: List[str] = [e["path"] for e in retained_entries]
    operations_applied: List[str] = []
    cur_op_name: str = "phase2_init"
    cur_rel_path: str = immutable_ops[0][1]["path"] if immutable_ops else ""

    try:
        for op_kind, ent, dest, actual_type, parsed_mode in immutable_ops:
            rel_path = ent["path"]
            cur_rel_path = rel_path
            if op_kind == "restore_dir":
                cur_op_name = "restore_dir"
                if actual_type == "absent":
                    os.makedirs(dest, exist_ok=True)
                    if parsed_mode is not None:
                        try:
                            os.chmod(dest, parsed_mode)
                        except Exception:
                            operations_applied.append(f"makedirs:{rel_path}")
                            paths_restored.append(rel_path)
                            raise
                elif parsed_mode is not None:
                    os.chmod(dest, parsed_mode)
                paths_restored.append(rel_path)
                operations_applied.append(f"restore_dir:{rel_path}")
            elif op_kind == "restore_file":
                cur_op_name = "atomic_replace"
                _atomic_restore_regular_file(ent["rollback_source"], dest, parsed_mode)
                paths_restored.append(rel_path)
                operations_applied.append(f"atomic_replace:{rel_path}")
            elif op_kind == "restore_symlink":
                cur_op_name = "restore_symlink"
                os.makedirs(os.path.dirname(dest), exist_ok=True)
                if actual_type == "symlink":
                    cur_op_name = "unlink"
                    os.unlink(dest)
                    cur_op_name = "symlink"
                    try:
                        os.symlink(ent["baseline_symlink_target"], dest)
                    except Exception:
                        operations_applied.append(f"unlink:{rel_path}")
                        raise
                else:
                    cur_op_name = "symlink"
                    os.symlink(ent["baseline_symlink_target"], dest)
                paths_restored.append(rel_path)
                operations_applied.append(f"restore_symlink:{rel_path}")
            elif op_kind == "remove":
                if actual_type in {"file", "symlink"}:
                    cur_op_name = "unlink"
                    os.unlink(dest)
                    paths_removed.append(rel_path)
                    operations_applied.append(f"unlink:{rel_path}")
                elif actual_type == "dir":
                    cur_op_name = "rmdir"
                    os.rmdir(dest)
                    paths_removed.append(rel_path)
                    operations_applied.append(f"rmdir:{rel_path}")
    except Exception as exc:
        has_mutations = len(operations_applied) > 0
        fail_status = STATUS_FAILED_PARTIAL if has_mutations else STATUS_FAILED
        exc_cls = type(exc).__name__
        b_msg = _sanitize_bounded_message(
            f"Unexpected Phase 2 filesystem error on '{cur_rel_path}' ({cur_op_name}): {exc_cls}: {exc}"
        )
        errors.append(b_msg)
        return RollbackResult(
            status=fail_status,
            is_partial=has_mutations,
            reverted_blocks=[],
            retained_blocks=sorted(all_blocks),
            paths_restored=paths_restored,
            paths_removed=paths_removed,
            paths_preserved=paths_preserved,
            conflicts=conflicts,
            errors=errors,
            operations_applied=list(operations_applied),
            failed_operation=cur_op_name,
            failed_path=cur_rel_path,
            exception_class=exc_cls,
            bounded_message=b_msg,
        )

    final_status = STATUS_NOT_COMPLETE if explicit_block_partial else STATUS_COMPLETE
    return RollbackResult(
        status=final_status,
        is_partial=explicit_block_partial,
        reverted_blocks=sorted(selected_blocks),
        retained_blocks=sorted(retained_blocks),
        paths_restored=paths_restored,
        paths_removed=paths_removed,
        paths_preserved=paths_preserved,
        operations_applied=operations_applied,
    )
