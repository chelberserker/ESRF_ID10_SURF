"""
Shared safety, path handling, and input-parsing utilities for ESRF_ID10_SURF.
"""

import os
import re
from pathlib import Path
from typing import Any, List, Union

import numpy as np

_SAFE_FILENAME_RE = re.compile(r"[^A-Za-z0-9._-]+")
_COLLAPSE_UNDERSCORES_RE = re.compile(r"_+")

MAX_SCAN_COUNT = 10_000


def decode_h5_string(value: Any) -> str:
    """Safely decode a string/bytes scalar read from an HDF5 dataset."""
    if value is None:
        return ""
    if isinstance(value, np.ndarray):
        if value.ndim == 0:
            value = value.item()
        elif value.size == 1:
            value = value.reshape(()).item()
    if isinstance(value, (bytes, np.bytes_)):
        return value.decode("utf-8", errors="replace")
    return str(value)


def sanitize_filename_component(value: Any, default: str = "unknown") -> str:
    """
    Sanitize an untrusted string (e.g., HDF5 sample_name or user prefix) so it
    can be safely embedded in a single path component without directory traversal.
    """
    raw = decode_h5_string(value).strip()
    if not raw:
        return default
    cleaned = _SAFE_FILENAME_RE.sub("_", raw)
    cleaned = _COLLAPSE_UNDERSCORES_RE.sub("_", cleaned).strip("._")
    if not cleaned:
        return default
    return cleaned


def safe_join(base_dir: Union[str, os.PathLike], *parts: str) -> str:
    """
    Join path components under ``base_dir`` and ensure the resolved target
    remains within ``base_dir`` (preventing path traversal).
    """
    base = Path(base_dir).resolve()
    target = base.joinpath(*parts).resolve()
    try:
        common = os.path.commonpath([str(base), str(target)])
    except ValueError as exc:
        raise ValueError(f"Unsafe output path outside saving directory: {target}") from exc
    if common != str(base):
        raise ValueError(f"Unsafe output path outside saving directory: {target}")
    return str(target)


def format_scans_for_filename(scans: Any) -> str:
    """Sanitize scan identifier array/list for safe inclusion in a filename."""
    return sanitize_filename_component(str(scans), default="scans")


def parse_scans(scan_str: str, max_scans: int = MAX_SCAN_COUNT) -> List[int]:
    """
    Parse a comma-separated string of scan numbers and inclusive ranges
    (e.g. ``"1, 3-5, 8"``) into a list of non-negative integers.

    Raises:
        ValueError: If syntax is invalid, range is reversed/negative, or the
            expanded scan count exceeds ``max_scans``.
    """
    if scan_str is None:
        raise ValueError("Scan string cannot be None.")
    text = str(scan_str).strip()
    if not text:
        return []

    scans: List[int] = []
    for raw_part in text.split(","):
        part = raw_part.strip()
        if not part:
            raise ValueError(f"Empty scan entry in '{scan_str}'.")
        if "-" in part:
            bounds = part.split("-")
            if len(bounds) != 2 or not bounds[0].strip() or not bounds[1].strip():
                raise ValueError(f"Invalid scan range '{part}'.")
            start = int(bounds[0].strip())
            end = int(bounds[1].strip())
            if start < 0 or end < 0:
                raise ValueError(f"Scan numbers must be non-negative: '{part}'.")
            if end < start:
                raise ValueError(f"Reversed scan range '{part}': start > end.")
            count = end - start + 1
            if len(scans) + count > max_scans:
                raise ValueError(
                    f"Scan range '{part}' exceeds maximum allowed scans ({max_scans})."
                )
            scans.extend(range(start, end + 1))
        else:
            val = int(part)
            if val < 0:
                raise ValueError(f"Scan numbers must be non-negative: '{part}'.")
            if len(scans) + 1 > max_scans:
                raise ValueError(f"Too many scans specified (limit: {max_scans}).")
            scans.append(val)
    return scans
