#!/usr/bin/env python3
"""Provenance helpers for hash-locked pipeline outputs.

The important property implemented here is not a decorative checksum: each
analysis output records the exact byte identity of the script and every input
file used to produce it.  The ephemeris comparison manifest then records the
byte identity of the output itself, so manuscript-facing values can be tested
against one immutable numerical chain instead of retyped or stale numbers.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable


def sha256_file(path: Path) -> str:
    """Return the full SHA-256 hex digest of *path*."""
    path = Path(path)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_record(path: Path, root: Path, role: str | None = None) -> dict:
    """Return a reproducibility record for one file."""
    path = Path(path)
    root = Path(root)
    if not path.is_file():
        raise FileNotFoundError(f"Provenance input missing: {path}")
    try:
        rel = str(path.relative_to(root))
    except ValueError:
        rel = str(path)
    record = {
        "path": rel,
        "sha256": sha256_file(path),
        "bytes": path.stat().st_size,
    }
    if role is not None:
        record["role"] = role
    return record


def provenance_block(
    *,
    root: Path,
    script_path: Path,
    inputs: Iterable[tuple[Path, str]],
    estimand: str,
    limitations: str,
) -> dict:
    """Build the standard provenance block embedded in a step output."""
    return {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "script": file_record(script_path, root, role="analysis script"),
        "inputs": [file_record(path, root, role=role) for path, role in inputs],
        "estimand": estimand,
        "limitations": limitations,
    }


def write_json(path: Path, payload: dict) -> None:
    """Write canonical UTF-8 JSON used by the pipeline outputs."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
