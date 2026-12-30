"""Deterministic SHA-256 manifest builder and verifier for PC-1598."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Dict

from common import ROOT, refuse_optimized_python, write_json_canonical

EXCLUDE_NAMES = {"manifest.json"}
EXCLUDE_DIRS = {".git", "__pycache__"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files() -> Dict[str, Dict[str, object]]:
    out: Dict[str, Dict[str, object]] = {}
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if p.name in EXCLUDE_NAMES or p.suffix in (".pyc", ".pyo"):
            continue
        out[rel.as_posix()] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }
    return out


def verify_manifest(manifest_path: Path) -> None:
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = data["files"]
    actual = collect_files()
    assert set(files.keys()) == set(actual.keys()), (
        f"file set mismatch: missing={sorted(set(actual)-set(files))}, "
        f"extra={sorted(set(files)-set(actual))}"
    )
    for k, expected in sorted(files.items()):
        got = actual[k]
        assert expected["bytes"] == got["bytes"], f"byte mismatch: {k}"
        assert expected["sha256"] == got["sha256"], f"sha256 mismatch: {k}"
    print(f"MANIFEST OK: {len(files)} files verified")


def main() -> None:
    refuse_optimized_python()
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", type=str, default=None)
    args = ap.parse_args()
    if args.verify is not None:
        verify_manifest(Path(args.verify))
    else:
        files = collect_files()
        write_json_canonical(
            ROOT / "manifest.json",
            {"schema": "pc-1598-manifest/1", "file_count": len(files), "files": files},
        )
        print(f"MANIFEST WRITTEN: {len(files)} files")


if __name__ == "__main__":
    main()
