#!/usr/bin/env python3
"""Generate deterministic manifest.json (sorted relative paths, SHA-256)
for all tracked repository artifacts excluding manifest.json and .git/.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_entries(root: Path):
    entries = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        rel_dir = Path(dirpath).relative_to(root)
        for fname in sorted(filenames):
            if rel_dir == Path(".") and fname in EXCLUDE_FILES:
                continue
            if fname.endswith(".pyc"):
                raise RuntimeError(f"Refusing to include bytecode file: {fname}")
            full = Path(dirpath) / fname
            rel = full.relative_to(root).as_posix()
            entries.append({
                "path": rel,
                "sha256": sha256_file(full),
                "size_bytes": full.stat().st_size,
            })
    entries.sort(key=lambda e: e["path"])
    return entries


def main():
    check_mode = "--check" in sys.argv[1:]
    entries = collect_entries(ROOT)
    payload = {
        "schema": "pc-manifest/1",
        "problem": "PC-2166",
        "file_count": len(entries),
        "files": entries,
    }
    text = json.dumps(payload, sort_keys=True, indent=2) + "\n"
    mpath = ROOT / "manifest.json"
    if check_mode:
        if not mpath.exists():
            sys.stderr.write("MANIFEST CHECK FAIL: manifest.json missing.\n")
            sys.exit(1)
        cur = mpath.read_text(encoding="utf-8")
        if cur != text:
            sys.stderr.write("MANIFEST CHECK FAIL: manifest.json mismatch.\n")
            sys.exit(1)
        print(f"MANIFEST OK: {len(entries)} files verified.")
    else:
        mpath.write_text(text, encoding="utf-8")
        print(f"MANIFEST WROTE: {len(entries)} files -> manifest.json")


if __name__ == "__main__":
    main()
