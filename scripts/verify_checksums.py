#!/usr/bin/env python3
"""Generate or verify SHA256SUMS.txt across the reproducibility package."""
import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "SHA256SUMS.txt"

INCLUDE_DIRS = ["src", "scripts", "data/raw", "data/processed", "docs"]
INCLUDE_FILES = [
    "figures/FigS4_cluster_snapshots_3D.png",
    "requirements.txt",
    "CITATION.cff",
    ".zenodo.json",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files():
    paths = []
    for d in INCLUDE_DIRS:
        base = ROOT / d
        if base.exists():
            for p in sorted(base.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts:
                    paths.append(p)
    for rel in INCLUDE_FILES:
        p = ROOT / rel
        if p.is_file():
            paths.append(p)
    return sorted(set(paths), key=lambda x: x.relative_to(ROOT).as_posix())


def write_manifest():
    files = collect_files()
    lines = [f"{sha256_file(p)}  {p.relative_to(ROOT).as_posix()}" for p in files]
    MANIFEST.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote {len(lines)} SHA-256 checksums to {MANIFEST.name}")


def verify_manifest():
    if not MANIFEST.is_file():
        raise FileNotFoundError(f"Missing {MANIFEST}")
    lines = [l.strip() for l in MANIFEST.read_text(encoding="utf-8").splitlines() if l.strip()]
    checked = 0
    for line in lines:
        expected, rel = line.split("  ", 1)
        target = ROOT / rel
        if not target.is_file():
            raise FileNotFoundError(f"Missing file listed in SHA256SUMS.txt: {rel}")
        actual = sha256_file(target)
        if actual != expected:
            raise AssertionError(f"Checksum mismatch for {rel}: expected {expected}, got {actual}")
        checked += 1
    print(f"SHA-256 verification PASSED: {checked}/{checked} files verified cleanly.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="Regenerate SHA256SUMS.txt")
    args = ap.parse_args()
    if args.write:
        write_manifest()
    else:
        verify_manifest()
