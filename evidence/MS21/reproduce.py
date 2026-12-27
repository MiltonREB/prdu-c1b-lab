#!/usr/bin/env python3
"""Fully offline replay of the immutable MS21 Zenodo release."""
from pathlib import Path, PurePosixPath
from hashlib import sha256
import argparse, subprocess, sys, tempfile, zipfile

ROOT = Path(__file__).resolve().parent
EXPECTED = "5c76060d178b5a7cb00a39d0e3dd0f52f8ba50be3db4c85f40cfcfc7c6a47ccf"
ARCHIVE = "C1b_MEB2026_MS21_RELEASE.zip"
PREFIX = "C1b_MEB2026_MS21/"
FILES = {"LICENSE-Majchrzak.txt", "LICENSE-upper.txt", "LICENSE-verifiers.txt",
         "MS21_note.pdf", "MS21_note.tex", "README.md", "SHA256SUMS",
         "certificate.json", "profile.cpp", "replay.log", "replay.py",
         "verify_ntt64.cpp", "witness.bin"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / ARCHIVE,
                        help="alternate copy of the identical Zenodo ZIP")
    args = parser.parse_args()
    data = args.archive.read_bytes()
    if sha256(data).hexdigest() != EXPECTED:
        raise SystemExit("FAIL: release SHA-256 mismatch")
    print("Release SHA-256 PASS", flush=True)
    with tempfile.TemporaryDirectory(prefix="ms21-") as tmp:
        dst = Path(tmp)
        with zipfile.ZipFile(args.archive) as z:
            names = [item.filename for item in z.infolist() if not item.is_dir()]
            expected_names = {PREFIX + name for name in FILES}
            if set(names) != expected_names or len(names) != len(expected_names):
                raise SystemExit("FAIL: unexpected or duplicate archive entries")
            if any(PurePosixPath(name).is_absolute() or ".." in PurePosixPath(name).parts
                   for name in names):
                raise SystemExit("FAIL: unsafe archive path")
            for name in sorted(FILES):
                (dst / name).write_bytes(z.read(PREFIX + name))
        subprocess.run([sys.executable, str(dst / "replay.py")], check=True, cwd=dst)
    print("MS21 OFFLINE REPRODUCTION PASS", flush=True)

if __name__ == "__main__":
    main()
