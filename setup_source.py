"""Verify and extract the source tree."""

from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

root = Path(__file__).resolve().parent
archive = root / "src.zip"
expected = "13eb0e634a01aa5acca78463f4303f3ea3ac5c8054b7e274f7a9bb0d71710f81"

if sha256(archive.read_bytes()).hexdigest() != expected:
    raise SystemExit("Checksum mismatch")
if (root / "src").exists():
    raise SystemExit("Source directory already exists")

with ZipFile(archive) as files:
    for item in files.namelist():
        if not (root / item).resolve().is_relative_to(root / "src"):
            raise SystemExit("Invalid archive path")
    files.extractall(root)
print("Source verified.")
