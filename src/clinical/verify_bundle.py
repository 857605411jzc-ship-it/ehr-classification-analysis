"""Inventory-only verifier. Reading and hashing are the only operations here."""
from pathlib import Path
import re,hashlib,csv
here=Path(__file__).resolve().parent
EXTERNAL='analysis/sources/outputevents_to_loinc.csv'
MAP_SHA='e46a7b0e1ef4debcbd283d0c0fa8a698e761b36bd710eb69be3f1a1eed7ec103'
def verify():
 expected={}
 for line in (here/'SHA256SUMS').read_text(encoding='utf8').splitlines():
  digest,key=line.split('  ',1)
  p=here/key
  if key in expected or not re.fullmatch('[a-f0-9]{64}',digest) or p.is_symlink() or not p.resolve().is_relative_to(here)or not p.is_file():raise RuntimeError('Manifest or file error')
  if hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise RuntimeError('Checksum mismatch for '+key)
  expected[key]=digest
 return expected
