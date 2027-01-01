"""Local execution only. This script creates restricted temporary files in ../private."""
import subprocess
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
for args in [('enroll', 'sql'), ('enroll', 'py'),('labels','sql'),('labels','py'),
             ('charts','sql'),('charts','py'),('records','sql'),('records','py'),
             ('context','sql'),('context','py'),('infusions','sql'),('infusions','py'),
             ('extra','sql'),('extra','py'),('verify',),('summary',)]:
    child=subprocess.run([sys.executable,'-B',str(here/(args[0]+'.py')),*args[1:]])
    if child.returncode:sys.exit(child.returncode)
