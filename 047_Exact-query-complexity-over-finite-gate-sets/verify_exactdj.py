"""Verify the archived checks next to this file. Python 3.11+, standard library."""
from pathlib import Path
import hashlib,sys,subprocess
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Leave assertions enabled.')
for line in (root/'SHA256SUMS.txt').read_text('utf8').splitlines():
    h,n=line.split('  ',1)
    if Path(n).name!=n or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h:
        raise ValueError(n)
for name in ('length','thirty','quarter','oracle','html'):
    tail=['--require-node'] if name=='html' and '--require-node' in sys.argv else []
    subprocess.run([sys.executable,'-B','-X','utf8',str(root/('verify_alignment_'+name+'.py')),*tail],check=True)
print('PASS: file integrity and finite checks. General statements require proof review.')
