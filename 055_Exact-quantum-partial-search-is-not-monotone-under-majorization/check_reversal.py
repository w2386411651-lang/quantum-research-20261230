"""Offline certificate verification for the majorization reversal."""
import hashlib,sys,subprocess
from pathlib import Path
if not __debug__:raise SystemExit("Enable assertions.")
root=Path(__file__).resolve().parent
for line in (root/'SHA256SUMS.txt').read_text('utf8').splitlines():
    h,n=line.split("  ",1)
    assert Path(n).name==n and hashlib.sha256((root/n).read_bytes()).hexdigest()==h
for name in ['counterexample','address','first','38','finite','audit']:
    script=root/('verify_angle_'+name+'.py')
    print("Running",script.name,flush=True)
    subprocess.run([sys.executable,'-B',str(script)],check=True,cwd=root)
print("PASS: verified the reversal and complete coverage through N=38.")
