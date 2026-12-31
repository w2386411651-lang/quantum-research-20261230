"""Run the batch conjugation checks offline using exact arithmetic."""
from pathlib import Path
import os, hashlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent

def main():
    if not __debug__: raise SystemExit("keep Python assertions enabled")
    for entry in (root/'SHA256SUMS.txt').read_text('utf-8').splitlines():
        h,n=entry.split('  ',1)
        assert Path(n).name==n and hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    for key in ('mixed_pair','pair_record'):
        subprocess.run([sys.executable,'-B','-X','utf8',str(root/('verify_'+key+'.py'))], check=True)
    print("PASS: manifest and two supplementary checks")
if __name__=='__main__':main()
