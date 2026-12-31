"""Run the two-round and many-block checks offline in a temporary directory."""
from pathlib import Path
import csv, hashlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent

def main():
    if not __debug__: raise SystemExit("keep Python assertions enabled")
    for entry in (root/'SHA256SUMS.txt').read_text('utf-8').splitlines():
        h,n=entry.split('  ',1)
        assert Path(n).name==n and hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    print('Manifest OK')
    tasks=['verify_capacity_exceptions.py','verify_capacity_two.py',
           'verify_capacity_many.py --selftest','verify_capacity_distribution.py',
           'verify_capacity_108.py','verify_capacity_mixed.py','verify_capacity_57.py',
           'verify_capacity_57_grid.py','test_two_html.py']
    with tempfile.TemporaryDirectory() as folder:
        def run(task):
            f,*args=task.split()
            proc=subprocess.run([sys.executable,'-B','-X','utf8',str(root/f),*args],cwd=folder,
                    capture_output=True,text=True,encoding='utf8')
            if proc.returncode: raise RuntimeError((task,proc.stdout,proc.stderr))
            return proc.stdout.strip()
        with ThreadPoolExecutor(max_workers=3) as pool:
            for item,out in zip(tasks,pool.map(run,tasks)):
                print(item,out,sep='\n')
    print('PASS: two-round certificates, four mixed families, bounds, distribution and web demo')

if __name__=='__main__':main()
