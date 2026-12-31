"""Run the finite-depth checks offline in a temporary directory."""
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
    tasks=['full_curve.py --selftest','verify_eight.py','verify_twelve.py','census.py',
           'verify_complete.py --limit 300','verify_full_phase.py']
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
        def table(p):
            with p.open(encoding='utf-8',newline='') as fh:return list(csv.reader(fh))
        rows=table(Path(folder)/'census.csv')
        assert rows==table(root/'census.csv') and len(rows)==27751
        data=[tuple(map(int,r[:7])) for r in rows[1:]]
        assert len(set(r[:3] for r in data))==27750
        assert all(lo<=g<=s<=lo+1 for K,n,m,lo,g,s,u in data)
        savings=[r for r in data if r[4]<r[5]]
        assert len(savings)==894
        assert sum(n%m==0 for K,n,m,*_ in savings)==25
        assert sum(g>lo for K,n,m,lo,g,s,u in data)==6
        assert sum(u for *_,u in data)==9
        from collections import Counter
        assert Counter(r[7] for r in rows[1:] if r[4]!=r[5])==dict(envelope=805,complete=37,partial=52)
    print('PASS: 27750 exact comparisons / 894 differences / all nine resolved')

if __name__=='__main__':main()
