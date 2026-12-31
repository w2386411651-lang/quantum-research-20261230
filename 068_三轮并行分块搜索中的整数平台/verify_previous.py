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
    tasks=['single_rational.py --selftest','two_exact.py --selftest','rounds.py --selftest',
           'verify_bridge.py','make_explorer.py --check','verify_gap.py --scan','verify_scale.py','verify_one.py','verify_phase.py','compare_group.py']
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
        rows=table(Path(folder)/'grouping.csv')
        assert rows==table(root/'grouping.csv') and len(rows)==18415
        assert sum(r[-1]!=r[-2] for r in rows[1:])==7
    print('PASS: 18414 threshold pairs / 7 differences')

if __name__=='__main__':main()
