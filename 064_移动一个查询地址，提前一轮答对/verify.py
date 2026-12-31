"""Run the spread checks offline in a temporary directory."""
from pathlib import Path
import os, hashlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent

def main():
    if not __debug__: raise SystemExit("keep Python assertions enabled")
    for entry in (root/'SHA256SUMS.txt').read_text('utf-8').splitlines():
        h,n=entry.split('  ',1)
        assert Path(n).name==n and hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    print('Manifest OK')
    tasks=['verify_spread_example.py','verify_spread_width.py',
           'verify_spread_threshold.py --scale 10','verify_spread_html.py']
    if '--quick' not in sys.argv:
        tasks=['verify_spread_band.py','verify_spread_mean.py','verify_spread_loss.py',
               'verify_spread_prefix.py','verify_spread_transfer.py','verify_spread_explicit.py',
               'verify_saving_example.py','verify_saving_limit.py']+tasks
    if '--flint-dir' in sys.argv:
        dep=Path(sys.argv[sys.argv.index('--flint-dir')+1]).resolve(strict=True)
        os.environ['PYTHONPATH']=str(dep)
    if '--previous' in sys.argv:
        tasks.append('verify_saving_volume.py')
    with tempfile.TemporaryDirectory() as folder:
        def run(task):
            f,*args=task.split()
            proc=subprocess.run([sys.executable,'-B','-X','utf8',str(root/f),*args],cwd=folder,
                    capture_output=True,text=True,encoding='utf8')
            if proc.returncode: raise RuntimeError((task,proc.stdout,proc.stderr))
            return proc.stdout.strip()
        with ThreadPoolExecutor(max_workers=4) as pool:
            for item,out in zip(tasks,pool.map(run,tasks)):
                print(item,out,sep='\n')
    print('PASS: quick checks only' if '--quick' in sys.argv else 'PASS: address caps, two constructions, widths, costs, near-critical losses, asymptotic band and offline controls. Theorems also use analytical arguments.')

if __name__=='__main__':main()
