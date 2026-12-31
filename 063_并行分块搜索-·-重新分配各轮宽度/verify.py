"""Run the width-total checks offline in a temporary directory."""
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
    tasks=['verify_redistribute_'+k+'.py' for k in ('replay','bound','mixed','sharp','html')]
    if '--quick' not in sys.argv:
        tasks=['verify_redistribute_'+k+'.py' for k in ('fine','uniform','first','last',
               'peak','ramp','rounding','drift')]+tasks+['verify_spread_example.py','verify_spread_width.py']
    if '--flint-dir' in sys.argv:
        dep=Path(sys.argv[sys.argv.index('--flint-dir')+1]).resolve(strict=True)
        os.environ['PYTHONPATH']=str(dep)
    if '--previous' in sys.argv:
        tasks.append('verify_spread_volume.py')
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
    print('PASS: quick checks only' if '--quick' in sys.argv else 'PASS: five exact totals, first/last/peak constraints, general bounds, finite tail certificates and offline controls. Theorems also use analytical arguments.')

if __name__=='__main__':main()
