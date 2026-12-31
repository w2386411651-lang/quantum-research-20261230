"""Run the four-round resource checks offline in a temporary directory."""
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
    tasks=['verify_band_second.py','verify_band_four.py','verify_band_html.py']
    tasks+=['verify_band_last.py --quick'] if '--quick' in sys.argv else [
            'verify_band_last.py','verify_band_table.py']
    if '--flint-dir' in sys.argv:
        dep=Path(sys.argv[sys.argv.index('--flint-dir')+1]).resolve(strict=True)
        os.environ['PYTHONPATH']=str(dep)
    if '--previous' in sys.argv:
        tasks.append('verify_joint_volume.py')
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
    print('PASS: quick checks only' if '--quick' in sys.argv else 'PASS: four-round endpoints, slope bounds, table and last transition. Theorems also use analytical arguments.')

if __name__=='__main__':main()
