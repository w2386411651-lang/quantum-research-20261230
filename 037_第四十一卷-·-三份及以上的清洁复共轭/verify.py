"""Run the block search checks offline in a temporary directory."""
from pathlib import Path
import os, hashlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent

def main():
    if not __debug__: raise SystemExit("keep Python assertions enabled")
    for entry in (root/'SHA256SUMS.txt').read_text('utf-8').splitlines():
        h,n=entry.split('  ',1)
        assert Path(n).name==n and hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    gates=subprocess.check_output([sys.executable,'-B','-X','utf8',str(root/'verify_dyadic_example.py'),'--gates'],text=True,encoding="utf8")
    assert gates.splitlines()==(root/'dyadic-gates.txt').read_text('utf-8').splitlines()
    print('Manifest and gate sequence OK')
    tasks=['verify_mixed.py','verify_mixed_three.py','verify_mixed_record.py']
    if '--quick' not in sys.argv:
        tasks+=['verify_mixed_html.py --require-node']
        tasks+=['verify_batch_parallel.py','verify_batch_paths.py','verify_batch_memory.py','verify_batch_qubit.py']
        tasks+=['verify_batch_html.py --require-node']
        tasks+=['verify_synthesis_five.py','verify_synthesis_seven.py','verify_synthesis_determinant.py','verify_synthesis_amplify.py','verify_synthesis_thirteen.py','verify_synthesis_query.py']
        tasks+=['verify_synthesis_html.py --require-node']
        tasks+=['verify_rotation_general.py','verify_rotation_stages.py','verify_rotation_norm.py','verify_rotation_two.py']
        tasks+=['verify_rotation_html.py --require-node']
        tasks+=['verify_alignment_build.py','verify_alignment_obstruction.py','verify_witness_candidates.py','verify_witness_maximal.py','verify_witness_small.py','verify_witness_function.py','verify_witness_complex.py','verify_witness_extension.py']
        tasks+=['verify_witness_html.py --require-node']
        tasks+=['verify_alignment_length.py','verify_alignment_thirty.py','verify_alignment_quarter.py','verify_alignment_oracle.py','verify_alignment_boolean.py','verify_alignment_compact.py','verify_alignment_relation.py']
        tasks+=['verify_alignment_html.py --require-node']
        tasks+=['verify_dyadic_preserve.py','verify_dyadic_contraction.py','verify_dyadic_example.py','verify_dyadic_lower.py']
        tasks+=['verify_dyadic_html.py --require-node','verify_fields.py']
        tasks+=['verify_twentyseven.py','verify_abstain_family.py','verify_abstain_monodromy.py','verify_radicals_height.py','verify_radicals_exception.py','verify_fibers_counts.py','verify_fibers_collisions.py']
        tasks+=['verify_fibers_html.py --require-node']
        tasks+=['verify_radicals_records.py','verify_radicals_input.py --extended','verify_abstain_average.py --density','verify_radicals_space.py','verify_radicals_real.py']
        tasks+=['verify_radicals_html.py --require-node']
        tasks+=['verify_abstain_degree.py','verify_abstain_algebra.py','verify_abstain_support.py','verify_abstain_two.py','verify_abstain_one.py']
        tasks+=['verify_abstain_html.py --require-node']
        tasks+=['verify_angle_counterexample.py','verify_angle_first.py','verify_angle_38.py','verify_angle_finite.py','verify_angle_address.py','verify_angle_audit.py']
        tasks+=['verify_angle_html.py --require-node']
        tasks+=['verify_three_small.py','verify_three_large.py','verify_three_half.py','verify_three_stop.py']
        tasks+=['verify_three_html.py --require-node']
        tasks+=['verify_continuum_example.py','verify_continuum_round.py']
        tasks+=['verify_continuum_html.py --require-node']
        tasks+=['verify_shape_instance.py','verify_shape_support.py','verify_shape_distinct.py','verify_shape_budget.py','verify_shape_menu.py']
        tasks+=['verify_shape_html.py --require-node']
        tasks0=['verify_groups_bounds.py','verify_groups_large_lower.py','verify_groups_large_upper.py']
        tasks+=['verify_arbitrary_'+k+'.py' for k in ('instance','count','refine','direct')]
        old=['verify_access_'+k+'.py' for k in ('transfer','count','upper','lower','windows')]
        tasks+=['verify_arbitrary_html.py --require-node','verify_access_html.py --require-node']+old+tasks0
        tasks+=['verify_groups_'+k+'.py' for k in ('lower','irregular','ranges')]
        tasks+=['verify_groups_html.py --require-node']
        tasks+=['verify_unequal_'+k+'.py' for k in ('six','small','dual','nullparallel','locate','stability','threshold','html')]
    if '--flint-dir' in sys.argv:
        dep=Path(sys.argv[sys.argv.index('--flint-dir')+1]).resolve(strict=True)
        os.environ['PYTHONPATH']=str(dep)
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
    print('PASS: quick checks only' if '--quick' in sys.argv else 'PASS: mixed, 111 checks including previous dependencies. Theorems also use analytical arguments.')

if __name__=='__main__':main()
