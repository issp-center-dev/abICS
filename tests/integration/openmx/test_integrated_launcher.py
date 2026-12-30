"""Run the real libEnsemble MPIExecutor with OpenMX recorded output fixtures.

This exercises launch/copy-back/retry handling, not OpenMX's SCF computation.
Run from the repository root with libEnsemble and an MPI launcher available.
"""

import os
import tempfile
from pathlib import Path
from tests.test_activelearn_stage_names import make_templates, DATA, copy_outputs
from abics.applications.latgas_abinitio_interface.openmx import OpenMXSolver
from abics.applications.latgas_abinitio_interface import activelearn_integrated as ai

def run(scratch):
    with tempfile.TemporaryDirectory(prefix="abics-openmx-executor-") as td:
        root = Path(td)
        templates = make_templates(root)
        exe = root / "fake-openmx"
        exe.write_text(f"""#!/usr/bin/env python3
import pathlib, sys, shutil, time
run = pathlib.Path.cwd()
arg = pathlib.Path(sys.argv[1])
assert not arg.is_absolute() and arg.parent == pathlib.Path('.')
assert sys.argv[2:] == ['-nt','1']
text = arg.read_text()
line = next(x for x in text.splitlines() if x.startswith('System.CurrrentDirectory'))
assert pathlib.Path(line.split()[1]).resolve() == run, (line, run)
time.sleep(2.2)
if (run/'zero_exit').exists():
    sys.exit(0)
for ext in ('.out','.dat#','.xyz'):
    shutil.copyfile(pathlib.Path({str(DATA / 'output')!r}) / ('Al'+ext), run/(arg.stem+ext))
""")
        exe.chmod(0o755)
        solver=OpenMXSolver(str(exe)); solver.input.from_directory(templates[0])
        st=solver.output.get_results(str(DATA/'output')).structure
        tasks=[]; replicas=[]
        for i in range(2):
            replica=root/'AL1'/str(i); replicas.append(str(replica))
            inp=replica/'input0'; inp.mkdir(parents=True)
            st.to(fmt='POSCAR',filename=str(inp/'initial.vasp'))
            stage=inp/'baseinput0'
            solver.input.update_info_by_structure(st)
            solver.input.write_input(str(stage))
            copy_outputs(stage,'Al') # stale, not marked
            tasks.append(ai.ReferenceTask(i,0,str(inp)))
        sc=root/'scratch'; sc.mkdir()
        ip=ai.IntegratedParams(nworkers=2,nprocs=1,nthreads=1,output_wait=0,retries=0,scratch_dir=str(sc) if scratch else '')
        params=dict(type='openmx',path=str(exe),run_scheme='subprocess',base_input_dir=templates,perturb=0)
        cwd=os.getcwd()
        try:
            os.chdir(root)
            runs=ai.run_reference_calculations(tasks,params,ip,str(root),replicas,1,str(root/'libe1'),str(sc))
            print('scratch',scratch,'fresh',[(r.status,r.attempts,r.energy) for r in runs],flush=True)
            assert len(runs)==2 and all(r.status=='ok' and r.attempts==2 for r in runs)
            resumed=ai.run_reference_calculations(tasks,params,ip,str(root),replicas,1,str(root/'libe2'),str(sc))
            print('scratch',scratch,'resume',[(r.status,r.attempts,r.energy) for r in resumed],flush=True)
            assert len(resumed)==2 and all(r.status=='ok' and r.attempts==0 for r in resumed)
            stage=Path(tasks[0].input_dir)/'baseinput1'
            (stage/ai.DONE_MARKER).unlink()
            (stage/'zero_exit').touch()
            failed=ai.run_reference_calculations(tasks,params,ip,str(root),replicas,1,str(root/'libe3'),str(sc))
            print('scratch',scratch,'zero-exit',[(r.replica,r.status,r.attempts) for r in failed],flush=True)
            assert any(r.replica==0 and r.status!='ok' and r.attempts==1 for r in failed)
            assert any(r.replica==1 and r.status=='ok' and r.attempts==0 for r in failed)
            assert not (stage/ai.DONE_MARKER).exists()
        finally:
            os.chdir(cwd)

if __name__=='__main__':
    for scratch in (False,True): run(scratch)
