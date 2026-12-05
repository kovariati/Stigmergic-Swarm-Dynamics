"""One entry point for the radial witness and the 300-update step runs; writes new executions to a separate directory."""
from pathlib import Path
import subprocess,sys,argparse
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--fresh-ac',action='store_true');a=p.parse_args();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True);base=Path(__file__).resolve().parent
for script,args in [('radial_witness.py',['--out',str(a.out/'radial')]),('audit_step_study.py',[]),('plot_step_study.py',['--out',str(a.out/'step_runs_300.png')])]:subprocess.run([sys.executable,str(base/script),*args],check=True)
if a.fresh_ac:subprocess.run([sys.executable,str(base/'step_study.py'),'--out',str(a.out/'fresh_ac')],check=True)
