"""Offline, isolated reconstruction of either clock from the frozen local inputs."""
import argparse,subprocess,sys,os
from pathlib import Path
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--earth',action='store_true',help='Write the sensitivity control to earth/ only')
    p.add_argument('--reuse-fits',action='store_true',help='Use the five saved parameter vectors, rechecking the per-point scores at the end')
    p.add_argument('--check',action='store_true',help='Only verify already-built results')
    arg=p.parse_args()
    env=dict(os.environ,CLOCK352='earth' if arg.earth else 'tess')
    base=Path(__file__).resolve().parent
    def run(name,*args):
        print(name,*args,flush=True)
        subprocess.run([sys.executable,'-B','-X','utf8',str(base/name),*args],cwd=base,env=env,check=True)
    run('verify.py','--inputs')
    if not arg.check:
        run('audit_clock.py')
        if not arg.earth:run('reference_check.py')
        if not arg.reuse_fits:run('original.py')
        for f in ['event_times.py','sensitivity.py','cross_checks.py','figure.py']:run(f)
    run('verify.py')
if __name__=='__main__':main()
