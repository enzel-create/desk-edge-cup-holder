"""Re-run the stored M7 design stages from B4 loads and F1 assembly responses."""
from pathlib import Path
import os,sys,subprocess,shutil,csv,math
base=Path(__file__).resolve().parent
if __name__=="__main__":
    work=base/"work"
    work.mkdir(exist_ok=True)
    shutil.copytree(base/"inputs",work,dirs_exist_ok=True)
    for var in ["OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:
        os.environ[var]="1"
    for cmd in (["armopt.py"],["plan.py","F1"],["feedback.py"],["derive.py"]):
        subprocess.run([sys.executable,"-u",*cmd],cwd=base,check=True)
    def read(p):
        with p.open(encoding="utf-8-sig") as f:
            return [list(map(float,a)) for a in list(csv.reader(f))[1:]]
    for ref in sorted((base/"reference").glob("*.csv")):
        a,b=read(ref),read(work/ref.name)
        assert len(a)==len(b) and all(len(x)==len(y) and all(math.isclose(i,j,rel_tol=1e-5,abs_tol=1e-7) for i,j in zip(x,y)) for x,y in zip(a,b)),ref.name
        print("OK",ref.name,len(a))
