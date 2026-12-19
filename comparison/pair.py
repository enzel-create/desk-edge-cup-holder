"""Re-solve both matched assemblies in a clean scratch directory."""
import os,sys,tempfile,shutil,csv
from pathlib import Path
for key in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"]:
    os.environ[key]="1"
import numpy as np
base=Path(__file__).resolve().parent
def run():
    rows=list(csv.DictReader((base/"reference/versions.csv").open(encoding="utf-8-sig")))
    here=Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            for path in [*base.glob("*.npz"),base/"inputs.json"]:
                if path.name.startswith(("gc","mesh","phi","inputs")):shutil.copyfile(path,Path(tmp)/path.name)
            os.chdir(tmp)
            from cases import ordinary
            for v in (13,14):
                ordinary(v,1.95)
                z=np.load(f"st_{v}_1.95.npz")
                dn=z["time2"][:,3]-z["time0"][:,3]
                got=[dn[0],dn[-1],z["time2"][0,2],z["time2"][-1,2]]
                expected=[float(rows[v][n]) for n in ("d1_mm","d96_mm","N_1kg","full96_N")]
                np.testing.assert_allclose(got,expected,rtol=1e-5,atol=1e-7)
                print(rows[v]["ID"],"OK",np.round(got,6))
        finally:
            os.chdir(here)
if __name__=="__main__":run()
