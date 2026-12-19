"""Quick check for the reference mesh, independent of cached response files."""
from pathlib import Path
import os,csv
for k in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"]: os.environ[k]="1"
import numpy as np
from cases import ordinary
def check(count=15):
    rows=list(csv.DictReader(Path("reference/versions.csv").open(encoding="utf-8-sig")))
    assert len(rows)==count
    for i,row in enumerate(rows):
        ordinary(i,1.95)
        z=np.load(f"st_{i}_1.95.npz")
        a=z["time2"]
        dn=a[:,3]-z["time0"][:,3]
        got=[dn[0],dn[-1],a[0,2],a[-1,2]]
        expected=[float(row[k]) for k in ["d1_mm","d96_mm","N_1kg","full96_N"]]
        np.testing.assert_allclose(got,expected,rtol=1e-5,atol=1e-7)
        print(row["ID"],"OK",np.round(got,6),flush=True)
if __name__=="__main__":
    if not Path("gc0.npz").is_file():
        raise SystemExit("Extract replication-15.zip for the full data, or use python pair.py for G0 vs S6.")
    check()
