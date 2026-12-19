"""Inspect costs and nominal predictions. Standard library only."""
import csv, math
from pathlib import Path
def main():
    f = Path(__file__).resolve().parent/"comparison/reference/versions.csv"
    with f.open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if [r["ID"] for r in rows] != [f"V{i:02d}" for i in range(1,16)]:
        raise ValueError("Missing or misordered version IDs")
    a,b = rows[-2:]
    assert (a["key"],b["key"]) == ("G0","S6") and a["scope"] == b["scope"] == "八件一盘"
    value=lambda r,k:float(r[k])
    print("ID  label      plate(g)    time(s)   d0(mm)   d96(mm)    scope")
    for i in rows:
        print(f"{i['ID']} {i['key']:8} {float(i['slice_g']):10.2f} {float(i['slice_s']):10.0f} {float(i['d1_mm']):8.3f} {float(i['d96_mm']):9.3f}    {i['scope']}")
    savings=[value(a,k)-value(b,k) for k in ("slice_g","slice_s")]
    grams,seconds=savings
    assert round(grams,2)==8.55 and round(seconds)==689
    assert value(a,"d1_mm")>value(b,"d1_mm") and value(a,"d96_mm")<value(b,"d96_mm")
    print(f"G0 minus S6: {grams:.2f} g, {seconds:.0f} s, USD {grams*0.02+seconds/3600:.3f} at USD 20/kg + USD 1/h")
if __name__=="__main__":
    main()
