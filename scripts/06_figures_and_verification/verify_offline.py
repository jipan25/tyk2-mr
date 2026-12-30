"""Isolated offline replay of the two colocalization analyses only."""
from pathlib import Path
import csv,hashlib,sys,tempfile,subprocess,shutil
import pandas as pd
root=Path(__file__).resolve().parent
for line in (root/"inputs.sha256").read_text().splitlines():
    expected,name=line.split("  ",1)
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==expected,name
with tempfile.TemporaryDirectory() as tmp:
    d=Path(tmp)/"data"
    shutil.copytree(root/"data",d)
    for folder,script,targets in [
        ("TYK2_RA_signal_followup_2026-12-15","analyse.py",{"coloc":"gains","overlap":"retention","GAinS_top":"quality"}),
        ("TYK2_topic_decision_2026-12-15","matched.py",{"coloc":"matched","coverage":"coverage"})]:
        subprocess.run([sys.executable,d/folder/script],cwd=d/folder,check=True,stdout=subprocess.PIPE)
        for name,snap in targets.items():
            a=pd.read_csv(d/folder/(name+".csv"))
            b=pd.read_csv(root/"expected"/(snap+".csv"))
            pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-14)
            print(snap,len(a),"PASS")
