import subprocess,gzip,hashlib,csv,json
from pathlib import Path
root=Path(__file__).resolve().parent
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297994/suppl/"
for kind in ["Native_long-read","short-read"]:
    for measure in ["salmon_abundance","raw_count"]:
        name="GSE297994_"+kind+"_RNASeq_"+measure+".txt.gz"
        f=root/name
        for _ in range(3):
            try:
                if f.exists():gzip.decompress(f.read_bytes());break
            except Exception:pass
            r=subprocess.run(["curl","-fsSL","--max-time","50",base+name],stdout=subprocess.PIPE)
            if not r.returncode:
                gzip.decompress(r.stdout)
                f.write_bytes(r.stdout);break
        else:print("Unavailable",name);continue
        with gzip.open(f,"rt") as fp:
            header=next(fp)
            hits=[]
            for i,r in enumerate(fp):
                if any(s in r for s in ["ENST00000525976","ENST00000525621","ENSG00000105397","TYK2","ENST00000524462","ENST00000264818"]):hits.append(r)
        (root/(name+".hits")).write_text(header+"".join(hits))
        (root/(name+".json")).write_text(json.dumps({"name":name,"url":base+name,"nrows":i+1,"hits":len(hits),"sha256":hashlib.sha256(f.read_bytes()).hexdigest()}))
        print(name,header[:86],len(hits),flush=True)
