"""Check published long-read annotations, not donor-level expression. GRCh38 negative strand.
Target 23 to 25, inclusion 23 to 24 to 25, 22 to 23 and exon 8 control. No genotype inference.
"""
import csv, gzip, hashlib, json, re, subprocess, concurrent.futures
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parent
def get(name):
    path=root/name
    blobs={"TRAILS.gtf.gz":"95d0953cba79fa458febf4b29e6c42622c733ead",
           "male_PBMC.gtf.gz":"2b78ad2c6016fe88af7952d8ba24ecbca3cf3e68",
           "Validated_TRAILS_by_PBMC.gtf.gz":"eee6dda5f923def74b7b48edbea52553b304a535"}
    def curl(url):
        return subprocess.check_output(["curl","-fsSL","--max-time","90","--retry","1",url])
    meta=dict(sha=blobs[name],download_url="https://raw.githubusercontent.com/juninamo/TRAILS/main/"+name)
    parts=sorted(root.glob(name+".*.part"),key=lambda p:int(p.name.split(".")[-2]))
    if parts and not path.exists():
        import base64
        data=b"".join(base64.b64decode(json.loads(p.read_text())["value"]) for p in parts)
        assert hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==blobs[name]
        path.write_bytes(data)
    if not path.exists():
        data=curl(meta["download_url"])
        assert hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==blobs[name]
        path.write_bytes(data)
    data=path.read_bytes()
    assert hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==meta["sha"]
    ex=defaultdict(list)
    with gzip.open(path,"rt") as f:
        for line in f:
            if not line.startswith(("chr19\t","19\t")): continue
            v=line.split("\t")
            if v[2]!="exon" or v[6]!="-" or int(v[3])>10380572 or int(v[4])<10350529:continue
            tid=re.search('transcript_id "([^"]+)"',v[8])[1]
            ex[tid].append((int(v[3]),int(v[4])))
    out=[]
    for tid,intervals in ex.items():
        x=sorted(set(intervals))
        js={(b,c) for (a,b),(c,d) in zip(x,x[1:])}
        hits=[int(k in js) for k in [(10350968,10352434),(10351162,10352434),(10350968,10351052),(10352551,10352926),(10364771,10365517)]]
        if any(hits):
            out.append([name,tid,len(x),*hits,";".join(str(a)+"-"+str(b) for a,b in x)])
    report=dict(name=name,url=meta["download_url"],sha=meta["sha"],local_models=len(ex),matching=len(out),counts=[sum(r[i] for r in out) for i in range(3,8)])
    print(report,flush=True)
    with (root/(name+".csv")).open("w",newline="") as h:
        w=csv.writer(h);w.writerow(["resource","id","exons_in_window","23to25","23to24","24to25","22to23","7to9","exons"]);w.writerows(out)
    (root/(name+".json")).write_text(json.dumps(report,indent=2))
if __name__=="__main__":
    with concurrent.futures.ThreadPoolExecutor(2) as p:list(p.map(get,["TRAILS.gtf.gz","Validated_TRAILS_by_PBMC.gtf.gz","male_PBMC.gtf.gz"]))
