"""GSE202327: same donor, four subsets, same models with and without SR filtering."""
from pathlib import Path
import gzip,hashlib,json,concurrent.futures,subprocess,re,time
from collections import defaultdict
root=Path(__file__).resolve().parent
source="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202327/suppl/filelist.txt"
manifest=subprocess.check_output(["curl","-fsSL","--max-time","25",source]).decode()
(root/"filelist.txt").write_text(manifest)
def extract(item):
    name,n=item
    url="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6108nnn/"+name.split("_")[0]+"/suppl/"+name
    f=root/name
    data=f.read_bytes() if f.exists() else b""
    for _ in range(5):
        if len(data)==n:break
        result=subprocess.run(["curl","-fsSL","--max-time","38","--range",str(len(data))+"-"+str(n-1),url],stdout=subprocess.PIPE)
        data=data+result.stdout if len(result.stdout)!=n else result.stdout
        if not result.stdout:time.sleep(2)
    if len(data)!=n:print("failed",name,len(data),flush=True);return
    gzip.decompress(data)
    f.write_bytes(data)
    loc=defaultdict(list)
    with gzip.open(f,'rt') as h:
        for line in h:
            if not line.startswith(("19\t","chr19\t")):continue
            r=line.split("\t")
            if r[2]!="exon" or r[6]!="-" or int(r[3])>10380572 or int(r[4])<10350529: continue
            loc[re.search('transcript_id "([^"]+)"',r[8])[1]].append((int(r[3]),int(r[4])))
    (root/(name+".json")).write_text(json.dumps(dict(file=name,url=url,sha256=hashlib.sha256(data).hexdigest(),exons=loc)))
    print(name,len(loc),flush=True)
items=[(r.split("\t")[1],int(r.split("\t")[3])) for r in manifest.splitlines() if ".gtf.gz" in r]
assert len(items)==8
with concurrent.futures.ThreadPoolExecutor(3) as p:list(p.map(extract,items))
