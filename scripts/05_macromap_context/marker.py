import os, shutil
from probe import root,subprocess,concurrent,json
from collections import Counter
url="https://ftp.sanger.ac.uk/pub/project/humgen/summary_statistics/macromap_sqtl/FTP/sqtl_summary_statistics/"
def run(cond):
    f=root/(cond+".json")
    u=url+cond+"/"+cond+".chr19.gz"
    cmd=[os.environ.get("TABIX_BIN") or shutil.which("tabix") or "tabix",u,"chr19:10351442-10353442"]
    r=subprocess.run(cmd,cwd=root,capture_output=True,timeout=100)
    print(cond,r.returncode,r.stderr[-230:],len(r.stdout),flush=True)
    if r.returncode:return
    lines=[s.split("\t") for s in r.stdout.decode().splitlines()]
    if not lines:return
    v=[s for s in lines if len(s)>=13 and (s[9]=="rs34536443" or "10352442" in s[11:13])]
    assert all(s[9]=="rs34536443" and s[11]=="10352442" for s in v)
    introns=[s for s in v if s[0].startswith("ENSG00000105397")]
    f.write_text(json.dumps(dict(source=u,rows=len(lines),exact=len(v),tyk2=introns,rsids=dict(Counter(s[9] for s in v)),nearby=sorted(set((s[9],s[11],s[12]) for s in lines))),indent=1))
if __name__=="__main__":
    import sys
    with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(run,sys.argv[1:]))
