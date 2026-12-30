"""Read selected GRCh38 marker rows from public filtered r8 files, not just lead hits."""
import csv, json, tempfile, subprocess, re, hashlib, sys, time, io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pyarrow.parquet as pq
import pyarrow.compute as pc

root=Path(__file__).resolve().parent
meta=json.loads((root/"Dataset_R8.json").read_text())["value"]
datasets={r["dataset_id"]:r for r in csv.DictReader(meta.splitlines(),delimiter="\t")}
markers=[10352442,10364976]
def fetch(url,span):
    cache=root/(url.split("/")[-1]+"."+span+".part")
    if cache.exists():
        data=cache.read_bytes()
        return int.from_bytes(data[:8],"little"),data[8:]
    with tempfile.TemporaryDirectory() as tmp:
        hdr=Path(tmp)/"headers"
        b=b""
        for attempt in range(9):
            ask=span if not b else f"{a+len(b)}-{z}"
            result=subprocess.run(["curl","-fsS","--max-time","65","--max-filesize","40000000",
                                   "--range",ask,"-D",str(hdr),url],stdout=subprocess.PIPE)
            ranges=re.findall(r"content-range: bytes (\d+)-(\d+)/(\d+)",hdr.read_text(),re.I)
            if not ranges or not result.stdout:
                time.sleep(2+attempt);continue
            if not b: a,z,n=map(int,ranges[-1])
            assert tuple(map(int,ranges[-1]))==(a+len(b),z,n)
            b+=result.stdout
            if len(b)==z-a+1:break
            time.sleep(2)
        assert b
        assert z-a+1==len(b)
        if span.startswith("-"):
            assert z+1==n and len(b)==min(n,int(span[1:]))
        else:
            assert span==f"{a}-{z}"
        cache.write_bytes(n.to_bytes(8,"little")+b)
        return n,b

def inspect(key):
    ds=datasets[key]
    url=f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/{ds['study_id']}/{key}/{key}.cc.parquet"
    rec={"id":key,"url":url,"study":ds["study_label"],"cell":ds["sample_group"],"method":ds["quant_method"]}
    log=root/(key+".json")
    if log.exists() and json.loads(log.read_text()).get("status")=="ok":
        return
    try:
        path=root/(key+".tail")
        if path.exists() and (root/(key+".headers")).exists():
            tail=path.read_bytes()
            n=int(re.findall(r"Content-Range: bytes .+?/(\d+)",(root/(key+".headers")).read_text(),re.I)[-1])
        else:
            n,tail=fetch(url,"-8")
            size=int.from_bytes(tail[-8:-4],"little")+8
            assert tail[-4:]==b"PAR1" and 8<size<20000000
            n,tail=fetch(url,"-"+str(size))
        m=pq.read_metadata(io.BytesIO(tail))
        names=m.schema.names
        rec.update(size=n,footer_sha=hashlib.sha256(tail).hexdigest(),rows=m.num_rows,groups=[],chunks=[])
        idx=[]
        for i in range(m.num_row_groups):
            g=m.row_group(i)
            chrom=g.column(names.index("chromosome")).statistics
            pos=g.column(names.index("position")).statistics
            if not (str(chrom.min)<="19"<=str(chrom.max) and any(pos.min<=x<=pos.max for x in markers)):
                continue
            idx.append(i)
        rows=[]
        assert idx, "no candidate row groups"
        print(key,"row groups",idx,flush=True)
        with tempfile.TemporaryFile() as f:
            f.write(b"PAR1")
            f.seek(n-len(tail));f.write(tail)
            for i in idx:
                g=m.row_group(i)
                cols=[g.column(j) for j in range(g.num_columns)]
                starts=[c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset for c in cols]
                if g.column(names.index("chromosome")).statistics.min!=g.column(names.index("chromosome")).statistics.max:
                    # Check chromosome-transition groups with only the chromosome and position chunks.
                    for k in ["chromosome","position"]:
                        j=names.index(k)
                        a=starts[j];z=a+cols[j].total_compressed_size-1
                        nn,b=fetch(url,f"{a}-{z}")
                        assert nn==n
                        f.seek(a);f.write(b)
                    f.flush()
                    check=pq.ParquetFile(f,metadata=m).read_row_group(i,columns=["chromosome","position"])
                    check=check.filter(pc.is_in(check["position"],value_set=__import__("pyarrow").array(markers,type=check["position"].type)))
                    if "19" not in check["chromosome"].to_pylist():continue
                a=min(starts); z=max(x+c.total_compressed_size for x,c in zip(starts,cols))-1
                assert z-a < 20000000
                nn,b=fetch(url,f"{a}-{z}")
                assert nn==n
                rec["chunks"].append([i,a,z,hashlib.sha256(b).hexdigest()])
                f.seek(a);f.write(b);f.flush()
                t=pq.ParquetFile(f,metadata=m).read_row_group(i)
                assert t.num_rows==g.num_rows
                t=t.filter(pc.is_in(t["position"],value_set=__import__("pyarrow").array(markers,type=t["position"].type)))
                rows.extend(r for r in t.to_pylist() if str(r["chromosome"])=="19")
                rec["groups"].append(i)
        with (root/(key+".csv")).open("w",newline="") as h:
            w=csv.DictWriter(h,fieldnames=names)
            w.writeheader();w.writerows(rows)
        rec.update(status="ok",marker_rows=len(rows))
    except Exception as exc:
        rec.update(status="failed",reason=repr(exc))
    log.write_text(json.dumps(rec,indent=2))
    print(key,rec["status"],rec.get("reason",len(rows) if "rows" in locals() else None),flush=True)

if __name__=="__main__":
    keys=[f"QTD{int(s):06d}" for s in sys.argv[1:]]
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(inspect,keys))
