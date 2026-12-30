"""Post hoc locus audit in the new GAinS data. Save TYK2 rows only."""
from extract import root, fetch, pq, io, csv, json, hashlib
base="http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/"
for sub,suffix in [("sumstats","permuted"),("susie","credible_sets")]:
    url=base+sub+"/QTS000062/QTD001274/QTD001274."+suffix+".parquet"
    n,_=fetch(url,"-8")
    print(suffix,n,flush=True)
    assert n<100000000
    sha=hashlib.sha256()
    buf=io.BytesIO()
    for a in range(0,n,3500000):
        size,b=fetch(url,f"{a}-{min(a+3499999,n-1)}")
        assert size==n
        sha.update(b);buf.write(b)
    buf.seek(0)
    tab=pq.ParquetFile(buf)
    rows=[]
    for batch in tab.iter_batches(batch_size=2048):
        rows.extend(r for r in batch.to_pylist() if r["molecular_trait_id"].startswith("ENSG00000105397."))
    print(tab.schema.names, len(rows),flush=True)
    if rows:
        with (root/("GAinS_"+suffix+".csv")).open("w",newline="") as h:
            w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (root/("GAinS_"+suffix+".json")).write_text(json.dumps(dict(url=url,bytes=n,sha256=sha.hexdigest(),n=tab.metadata.num_rows,retained=len(rows))))
