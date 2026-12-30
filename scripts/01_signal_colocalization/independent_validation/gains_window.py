"""Post hoc sensitivity within predeclared +/- 100 kb; no LD proxy assumption or conditional fit."""
from extract import *
name="QTD001274"
log=json.loads((root/(name+".json")).read_text())
n,tail=fetch(log["url"],"-"+str(int.from_bytes(fetch(log["url"],"-8")[1][:4],"little")+8))
m=pq.read_metadata(io.BytesIO(tail))
p=10352442
radius=100000
target="ENSG00000105397.grp_2.contained.ENST00000525976"
region=[]
with tempfile.TemporaryFile() as f:
    f.write(b"PAR1");f.seek(n-len(tail));f.write(tail)
    for i in range(m.num_row_groups):
        g=m.row_group(i)
        chrom=g.column(1).statistics
        pos=g.column(2).statistics
        if str(chrom.min)!="19" or str(chrom.max)!="19" or pos.max<p-radius or pos.min>p+radius:continue
        print(i,pos.min,pos.max,flush=True)
        cols=[g.column(j) for j in range(g.num_columns)]
        starts=[c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset for c in cols]
        a=min(starts);z=max(x+c.total_compressed_size for x,c in zip(starts,cols))-1
        nn,b=fetch(log["url"],f"{a}-{z}")
        assert nn==n
        f.seek(a);f.write(b);f.flush()
        t=pq.ParquetFile(f,metadata=m).read_row_group(i)
        for r in t.filter(pc.equal(t["molecular_trait_id"],target)).to_pylist():
            if abs(r["position"]-p)<=radius:region.append(r)
assert min(x["position"] for x in region)<p-95000 and max(x["position"] for x in region)>p+95000
with (root/"GAinS_window.csv").open("w",newline="") as h:
    w=csv.DictWriter(h,fieldnames=list(region[0]));w.writeheader();w.writerows(region)
