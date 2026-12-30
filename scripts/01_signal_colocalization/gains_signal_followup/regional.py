"""Export the full GAinS TYK2 event from two r8 files, checking chromosome boundary groups."""
from extract import fetch,root,pq,pc,io,tempfile,csv,json,hashlib
import sys
target="ENSG00000105397.grp_2.contained.ENST00000525976"
for kind in sys.argv[1:]:
    sub="susie" if kind=="lbf_variable" else "sumstats"
    url=f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/{sub}/QTS000062/QTD001274/QTD001274.{kind}.parquet"
    n,b=fetch(url,"-8")
    size=int.from_bytes(b[:4],"little")+8
    assert b[-4:]==b"PAR1" and size<20000000
    nn,tail=fetch(url,"-"+str(size))
    assert nn==n
    m=pq.read_metadata(io.BytesIO(tail))
    print(kind,m.num_row_groups,m.schema.names,flush=True)
    print([(c.path_in_schema,(c.statistics.min,c.statistics.max) if c.statistics else None) for c in [m.row_group(m.num_row_groups//2).column(k) for k in range(min(7,m.num_columns))]],flush=True)
    info=dict(url=url,bytes=n,footer=hashlib.sha256(tail).hexdigest(),groups=[])
    rows=[]
    with tempfile.TemporaryFile() as f:
        f.write(b"PAR1"); f.seek(n-len(tail)); f.write(tail)
        for i in range(m.num_row_groups):
            g=m.row_group(i)
            def stats(name):return g.column(m.schema.names.index(name)).statistics
            if "chromosome" in m.schema.names:
                c=stats("chromosome")
                if not str(c.min)<="19"<=str(c.max):continue
            if "position" in m.schema.names:
                p=stats("position")
                if p.min>11380572 or p.max<9380572:continue
            t=stats("molecular_trait_id")
            if t and t.has_min_max and not t.min<=target<=t.max:continue
            cols=[g.column(k) for k in range(g.num_columns)]
            starts=[c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset for c in cols]
            def read(indices):
                a=min(starts[k] for k in indices)
                z=max(starts[k]+cols[k].total_compressed_size for k in indices)-1
                assert z-a<39000000
                nn,b=fetch(url,f"{a}-{z}")
                assert nn==n
                info["groups"].append([i,a,z,hashlib.sha256(b).hexdigest()])
                f.seek(a);f.write(b);f.flush()
                return pq.ParquetFile(f,metadata=m).read_row_group(i,columns=[m.schema.names[k] for k in indices])
            test=read([m.schema.names.index("molecular_trait_id")])
            if target not in pc.unique(test["molecular_trait_id"]).to_pylist():continue
            print("selected",i,flush=True)
            data=read(list(range(g.num_columns)))
            rows.extend(data.filter(pc.equal(data["molecular_trait_id"],target)).to_pylist())
    assert rows
    name=root/("GAinS_"+kind+".csv")
    with name.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    info["rows"]=len(rows)
    name.with_suffix(".json").write_text(json.dumps(info,indent=2))
    print(kind,len(rows),flush=True)
