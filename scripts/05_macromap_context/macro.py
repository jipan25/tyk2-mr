from probe import url,root,concurrent,subprocess
import hashlib,json,collections,time,re
# Bracket RA by observed PSR and RISK blocks; verify contiguous trait order.
def chunk(a):
    z=a+499999
    f=root/f"macro_{a}.bin"
    if f.exists() and f.stat().st_size==500000:return f.read_bytes()
    b=b""
    for _ in range(6):
        start=a+len(b)
        r=subprocess.run(["curl","-fsS","--range",f"{start}-{z}","--max-filesize","500000","--max-time","32","-D","-",url],capture_output=True)
        if b"\r\n\r\n" not in r.stdout:continue
        hdr,data=r.stdout.split(b"\r\n\r\n",1)
        if f"bytes {start}-{z}/537396916".encode() not in hdr:continue
        b+=data
        if len(b)==500000:
            f.write_bytes(b);return b
        time.sleep(1)
    print("missing",a,flush=True)
    return b""
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    blocks=list(pool.map(chunk,range(444000000,468000000,500000)))
assert all(blocks)
buf=b"".join(blocks)
rows=[line.split("\t") for line in buf.decode().splitlines()[1:-1]]
assert all(len(x)==9 for x in rows)
traits=[r[6] for r in rows]
print(collections.Counter(traits))
assert traits==sorted(traits) and "RA" in traits and traits[0]!="RA" and traits[-1]!="RA"
ra=[r for r in rows if r[6]=="RA"]
hits=[r for r in ra if "ENSG00000105397" in r[7] or re.search(r"19:1035[0-7]\d{3}:",r[7])]
hdr="n_snps H0 H1 H2 H3 H4 gwas_trait gene_intron condition".split()
(root/"MacroMap_RA_local.tsv").write_text("\n".join("\t".join(r) for r in [hdr]+hits)+"\n")
d=dict(source=url,start=444000000,end=467999999,sha256=hashlib.sha256(buf).hexdigest(),counts=dict(collections.Counter(traits)),RA_contexts=sorted(set(r[-1] for r in ra)),local=len(hits))
(root/"MacroMap_RA.json").write_text(json.dumps(d,indent=2))
print(d)
