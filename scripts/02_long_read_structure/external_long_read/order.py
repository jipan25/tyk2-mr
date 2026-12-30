import pysam,struct
from pathlib import Path
root=Path(__file__).resolve().parent
for acc in ("ENCFF225CCJ","ENCFF648NAR"):
    h=(root/(acc+".head.bam")).read_bytes()
    for f in sorted(root.glob(acc+".*.bgz"),key=lambda f:int(f.name.split(".")[1].split("-")[0])):
        if ".0-" in f.name:continue
        b=f.read_bytes()
        k=b.find(b"\x1f\x8b\x08\x04")
        start=k
        while k+18<=len(b):
            n=struct.unpack_from("<H",b,k+16)[0]+1
            if k+n>len(b):break
            assert n>=28
            k+=n
        tmp=root/"inspect.bam"
        tmp.write_bytes(h+b[start:k]+bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
        with pysam.AlignmentFile(tmp,"rb") as bam:
            bam.seek(len(h)<<16);x=next(bam)
            print(f.name.split("-")[0],x.reference_name,x.reference_start)
