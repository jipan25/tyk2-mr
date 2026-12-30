"""Read only public eQTL Catalogue summary rows at one GRCh38 position."""
import csv, hashlib, json, os, shutil, subprocess, time, zlib
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parent
out = root / "raw"
out.mkdir(exist_ok=True)
tabix = os.environ.get("TABIX_BIN") or shutil.which("tabix") or "tabix"
with (root / "datasets.tsv").open() as handle:
    paths = {row["dataset_id"]: row for row in csv.DictReader(handle,delimiter="\t")}
for num in [376,552,377,553,373,549,374,550,360,113,114,108,109,412,413]:
    key = f"QTD{num:06}"
    source = paths[key]
    url = source["ftp_path"].replace("ftp://","https://")
    path = out / (key+".tsv")
    if path.exists():
        continue
    status = dict(dataset=key,url=url,utc=datetime.now(timezone.utc).isoformat())
    try:
        block = subprocess.check_output(["curl","-fsSL","--max-filesize","1000000","--max-time","25",
                                         "--range","0-65535",url])
        hdr = zlib.decompressobj(31).decompress(block).splitlines()[0].decode()
        assert hdr.startswith("molecular_trait_id") and "pvalue" in hdr
        time.sleep(1)
        run = subprocess.run([tabix,url,"19:10352442-10352442"],cwd=out,
                             capture_output=True,text=True,timeout=55,check=True)
        rows = [x for x in run.stdout.splitlines() if x and x!=hdr]
        assert all(len(x.split("\t"))==len(hdr.split("\t")) for x in rows)
        b = ("\n".join([hdr]+rows)+"\n").encode()
        path.write_bytes(b)
        status.update(sha256=hashlib.sha256(b).hexdigest(),rows=len(rows),status="retrieved")
    except Exception as exc:
        status.update(status="failed",error=str(exc)[:300],stderr=str(getattr(exc,"stderr",""))[:300])
    print(json.dumps(status),flush=True)
    with (out/"retrieval.jsonl").open("a") as handle:
        handle.write(json.dumps(status)+"\n")
    time.sleep(2)
