"""Validate each complete SRA object, align all reads and retain aggregate data locally."""
from pathlib import Path
import csv,json,subprocess,sys,time,hashlib,re,os
from fetch import root,ids,manifest
import pysam
from count import audit
run=sys.argv[1]
assert run in ids
d=root/run
os.chdir(d)
archive=d/(run+".sra")
sample=next(r for r in manifest if r["run"]==run)
with (root/"names.tsv").open() as fp:
    key=next(r for r in csv.DictReader(fp,delimiter="\t") if r["run_accession"]==run)
assert key["experiment_accession"]==sample["experiment"] and "MinION" in key["experiment_title"]
donor=re.search("volunteer (\\d+)",key["experiment_title"])[1]
condition="LPS_3h" if "3h LPS" in key["experiment_title"] else "Ex_vivo"
assert condition=="LPS_3h" or "Ex vivo" in key["experiment_title"]
meta=json.loads((d/"complete.json").read_text())
report=d/"audit.json"
if report.exists() and json.loads(report.read_text()).get("sha256")==meta["sha256"]:
    from review import verify
    from summary import collect
    verify(run)
    collect()
    sys.exit()
tools=root/"tools/bin"
mm=root/"minimap2-2.30_x64-linux/minimap2"
samtools=Path(sys.executable).parent/"samtools"
with (d/"alignment.log").open("a") as log:
    def run_checked(command):
        return subprocess.run(command,stdout=log,stderr=log,check=True)
    run_checked([tools/"vdb-validate",archive])
    fq=d/(run+".fastq")
    run_checked([tools/"fasterq-dump",archive,"-s","-e","6","-t",d,"-o",fq,"-f"])
    bam=d/"locus.bam"
    with (d/"alignment.stats").open("w") as stats:
        p1=subprocess.Popen([mm,"-t","12","-ax","splice","-uf","-k14","--secondary=no","-K","100M",root/"human.mmi",fq],stdout=subprocess.PIPE,stderr=log)
        p2=subprocess.Popen([samtools,"view","-u","-@", "2","-e",'rname=="19" && pos<=10380572 && endpos>=10350529',"-"],stdin=p1.stdout,stdout=subprocess.PIPE,stderr=log)
        p1.stdout.close()
        p3=subprocess.Popen([samtools,"sort","-@", "2","-o",bam,"-"],stdin=p2.stdout,stderr=log)
        p2.stdout.close()
        codes=[p3.wait(),p2.wait(),p1.wait()]
        if any(codes):raise RuntimeError(("alignment failure",codes))
    run_checked([samtools,"index",bam])
    lines=subprocess.check_output(["wc","-l",fq],text=True)
    if int(lines.split()[0])!=int(sample["reads"])*4:raise ValueError("FASTQ count mismatched")
    with pysam.AlignmentFile(bam,"rb") as f:
        result=audit(f.fetch("19",10350528,10380572))
    result.update(run=run,donor=donor,condition=condition,reads=int(sample["reads"]),sha256=meta["sha256"])
    main=result["counts"][8]
    result["status"]="check_strand" if result["qc"]["other_strand_inclusion"]>main["include23"]+main["include25"] else ("low_or_no_coverage" if main["include23"]+main["skip"]<20 else "coverage_ge20")
    tmp=d/"audit.tmp"
    tmp.write_text(json.dumps(result,indent=2))
    tmp.replace(report)
    from review import verify
    verify(run)
    from summary import collect
    collect()
    print(run,result["status"],main,flush=True)
    fq.unlink()
