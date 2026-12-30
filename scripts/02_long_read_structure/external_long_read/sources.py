from pathlib import Path
import subprocess,concurrent.futures,sys
root=Path(__file__).resolve().parent
urls={"ens.json":"https://rest.ensembl.org/lookup/id/ENST00000699361?expand=1;content-type=application/json",
      "zen.json":"https://zenodo.org/api/records/17372869",
      "geo.txt":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297994&targ=self&form=text&view=brief",
      "gsm.txt":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9003827&targ=self&form=text&view=brief",
      "geo.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC13392291.1/PMC13392291.1.xml",
      "pbmc.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC13252915.1/PMC13252915.1.xml"}
urls["ena.tsv"]="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1267092&result=read_run&fields=run_accession,experiment_accession,sample_title,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes,submitted_ftp,submitted_bytes&format=tsv"
urls["ena_pbmc.tsv"]="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR37807425&result=read_run&fields=run_accession,experiment_accession,sample_title,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes,submitted_ftp,submitted_bytes&format=tsv"
def download(k):
    path=root/k
    if path.exists():return
    r=subprocess.run(["curl","-fsSL","--max-time","35","--max-filesize","4000000",urls[k]],capture_output=True)
    if not r.returncode:path.write_bytes(r.stdout)
    print(k,len(r.stdout),r.stderr[:95],flush=True)
if __name__=="__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as p:list(p.map(download,urls))
