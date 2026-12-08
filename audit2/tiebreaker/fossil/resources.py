"""Fetch assembly reference, strict accessibility, and outgroup sequences from the primary archives."""
import hashlib, os, json, time, tarfile, shutil, requests, psutil
from pathlib import Path
P=Path(__file__).resolve().parent
R=P/'resources'; R.mkdir(exist_ok=True)
CHRS=['22','X']+list(map(str,range(21,0,-1)))
ANCESTOR='https://1000genomes.s3.amazonaws.com/phase1/analysis_results/supporting/ancestral_alignments/human_ancestor_GRCh37_e59.'
STRICT='https://1000genomes.s3.amazonaws.com/release/20130502/supporting/accessible_genome_masks/'
UCSC='https://genome-browser.s3.amazonaws.com/goldenPath/hg38/chromosomes/'
def md5(path):
 h=hashlib.md5()
 with path.open('rb') as f:
  while data:=f.read(2<<20):h.update(data)
 return h.hexdigest()
def fetch(name,url,expected=None):
 dest=R/name;tmp=R/(name+'.building')
 if dest.exists() and (not expected or md5(dest)==expected):return dest
 for attempt in range(5):
  try:
   with requests.get(url,stream=True,timeout=(12,45)) as res:
    res.raise_for_status();size=int(res.headers.get('Content-Length',0))
    with tmp.open('wb') as out:
     for block in res.iter_content(1<<20):out.write(block)
    if size:assert tmp.stat().st_size==size
    etag=res.headers.get('ETag','').strip('"');target=expected or (etag if '.s3.amazonaws.com/' in url and len(etag)==32 else None)
    if target:assert md5(tmp)==target,(name,target)
   tmp.replace(dest);print(name,dest.stat().st_size,flush=True);return dest
  except Exception:
   if attempt==4:raise
   time.sleep(1+attempt)
def run():
 process=psutil.Process(); process.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS);process.ionice(psutil.IOPRIO_LOW);process.cpu_affinity([18,19])
 fetch('ancestor59.README',ANCESTOR+'README')
 arc=fetch('ancestor59.tar.bz2',ANCESTOR+'tar.bz2','9cb815a399a305371e4543398b31f011')
 members=set()
 with tarfile.open(arc,'r|bz2') as archive:
  for item in archive:
   if not item.isfile() or not item.name.endswith('.fa'):continue
   with archive.extractfile(item) as src:
    header=src.readline();t=header.decode().split()[0].split(':');assert t[0]=='>ANCESTOR_for_chromosome' and t[1]=='GRCh37',header
    c=t[2]
    if c not in CHRS:continue
    assert c not in members;members.add(c)
    dest=R/f'chr{c}.EPO59.fa'
    if dest.exists():continue
    tmp=dest.with_suffix('.building')
    with tmp.open('wb') as f:
     f.write(header);shutil.copyfileobj(src,f,length=4<<20)
    tmp.replace(dest);print('EPO',c,flush=True)
 assert members==set(CHRS)
def refs():
 process=psutil.Process();process.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS);process.ionice(psutil.IOPRIO_LOW);process.cpu_affinity([18,19])
 checks=fetch('ucsc-md5sum.txt',UCSC+'md5sum.txt')
 hashes={f:h for h,f in (x.split() for x in checks.read_text().splitlines())}
 for c in CHRS:
  date='20141020' if c=='X' else '20140520'
  mask=f'{date}.chr{c}.strict_mask.fasta.gz'
  fetch(mask,STRICT+'StrictMask/'+mask)
  name=f'chr{c}.fa.gz';fetch(name,UCSC+name,hashes[name])
 fetch('20141020.strict_mask.whole_genome.bed',STRICT+'20141020.strict_mask.whole_genome.bed','814098324c2eaf9ee1330bd12b918262')
if __name__=='__main__':
 import sys
 (refs if 'refs' in sys.argv else run)()

