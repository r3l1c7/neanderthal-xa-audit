"""Sequential original MPI VCF scan. Recover genotype-specific DP and GQ, retaining site filters and exact allele orientation."""
import ctypes, json, os, sys, time, functools, hashlib, gzip, io, contextlib
from pathlib import Path
import numpy as np, psutil
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'lib'))
from isal import igzip
SRC=P.parents[1]/'genomes'/'genome-inputs'/'archaic'
OUT=P/'raw'; OUT.mkdir(exist_ok=True)
CHRS=['22','X']+list(map(str,range(21,0,-1)))
SPECS=['Altai','Chagyrskaya','Vindija']
SAMPLE=dict(zip(SPECS,[b'AltaiNea',b'Chagyrskaya-Phalanx',b'Vindija33.19']))
DT=np.dtype([('pos','<i4'),('ref','S1'),('alt','S1'),('dosage','u1'),('dp','<u2'),('gq','<f4')])
lib=ctypes.CDLL(str(P/'locate.dll'))
lib.locate.argtypes=[ctypes.c_char_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_int];lib.locate.restype=ctypes.c_int
@functools.lru_cache(None)
def indices(fmt):
 fields=fmt.split(b':')
 if fields[0]!=b'GT':raise ValueError(fmt)
 return (fields.index(b'DP'),fields.index(b'GQ')) if b'DP' in fields and b'GQ' in fields else None
def parse(x):
 v=x.rstrip(b'\r\n').split(b'\t'); assert len(v)==10
 if not(len(v[3])==len(v[4])==1 and v[3] in b'ACGT' and v[4] in b'ACGT' and v[4]!=v[3] and v[6] in (b'.',b'PASS')):return
 g=v[-1].split(b':'); idx=indices(v[8]); gt=g[0].replace(b'|',b'/')
 if gt not in (b'0/1',b'1/0',b'1/1') or idx is None:return
 dpq,gqq=(g[i] for i in idx)
 if b'.' in (dpq,gqq):return
 dp=int(dpq);gq=float(gqq)
 if dp<10 or dp>65535 or not np.isfinite(gq) or gq<30:return
 return int(v[1]),v[3],v[4],gt.count(b'1'),dp,gq
class PacedFile(io.RawIOBase):
 """Issue contiguous reads separated by pauses when a second chromosome shares the disk."""
 def __init__(self,stream,mbps):
  self.stream=stream;self.rate=mbps*1e6;self.next_read=time.monotonic()
 def readable(self):return True
 def readinto(self,buffer):
  delay=self.next_read-time.monotonic()
  if delay>0:time.sleep(delay)
  count=self.stream.readinto(buffer)
  self.next_read=max(time.monotonic(),self.next_read)+count/self.rate
  return count
def scan(c,s,mbps=None):
 t=time.monotonic(); f=SRC/f'{s}.chr{c}.vcf.gz'
 name=OUT/f'chr{c}.{s}'; dst=Path(str(name)+'.bin'); meta=Path(str(name)+'.json')
 if meta.exists():
  assert dst.stat().st_size==json.loads(meta.read_text())['passed']*DT.itemsize
  return
 tmp=dst.with_suffix('.part'); count=0;seen=0; nraw=0
 ix=np.empty((80000,2),dtype=np.int32)
 with contextlib.ExitStack() as stack:
  if mbps:
   original=stack.enter_context(f.open('rb',buffering=0))
   source=stack.enter_context(io.BufferedReader(PacedFile(original,mbps),buffer_size=8<<20))
  else:source=f
  vcf=stack.enter_context(igzip.open(source,'rb'));output=stack.enter_context(tmp.open('wb'))
  while True:
   line=vcf.readline()
   if not line.startswith(b'#'):raise ValueError('missing header')
   if line.startswith(b'#CHROM'):
    assert line.rstrip().split(b'\t')[-1]==SAMPLE[s];break
  tail=b''
  while True:
   data=vcf.read(8<<20)
   if not data:break
   nraw+=len(data)
   data=tail+data;end=data.rfind(b'\n')+1;tail=data[end:]
   if not end:continue
   n=lib.locate(data,end,ix.ctypes.data,len(ix)); assert n<len(ix)
   seen+=n;records=[]
   for a,b in ix[:n]:
    r=parse(data[a:b])
    if r:records.append(r)
   if records:
    np.asarray(records,dtype=DT).tofile(output);count+=len(records)
  assert not tail
 assert count>0
 tmp.replace(dst)
 metadata=dict(chr=c,specimen=s,sample=SAMPLE[s].decode(),source=str(f),source_bytes=f.stat().st_size,
  decompressed_vcf_body_bytes=nraw,raw_ALT_GT_lines=seen,passed=count,dp_min=10,gq_min=30,elapsed_seconds=round(time.monotonic()-t,3))
 tmp=meta.with_suffix('.writing');tmp.write_text(json.dumps(metadata,indent=2));tmp.replace(meta)
 print(metadata,flush=True)
if __name__=='__main__':
 process=psutil.Process();process.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS);process.ionice(psutil.IOPRIO_LOW)
 process.cpu_affinity([18,19])
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('--chr',choices=CHRS);parser.add_argument('--mbps',type=float)
 opts=parser.parse_args()
 if opts.mbps is not None and opts.mbps<=0:parser.error('--mbps must be positive')
 for c in ([opts.chr] if opts.chr else CHRS):
  for s in SPECS:scan(c,s,opts.mbps)

