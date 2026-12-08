"""Fuse MPI genotype QC, specimen masks, reference-preserving reciprocal lifts and high-confidence ancestral states."""
import csv, functools, gzip, hashlib, io, json, sys, time, zipfile
from pathlib import Path
import numpy as np, pandas as pd, psutil
from scan import P,DT,CHRS,SPECS,SAMPLE,igzip
R=P/'resources'; G=P.parents[1]/'genomes'; MOD=G/'genome-inputs'/'modern'
sys.path.insert(0,str(G/'python-libs'))
from pyliftover import LiftOver
BASE='ACGT'; BIT={b:1<<i for i,b in enumerate(b'ACGT')};COMP=np.arange(256,dtype='u1')
for a,b in zip(b'ACGT',b'TGCA'):COMP[a]=b
def npseq(data):
 return np.frombuffer(data,dtype='u1')
def fasta_values(path,positions):
 with (igzip.open(path,'rb') if path.name.endswith('.gz') else path.open('rb')) as f:
  head=f.readline().decode().strip(); assert head.startswith('>')
  seq=f.read().replace(b'\n',b'').replace(b'\r',b'')
  assert positions.max()<=len(seq)
  return head,npseq(seq)[positions-1],len(seq)
def indexed_values(fasta,c,pos):
 fai={t[0]:list(map(int,t[1:])) for t in [x.split() for x in (MOD/(fasta+'.fai')).read_text().splitlines()]}
 n,off,bases,width=fai[c];assert np.all((pos>=1)&(pos<=n))
 z=pos.astype(np.int64)-1;ix=off+z//bases*width+z%bases
 with (MOD/fasta).open('rb') as f:
  values=np.empty_like(pos,dtype='u1')
  for rows in np.split(np.arange(len(pos)),np.flatnonzero(np.diff(ix//(8<<20)))+1):
   start=ix[rows[0]];end=ix[rows[-1]]+1
   f.seek(int(start));values[rows]=npseq(f.read(int(end-start)))[ix[rows]-start]
 return values
@functools.lru_cache(None)
def chains(name):
 result={}
 with gzip.open(G/(name+'.over.chain.gz'),'rt') as f:
  for line in f:
   w=line.split()
   if not w:continue
   if w[0]=='chain':
    _,score,t,tsize,ts,t0,t1,q,qsize,qs,q0,q1,_id=w
    assert ts=='+'; x=int(t0); y=int(q0); qsize=int(qsize);rev=qs=='-'; arr=result.setdefault(t,[])
   else:
    size=int(w[0]); arr.append((x,x+size,q,y if not rev else qsize-y-1,rev))
    if len(w)==3:x+=size+int(w[1]);y+=size+int(w[2])
    else:assert x+size==int(t1) and y+size==int(q1)
 return result
@functools.lru_cache(None)
def index_chain(name,c):
 records=chains(name)['chr'+c]
 start=np.array([r[0] for r in records],dtype='i4');end=np.array([r[1] for r in records],dtype='i4')
 oid=np.argsort(start);eid=np.argsort(end)
 return (start[oid],end[eid],np.r_[0,np.cumsum(oid,dtype='i8')],np.r_[0,np.cumsum(eid,dtype='i8')],
         start,np.array([r[3] for r in records],dtype='i4'),
         np.array([r[2]=='chr'+c for r in records]),np.array([r[4] for r in records]))
def lift(direction,c,positions):
 # The sum of active chain block ids identifies its unique member exactly when count=1.
 orders,ends,oc,ec,starts,qstart,same,reversed_=index_chain(direction,c)
 s=np.searchsorted(orders,positions,side='right'); e=np.searchsorted(ends,positions,side='right')
 unique=s-e==1;i=np.where(unique,oc[s]-ec[e],0)
 delta=positions-starts[i]; mapped=qstart[i]+np.where(reversed_[i],-delta,delta)
 return np.where(unique & same[i],mapped,-1),reversed_[i]
def reciprocal(c,pos):
 p=pos-1; q,rev=lift('hg19ToHg38',c,p)
 back,rev2=lift('hg38ToHg19',c,q)
 return q+1,rev,(q>=0)&(back==p)&(rev2==rev)
@functools.lru_cache(None)
def slowchain(d):return LiftOver(str(G/(d+'.over.chain.gz')))
def verify_lift(c,p,q,r,good):
 ix=np.unique(np.r_[np.linspace(0,len(p)-1,min(64,len(p))).astype(int),
                      np.flatnonzero(good&r)[:8],np.flatnonzero(~good)[:8]])
 for i in ix:
  found=slowchain('hg19ToHg38').convert_coordinate('chr'+c,int(p[i])-1)
  valid=False
  if found and len(found)==1 and found[0][0]=='chr'+c:
   chrom,coord,strand=found[0][:3]
   back=slowchain('hg38ToHg19').convert_coordinate(chrom,coord)
   valid=bool(back and len(back)==1 and back[0][:3]==('chr'+c,int(p[i])-1,strand))
   if valid:assert coord==q[i]-1 and (strand=='-')==r[i]
  assert bool(good[i])==valid,(c,p[i],found,valid,good[i])
 return len(ix)
def mask_open(c,s,pos):
 z=pos-1
 with zipfile.ZipFile(P.parents[2]/'MaskFiles_Plattetal.zip') as arc:
  with arc.open(f'MaskFiles/Mask_chr{c}_{s}.bed.gz') as member,gzip.open(member,'rb') as bed:
   data=pd.read_csv(bed,sep='\t',header=None,dtype={0:'string',1:'int32',2:'int32'})
 starts=data[1].to_numpy();ends=data[2].to_numpy()
 assert (data[0]==('23' if c=='X' else c)).all() and np.all(starts<ends) and np.all(ends[:-1]<=starts[1:])
 i=np.searchsorted(starts,z,side='right')-1
 return ~((i>=0)&(z<ends[i]))
def verify_pilot(c,s,data):
 if c not in ['22','X']:return
 path=G/'pilot'/f'chr{c}.{s}.raw.vcf.gz';gold=[]
 with gzip.open(path,'rt') as f:
  for line in f:
   if line.startswith('#'):continue
   ch,position,id,ref,alt,qual,filt,info,fmt,sample=line.rstrip().split('\t')
   args=dict(zip(fmt.split(':'),sample.split(':')))
   gt=args.get('GT','').replace('|','/')
   if not (gt in ('0/1','1/0','1/1') and ref in list(BASE) and alt in list(BASE) and ref!=alt and filt in ('.','PASS')):continue
   if args.get('GQ','.')=='.' or args.get('DP','.')=='.':continue
   dp=int(args['DP']);gq=float(args['GQ'])
   if 10<=dp<=65535 and np.isfinite(gq) and gq>=30:
    gold.append((int(position),ref.encode(),alt.encode(),gt.count('1'),dp,gq))
 selected=data[(data['pos']>20000000)&(data['pos']<=21000000)]
 assert np.array_equal(selected,np.array(gold,dtype=DT)),(c,s,len(selected),len(gold))
 return len(selected)
def raw(c,s):
 path=P/'raw'/f'chr{c}.{s}.bin';d=np.fromfile(path,dtype=DT)
 assert np.all(np.diff(d['pos'])>=0) and np.all(d['gq']>=30) and np.all(d['dp']>=10)
 md=json.loads(path.with_suffix('.json').read_text());assert md['sample']==SAMPLE[s].decode() and len(d)==md['passed']
 pilot=verify_pilot(c,s,d)
 compact=G/'genome-inputs'/'fossil-compact'/f'{s}.chr{c}.u16'
 # A single sequential scan avoids thousands of individual page faults on the shared disk.
 with compact.open('rb') as f:
  u=np.empty(len(d),dtype='<u2');cursor=0
  for offset in range(0,compact.stat().st_size//2,8<<20):
   slab=np.fromfile(f,dtype='<u2',count=8<<20)
   stop=np.searchsorted(d['pos'],offset+len(slab),side='right')
   u[cursor:stop]=slab[d['pos'][cursor:stop]-offset-1];cursor=stop
  assert cursor==len(d)
 flags=(u>>8).astype('u1');keep=(flags&8)==0
 d=d[keep];flags=flags[keep];u=u[keep]
 bit=np.zeros(256,dtype='u1')
 for b,value in BIT.items():bit[b]=value
 assert np.all((flags&36)==36) and not np.any(flags&16)
 assert np.array_equal(flags&3,d['dosage']) and np.array_equal(u&15,bit[d['ref'].view('u1')]) and np.array_equal((u>>4)&15,bit[d['alt'].view('u1')])
 assert np.all(np.diff(d['pos'])>0)
 return d,dict(source=md,independent_pilot_ALT_calls_matched=pilot,duplicate_source_positions_removed=int((~keep).sum()),single_position_genotypes_checked_against_compact=len(d))
def atomic_json(path,meta):
 tmp=path.with_suffix('.writing');tmp.write_text(json.dumps(meta,indent=2));tmp.replace(path)
def build(c,specimens=SPECS):
 rows={};qcs={}
 for s in specimens:
  rows[s],qcs[s]=raw(c,s)
 union=np.unique(np.concatenate([r['pos'] for r in rows.values()]));q,rev,ok=reciprocal(c,union)
 checked=verify_lift(c,union,q,rev,ok)
 hr19=indexed_values('Href.fa',c,union)
 h,anc,n=fasta_values(R/f'chr{c}.EPO59.fa',union)
 assert h.startswith(f'>ANCESTOR_for_chromosome:GRCh37:{c}:1:') and n==int(h.split(':')[4])
 chimp=indexed_values('Chimp.fa',c,union);chimp_upper=chimp & 223
 hm,strict,nm=fasta_values(R/(('20141020' if c=='X' else '20140520')+f'.chr{c}.strict_mask.fasta.gz'),union)
 assert hm.startswith(f'>{c} ') and f'chromosome:GRCh37:{c}:1:' in hm and nm==n
 h38,hr38,_=fasta_values(R/f'chr{c}.fa.gz',np.where(ok,q,1));assert h38=='>chr'+c
 oriented=np.where(rev,COMP[hr38&223],hr38&223)
 for s in specimens:
  d=rows[s];p=d['pos'];r=d['ref'].view('u1');a=d['alt'].view('u1');i=np.searchsorted(union,p)
  qc=qcs[s];cond=np.ones(len(d),dtype=bool);qc['filter_sequence']={}
  conditions=[('local_hg19_ref_match',r==(hr19[i]&223)),('unique_reciprocal_same_chromosome',ok[i]),('hg38_strand_adjusted_ref_matches',r==oriented[i]),('EPO_high_confidence_ancestral_is_ref',anc[i]==r),('SGDP_chimp_is_ref',chimp_upper[i]==r)]
  for label,fl in conditions:
   cond &= fl;qc['filter_sequence'][label]=int(cond.sum())
  ii=i[cond];selected=d[cond];ans=selected['pos']
  st=(strict[ii]==ord('P'));op=mask_open(c,s,ans);v=(np.isin(selected['ref'],[b'A',b'G'])!=np.isin(selected['alt'],[b'A',b'G']))
  name=f'chr{c}.{s}';dst=P/(name+'.npz');temp=P/(name+'.tmp')
  with temp.open('wb') as f:
   np.savez_compressed(f,pos19=ans,pos38=q[ii].astype('i4'),ref=selected['ref'],alt=selected['alt'],
    dosage=selected['dosage'],dp=selected['dp'],gq=selected['gq'],strict=st,fossil_open=op,
    transversion=v,reverse=rev[ii],chimp_uppercase=chimp[ii]==chimp_upper[ii],ancestral=anc[ii].view('S1'))
  with np.load(temp) as x:
   assert np.all(np.diff(x['pos19'])>0) and np.all(x['pos38']>0) and len(np.unique(x['pos38']))==len(ans)
   assert np.array_equal(x['ref'],x['ancestral']) and np.all(x['ref']!=x['alt']) and np.all(np.isin(x['dosage'],[1,2]))
   assert np.all(x['dp']>=10) and np.all(x['gq']>=30)
  temp.replace(dst)
  qc.update(chromosome=c,specimen=s,strict_pass=int(st.sum()),Platt_specimen_unmasked=int(op.sum()),
   both_masks_pass=int((st&op).sum()),both_masks_pass_transversions=int((st&op&v).sum()),
   reverse_strand_retained=int(rev[ii].sum()),reverse_both_masks=int((rev[ii]&st&op).sum()),
   count=len(ans),pyliftover_independently_checked=checked,sha256=hashlib.sha256(dst.read_bytes()).hexdigest())
  atomic_json(P/(name+'.json'),qc);print(c,s,len(ans),int((op&st).sum()),flush=True)
def ready_resources(c):
 return all(p.exists() for p in [
  R/f'chr{c}.EPO59.fa',R/f'chr{c}.fa.gz',R/(('20141020' if c=='X' else '20140520')+f'.chr{c}.strict_mask.fasta.gz')])
if __name__=='__main__':
 process=psutil.Process();process.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS);process.ionice(psutil.IOPRIO_LOW);process.cpu_affinity([18,19])
 order=list(dict.fromkeys(['22','X','1','2','3']+CHRS))
 while True:
  missing={c:[s for s in SPECS if not (P/f'chr{c}.{s}.json').exists()] for c in order}
  if not any(missing.values()):break
  for c,needed in missing.items():
   ready=[s for s in needed if (P/'raw'/f'chr{c}.{s}.json').exists()]
   if ready and ready_resources(c):
    build(c,ready);break
  else:time.sleep(3)

