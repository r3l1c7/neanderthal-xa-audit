"""Independently intersect the complete IGSR strict BED and per-base FASTAs, then verify all 69 candidate products."""
from pathlib import Path
import csv, gzip, json, hashlib, sys
import numpy as np, pandas as pd, psutil
from assemble import P,R,G,CHRS,SPECS,atomic_json
def strict_audit():
 path=R/'20141020.strict_mask.whole_genome.bed'
 assert hashlib.md5(path.read_bytes()).hexdigest()=='814098324c2eaf9ee1330bd12b918262'
 tracks={}
 for frame in pd.read_csv(path,sep='\t',header=None,dtype={0:str,1:'int32',2:'int32',3:str},chunksize=250000):
  assert (frame[3]=='strict').all()
  for k,sub in frame.groupby(0,sort=False):tracks.setdefault(k,[]).append(sub[[1,2]].to_numpy())
 rows=[]
 for c in CHRS:
  z=np.concatenate(tracks['chr'+c]);assert np.all(z[:,0]<z[:,1]) and np.all(z[:-1,1]<=z[1:,0])
  date='20141020' if c=='X' else '20140520'
  with gzip.open(R/f'{date}.chr{c}.strict_mask.fasta.gz','rb') as f:
   h=f.readline().decode().strip();passes=np.frombuffer(f.read().replace(b'\n',b''),dtype='u1')==ord('P')
  def disagreements(shift):
   bounds=np.clip(z+shift,0,len(passes));change=np.zeros(len(passes)+1,'i1')
   np.add.at(change,bounds[:,0],1);np.add.at(change,bounds[:,1],-1)
   bed=np.cumsum(change,dtype='i1')[:-1]
   return int(np.count_nonzero(bed!=passes))
  direct=disagreements(0);corrected=disagreements(-1)
  bp=int(passes.sum())
  rows.append(dict(chr=c,assembly='GRCh37',track_date=date,reference_length=len(passes),BED_intervals=len(z),pass_bp=bp,
   chrX_interPAR_pass_bp=int(passes[2699520:154931043].sum()) if c=='X' else '',
   published_BED_as_standard_halfopen_mismatched_bases=direct,
   published_BED_minus_one_both_endpoints_mismatched_bases=corrected,FASTA_header=h))
 dest=P/'strict-mask-verification.tsv'
 pd.DataFrame(rows).to_csv(dest,sep='\t',index=False)
 return rows
def products():
 totals=[]
 for c in CHRS:
  for s in SPECS:
   f=P/f'chr{c}.{s}.npz';m=json.loads((P/f'chr{c}.{s}.json').read_text())
   assert hashlib.sha256(f.read_bytes()).hexdigest()==m['sha256']
   with np.load(f) as z:
    p=z['pos19'];n=len(p);mask=z['fossil_open']&z['strict']
    assert all(len(z[k])==n for k in z.files) and np.all(np.diff(p)>0) and np.all(z['pos38']>=1)
    assert len(np.unique(z['pos38']))==n and np.array_equal(z['ref'],z['ancestral'])
    assert np.all(np.isin(z['dosage'],[1,2])) and np.all(z['dp']>=10) and np.all(z['gq']>=30)
    assert np.all(z['ref']!=z['alt']) and np.array_equal(z['transversion'],np.isin(z['ref'],[b'A',b'G'])^np.isin(z['alt'],[b'A',b'G']))
    assert (n,int(mask.sum()),int(z['reverse'].sum()))==(m['count'],m['both_masks_pass'],m['reverse_strand_retained'])
    totals.append(dict(chr=c,specimen=s,source_qc_ALT=m['source']['passed'],duplicates_removed=m['duplicate_source_positions_removed'],ancestral_reference_high_confidence=n,
     strict_pass=int(z['strict'].sum()),specimen_unmasked=int(z['fossil_open'].sum()),both_masks_pass=int(mask.sum()),
     both_masks_nonPAR=int((mask&(p>=2699521)&(p<=154931043)).sum()) if c=='X' else int(mask.sum()),
     both_masks_hom_alt=int((mask&(z['dosage']==2)).sum()),both_masks_het=int((mask&(z['dosage']==1)).sum()),
     both_masks_transversion=int((mask&z['transversion']).sum()),both_masks_reverse=int((mask&z['reverse']).sum()),
     compared_independent_pilot=m['independent_pilot_ALT_calls_matched']))
 pd.DataFrame(totals).to_csv(P/'candidate-counts.tsv',sep='\t',index=False)
 groups=pd.DataFrame(totals).groupby('specimen')[['ancestral_reference_high_confidence','both_masks_pass','both_masks_hom_alt','both_masks_het','both_masks_transversion','both_masks_reverse']].sum()
 report=dict(chromosomes=len(CHRS),specimens=len(SPECS),verified_products=len(totals),totals=groups.to_dict('index'))
 atomic_json(P/'complete.json',report);print(json.dumps(report,indent=2))
if __name__=='__main__':
 process=psutil.Process();process.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS);process.ionice(psutil.IOPRIO_LOW);process.cpu_affinity([18,19])
 if 'mask' in sys.argv or len(sys.argv)==1:strict_audit()
 if 'products' in sys.argv or len(sys.argv)==1:products()

