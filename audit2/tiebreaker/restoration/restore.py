"""Restore independently observed hom-reference/fossil-derived rows to the stored NYGC GTs."""
import argparse
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import zipfile

import numpy as np

OUT=Path(__file__).resolve().parent
TIE=OUT.parent
ROOT=TIE.parent
GENOMES=ROOT/'genomes'
SCORED=GENOMES/'nygc-genome'
RESULTS=OUT/'paired-calls'
CHROMS=['22','X']+[str(i) for i in range(1,22)]
SPEC=('Altai','Chagyrskaya','Vindija')
MODES=('restored','off_catalog','transversions')
BASECODE={b'A':1,b'C':2,b'G':4,b'T':8}

def save_json(target,obj):
    tmp=target.with_suffix('.json.part')
    tmp.write_text(json.dumps(obj,indent=2)+'\n')
    tmp.replace(target)

def catalog(ch):
    source=ROOT.parent/'ImputationPanelSites.zip'
    which=['chr'+ch] if ch!='X' else ['chrX_NonPAR','chrX_PAR1','chrX_PAR2']
    with zipfile.ZipFile(source) as archive:
        parts=[]
        for tag in which:
            with archive.open(f'ImputationPanelSites/ImputationPanel_Sites_{tag}.txt.gz') as f,gzip.GzipFile(fileobj=f) as gz:
                next(gz)
                x=np.fromiter((int(line.split()[1]) for line in gz if line.strip()),dtype=np.int32)
                assert len(x)>0 and (np.diff(x)>=0).all()
                parts.append(x)
    return np.sort(np.concatenate(parts))

def member(sorted_array,positions):
    ix=np.searchsorted(sorted_array,positions)
    ok=ix<len(sorted_array)
    ok[ok]=sorted_array[ix[ok]]==positions[ok]
    return ok,ix

def reference_blocks(ch):
    dat=TIE/'modern'/'intersection'/f'chr{ch}.bed.gz'
    with gzip.open(dat,'rt') as f:
        def pairs():
            for line in f:
                if not line.strip() or line.startswith('#'):continue
                name,start,end=line.split()[:3]
                assert name.removeprefix('chr')==ch
                yield int(start),int(end)
        blocks=np.fromiter(pairs(),dtype=np.dtype([('start','<i4'),('end','<i4')]))
    lo,hi=np.ascontiguousarray(blocks['start']),np.ascontiguousarray(blocks['end'])
    assert (lo>=0).all() and (lo<hi).all() and (lo[1:]>=hi[:-1]).all()
    return lo,hi

def covered(lo,hi,pos0):
    ix=np.searchsorted(lo,pos0,side='right')-1
    ok=ix>=0
    ok[ok]=pos0[ok]<hi[ix[ok]]
    return ok

def pick(ch,sp,cat,blocks,folder):
    with np.load(TIE/'fossil'/f'chr{ch}.{sp}.npz',allow_pickle=False) as z:
        p=z['pos19']; q=z['pos38']; ref=z['ref'].astype('S1'); alt=z['alt'].astype('S1')
        dose=z['dosage']; strict=z['strict'].astype(bool); fos=z['fossil_open'].astype(bool)
        tv=z['transversion'].astype(bool)
    assert (p>0).all() and (q>0).all() and (np.diff(p)>0).all() and np.isin(dose,[1,2]).all()
    assert np.isin(ref,list(BASECODE)).all() and np.isin(alt,list(BASECODE)).all() and (alt!=ref).all()
    assert np.array_equal(tv,np.array([b''.join(sorted((r,a))) not in (b'AG',b'CT') for r,a in zip(ref,alt)]))
    allowed=strict&fos
    all_ref=covered(*blocks,q-1)
    matched=allowed&all_ref
    positions=np.memmap(SCORED/f'chr{ch}.hg19.i4',dtype='<i4',mode='r')
    existing,hits=member(positions,p-1)
    # The joint catalog also has alternates carried only by people outside this analysis.
    # The archived sparse join emitted a focal GT row only if its alternate matched
    # the fossil and at least one woman had a called genotype.
    check=np.flatnonzero(existing&matched)
    different_ref=discordant=0
    old_row=np.zeros(len(p),dtype=bool)
    conflict=np.zeros(len(p),dtype=bool)
    if len(check):
        matrix=np.memmap(SCORED/f'chr{ch}.alleles.u8',dtype='u1',mode='r',shape=(len(positions),75))
        for j in range(0,len(check),16000):
            idx=check[j:j+16000]
            row=matrix[hits[idx]]
            code=np.asarray([BASECODE[t] for t in ref[idx]],dtype=np.uint8)
            altcode=np.asarray([BASECODE[t] for t in alt[idx]],dtype=np.uint8)
            different_ref+=int(np.count_nonzero(row[:,0]!=code))
            conflict[idx]=np.any((row[:,1:74]&~code[:,None])!=0,axis=1)
            discordant+=int(conflict[idx].sum())
            old_row[idx]=(row[:,74]==altcode)&np.any(row[:,1:74]!=0,axis=1)
        assert different_ref==0,(ch,sp,different_ref)
    new=matched&~old_row&~conflict
    idx=np.flatnonzero(new)
    inc,_=member(cat,p[idx])
    informative=dose[idx]==2
    qc=dict(chrom=ch,specimen=sp,high_quality_polarized_candidates=len(p),
            strict_and_fossil_open=int(allowed.sum()),all73_ref_in_strict_fossil_open=int(matched.sum()),
            already_in_original_NYGC_position_array=len(check),original_nonreference_disagreement=discordant,
            already_in_actual_caller_input=int(old_row.sum()),discordant_excluded_missing_rows=int((conflict&~old_row).sum()),
            restored_at_unscored_joint_positions=int((new&existing).sum()),
            restored_rows=len(idx),heterozygous_added=int((~informative).sum()),homozygous_alt_added=int(informative.sum()),
            in_published_catalog=int(inc.sum()),off_catalog_homozygous_added=int((~inc&informative).sum()),
            transversion_rows=int(tv[idx].sum()),transversion_homozygous_added=int((tv[idx]&informative).sum()))
    assert qc['all73_ref_in_strict_fossil_open']==qc['already_in_actual_caller_input']+qc['discordant_excluded_missing_rows']+len(idx)
    if ch=='X':assert np.all((p[idx]>2699520)&(p[idx]<=154931043))
    np.savez_compressed(folder/'added-sites.npz',pos19=p[idx],pos38=q[idx],ref=ref[idx],alt=alt[idx],
                        dosage=dose[idx],catalog=inc,transversion=tv[idx])
    return qc

def merge(base,target,selected,chrom):
    """Copy each original GT row unchanged and interleave a disjoint sorted series."""
    pos,refs,alts,doses=selected
    pos=pos.tolist()
    j=0; before=0; added=0; source_digest=hashlib.sha256()
    zeros=b'\t0'*73+b'\n'
    ch=(b'23' if chrom=='X' else chrom.encode())+b'\t'
    def emit(f):
        nonlocal j,added
        f.write(ch+str(int(pos[j])).encode()+b'\t'+refs[j]+b'\t'+alts[j]+b'\t'+str(int(doses[j])).encode()+zeros)
        added+=1;j+=1
    with base.open('rb',buffering=2**20) as inp,target.open('wb',buffering=2**20) as out:
        header=next(inp);assert len(header.rstrip().split(b'\t'))==78
        assert header.rstrip().split(b'\t')[5:]==[f'W{i:02}'.encode() for i in range(1,74)]
        out.write(header);source_digest.update(header)
        prior=0
        for line in inp:
            c,n,_=line.split(b'\t',2);p=int(n)
            assert p>prior and c+b'\t'==ch;prior=p
            while j<len(pos) and pos[j]<p:emit(out)
            assert j==len(pos) or pos[j]>p
            out.write(line);source_digest.update(line);before+=1
        while j<len(pos):emit(out)
    assert added==len(pos)
    return before,source_digest.hexdigest()

def run_specimen(ch,sp,cat,blocks):
    folder=RESULTS/f'chr{ch}.{sp}'
    folder.mkdir(parents=True,exist_ok=True)
    marker=folder/'complete.json'
    if marker.exists():return
    qc=pick(ch,sp,cat,blocks,folder)
    rows=SCORED/f'chr{ch}.{sp}.gt'
    mask=GENOMES/'genome-calls'/f'chr{ch}.{sp}.mask.bed'
    with (SCORED/f'chr{ch}.{sp}.qc.tsv').open() as f:
        expected=int(next(csv.DictReader(f,delimiter='\t'))['genotype_table_rows'])
    with np.load(folder/'added-sites.npz') as z:
        pos,ref,alt,dose,oncat,tv=[z[k] for k in ('pos19','ref','alt','dosage','catalog','transversion')]
    options={'restored':np.ones(len(pos),dtype=bool),'off_catalog':~oncat,'transversions':tv}
    required=2*rows.stat().st_size+len(pos)*200+mask.stat().st_size+300_000_000
    scratch=Path('/dev/shm') if Path('/dev/shm').is_dir() and shutil.disk_usage('/dev/shm').free>=required else folder
    with tempfile.TemporaryDirectory(prefix='restored-',dir=scratch) as td:
        tmp=Path(td);local=tmp/'baseline.gt';gaps=tmp/'mask.bed';gt=tmp/'augmented.gt'
        shutil.copyfile(rows,local);shutil.copyfile(mask,gaps)
        counts={};source_sha=None;prior=[]
        for mode,sel in options.items():
            dest=folder/(mode+'.ibd.tsv')
            equivalent=next((m for m,other in prior if np.array_equal(sel,other)),None)
            if equivalent:
                shutil.copyfile(folder/(equivalent+'.ibd.tsv'),dest)
            else:
                nr,h=merge(local,gt,[v[sel] for v in (pos,ref,alt,dose)],ch)
                assert nr==expected,(ch,sp,nr,expected)
                assert source_sha is None or source_sha==h
                source_sha=h
                callfile=tmp/'called.tsv'
                cmd=[GENOMES/'build/src/ibdmix','-g',gt,'-r',gaps,'-d','4','-m','1','-a','0.01','-e','0.0025','-c','2','-o',callfile]
                with (folder/(mode+'.log')).open('w') as log:
                    subprocess.run(list(map(str,cmd)),stdout=log,stderr=subprocess.STDOUT,check=True)
                stage=dest.with_suffix('.part');shutil.copyfile(callfile,stage);stage.replace(dest)
            prior.append((mode,sel))
            counts[mode]=dict(added_rows=int(sel.sum()),homozygous_added=int(np.count_nonzero(sel&(dose==2))),
                              calls_sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
        qc.update(original_rows=expected,original_sha256=source_sha,arms=counts)
    save_json(marker,qc)
    print('complete',ch,sp,qc['restored_rows'],qc['homozygous_alt_added'],flush=True)

def ready(ch,sp):
    return (TIE/'modern/intersection'/f'chr{ch}.json').exists() and (TIE/'fossil'/f'chr{ch}.{sp}.json').exists()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--once',action='store_true');args=ap.parse_args()
    while True:
        done=0
        for ch in CHROMS:
            todo=[]
            for sp in SPEC:
                if (RESULTS/f'chr{ch}.{sp}'/'complete.json').exists():done+=1
                elif ready(ch,sp):todo.append(sp)
            if todo:
                cat=catalog(ch);blocks=reference_blocks(ch)
                for sp in todo:run_specimen(ch,sp,cat,blocks);done+=1
        if done==69 or args.once:return
        time.sleep(30)

if __name__=='__main__':main()
