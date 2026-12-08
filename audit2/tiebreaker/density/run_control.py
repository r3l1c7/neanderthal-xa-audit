"""Run the previously validated stock Windows IBDmix executable on lossless merged GT files."""
from contextlib import ExitStack
import csv
import hashlib
import json
import os
import subprocess
import time
import numpy as np
import psutil
from design import OUT,REST,GEN,SCORED,EXE,CHROM,SPEC,SEEDS,PARAMS,digest,dump

def coord(block,start):
    a=block.index(b'\t',start)+1
    return int(block[a:block.index(b'\t',a)])
def row_after(block,target,left):
    # Binary search variable-width sorted GT lines in a bounded byte block.
    right=len(block)
    while left<right:
        mid=(left+right)//2
        s=block.rfind(b'\n',left,mid)+1
        if s<left:s=left
        p=coord(block,s)
        if p==target:raise ValueError('restored row already in original GT')
        if p<target:left=block.index(b'\n',s)+1
        else:right=s
    return left
def merged_pair(base,outs,pos,formats,select,ch,sp,expected):
    h=hashlib.sha256()
    nr=0; j=0; previous=0
    with base.open('rb',buffering=1024**2) as f:
        header=f.readline()
        h.update(header)
        cells=header.rstrip().split(b'\t')
        assert cells[4]==sp.encode() and cells[5:]==[f'W{i:02}'.encode() for i in range(1,74)]
        for out in outs:out.write(header)
        while block:=f.read(8*1024**2):
            if not block.endswith(b'\n'):block+=f.readline()
            assert block.endswith(b'\n')
            h.update(block);nr+=block.count(b'\n')
            start=block.rfind(b'\n',0,len(block)-1)+1
            last=coord(block,start)
            assert last>previous and coord(block,0)>previous
            q=int(np.searchsorted(pos,last,side='right'))
            line_offset=0
            offsets=[0]*len(outs)
            chunk=memoryview(block)
            for i in range(j,q):
                line_offset=row_after(block,int(pos[i]),line_offset)
                for k,(out,sel) in enumerate(zip(outs,select)):
                    if sel[i]:
                        out.write(chunk[offsets[k]:line_offset]);out.write(formats[i]);offsets[k]=line_offset
            for out,p in zip(outs,offsets):out.write(chunk[p:])
            j=q;previous=last
        for i in range(j,len(pos)):
            for out,sel in zip(outs,select):
                if sel[i]:out.write(formats[i])
    assert nr==int(expected['baseline_rows']) and h.hexdigest()==expected['baseline_sha256_expected'],(ch,sp,nr,h.hexdigest())
    for out in outs:out.flush()
    return h.hexdigest()
def temporary(path):
    # Windows cache manager may keep these short-lived writable files in cache.
    fd=os.open(str(path),os.O_RDWR|os.O_CREAT|os.O_TRUNC|os.O_SHORT_LIVED|os.O_BINARY)
    return os.fdopen(fd,'w+b',buffering=2**20)
def run_pair(ch,sp,arms,expected):
    tag=f'chr{ch}.{sp}'
    folder=OUT/'calls'/tag; source=REST/'paired-calls'/tag
    todo=[arm for arm in arms if not (folder/(arm+'.json')).is_file()]
    if not todo:return
    started=time.monotonic()
    with np.load(source/'added-sites.npz') as pool, np.load(folder/'draws.npz') as ix:
        pos=pool['pos19'];ref=pool['ref'];alt=pool['alt'];dose=pool['dosage']
        tv=pool['transversion'].astype(bool)
        select=[]
        for arm in todo:
            sel=np.zeros(len(pos),dtype=bool)
            if arm=='tv_check':sel=tv
            elif arm=='full_check':sel[:]=True
            else:sel[ix[arm]]=True
            select.append(sel)
        any_sel=np.logical_or.reduce(select)
        pos=pos[any_sel]
        chb=('23' if ch=='X' else ch).encode()
        zero=b'\t0'*73+b'\n'
        fmt=[b'\t'.join([chb,str(int(p)).encode(),r,a,str(int(d)).encode()])+zero for p,r,a,d in zip(pos,ref[any_sel],alt[any_sel],dose[any_sel])]
        select=[s[any_sel] for s in select]
    paths=[folder/(arm+'.work.gt') for arm in todo]
    jobs=[]
    try:
        with ExitStack() as stack:
            outs=[stack.enter_context(temporary(p)) for p in paths]
            base=SCORED/(tag+'.gt')
            sha=merged_pair(base,outs,pos,fmt,select,ch,sp,expected)
            mask=GEN/'genome-calls'/(tag+'.mask.bed')
            assert digest(mask)==expected['mask_sha256']
            for arm,path in zip(todo,paths):
                dest=folder/(arm+'.part.tsv')
                cmd=[EXE,'-g',path,'-r',mask,*PARAMS,'-o',dest]
                p=subprocess.Popen(list(map(str,cmd)),stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
                jobs.append((p,arm,dest))
            for p,arm,dest in jobs:
                _,err=p.communicate()
                assert p.returncode==0,(p.returncode,err)
                normalized=dest.read_bytes().replace(b'\r\n',b'\n')
                assert normalized.startswith(b'ID\tchrom\tstart\tend\tslod\n')
                if arm.endswith('_check'):
                    mode='transversions' if arm=='tv_check' else 'restored'
                    ref=source/(mode+'.ibd.tsv')
                    assert digest(ref)==expected['tv_calls_sha256' if mode=='transversions' else 'full_calls_sha256']
                    assert ref.read_bytes().replace(b'\r\n',b'\n')==normalized,(tag,arm,'stock mismatch')
                calls=folder/(arm+'.ibd.tsv')
                dest.replace(calls)
                dump(folder/(arm+'.json'),dict(arm=arm,chrom=ch,specimen=sp,baseline_verified_sha256=sha,mask_verified_sha256=expected['mask_sha256'],selected=int(select[todo.index(arm)].sum()),sha256=digest(calls),normalized_sha256=hashlib.sha256(normalized).hexdigest(),tracts=normalized.count(b'\n')-1))
    finally:
        for p,_,_ in jobs:
            if p.poll() is None:p.terminate();p.wait()
        for path in paths:path.unlink(missing_ok=True)
    print(tag,','.join(todo),round(time.monotonic()-started,1),'s',flush=True)
def main():
    current=psutil.Process()
    current.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    allowed=current.cpu_affinity()
    current.cpu_affinity([8,14] if {8,14} <= set(allowed) else allowed[:2])
    manifest=json.loads((OUT/'manifest.json').read_text())
    assert digest(EXE)==manifest['exe_sha256'] and digest(OUT/'inputs.tsv')==manifest['inputs_sha256']
    with (OUT/'inputs.tsv').open() as f:
        entries={(r['chrom'],r['specimen']):r for r in csv.DictReader(f,delimiter='\t')}
    for ch in ['22','X']+CHROM[:-2]:
        for sp in SPEC:
            r=entries[ch,sp];tag=f'chr{ch}.{sp}'
            assert digest(REST/'paired-calls'/tag/'added-sites.npz')==r['pool_sha256']
            if ch in ('22','X') and sp=='Altai':run_pair(ch,sp,['tv_check','full_check'],r)
            run_pair(ch,sp,['local1','global1'],r)
            run_pair(ch,sp,['local2','local3'],r)
    print('Complete 69 genotype tables x four draws',flush=True)
if __name__=='__main__':
    main()
