"""Deliver the identical merged GT byte stream to stock IBDmix using bounded Windows pipes."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from queue import Queue, Full
import io
import json
import os
import subprocess
import sys
import threading
import time
import uuid
import numpy as np
import psutil
import pywintypes
import win32file
import win32pipe
from design import OUT,REST,GEN,SCORED,EXE,CHROM,SPEC,SEEDS,PARAMS,digest,dump
import run_control as raw
import hashlib

class Stream(io.RawIOBase):
    def __init__(self, path):
        super().__init__()
        self.path=path
        self.handles=[win32pipe.CreateNamedPipe(path,win32pipe.PIPE_ACCESS_OUTBOUND,win32pipe.PIPE_TYPE_BYTE|win32pipe.PIPE_WAIT,2,1024**2,1024**2,5000,None) for _ in range(2)]
        self.q=Queue(maxsize=4);self.done=threading.Event();self.error=None
    def writable(self):return True
    def serve(self):
        try:
            for i,h in enumerate(self.handles):
                try:win32pipe.ConnectNamedPipe(h,None)
                except pywintypes.error as exc:
                    if exc.winerror not in (535,232):raise
                if i==0:
                    # CLI11 checks that the path exists, opening a short-lived first connection.
                    h.Close()
                    continue
                while True:
                    chunk=self.q.get()
                    if chunk is None:break
                    win32file.WriteFile(h,chunk)
                win32file.FlushFileBuffers(h)
        except BaseException as exc:self.error=exc
        finally:
            for h in self.handles:h.Close()
            self.done.set()
    def enqueue(self,chunk):
        while not self.done.is_set():
            try:self.q.put(chunk,timeout=.2);return
            except Full:pass
        if self.error:raise RuntimeError('native input pipe failed') from self.error
        raise RuntimeError('native input pipe was closed')
    def write(self,b):
        for off in range(0,len(b),1024**2):self.enqueue(bytes(b[off:off+1024**2]))
        return len(b)
    def finish(self):
        self.enqueue(None)

def call(ch,sp,arms,expected,benchmark=False):
    tag=f'chr{ch}.{sp}'
    folder=OUT/'calls'/tag;source=REST/'paired-calls'/tag
    todo=[a for a in arms if benchmark or not (folder/(a+'.json')).is_file()]
    if not todo:return
    started=time.monotonic()
    with np.load(source/'added-sites.npz') as pool,np.load(folder/'draws.npz') as draws:
        pos=pool['pos19'];ref=pool['ref'];alt=pool['alt'];dose=pool['dosage'];tv=pool['transversion'].astype(bool)
        select=[]
        for arm in todo:
            selected=np.zeros(len(pos),dtype=bool)
            if arm=='tv_check':selected=tv
            elif arm=='full_check':selected[:]=True
            else:selected[draws[arm]]=True
            select.append(selected)
        any_sel=np.logical_or.reduce(select)
        pos=pos[any_sel]
        chb=('23' if ch=='X' else ch).encode()
        zero=b'\t0'*73+b'\n'
        fmt=[b'\t'.join([chb,str(int(p)).encode(),r,a,str(int(d)).encode()])+zero for p,r,a,d in zip(pos,ref[any_sel],alt[any_sel],dose[any_sel])]
        select=[s[any_sel] for s in select]
    mask=GEN/'genome-calls'/(tag+'.mask.bed')
    assert digest(mask)==expected['mask_sha256']
    pipes=[];jobs=[];threads=[]
    try:
        for arm in todo:
            name=r'\\.\pipe\density-ibdmix-'+uuid.uuid4().hex
            pipe=Stream(name)
            pipes.append(pipe)
            t=threading.Thread(target=pipe.serve,daemon=True);threads.append(t);t.start()
            out=folder/(arm+'.stream.part.tsv')
            args=[EXE,'-g',name,'-r',mask,*PARAMS,'-o',out]
            jobs.append((subprocess.Popen(list(map(str,args)),stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS),arm,out))
        with ExitStack() as stack:
            outputs=[stack.enter_context(io.BufferedWriter(pipe,buffer_size=512*1024)) for pipe in pipes]
            sha=raw.merged_pair(SCORED/(tag+'.gt'),outputs,pos,fmt,select,ch,sp,expected)
            for pipe in pipes:pipe.finish()
            for p,arm,out in jobs:
                _,err=p.communicate(timeout=240)
                assert p.returncode==0,(tag,arm,p.returncode,err)
        for p,t in zip(pipes,threads):
            t.join(timeout=5)
            assert p.done.is_set() and p.error is None,p.error
        for idx,(_,arm,part) in enumerate(jobs):
            norm=part.read_bytes().replace(b'\r\n',b'\n')
            assert norm.startswith(b'ID\tchrom\tstart\tend\tslod\n')
            final=folder/(arm+'.ibd.tsv')
            if arm.endswith('_check'):
                mode='transversions' if arm=='tv_check' else 'restored'
                assert norm==(source/(mode+'.ibd.tsv')).read_bytes().replace(b'\r\n',b'\n')
            if benchmark:
                assert part.read_bytes()==final.read_bytes(),(tag,arm,'stream/disk difference')
                part.unlink()
                continue
            part.replace(final)
            dump(folder/(arm+'.json'),dict(arm=arm,chrom=ch,specimen=sp,baseline_verified_sha256=sha,mask_verified_sha256=expected['mask_sha256'],selected=int(select[idx].sum()),sha256=digest(final),normalized_sha256=hashlib.sha256(norm).hexdigest(),tracts=norm.count(b'\n')-1,delivery='Windows byte stream; stock ibdmix.exe'))
    finally:
        for p,_,_ in jobs:
            if p.poll() is None:p.terminate();p.wait()
    print(tag,','.join(todo),'verified pipe/disk' if benchmark else 'pipe',round(time.monotonic()-started,1),'s',flush=True)
if __name__=='__main__':
    if '--test' in sys.argv:
        import csv
        current=psutil.Process();current.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS);current.cpu_affinity([8,14])
        with (OUT/'inputs.tsv').open() as f:
            expected=next(r for r in csv.DictReader(f,delimiter='\t') if r['chrom']=='22' and r['specimen']=='Altai')
        call('22','Altai',['local1','global1'],expected,benchmark=True)
    else:
        raw.run_pair=call
        raw.main()
