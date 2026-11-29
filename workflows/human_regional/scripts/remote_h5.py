import io,sys,urllib.request,time,os,threading,tempfile
from pathlib import Path
import h5py
ROOT=Path(os.environ.get('HU2_CACHE_DIR',str(Path(tempfile.gettempdir())/'human_part2_ranges')))
ROOT.mkdir(parents=True,exist_ok=True)

class HTTPFile(io.RawIOBase):
    def __init__(self,url,size,block=65536):
        self.url=url;self.size=size;self.pos=0;self.block=block;self.calls=0;self.read_trace=[]
        self.cache=ROOT/'range_cache'/str(block);self.cache.mkdir(parents=True,exist_ok=True)
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):
        self.pos=n if whence==0 else self.pos+n if whence==1 else self.size+n
        if self.pos<0:raise ValueError('negative seek')
        return self.pos
    def fetch(self,start):
        stop=min(start+self.block,self.size);p=self.cache/f'{start}.bin'
        if p.exists():return p.read_bytes()
        if self.block<1048576:
            bigstart=start//1048576*1048576;bp=self.cache.parent/'1048576'/f'{bigstart}.bin'
            if bp.exists():
                with bp.open('rb') as f:f.seek(start-bigstart);return f.read(stop-start)
        for attempt in range(4):
            try:
                req=urllib.request.Request(self.url,headers={'Range':f'bytes={start}-{stop-1}'})
                with urllib.request.urlopen(req,timeout=45) as r:
                    assert r.status==206 and r.headers.get('Content-Range')==f'bytes {start}-{stop-1}/{self.size}'
                    b=r.read()
                assert len(b)==stop-start
                tmp=p.with_suffix(f'.{os.getpid()}.{threading.get_ident()}.part');tmp.write_bytes(b);tmp.replace(p);self.calls+=1
                return b
            except Exception:
                if attempt==3:raise
                time.sleep(attempt+1)
    def read(self,n=-1):
        self.read_trace.append((self.pos,n))
        end=min(self.size,self.pos+(self.size-self.pos if n<0 else n));out=[]
        while self.pos<end:
            start=self.pos//self.block*self.block;b=self.fetch(start);take=min(end-self.pos,len(b)-(self.pos-start))
            out.append(b[self.pos-start:self.pos-start+take]);self.pos+=take
        return b''.join(out)
    def readinto(self,b):
        data=self.read(len(b));b[:len(data)]=data;return len(data)

