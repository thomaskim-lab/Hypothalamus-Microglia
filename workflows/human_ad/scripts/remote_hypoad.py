"""Validated HTTP range reader for the public HypoAD release.

Set HYPOAD_CACHE_DIR to a directory with sufficient space (~12 GB for the
primary-data ranges). No data are fetched when running the packaged analysis.
"""
import io,os,time,urllib.request
from pathlib import Path
class HTTPFile(io.RawIOBase):
    def __init__(self,url,size):
        self.url=url;self.size=size;self.pos=0;self.unit=16*1048576
        self.cache=Path(os.environ.get('HYPOAD_CACHE_DIR','hypoad_http_cache'))
        self.cache.mkdir(parents=True,exist_ok=True)
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):
        self.pos=n if whence==0 else self.pos+n if whence==1 else self.size+n
        if self.pos<0:raise ValueError('negative seek')
        return self.pos
    def fetch(self,start):
        path=self.cache/f'{start}.bin';stop=min(start+self.unit,self.size)
        if path.exists():
            assert path.stat().st_size==stop-start
            return path
        for attempt in range(6):
            try:
                req=urllib.request.Request(self.url,headers={'Range':f'bytes={start}-{stop-1}'})
                with urllib.request.urlopen(req,timeout=120) as response:
                    assert response.status==206
                    assert response.headers['Content-Range']==f'bytes {start}-{stop-1}/{self.size}'
                    data=response.read()
                assert len(data)==stop-start
                temporary=path.with_suffix('.part');temporary.write_bytes(data);temporary.replace(path)
                return path
            except Exception:
                if attempt==5:raise
                time.sleep(5+attempt*5)
    def read(self,n=-1):
        end=min(self.size,self.size if n<0 else self.pos+n);parts=[]
        while self.pos<end:
            start=self.pos//self.unit*self.unit
            path=self.fetch(start);offset=self.pos-start;take=min(end-self.pos,path.stat().st_size-offset)
            with path.open('rb') as stream:
                stream.seek(offset);parts.append(stream.read(take))
            self.pos+=take
        return b''.join(parts)
    def readinto(self,buffer):
        data=self.read(len(buffer));buffer[:len(data)]=data;return len(data)
