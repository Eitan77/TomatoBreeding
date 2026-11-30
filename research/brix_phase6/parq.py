import struct, io, ctypes, ctypes.util, gzip
from thrift.protocol.TCompactProtocol import TCompactProtocol
from thrift.transport.TTransport import TMemoryBuffer
from thrift.Thrift import TType
import numpy as np, pandas as pd

def val(p,t):
 if t==TType.STRUCT:
  d={};p.readStructBegin()
  while True:
   _,t,k=p.readFieldBegin()
   if t==TType.STOP:break
   d[k]=val(p,t);p.readFieldEnd()
  p.readStructEnd();return d
 if t==TType.LIST or t==TType.SET:
  tt,n=p.readListBegin(); v=[val(p,tt) for _ in range(n)];p.readListEnd();return v
 return {TType.BOOL:p.readBool,TType.BYTE:p.readByte,TType.I16:p.readI16,TType.I32:p.readI32,TType.I64:p.readI64,TType.DOUBLE:p.readDouble,TType.STRING:p.readBinary}[t]()
def parse(b):
 tr=TMemoryBuffer(b); p=TCompactProtocol(tr); d=val(p,TType.STRUCT);return d,tr.cstringio_buf.tell()
def meta(b):return parse(b[-8-struct.unpack('<I',b[-8:-4])[0]:-8])[0]

sn=ctypes.CDLL('libsnappy.so.1');sn.snappy_uncompress.argtypes=[ctypes.c_void_p,ctypes.c_size_t,ctypes.c_void_p,ctypes.POINTER(ctypes.c_size_t)]
def decomp(b,codec,n):
 if codec==0:return b
 if codec==1:
  out=ctypes.create_string_buffer(n);s=ctypes.c_size_t(n);assert sn.snappy_uncompress(b,len(b),out,ctypes.byref(s))==0 and s.value==n;return out.raw
 if codec==2:return gzip.decompress(b)
 raise ValueError(codec)
def hybrid(b,width,n):
 out=[];i=0;got=0
 while got<n:
  h=0;s=0
  while True:
   v=b[i];i+=1;h|=(v&127)<<s;s+=7
   if v<128:break
  if h&1:
   k=(h>>1)*8;size=k*width//8;raw=b[i:i+size];i+=size
   if width==0:a=np.zeros(k,dtype=np.int32)
   else:
    bits=np.unpackbits(np.frombuffer(raw,dtype=np.uint8),bitorder='little').reshape(k,width);a=bits@ (1<<np.arange(width,dtype=np.int32))
  else:
   k=h>>1;size=(width+7)//8;a=np.full(k,int.from_bytes(b[i:i+size],'little'),dtype=np.int32);i+=size
  out.append(a);got+=k
 return np.concatenate(out)[:n] if out else np.empty(0,dtype=int)
def plain(b,t,n):
 if t==6:
  a=[];i=0
  for _ in range(n):
   l=struct.unpack_from('<I',b,i)[0];i+=4;a.append(b[i:i+l].decode('utf8'));i+=l
  return np.array(a,dtype=object)
 if t==0:return np.unpackbits(np.frombuffer(b,dtype=np.uint8),bitorder='little')[:n].astype(bool)
 return np.frombuffer(b,dtype={1:'<i4',2:'<i8',4:'<f4',5:'<f8'}[t],count=n)
def read(b,cols=None):
 m=meta(b);out={}
 for rg in m[4]:
  for c in rg[1]:
   d=c[3];name=d[3][0].decode();typ=d[1];codec=d[4];pos=d.get(11,d[9]);remaining=d[5];dicts=None;res=[]
   if cols is not None and name not in cols:continue
   while remaining>0:
    h,s=parse(b[pos:pos+2048]);pos+=s;raw=decomp(b[pos:pos+h[3]],codec,h[2]);pos+=h[3]
    if h[1]==2:dicts=plain(raw,typ,h[7][1]);continue
    assert h[1]==0,h
    nn,enc=h[5][1],h[5][2];l=struct.unpack_from('<I',raw)[0];defs=hybrid(raw[4:4+l],1,nn).astype(bool);payload=raw[4+l:];n=int(defs.sum())
    if n:
     if enc in (2,8):a=dicts[hybrid(payload[1:],payload[0],n)]
     elif enc==0:a=plain(payload,typ,n)
     else:raise ValueError(enc)
    else:a=np.array([])
    if typ==6:arr=np.full(nn,None,dtype=object)
    else:arr=np.full(nn,np.nan)
    arr[defs]=a;res.append(arr);remaining-=nn
   assert remaining==0
   out.setdefault(name,[]).extend(res)
 return pd.DataFrame({k:np.concatenate(v) for k,v in out.items()})
