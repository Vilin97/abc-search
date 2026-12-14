"""GPU residue membership, with exact host-side arithmetic and factoring."""
import argparse
from math import gcd, isqrt
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

import numpy as np

from runner import BUILD, FLOOR, RUN

COMMON=r'''
uint invocation_index() {
    uint group=gl_WorkGroupID.y*gl_NumWorkGroups.x+gl_WorkGroupID.x;
    return group*gl_WorkGroupSize.x+gl_LocalInvocationID.x;
}
uint hash_key(uint value) {
    value ^= value >> 16;
    value *= 0x7feb352du;
    value ^= value >> 15;
    value *= 0x846ca68bu;
    return value ^ (value >> 16);
}
const uint EMPTY=0xffffffffu;
uniform uint size,slot_mask,bloom_mask,modulus;
uniform uint reciprocal_high,reciprocal_low;
uniform uint second_modulus,second_reciprocal_high,second_reciprocal_low;
uint reduce_word(uint high,uint word,uint modulus,uint reciprocal_high,uint reciprocal_low) {
    if(high==0u && word<modulus) return word;
    uint hi0,lo0,hi1,lo1,hi2,lo2;
    umulExtended(word,reciprocal_low,hi0,lo0);
    umulExtended(high,reciprocal_low,hi1,lo1);
    umulExtended(word,reciprocal_high,hi2,lo2);
    uint middle=lo1+lo2;
    uint carry=uint(middle<lo1)+uint(middle+hi0<middle);
    uint quotient=high*reciprocal_high+hi1+hi2+carry;
    uint upper,lower;
    umulExtended(quotient,modulus,upper,lower);
    uint residue=word-lower;
    uint top=high-upper-uint(word<lower);
    return (top>0u || residue>=modulus) ? residue-modulus : residue;
}
uint residue_at(uint row,uint modulus,uint reciprocal_high,uint reciprocal_low) {
    uint r=raw[row+3u];
    if(r>=modulus) r%=modulus;
    r=reduce_word(r,raw[row+2u],modulus,reciprocal_high,reciprocal_low);
    r=reduce_word(r,raw[row+1u],modulus,reciprocal_high,reciprocal_low);
    return reduce_word(r,raw[row],modulus,reciprocal_high,reciprocal_low);
}
uint key_at(uint i) {
    uint row=i*5u;
    uint r=residue_at(row,modulus,reciprocal_high,reciprocal_low);
    if(second_modulus==0u) return min(r,modulus-r);
    uint s=residue_at(row,second_modulus,second_reciprocal_high,second_reciprocal_low);
    uint opposite_r=r==0u ? 0u : modulus-r;
    uint opposite_s=s==0u ? 0u : second_modulus-s;
    if(r>opposite_r || (r==opposite_r && s>opposite_s)) {
        r=opposite_r;
        s=opposite_s;
    }
    // The CPU verifies the full modulus for every matching fingerprint.
    uint key=hash_key(r)^hash_key(s+0x9e3779b9u);
    return min(key,EMPTY-1u);
}
'''

BUILD_TABLE=r'''
#version 430
layout(local_size_x=256) in;
layout(std430,binding=0) readonly buffer Input { uint raw[]; };
layout(std430,binding=1) buffer Table { uint slots[]; };
layout(std430,binding=2) buffer Filter { uint bloom[]; };
uniform uint modulus_radical;
'''+COMMON+r'''
void main() {
    uint i=invocation_index();
    if(i>=size) return;
    uint a=raw[5u*i+4u];
    uint b=modulus_radical;
    while(b>1u) {
        uint remainder=a%b;
        a=b;
        b=remainder;
    }
    if(b!=1u) return;
    uint key=key_at(i);
    uint symbol=hash_key(key);
    uint h=symbol&bloom_mask;
    atomicOr(bloom[h>>5],1u<<(h&31u));
    uint index=symbol&slot_mask;
    while(true) {
        uint old=atomicCompSwap(slots[index],EMPTY,key);
        if(old==EMPTY || old==key) break;
        index=(index+1u)&slot_mask;
    }
}
'''

LOOKUP=r'''
#version 430
layout(local_size_x=256) in;
layout(std430,binding=0) readonly buffer Input { uint raw[]; };
layout(std430,binding=1) readonly buffer Table { uint slots[]; };
layout(std430,binding=2) readonly buffer Filter { uint bloom[]; };
layout(std430,binding=3) buffer Output { uint count; uint indices[]; };
'''+COMMON+r'''
void main() {
    uint i=invocation_index();
    if(i>=size) return;
    uint key=key_at(i);
    uint symbol=hash_key(key);
    uint h=symbol&bloom_mask;
    if((bloom[h>>5]&(1u<<(h&31u)))==0u) return;
    uint index=symbol&slot_mask;
    while(true) {
        uint entry=slots[index];
        if(entry==key) {
            uint at=atomicAdd(count,1u);
            indices[at]=i;
            return;
        }
        if(entry==EMPTY) return;
        index=(index+1u)&slot_mask;
    }
}
'''

TOTAL=re.compile(r"tested (\d+) reported (\d+) seconds ([\d.]+)")

def modulus_parts(modulus, radical):
    maximum=(1<<32)-1
    if not 2<=modulus<(1<<64) or not 1<=radical<=maximum:
        raise ValueError("invalid GPU modulus or radical")
    if modulus<=maximum:
        return modulus,0
    for p in range(2,isqrt(radical)+1):
        if radical%p or modulus%p:
            continue
        first,second=1,modulus
        while second%p==0:
            first*=p
            second//=p
        if 2<=first<=maximum and 2<=second<=maximum and gcd(first,second)==1:
            return first,second
    raise ValueError("GPU modulus needs two factors that each fit in 32 bits")

class Device:
    def __init__(self,low,high):
        import moderngl
        self.context=moderngl.create_standalone_context(require=430,backend="egl")
        if "llvmpipe" in self.context.info["GL_RENDERER"].lower():
            raise RuntimeError("EGL selected software rendering")
        self.group_limits=self.context.info["GL_MAX_COMPUTE_WORK_GROUP_COUNT"]
        block_limit=self.context.info["GL_MAX_SHADER_STORAGE_BLOCK_SIZE"]
        capacity=1<<(2*len(low)).bit_length()
        bloom_count=max(32,1<<(24*len(low)).bit_length())
        output_size=4*(len(high)+1)
        if max(low.nbytes,high.nbytes,4*capacity,bloom_count//8,output_size)>block_limit:
            raise RuntimeError("candidate pool exceeds the GPU storage block limit")
        self.build=self.context.compute_shader(BUILD_TABLE)
        self.look=self.context.compute_shader(LOOKUP)
        self.low_size=len(low)
        self.high_size=len(high)
        self.low=self.context.buffer(memoryview(low))
        self.high=self.context.buffer(memoryview(high))
        self.table=self.context.buffer(reserve=4*capacity)
        self.bloom=self.context.buffer(reserve=bloom_count//8)
        self.output=self.context.buffer(reserve=output_size)
        for shader,size in ((self.build,self.low_size),(self.look,self.high_size)):
            shader["size"].value=size
            shader["slot_mask"].value=capacity-1
            shader["bloom_mask"].value=bloom_count-1

    def dispatch(self,shader,length):
        groups=(length+255)//256
        width=min(groups,self.group_limits[0])
        height=(groups+width-1)//width
        if height>self.group_limits[1]:
            raise RuntimeError("candidate pool exceeds GPU dispatch limits")
        shader.run(group_x=width,group_y=height)
        error=self.context.error
        if error!="GL_NO_ERROR":
            raise RuntimeError(f"OpenGL compute dispatch failed: {error}")

    def matching(self,modulus,indices,radical=1):
        ctx=self.context
        self.table.clear(chunk=b"\xff"*4)
        self.bloom.clear()
        self.output.write(b"\x00"*4)
        self.table.bind_to_storage_buffer(1)
        self.bloom.bind_to_storage_buffer(2)
        first,second=modulus_parts(modulus,radical)
        reciprocal=(1<<64)//first
        second_reciprocal=(1<<64)//second if second else 0
        for shader in (self.build,self.look):
            shader["modulus"].value=first
            shader["reciprocal_high"].value=reciprocal>>32
            shader["reciprocal_low"].value=reciprocal&0xffffffff
            shader["second_modulus"].value=second
            shader["second_reciprocal_high"].value=second_reciprocal>>32
            shader["second_reciprocal_low"].value=second_reciprocal&0xffffffff
        self.build["modulus_radical"].value=radical
        self.low.bind_to_storage_buffer(0)
        self.dispatch(self.build,self.low_size)
        ctx.memory_barrier()
        self.high.bind_to_storage_buffer(0)
        self.output.bind_to_storage_buffer(3)
        self.dispatch(self.look,self.high_size)
        ctx.memory_barrier()
        length=int.from_bytes(self.output.read(size=4),"little")
        if length>self.high_size:
            raise RuntimeError("GPU output exceeds the candidate pool")
        indices.write_bytes(self.output.read(size=4*length,offset=4) if length else b"")
        return length

def run(low_path,high_path,quality,moduli):
    low=np.memmap(low_path,dtype="<u4",mode="r").reshape(-1,5)
    high=np.memmap(high_path,dtype="<u4",mode="r").reshape(-1,5)
    started=time.monotonic()
    try:
        gpu=Device(low,high)
    except Exception as error:
        print(f"GPU setup unavailable, using CPU for this shard: {error}",file=sys.stderr,flush=True)
        gpu=None
    tests=reports=0
    with tempfile.TemporaryDirectory(dir=RUN) as temp:
        indices=Path(temp)/"indices.bin"
        for modulus,rad in moduli:
            args=[str(low_path),FLOOR,quality,701,str(high_path),modulus,rad]
            selected=False
            if gpu is not None:
                try:
                    gpu.matching(modulus,indices,rad)
                    selected=True
                except Exception as error:
                    print(f"GPU residue pass failed, using CPU for modulus {modulus}: {error}",
                          file=sys.stderr,flush=True)
            command=[str(BUILD),"gpu-cross-factor" if selected else "cross-factor",*map(str,args)]
            if selected:
                command.append(str(indices))
            results=subprocess.run(command,text=True,check=True,stderr=subprocess.PIPE)
            match=TOTAL.search(results.stderr)
            if match is None:
                raise ValueError(results.stderr)
            tests+=int(match[1])
            reports+=int(match[2])
    print(f"tested {tests} reported {reports} seconds {time.monotonic()-started:.6f}",file=sys.stderr,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("low",type=Path)
    parser.add_argument("high",type=Path)
    parser.add_argument("quality",type=float)
    parser.add_argument("moduli",nargs="+")
    args=parser.parse_args()
    run(args.low,args.high,args.quality,[tuple(map(int,m.split(":"))) for m in args.moduli])
