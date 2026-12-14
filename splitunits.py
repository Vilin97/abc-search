"""Disjoint support collisions and mixed-height lattice sampling."""
from runner import connection,add,prefix,trial_primes,RUN,FLOOR,WINNER
import random,math,struct,sys
from itertools import combinations

def save(name,values):
    file=RUN/'pools'/name
    data=b''.join(struct.pack('<QQI',n%2**64,n//2**64,r) for n,r in sorted(values.items()))
    if file.exists():
        assert file.read_bytes()==data
    else:
        tmp=file.with_suffix('.partial')
        tmp.write_bytes(data)
        tmp.replace(file)

def pool(primes,lo,hi,cap):
    result={}
    def visit(i,n,r):
        if n>=lo: result[n]=r
        for j in range(i,len(primes)):
            p=primes[j]
            if r*p>cap or n*p>hi: break
            x=n*p
            while x<=hi:
                visit(j+1,x,r*p)
                x*=p
    visit(0,1,1)
    return result

def wave(k):
    rng=random.Random(117662320+k)
    db=connection()
    start='splitunits-v1-%04d'%k
    primes=trial_primes(199)
    small=primes[:6]
    large=primes[6:]
    rng.shuffle(small)
    rng.shuffle(large)
    h=(22,23,25,24,27,29)[k%6]
    forced=small.pop()
    left=sorted(small[:2]+large[:13])
    right=sorted(small[2:]+large[13:26])
    print(start,left,right,forced,flush=True)
    a=pool(left,10**(h-14),10**h,65000)
    b=pool(right,FLOOR//2,10**h,135000)
    if len(a)>900000: a=dict(rng.sample(sorted(a.items()),900000))
    if len(b)>1200000: b=dict(rng.sample(sorted(b.items()),1200000))
    print(len(a),len(b),flush=True)
    if not a or not b: return
    l,r,m=[start+'-'+s+'.bin' for s in 'lrm']
    save(l,a)
    save(r,b)
    mixed={n:t for d in (a,b) for n,t in d.items() if t<=3000}
    for p in [forced]+large[26:]:
        x=p
        while x<=10**h:
            if x>=10**7: mixed[x]=p
            x*=p
    save(m,mixed)
    def submit(tag,params):
        add(db,start+'-'+tag,params)
    print(len(mixed),flush=True)
    for i in range(24):
        submit('lat-%03d'%i,prefix('lat',m,1.35,1301)+[rng.getrandbits(64),65000,2,i%3])
    count=sum(t<=43 for t in mixed.values())
    for i in range(0,count,100):
        submit('sunit-%06d'%i,prefix('sunit',m,1.35,41)+[i,min(count,i+100),43])
    for i,p in enumerate([forced]+large[26:]):
        for n in (2,3,4,5,7):
            cap=rng.randrange(400,1700)
            lo=rng.randrange(1,cap-16)
            submit('padic-%d-%d'%(p,n),prefix('padic','none',1.35,1301)+
                   [lo,lo+16,cap,p,n,3,int(10**max(3,38/n-1)),10**19])
    target=max(10**6,len(a)*len(b)//8000)
    for q in [1]+large[26:]:
        for e in ([0] if q==1 else range(2,8)):
            for scale in (1,100,10000):
                f=max(2,round(math.log(target*scale/q**e,forced)))
                z=forced**f*q**e
                if z>=2**64 or z<target//5: continue
                submit('cross-%d'%z,prefix('cross-factor',l,1.35,997)+[RUN/'pools'/r,z,forced*q])
    db.commit()
    print('added',db.total_changes,flush=True)

if __name__=='__main__':
    for k in range(*map(int,sys.argv[1:])):
        if WINNER.exists(): break
        wave(k)

