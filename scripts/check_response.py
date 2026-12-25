import math,cmath,time
from datetime import datetime,timezone,timedelta
local=lambda:datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="milliseconds")
print('start',local()); st=time.perf_counter()
def fft(v,inv=False):
 a=[complex(x) for x in v]; n=len(a); j=0
 for i in range(1,n):
  bit=n>>1
  while j&bit:j^=bit;bit>>=1
  j^=bit
  if i<j:a[i],a[j]=a[j],a[i]
 m=2
 while m<=n:
  step=cmath.exp((2 if inv else -2)*1j*math.pi/m)
  for start in range(0,n,m):
   w=1
   for k in range(start,start+m//2):
    y=a[k+m//2]*w;x=a[k];a[k]=x+y;a[k+m//2]=x-y;w*=step
  m*=2
 return [x/n for x in a] if inv else a
def jzero(x):
 v=ans=1.
 for i in range(1,60):
  v*=-x*x/(4*i*i);ans+=v
 return ans
def diff3(v):return v[3]-3*v[2]+3*v[1]-v[0]
tau=2*math.pi; alpha=(math.sqrt(5)-1)/2; zz=[i*.12 for i in range(4)]
target=[-5/(8*math.pi**2)*jzero(tau*z) for z in zz]
for q in (34,55,89,144,233,377,610):
 n=1<<(10*q).bit_length(); xs=[i/n for i in range(n)]; phase=[tau*x for x in xs]
 sn=[math.sin(x) for x in phase];cs=[math.cos(x) for x in phase];cp=[math.cos(x+tau*alpha) for x in phase]
 den=[cmath.exp(1j*tau*math.remainder((k if k<=n//2 else k-n)*alpha,1))-1 for k in range(n)];den[0]=1
 def solve(y,back):
  t=fft(y);t[0]=0
  return [a.real for a in fft([v/(-d.conjugate() if back else d) for v,d in zip(t,den)],True)]
 vals=[]
 for z in zz:
  t=z/q;hp=[1+tau*t*c for c in cs];ai=[1/(a*(1+tau*t*c)) for a,c in zip(hp,cp)]
  flux=solve([a*math.cos(q*(x+tau*t*b)) for a,x,b in zip(hp,phase,sn)],True)
  c=-sum(v*y for v,y in zip(flux,ai))/sum(ai)
  w=solve([y*(v+c) for y,v in zip(ai,flux)],False)
  c=-sum(a*v for a,v in zip(hp,w))/n
  vs=[a*(v+c) for a,v in zip(hp,w)]
  vals.append(sum(v*math.cos(q*x) for v,x in zip(vs,phase))/(n*q*q))
 print(q,"max error",round(max(abs(a-b) for a,b in zip(vals,target)),9),"third difference",round(diff3(vals),9))
assert abs(diff3(vals)-diff3(target))<1e-5
print("target", diff3(target),"end",local(),"seconds",round(time.perf_counter()-st,4))