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
tau=2*math.pi; omega=(math.sqrt(5)-1)/2; amp=.035; N=256
xs=[i/N for i in range(N)]
def h(x):return x+amp*math.sin(tau*x)
def hp(x):return 1+tau*amp*math.cos(tau*x)
def g(x):return math.cos(tau*3*x)
ks=[k if k<N//2 else k-N for k in range(N)]
den=[cmath.exp(1j*tau*math.remainder(k*omega,1))-1 for k in ks];den[0]=1
def solve(y,back):
 y=fft(y);y[0]=0;return [z.real for z in fft([a/(-d.conjugate() if back else d) for a,d in zip(y,den)],True)]
ai=[1/(hp(x)*hp(x+omega)) for x in xs]; flux=solve([hp(x)*g(h(x)) for x in xs],True)
c=-sum(a*b for a,b in zip(ai,flux))/sum(ai)
ww=solve([a*(v+c) for a,v in zip(ai,flux)],False)
c=-sum(hp(x)*v for x,v in zip(xs,ww))/N
modes=[(k,val/N) for k,val in zip(ks,fft([v+c for v in ww])) if abs(val/N)>3e-12]
def inv(x,b):
 y=x
 for _ in range(6):
  e=[v*cmath.exp(1j*tau*k*y) for k,v in modes]
  w=sum(e).real; wp=sum(1j*tau*k*u for (k,_),u in zip(modes,e)).real
  y-=(y-b*w-x)/(1-b*wp)
 return y
errs=[]
for b in (.0004,.0002,.0001,.00005):
 vals=[]
 for x in xs:
  y=inv(x,b); H=h(y)
  e=h(inv(x+omega,b))+h(inv(x-omega,b))-2*H+4*math.sin(math.pi*omega)**2*amp*math.sin(tau*y)-b*g(H)
  vals.append(abs(e))
 err=max(vals);errs.append(err);print('b',b,'residual',format(err,'.9g'),'residual/b^2',format(err/b**2,'.8g'))
ratios=[x/y for x,y in zip(errs,errs[1:])]; assert all(3.8<ratio<4.2 for ratio in ratios)
print('ratios',ratios,'modes',len(modes),'end',local(),'seconds',round(time.perf_counter()-st,4))