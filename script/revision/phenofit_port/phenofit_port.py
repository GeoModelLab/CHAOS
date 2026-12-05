import numpy as np, math
def klos(p,t):
    a1,a2,b1,b2,c,B1,B2,m1,m2,q1,q2,v1,v2=p
    with np.errstate(all='ignore'):
        return (a1*t+b1)+(a2*t*t+b2*t+c)*(1/(1+q1*np.exp(-B1*(t-m1)))**v1-1/(1+q2*np.exp(-B2*(t-m2)))**v2)
def goal(p,y,t,w):
    if not np.all(np.isfinite(p)): return 9999.0
    pr=klos(p,t)
    if not np.all(np.isfinite(pr)): return 9999.0
    return float(np.sum((y-pr)**2*w))
def vmmin(b,fn,maxit=1000,reltol=1.490116119384766e-08):
    n=len(b); b=np.array(b,float)
    def gr(x):
        g=np.zeros(n)
        for i in range(n):
            e=1e-3; xp=x.copy(); xp[i]=x[i]+e; v1=fn(xp); xp[i]=x[i]-e; v2=fn(xp); g[i]=(v1-v2)/(2*e)
            if not math.isfinite(g[i]): raise ValueError('non-finite finite-difference value')
        return g
    stepredn,acctol,reltest=0.2,1e-4,10.0
    f=fn(b)
    if not math.isfinite(f): raise ValueError('initial value not finite')
    Fmin=f; funcount=gradcount=1; g=gr(b); it=1; ilast=gradcount; B=np.eye(n); fail=1
    while True:
        if ilast==gradcount: B=np.eye(n)
        X=b.copy(); c=g.copy()
        t=np.zeros(n); gradproj=0.0
        for i in range(n):
            s=0.0
            for j in range(n): s-=B[i,j]*c[j] if j<=i else B[j,i]*c[j]
            t[i]=s; gradproj+=s*c[i]
        if gradproj<0:
            steplength=1.0; accpoint=False
            while True:
                count=0
                for i in range(n):
                    b[i]=X[i]+steplength*t[i]
                    if reltest+X[i]==reltest+b[i]: count+=1
                if count<n:
                    f=fn(b); funcount+=1
                    accpoint=math.isfinite(f) and (f<=Fmin+gradproj*steplength*acctol)
                    if not accpoint: steplength*=stepredn
                if count==n or accpoint: break
            enough=abs(f-Fmin)>reltol*(abs(Fmin)+reltol)
            if not enough: count=n; Fmin=f
            if count<n:
                Fmin=f; g=gr(b); gradcount+=1; it+=1; D1=0.0
                for i in range(n):
                    t[i]=steplength*t[i]; c[i]=g[i]-c[i]; D1+=t[i]*c[i]
                if D1>0:
                    D2=0.0
                    for i in range(n):
                        s=0.0
                        for j in range(n): s+=B[i,j]*c[j] if j<=i else B[j,i]*c[j]
                        X[i]=s; D2+=s*c[i]
                    D2=1.0+D2/D1
                    for i in range(n):
                        for j in range(i+1): B[i,j]+=(D2*t[i]*t[j]-X[i]*t[j]-t[i]*X[j])/D1
                else: ilast=gradcount
            else:
                if ilast<gradcount: count=0; ilast=gradcount
        else:
            count=0
            if ilast==gradcount: count=n
            else: ilast=gradcount
        if it>=maxit: break
        if gradcount-ilast>2*n: ilast=gradcount
        if not (count!=n or ilast!=gradcount): fail=0; break
    return b,Fmin,fail
def quantile7(x,p):
    x=np.sort(x); h=(len(x)-1)*p; lo=int(math.floor(h)); hi=min(lo+1,len(x)-1); return x[lo]+(h-lo)*(x[hi]-x[lo])
def check_input(y,alpha=.02,wmin=.02,nptperyear=60,maxgap=15):
    y=np.array(y,float); y0=y.copy(); n=len(y); w=np.ones(n)
    ylu=[max(quantile7(y,alpha/2),0),quantile7(y,1-alpha/2)]
    y[y<ylu[0]]=ylu[0]
    w[(y0<ylu[0])|(y0>y0.max())]=wmin
    std=np.std(y,ddof=1)
    left=y[[0]+list(range(0,n-2))+[n-2]]; right=y[[1]+list(range(2,n))+[n-1]]; ymov=(left+right)/2
    hw=math.ceil(nptperyear/36); ymov2=np.array([y[max(0,i-hw):min(n,i+hw+1)].mean() for i in range(n)])
    sp=(abs(y-ymov)>2*std)|(abs(y-ymov2)>2*std); y[sp]=np.nan
    w[np.isnan(y)]=wmin; w[w<=wmin]=wmin
    if sp.any():
        ok=~np.isnan(y); idx=np.arange(n); yi=np.interp(idx,idx[ok],y[ok]); 
        yi[idx<idx[ok][0]]=ylu[0]; yi[idx>idx[ok][-1]]=ylu[0]; y=yi
    return y,w,ylu
def wbisquare(y,yfit,w,wmin=.2):
    wn=w.copy(); lo,hi=yfit.min(),yfit.max(); A=hi-lo; re=yfit-y; ra=abs(re); sc=6*np.median(ra)
    I=(re>0)&(re<sc)&(yfit>0.3*A+lo); wn[I]=(1-(ra[I]/sc)**2)**2*w[I]
    wn[ra>=sc]=wmin; wn[wn<wmin]=wmin; return wn
def priors(y,t,w):
    wm=.5
    if (w>=wm).sum()/len(y)<.4: wm=0
    mx=y[w>=wm].max(); mn=y[w>=wm].min(); dmx=t[np.argmax(y)]; d1=(dmx+t[0])/2; d2=(t[-1]+dmx)/2
    a1=a2=0; b1=mn; b2=0; c=.2*mx; B1=4/(dmx-d1); B2=3.2/(d2-dmx); m1=d1+.5*(dmx-d1); m2=dmx+.5*(d2-dmx)
    return [[a1,a2,b1,b2,c,B1,B2,m1,m2,.5,.5,2,2],[a1,a2,b1,.01,0,B1,B2,m1,d2,.5,1,2,4],[a1,a2,b1,b2,c,B1,B2,d1,m2,.5,.5,2,2],[a1,a2,b1,b2,c,B1,B2,m1,d2,.5,.5,2,2],[a1,a2,b1,b2,c,B1,B2,d1,m2,.5,.5,2,2]]
def run_opt(P,y,t,w):
    res=[]
    for p0 in P:
        try: res.append(vmmin(p0,lambda p:goal(p,y,t,w)))
        except Exception: res.append((np.full(13,np.nan),np.nan,9999))
    return res
def fit(y,t,w,ylu,iters=2):
    P=priors(y,t,w); par=None; tout=np.arange(t[0],t[-1]+1,dtype=float); A=ylu[1]-ylu[0]; w=w.copy()
    for i in range(iters):
        res=run_opt(P,y,t,w); vals=[r[1] if np.isfinite(r[1]) else np.inf for r in res]
        if not np.isfinite(min(vals)): continue
        b=int(np.argmin(vals)); opt=res[b]
        if opt[2]!=0:
            try: opt=vmmin(opt[0],lambda p:goal(p,y,t,w))
            except Exception: pass
        rmse=math.sqrt(opt[1])/len(t)
        if opt[2]!=0 and rmse>0.1*A: continue
        par=np.array(opt[0]); Pn=P[:len(P)-1]+[list(par)]; P=[]
        for q in Pn:
            if not any(np.array_equal(q,r) for r in P): P.append(list(q))
        w=wbisquare(y,klos(par,t),w)
    return par,tout
def gu(par,tout,ylu):
    x=klos(par,tout); h=1e-4
    d=(klos(par,tout+h)-klos(par,tout-h))/(2*h); x=np.where(x<ylu[0],ylu[0],x)
    n=len(tout); hs=int(np.argmax(x))+1
    if hs<5 or hs>n-5: return [np.nan]*4
    si=int(np.argmax(d[:hs-5])); ei=int(np.argmin(d[hs+5-1:]))+1+hs-1   # R: which.min(der1[(hs+5):n]) + hs  (1-based)
    sos,eos=tout[si],tout[ei]; rsp,rau=d[si],d[ei]; rl=x[si]-rsp*sos; sl=x[ei]-rau*eos; base,top=x.min(),x.max()
    UD=(base-rl)/rsp; SD=(top-rl)/rsp; DD=(top-sl)/rau; RD=(base-sl)/rau
    m=(tout>=SD)&(tout<=DD)
    if m.sum()>3:
        a,b=np.polyfit(tout[m],x[m],1); DD=(sl-b)/(a-rau)
    r=lambda v: min(max(float(np.floor(v+.5)) if np.isfinite(v) else np.nan,tout[0]),tout[-1])
    return [r(UD)-365,r(SD)-365,r(DD)-365,r(RD)-365]
RING_DOY=(np.arange(1,61)-.5)*(365/60)
def rround(v): return np.floor(v+.5)  # R rounds half to even; ring doys never fall on .5 except exact cases
def phenofit_dates(rms):
    v=np.array(rms,float); y=(v-np.nanmin(v))/(np.nanmax(v)-np.nanmin(v))
    t=np.array([365+round(d) for d in RING_DOY],float)   # python round = half-even, like R
    yi,w,ylu0=check_input(y)
    good=w>0.1; ylu=[max(yi[good].min(),ylu0[0]),min(yi[good].max(),ylu0[1])]
    par,tout=fit(yi,t,w,ylu)
    if par is None: return [np.nan]*4,None
    return gu(par,tout,ylu),par
