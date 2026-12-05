/* ---- sonified phenology as in the article: a port of the phenofit steps used by the R script (check_input, Klosterman double logistic
   fitted by BFGS from the five phenofit priors with two bisquare iterations, dates of Gu). The fit uses the whole year instead of the
   window found by phenofit::season(); validated against phenofit 0.3.11 (see the repository). ---- */
function pfKlos(p,t){const a1=p[0],a2=p[1],b1=p[2],b2=p[3],c=p[4],B1=p[5],B2=p[6],m1=p[7],m2=p[8],q1=p[9],q2=p[10],v1=p[11],v2=p[12];return(a1*t+b1)+(a2*t*t+b2*t+c)*(1/Math.pow(1+q1*Math.exp(-B1*(t-m1)),v1)-1/Math.pow(1+q2*Math.exp(-B2*(t-m2)),v2));}
function pfGoal(p,y,t,w){let s=0;for(let i=0;i<13;i++)if(!isFinite(p[i]))return 9999;for(let i=0;i<y.length;i++){const pr=pfKlos(p,t[i]);if(!isFinite(pr))return 9999;const d=y[i]-pr;s+=d*d*w[i];}return s;}
function pfBFGS(b0,fn,maxit){const n=b0.length,b=Float64Array.from(b0),reltol=1.490116119384766e-08,stepredn=.2,acctol=1e-4,reltest=10;maxit=maxit||1000;
  const gr=x=>{const g=new Float64Array(n),xp=Float64Array.from(x);for(let i=0;i<n;i++){const e=1e-3;xp[i]=x[i]+e;const v1=fn(xp);xp[i]=x[i]-e;const v2=fn(xp);xp[i]=x[i];g[i]=(v1-v2)/(2*e);if(!isFinite(g[i]))throw new Error("non-finite gradient");}return g;};
  let f=fn(b);if(!isFinite(f))throw new Error("initial value not finite");let Fmin=f,gradcount=1,g=gr(b),it=1,ilast=1,fail=1,count=0;const B=[];for(let i=0;i<n;i++)B.push(new Float64Array(n));const X=new Float64Array(n),c=new Float64Array(n),t=new Float64Array(n);
  for(;;){if(ilast===gradcount){for(let i=0;i<n;i++){for(let j=0;j<i;j++)B[i][j]=0;B[i][i]=1;}}
    for(let i=0;i<n;i++){X[i]=b[i];c[i]=g[i];}let gradproj=0;
    for(let i=0;i<n;i++){let s=0;for(let j=0;j<=i;j++)s-=B[i][j]*c[j];for(let j=i+1;j<n;j++)s-=B[j][i]*c[j];t[i]=s;gradproj+=s*c[i];}
    if(gradproj<0){let step=1,acc=false;do{count=0;for(let i=0;i<n;i++){b[i]=X[i]+step*t[i];if(reltest+X[i]===reltest+b[i])count++;}if(count<n){f=fn(b);acc=isFinite(f)&&(f<=Fmin+gradproj*step*acctol);if(!acc)step*=stepredn;}}while(!(count===n||acc));
      const enough=Math.abs(f-Fmin)>reltol*(Math.abs(Fmin)+reltol);if(!enough){count=n;Fmin=f;}
      if(count<n){Fmin=f;g=gr(b);gradcount++;it++;let D1=0;for(let i=0;i<n;i++){t[i]=step*t[i];c[i]=g[i]-c[i];D1+=t[i]*c[i];}
        if(D1>0){let D2=0;for(let i=0;i<n;i++){let s=0;for(let j=0;j<=i;j++)s+=B[i][j]*c[j];for(let j=i+1;j<n;j++)s+=B[j][i]*c[j];X[i]=s;D2+=s*c[i];}D2=1+D2/D1;for(let i=0;i<n;i++)for(let j=0;j<=i;j++)B[i][j]+=(D2*t[i]*t[j]-X[i]*t[j]-t[i]*X[j])/D1;}else ilast=gradcount;}
      else if(ilast<gradcount){count=0;ilast=gradcount;}}
    else{count=0;if(ilast===gradcount)count=n;else ilast=gradcount;}
    if(it>=maxit)break;if(gradcount-ilast>2*n)ilast=gradcount;if(!(count!==n||ilast!==gradcount)){fail=0;break;}}
  return{par:b,value:Fmin,fail};}
function pfQuant(x,p){const s=Array.from(x).sort((a,b)=>a-b),h=(s.length-1)*p,lo=Math.floor(h),hi=Math.min(lo+1,s.length-1);return s[lo]+(h-lo)*(s[hi]-s[lo]);}
function pfMedian(x){const s=Array.from(x).sort((a,b)=>a-b),n=s.length;return n%2?s[(n-1)/2]:(s[n/2-1]+s[n/2])/2;}
function pfDates(rms){const n=rms.length;let mn=Infinity,mx=-Infinity;for(const v of rms){if(v==null||!isFinite(v))return null;mn=Math.min(mn,v);mx=Math.max(mx,v);}if(!(mx-mn>1e-9)||n<20)return null;
  const y0=Array.from(rms,v=>(v-mn)/(mx-mn)),t=[];for(let i=0;i<n;i++){const d=(i+.5)*365/n,r=Math.round(d);t.push(365+r);}
  /* check_input: floor at the 1st percentile, low weight to the points below it, spikes masked and interpolated */
  const wmin=.02,ylu0=[Math.max(pfQuant(y0,.01),0),pfQuant(y0,.99)],y=y0.map(v=>v<ylu0[0]?ylu0[0]:v),w=y0.map(v=>(v<ylu0[0]||v>1)?wmin:1);
  let mu=0;y.forEach(v=>mu+=v/n);let sd=0;y.forEach(v=>sd+=(v-mu)*(v-mu));sd=Math.sqrt(sd/(n-1));const hw=Math.ceil(n/36),sp=[];
  for(let i=0;i<n;i++){const l=y[i===0?0:(i===n-1?n-2:i-1)],r=y[i===0?1:(i===n-1?n-1:i+1)],mv=(l+r)/2;let s=0,k=0;for(let j=Math.max(0,i-hw);j<=Math.min(n-1,i+hw);j++){s+=y[j];k++;}sp.push(Math.abs(y[i]-mv)>2*sd||Math.abs(y[i]-s/k)>2*sd);}
  if(sp.some(Boolean)){const ok=[];for(let i=0;i<n;i++)if(!sp[i])ok.push(i);for(let i=0;i<n;i++)if(sp[i]){w[i]=wmin;if(i<ok[0]||i>ok[ok.length-1])y[i]=ylu0[0];else{let a=ok[0],b=ok[ok.length-1];for(const q of ok){if(q<i)a=q;if(q>i){b=q;break;}}y[i]=y[a]+(y[b]-y[a])*(i-a)/(b-a);}}}
  let gmn=Infinity,gmx=-Infinity;for(let i=0;i<n;i++)if(w[i]>.1){gmn=Math.min(gmn,y[i]);gmx=Math.max(gmx,y[i]);}const ylu=[Math.max(gmn,ylu0[0]),Math.min(gmx,ylu0[1])],A=ylu[1]-ylu[0];
  /* the five starting points of phenofit::init_Klos */
  let wm=.5;if(w.filter(v=>v>=wm).length/n<.4)wm=0;let pmx=-Infinity,pmn=Infinity,im=0;for(let i=0;i<n;i++){if(w[i]>=wm){pmx=Math.max(pmx,y[i]);pmn=Math.min(pmn,y[i]);}if(y[i]>y[im])im=i;}
  const dmx=t[im],d1=(dmx+t[0])/2,d2=(t[n-1]+dmx)/2,B1=4/(dmx-d1),B2=3.2/(d2-dmx),m1=d1+.5*(dmx-d1),m2=dmx+.5*(d2-dmx),c0=.2*pmx;
  let P=[[0,0,pmn,0,c0,B1,B2,m1,m2,.5,.5,2,2],[0,0,pmn,.01,0,B1,B2,m1,d2,.5,1,2,4],[0,0,pmn,0,c0,B1,B2,d1,m2,.5,.5,2,2],[0,0,pmn,0,c0,B1,B2,m1,d2,.5,.5,2,2],[0,0,pmn,0,c0,B1,B2,d1,m2,.5,.5,2,2]],par=null,ww=Float64Array.from(w);
  for(let iter=0;iter<2;iter++){const fn=p=>pfGoal(p,y,t,ww);let best=null;const seen=[];for(const p0 of P){if(seen.some(q=>q.every((v,i)=>v===p0[i])))continue;seen.push(p0);let r;try{r=pfBFGS(p0,fn);}catch(e){continue;}if(isFinite(r.value)&&(!best||r.value<best.value))best=r;}
    if(!best)continue;if(best.fail){try{best=pfBFGS(best.par,fn);}catch(e){}}if(best.fail&&Math.sqrt(best.value)/n>.1*A)continue;
    par=Array.from(best.par);const Pn=P.slice(0,P.length-1).concat([par]);P=[];for(const q of Pn)if(!P.some(r=>r.every((v,i)=>v===q[i])))P.push(q);
    /* bisquare weights */
    const yf=t.map(tt=>pfKlos(par,tt)),lo=Math.min(...yf),hi=Math.max(...yf),re=yf.map((v,i)=>v-y[i]),sc=6*pfMedian(re.map(Math.abs));
    for(let i=0;i<n;i++){const ra=Math.abs(re[i]);if(re[i]>0&&re[i]<sc&&yf[i]>.3*(hi-lo)+lo)ww[i]=Math.pow(1-(ra/sc)*(ra/sc),2)*ww[i];if(ra>=sc)ww[i]=.2;if(ww[i]<.2)ww[i]=.2;}}
  if(!par)return null;
  /* dates of Gu on the daily fitted curve */
  const T0=t[0],N=t[n-1]-T0+1,x=new Float64Array(N),dv=new Float64Array(N),h=1e-4;for(let i=0;i<N;i++){const tt=T0+i;x[i]=Math.max(pfKlos(par,tt),ylu[0]);dv[i]=(pfKlos(par,tt+h)-pfKlos(par,tt-h))/(2*h);if(!isFinite(x[i])||!isFinite(dv[i]))return null;}
  let ipk=0;for(let i=1;i<N;i++)if(x[i]>x[ipk])ipk=i;const hs=ipk+1;if(hs<5||hs>N-5)return null;
  let si=0;for(let i=1;i<hs-5;i++)if(dv[i]>dv[si])si=i;let ei=hs+4;for(let i=hs+4;i<N;i++)if(dv[i]<dv[ei])ei=i;
  const sos=T0+si,eos=T0+ei,rsp=dv[si],rau=dv[ei],rl=x[si]-rsp*sos,sl=x[ei]-rau*eos;let base=Infinity,top=-Infinity;for(let i=0;i<N;i++){base=Math.min(base,x[i]);top=Math.max(top,x[i]);}
  let UD=(base-rl)/rsp,SD=(top-rl)/rsp,DD=(top-sl)/rau,RD=(base-sl)/rau,sx=0,sy=0,sxx=0,sxy=0,m=0;for(let i=0;i<N;i++){const tt=T0+i;if(tt>=SD&&tt<=DD){sx+=tt;sy+=x[i];sxx+=tt*tt;sxy+=tt*x[i];m++;}}
  if(m>3){const a=(m*sxy-sx*sy)/(m*sxx-sx*sx),bb=(sy-a*sx)/m;DD=(sl-bb)/(a-rau);}
  const out=[UD,SD,DD,RD].map(v=>Math.min(Math.max(Math.round(v),T0),t[n-1])-365);return out.every(isFinite)?out:null;}
