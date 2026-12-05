// run the page's pfDates on per-ring csv files and write dates as json
const fs=require('fs');const src=fs.readFileSync('phenofit_port.js','utf8');eval(src+';globalThis.pfDates=pfDates;');
const out={};for(const f of process.argv.slice(2)){const L=fs.readFileSync(f,'utf8').trim().split('\n'),H=L[0].replace(/"/g,'').split(','),is=H.indexOf('site'),ir=H.indexOf('rms'),ic=H.indexOf('second'),S={};
 for(const l of L.slice(1)){const c=l.split(',');const s=c[is].replace(/"/g,'');(S[s]=S[s]||[])[+c[ic]-1]=+c[ir];}
 const t0=Date.now();out[f]={};for(const s in S)out[f][s]=pfDates(S[s]);out[f].__ms=Date.now()-t0;}
fs.writeFileSync('page_port_dates.json',JSON.stringify(out));
