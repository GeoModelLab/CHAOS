// Renders the 15 sites with the engine of the web application (docs/index.html), controls in their initial
// position (the encoding of the article), and writes 48 kHz 16-bit mono WAV files to wav_paper/.
// Usage (from the repository root): node script/revision/render_browser_audio.js
const {chromium}=require('playwright'); const fs=require('fs'); const path=require('path');
(async()=>{
 const b=await chromium.launch(); const p=await b.newPage();
 p.on('pageerror',e=>console.log('PAGEERR',e.message));
 await p.goto('file://'+path.resolve(__dirname,'../../docs/index.html')); await p.waitForTimeout(1500);
 const info=await p.evaluate(()=>({n:CHAOS_DATA.sites.length,names:CHAOS_DATA.sites.map(s=>s.id),SR:SR}));
 const enc=`(x)=>{const n=x.length,i16=new Int16Array(n);for(let i=0;i<n;i++){let v=Math.max(-1,Math.min(1,x[i]));i16[i]=Math.round(v*32767)}const u=new Uint8Array(i16.buffer);let s='';for(let i=0;i<u.length;i+=32768)s+=String.fromCharCode.apply(null,u.subarray(i,i+32768));return btoa(s)}`;
 function wav(b64,sr,f){const d=Buffer.from(b64,'base64');const h=Buffer.alloc(44);h.write('RIFF',0);h.writeUInt32LE(36+d.length,4);h.write('WAVEfmt ',8);h.writeUInt32LE(16,16);h.writeUInt16LE(1,20);h.writeUInt16LE(1,22);h.writeUInt32LE(sr,24);h.writeUInt32LE(sr*2,28);h.writeUInt16LE(2,32);h.writeUInt16LE(16,34);h.write('data',36);h.writeUInt32LE(d.length,40);fs.writeFileSync(f,Buffer.concat([h,d]))}
 fs.mkdirSync('wav_paper',{recursive:true});
 for(let i=0;i<info.n;i++){ const r=await p.evaluate(`(()=>{const x=renderYear(CHAOS_DATA.sites[${i}],'paper',st.user);let m=0;for(let k=0;k<x.length;k++)m=Math.max(m,Math.abs(x[k]));return {b:(${enc})(x),m,n:x.length}})()`); wav(r.b,info.SR,`wav_paper/${info.names[i]}.wav`); console.log(info.names[i],r.n,'samples, peak',r.m.toFixed(3)); }
 await b.close();
})().catch(e=>{console.log('ERR',e.message.slice(0,400));process.exit(1)});
