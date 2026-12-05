const {chromium}=require('playwright'); const fs=require('fs');
const V=JSON.parse(fs.readFileSync('variants.json')); const only=process.argv[2];
(async()=>{ const b=await chromium.launch(); const p=await b.newPage(); p.on('pageerror',e=>console.log('PAGEERR',e.message));
 await p.goto('file://'+require('path').resolve(__dirname,'../../../docs/index.html')); await p.waitForTimeout(1500); await p.evaluate(()=>{window.PSC={}});
 const enc=`(x)=>{const n=x.length,i16=new Int16Array(n);for(let i=0;i<n;i++){i16[i]=Math.round(Math.max(-1,Math.min(1,x[i]))*32767)}const u=new Uint8Array(i16.buffer);let s='';for(let i=0;i<u.length;i+=32768)s+=String.fromCharCode.apply(null,u.subarray(i,i+32768));return btoa(s)}`;
 function wav(b64,f){const d=Buffer.from(b64,'base64');const h=Buffer.alloc(44);h.write('RIFF',0);h.writeUInt32LE(36+d.length,4);h.write('WAVEfmt ',8);h.writeUInt32LE(16,16);h.writeUInt16LE(1,20);h.writeUInt16LE(1,22);h.writeUInt32LE(48000,24);h.writeUInt32LE(96000,28);h.writeUInt16LE(2,32);h.writeUInt16LE(16,34);h.write('data',36);h.writeUInt32LE(d.length,40);fs.writeFileSync(f,Buffer.concat([h,d]))}
 for(const v of V){ if(only&&v.name!==only) continue; const dir='wav/'+v.name; if(fs.existsSync(dir+'/US-WCr.wav')||fs.existsSync('out/'+v.name+'.json')) continue; fs.mkdirSync(dir,{recursive:true}); let clip=0;
  for(let i=0;i<15;i++){ const r=await p.evaluate(`(()=>{CONFIGS.__v={label:'v',analysable:true,aciMax:${v.aci},vars:${JSON.stringify(v.vars)},bands:${JSON.stringify(v.bands)}};const x=renderYear(CHAOS_DATA.sites[${i}],'__v',${JSON.stringify(v.user)});return {b:(${enc})(x),id:CHAOS_DATA.sites[${i}].id,c:x.clipped}})()`); wav(r.b,dir+'/'+r.id+'.wav'); clip+=r.c; }
  console.log('rendered',v.name,'clipped samples',clip); }
 await b.close(); })().catch(e=>{console.log('ERR',e.message.slice(0,400));process.exit(1)});
