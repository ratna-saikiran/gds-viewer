// Extracts aes_core.gds and checks it against two FIPS-197 AES-128 vectors. Run: node test/aes_check.js
const fs=require('fs');const h=fs.readFileSync(__dirname+'/../index.html','utf8'),a=h.indexOf('function workerMain'),b=h.indexOf('/* ---------- Sample layout');
let last={},T=Date.now();globalThis.postMessage=m=>{last[m.t]=m;if(m.t==='err'||m.t==='serr')console.log(m)};
const src=fs.readFileSync(__dirname+'/../sim.js','utf8')+h.slice(a,b)+';workerMain();';let om;(0,eval)('var onmessage;'+src);const send=d=>globalThis.onmessage({data:d});
const f=fs.readFileSync(process.argv[2]||__dirname+'/../aes_core.gds');send({buf:f.buffer.slice(f.byteOffset,f.byteOffset+f.length)});console.log('parsed',Date.now()-T);
const st=[['64/20','well'],['65/20','diff'],['65/44','tap'],['66/20','cond',1],['66/44','cut',2],['67/20','cond',2],['67/44','cut',3],['68/20','cond',3],['68/44','cut',4],['69/20','cond',4],['69/44','cut',5],['70/20','cond',5],['70/44','cut',6],['71/20','cond',6],['71/44','cut',7],['72/20','cond',7]];
for(const[n,v]of[[67,2],[68,3],[69,4],[70,5],[71,6],[72,7]])st.push([n+'/16','cond',v]);
const roles=last.lib.layers.map(([l,d])=>{const r=st.find(x=>x[0]===l+'/'+d);return r?{k:r[1]==='tap'?'diff':r[1],tap:r[1]==='tap',n:r[2],num:l}:null});
T=Date.now();send({sim:{do:'extract',roles}});const I=last.sinfo;console.log('extract',Date.now()-T,I&&{...I,ports:I.ports.length,ins:I.ports.filter(p=>!p.out).length,outs:I.ports.filter(p=>p.out).map(p=>p.s).slice(-5)},last.sgeo.n);
const g=q=>last.sstate.vals[I.ports.findIndex(p=>p.s===q)],bus=(n,w=128)=>{let s='';for(let i=w-1;i>=0;i-=4)s+=[0,1,2,3].some(k=>g(`${n}[${i-k}]`)===2)?'x':(g(`${n}[${i}]`)*8+g(`${n}[${i-1}]`)*4+g(`${n}[${i-2}]`)*2+g(`${n}[${i-3}]`)).toString(16);return s};
const X=(n,h)=>{const o={},v=BigInt('0x'+h);for(let i=0;i<128;i++)o[`${n}[${i}]`]=Number(v>>BigInt(i)&1n);return o};
console.log('after reset',bus('block_o'),'busy',g('busy_o'),'done',g('done_o'),'X nets',last.sstate.st.filter((_,i)=>i%4===0).filter(v=>v===2).length);
for(const[k,p,c]of[['000102030405060708090a0b0c0d0e0f','00112233445566778899aabbccddeeff','69c4e0d86a7b0430d8cdb78070b4c55a'],['2b7e151628aed2a6abf7158809cf4f3c','3243f6a8885a308d313198a2e0370734','3925841d02dc09fbdc118597196a0b32']]){
 T=Date.now();send({sim:{do:'run',set:{...X('key_i',k),...X('block_i',p),start_i:1},clock:1}});send({sim:{do:'run',set:{start_i:0}}});let n=0;for(;n<60;n++){if(g('done_o')===1)break;send({sim:{do:'run',clock:1}})}
 if(bus('block_o')!==c)process.exitCode=1;console.log('cycles',n,'got',bus('block_o'),'want',c,Date.now()-T,'ms on',last.sstate.on,'sw',last.sstate.sw);}
