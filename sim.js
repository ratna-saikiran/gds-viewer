/* Circuit extraction and switch-level simulation, run inside the viewer's worker.
   1. Per cell: poly over diffusion makes a channel; cuts and touching shapes make nets.
   2. Whole chip: metal shapes of every placed cell are stitched into global nets.
   3. Simulation: each cell is solved from its own transistors (0, 1 or X), one gate delay per step. */
function simMain(api){
  const post=(m,t)=>postMessage(m,t||[]),prog=(s,f)=>post({t:'sprog',s,f});
  class UF{constructor(n){this.p=new Int32Array(n);for(let i=0;i<n;i++)this.p[i]=i}
    f(a){const p=this.p;while(p[a]!==a){p[a]=p[p[a]];a=p[a]}return a}u(a,b){a=this.f(a);b=this.f(b);if(a!==b)this.p[a>b?a:b]=a>b?b:a}}
  /* Uniform grid over rectangles held in B as x0,y0,x1,y1 */
  function grid(B,ids,want){
    if(!ids.length)return null;let a=1/0,b=1/0,c=-1/0,d=-1/0;for(const i of ids){a=Math.min(a,B[i*4]);b=Math.min(b,B[i*4+1]);c=Math.max(c,B[i*4+2]);d=Math.max(d,B[i*4+3])}
    const k=Math.max(1,Math.min(400,Math.ceil(Math.sqrt(ids.length/(want||6))))),sx=(c-a)/k||1,sy=(d-b)/k||1,q=(v,o,s)=>Math.max(0,Math.min(k-1,Math.floor((v-o)/s))),st=new Uint32Array(k*k+1);
    const each=(i,f)=>{const x1=q(B[i*4+2],a,sx),y1=q(B[i*4+3],b,sy);for(let y=q(B[i*4+1],b,sy);y<=y1;y++)for(let x=q(B[i*4],a,sx);x<=x1;x++)f(y*k+x)};
    for(const i of ids)each(i,g=>st[g+1]++);for(let g=0;g<k*k;g++)st[g+1]+=st[g];const at=st.slice(),it=new Uint32Array(st[k*k]);for(const i of ids)each(i,g=>{it[at[g]++]=i});
    return{st,it,k,cell:(x,y)=>x<a||y<b||x>c||y>d?-1:q(y,b,sy)*k+q(x,a,sx)};
  }
  const touch=(B,i,j)=>{const w=Math.min(B[i*4+2],B[j*4+2])-Math.max(B[i*4],B[j*4]),h=Math.min(B[i*4+3],B[j*4+3])-Math.max(B[i*4+1],B[j*4+1]);return w>=0&&h>=0&&(w>0||h>0)};
  function join(B,ids,uf){const g=grid(B,ids);if(!g)return g;for(let c=0;c<g.k*g.k;c++)for(let a=g.st[c];a<g.st[c+1];a++)for(let b=a+1;b<g.st[c+1];b++){const i=g.it[a],j=g.it[b];if(uf.f(i)!==uf.f(j)&&touch(B,i,j))uf.u(i,j)}return g}
  const at=(B,g,x,y)=>{if(!g)return-1;const c=g.cell(x,y);if(c<0)return-1;for(let a=g.st[c];a<g.st[c+1];a++){const i=g.it[a];if(x>=B[i*4]&&x<=B[i*4+2]&&y>=B[i*4+1]&&y<=B[i*4+3])return i}return-1};
  const PWR=/^(vdd|vpwr|vcc|vdda|vccd)\w*!?$/i,GND=/^(vss|gnd|vgnd|vssd|vssa)\w*!?$/i;
  let S=null;

  function leaf(c,role,nl){
    api.build(c,nl);const F=c.g.f,U=c.g.u,lev=[],cuts=[],well=[];let diff=[],tap=[];
    for(let i=0;i<c.g.n;i+=6){const r=role[U[i*8+6]];if(!r)continue;const k=i*4,b=[Math.min(F[k],F[k+20]),F[k+1],Math.max(F[k+4],F[k+8]),F[k+9]];
      if(r.k==='well')well.push(b);else if(r.k==='diff')(r.tap?tap:diff).push(b);else if(r.k==='cut')cuts.push([r.n,b]);else(lev[r.n]??=[]).push(b)}
    const P=lev[1]||[],ch=[];
    for(const d of diff)for(let j=0;j<P.length;j++){const p=P[j],x0=Math.max(d[0],p[0]),y0=Math.max(d[1],p[1]),x1=Math.min(d[2],p[2]),y1=Math.min(d[3],p[3]);if(x1>x0&&y1>y0)ch.push([x0,y0,x1,y1,j])}
    for(const h of ch){const o=[];for(const d of diff){const x0=Math.max(d[0],h[0]),y0=Math.max(d[1],h[1]),x1=Math.min(d[2],h[2]),y1=Math.min(d[3],h[3]);if(x1<=x0||y1<=y0){o.push(d);continue}
      if(d[0]<x0)o.push([d[0],d[1],x0,d[3]]);if(d[2]>x1)o.push([x1,d[1],d[2],d[3]]);if(d[1]<y0)o.push([x0,d[1],x1,y0]);if(d[3]>y1)o.push([x0,y1,x1,d[3]])}diff=o}
    lev[0]=diff.concat(tap);const all=[],L=[];lev.forEach((a,n)=>a?.forEach(b=>{all.push(b[0],b[1],b[2],b[3]);L.push(n)}));
    const B=Float64Array.from(all),n=L.length,uf=new UF(n),G=[];
    for(let v=0;v<lev.length;v++)if(lev[v]?.length){const ids=[];for(let i=0;i<n;i++)if(L[i]===v)ids.push(i);G[v]=join(B,ids,uf)}
    const open=[];for(const[v,b]of cuts){const x=(b[0]+b[2])/2,y=(b[1]+b[3])/2,hi=at(B,G[v],x,y);let lo=v===2?at(B,G[1],x,y):at(B,G[v-1],x,y);if(lo<0&&v===2)lo=at(B,G[0],x,y);if(hi>=0&&lo>=0)uf.u(hi,lo);else if(v>2)open.push([v,x,y])}
    const id=new Map,net=new Int32Array(n);for(let i=0;i<n;i++){const r=uf.f(i);if(!id.has(r))id.set(r,id.size);net[i]=id.get(r)}
    /* channel pieces of one gate finger form one transistor */
    const dev=[],nP0=(lev[0]?.length||0);if(ch.length){const cb=Float64Array.from(ch.flatMap(h=>h.slice(0,4))),cu=new UF(ch.length);for(let i=0;i<ch.length;i++)for(let j=i+1;j<ch.length;j++)if(net[nP0+ch[i][4]]===net[nP0+ch[j][4]]&&touch(cb,i,j))cu.u(i,j);
      const m=new Map;ch.forEach((h,i)=>{const r=cu.f(i);let d=m.get(r);if(!d)m.set(r,d={g:net[nP0+h[4]],t:new Set,box:h.slice(0,4),p:0});d.box=[Math.min(d.box[0],h[0]),Math.min(d.box[1],h[1]),Math.max(d.box[2],h[2]),Math.max(d.box[3],h[3])];
        for(let k=0;k<nP0;k++){const w=Math.min(B[k*4+2],h[2])-Math.max(B[k*4],h[0]),q=Math.min(B[k*4+3],h[3])-Math.max(B[k*4+1],h[1]);if((w===0&&q>0)||(q===0&&w>0))d.t.add(net[k])}});
      for(const d of m.values()){const x=(d.box[0]+d.box[2])/2,y=(d.box[1]+d.box[3])/2;d.p=well.some(w=>x>w[0]&&x<w[2]&&y>w[1]&&y<w[3])?1:0;const t=[...d.t];const w=d.box[2]-d.box[0],h=d.box[3]-d.box[1];d.r=Math.min(w,h)/Math.max(w,h)*(d.p?2.5:1);d.a=t[0]??-1;d.b=t[1]??t[0]??-1;dev.push(d)}}
    const lab=[];for(const[s,x,y,l]of c.txt){const v=S.num.get(l);if(v===undefined)continue;const i=at(B,G[v],x,y);if(i>=0)lab.push([s,net[i]])}
    return{c,B,L,net,n:id.size,dev,open,lab,G};
  }

  function extract(roles){
    const fl=api.flat(),nl=api.lib().layers.length,role=roles;S={num:new Map,um:1};
    role.forEach((r,i)=>{if(r&&r.k==='cond'&&!S.num.has(r.num))S.num.set(r.num,r.n)});
    const types=[],top=fl.top;let nn=0,nb=0,k=0;
    for(const[c,v]of fl.inst){const t=leaf(c,role,nl);t.v=v;t.ni=v.length/6;t.base=nn;nn+=t.n*t.ni;nb+=t.L.length*t.ni;types.push(t);if(++k%10===0)prog('Finding transistors',k/fl.inst.size)}
    if(!types.some(t=>t.dev.length))throw Error('No transistors found: this cell has no poly over diffusion on the layers of the chosen process stack.');
    if(nb>6e6)throw Error('This layout is too large to trace in the browser ('+Math.round(nb/1e6)+' million wire shapes). Pick a smaller cell.');
    prog('Stitching nets',0);
    const B=new Float64Array(nb*4),L=new Uint8Array(nb),N=new Int32Array(nb);let q=0;const cuts=[];
    for(const t of types)for(let i=0;i<t.ni;i++){const m=i*6,[a,b,c,d,x,y]=[t.v[m],t.v[m+1],t.v[m+2],t.v[m+3],t.v[m+4],t.v[m+5]],o=t.base+i*t.n;
      for(let j=0;j<t.L.length;j++,q++){const u=t.B[j*4],v=t.B[j*4+1],w=t.B[j*4+2],h=t.B[j*4+3],X=a*u+b*v+x,Y=c*u+d*v+y,Z=a*w+b*h+x,W=c*w+d*h+y;B[q*4]=Math.min(X,Z);B[q*4+1]=Math.min(Y,W);B[q*4+2]=Math.max(X,Z);B[q*4+3]=Math.max(Y,W);L[q]=t.L[j];N[q]=o+t.net[j]}
      for(const[v,u,w]of t.open)cuts.push([v,a*u+b*w+x,c*u+d*w+y])}
    const uf=new UF(nn),ml=Math.max(...role.map(r=>r&&r.k==='cond'?r.n:0)),G=[];
    for(let v=1;v<=ml;v++){const ids=[];for(let i=0;i<nb;i++)if(L[i]===v)ids.push(i);const g=grid(B,ids,8);G[v]=g;if(g)for(let c=0;c<g.k*g.k;c++)for(let a=g.st[c];a<g.st[c+1];a++){const i=g.it[a];for(let b=a+1;b<g.st[c+1];b++){const j=g.it[b];if(N[i]!==N[j]&&touch(B,i,j))uf.u(N[i],N[j])}}prog('Stitching nets',v/ml)}
    for(const[v,x,y]of cuts){const a=at(B,G[v],x,y),b=at(B,G[v-1],x,y);if(a>=0&&b>=0)uf.u(N[a],N[b])}
    const map=new Int32Array(nn).fill(-1),comp=new Int32Array(nn);let M=0;for(let i=0;i<nn;i++){const r=uf.f(i);if(map[r]<0)map[r]=M++;comp[i]=map[r]}
    const sup=new Int8Array(M).fill(-1),ports=[],seen=new Set;
    for(const t of types)for(const[s,l]of t.lab){const p=PWR.test(s)?1:GND.test(s)?0:-1;if(p>=0)for(let i=0;i<t.ni;i++)sup[comp[t.base+i*t.n+l]]=p}
    const name=new Map;for(const[s,x,y,l]of top.txt){const v=S.num.get(l);if(v===undefined)continue;const i=at(B,G[v],x-fl.cx,y-fl.cy);if(i<0)continue;const n=comp[N[i]];if(sup[n]>=0)continue;if(!name.has(n))name.set(n,s);if(!seen.has(s)){seen.add(s);ports.push({s,n,x:x-fl.cx,y:y-fl.cy,v})}}
    if(!sup.includes(1)||!sup.includes(0))throw Error('Power and ground were not found. The layout needs labels such as VPWR/VGND or VDD/VSS on its supply metal.');
    /* simulation types and instances */
    const inst=[],T=[],drv=new Int32Array(M).fill(-1);
    for(const t of types){const o=t.base,sp=l=>sup[comp[o+l]],dv=t.dev.filter(d=>d.a>=0&&d.a!==d.b&&sp(d.g)<0);if(!dv.length||!t.dev.length)continue;
      const lab=new Map(t.lab.map(([s,l])=>[l,s])),reach=(p)=>{const s=new Set;for(let i=0;i<t.n;i++)if(sp(i)===p)s.add(i);let g=1;while(g){g=0;for(const d of t.dev)if(d.p===p&&d.a>=0){if(s.has(d.a)&&!s.has(d.b)&&sp(d.b)<0){s.add(d.b);g=1}if(s.has(d.b)&&!s.has(d.a)&&sp(d.a)<0){s.add(d.a);g=1}}}return s},up=reach(1),dn=reach(0);
      const sd=new Set,ga=new Set;dv.forEach(d=>{sd.add(d.a);sd.add(d.b);ga.add(d.g)});
      const used=[...new Set([...sd,...ga])],kind=new Int8Array(t.n);/* 0 unused, 1 input, 2 driven, 3 internal, 4 supply */
      for(const l of used)kind[l]=sp(l)>=0?4:!sd.has(l)?1:up.has(l)&&dn.has(l)?2:lab.has(l)?1:3;
      const y={name:t.c.name,n:t.n,dev:dv,kind,inp:used.filter(l=>kind[l]===1),out:used.filter(l=>kind[l]===2),free:used.filter(l=>kind[l]===2||kind[l]===3),sup:Int8Array.from({length:t.n},(_,i)=>sp(i)),lab,memo:new Map,t,first:inst.length};T.push(y);
      for(let i=0;i<t.ni;i++){const nets=comp.subarray(o+i*t.n,o+(i+1)*t.n);for(const l of y.out)if(lab.has(l)||drv[nets[l]]<0)drv[nets[l]]=inst.length;inst.push({y,nets,i})}}
    const fo=new Uint32Array(M+1);for(const u of inst)for(const l of u.y.inp)fo[u.nets[l]+1]++;for(let i=0;i<M;i++)fo[i+1]+=fo[i];const fa=fo.slice(),fi=new Uint32Array(fo[M]);inst.forEach((u,i)=>{for(const l of u.y.inp)fi[fa[u.nets[l]]++]=i});
    for(const p of ports)p.out=drv[p.n]>=0;
    const tr=inst.reduce((s,u)=>s+u.y.dev.length,0);
    Object.assign(S,{B,L,N,comp,sup,ports,name,inst,T,drv,fo,fi,M,tr,nb,fl,val:new Int8Array(M).fill(2),prev:new Int8Array(M).fill(2),when:new Float32Array(M).fill(-1),last:new Int32Array(M).fill(-1),ev:[],now:0,cyc:0,clk:-1,clkNet:new Uint8Array(M),rnd:1});
    for(let i=0;i<M;i++)if(sup[i]>=0)S.val[i]=S.prev[i]=sup[i];
    return S;
  }

  /* ---- switch-level solve of one cell ---- */
  const v=new Int8Array(65536),s=new Uint8Array(65536),r0=new Float64Array(65536),r1=new Float64Array(65536);
  /* Two sides fighting over a node: the lower-resistance path (from W/L, holes 2.5x weaker) wins if it is clearly stronger. */
  function ohms(y){for(let i=0;i<y.n;i++){const f=y.kind[i]===4||y.kind[i]===1;r0[i]=f&&v[i]===0?0:1/0;r1[i]=f&&v[i]===1?0:1/0}
    let g=1,k=0;while(g&&k++<200){g=0;for(const d of y.dev){const q=v[d.g];if(q===2||q===d.p)continue;for(const[a,b]of[[d.a,d.b],[d.b,d.a]]){if(y.kind[b]===4||y.kind[b]===1)continue;if(r0[a]+d.r<r0[b]){r0[b]=r0[a]+d.r;g=1}if(r1[a]+d.r<r1[b]){r1[b]=r1[a]+d.r;g=1}}}}}
  function pass(y,sync){
    for(let i=0;i<y.n;i++)s[i]=y.kind[i]===4||y.kind[i]===1?(v[i]===0?5:v[i]===1?10:12):0; /* bits: sure0 sure1 maybe0 maybe1 */
    let g=1;while(g){g=0;for(const d of y.dev){const q=v[d.g];if(q!==2&&q===d.p)continue;const a=d.a,b=d.b,fa=y.kind[a]===4||y.kind[a]===1,fb=y.kind[b]===4||y.kind[b]===1,m=q===2?12:15;
      if(!fb){const w=s[b]|(s[a]&m);if(w!==s[b]){s[b]=w;g=1}}if(!fa){const w=s[a]|(s[b]&m);if(w!==s[a]){s[a]=w;g=1}}}}
    let c=0,z=0;for(const i of y.free)if((s[i]&3)===3){ohms(y);z=1;break}
    for(const i of y.free){const w=s[i],o=v[i];let r=o;if(w&12){if((w&12)===4)r=(w&1)?0:o===0?0:2;else if((w&12)===8)r=(w&2)?1:o===1?1:2;else{r=2;if((w&3)===3){if(r0[i]*1.3<r1[i])r=0;else if(r1[i]*1.3<r0[i])r=1}}}if(r!==o){v[i]=r;c=1;if(!sync)return 1}}return c;
  }
  function evalInst(ix,init){
    const u=S.inst[ix],y=u.y,N=u.nets,val=S.val;let key='';
    for(const l of y.inp)key+=val[N[l]];
    let r=y.memo.get(key);
    if(r===undefined){for(let i=0;i<y.n;i++)v[i]=y.kind[i]===4?y.sup[i]:2;for(const l of y.inp)v[l]=val[N[l]];let k=0;while(pass(y,1)&&++k<60);r=y.out.every(l=>v[l]!==2)||key.includes('2')?v.slice(0,y.n):null;if(!key.includes('2')||y.memo.size<4096)y.memo.set(key,r)}
    if(r&&!y.seq||r&&!key.includes('2')){for(const l of y.free)v[l]=r[l]===2&&y.kind[l]===3?val[N[l]]:r[l];return y}
    y.seq=1;for(let i=0;i<y.n;i++)v[i]=y.kind[i]===4?y.sup[i]:y.kind[i]?val[N[i]]:2;
    if(init){for(const l of y.free)if(v[l]===2)v[l]=S.rnd=(S.rnd*16807%2147483647),v[l]=S.rnd>>7&1;let k=0;while(pass(y,0)&&++k<400);return y}
    let k=0;while(pass(y,1)&&++k<60);return y;
  }
  /* events: net, value, step, cause, cell */
  function setNet(n,x,cause,ix){const E=S.ev;if(S.val[n]===x)return;S.prev[n]=S.when[n]>=S.t0?S.prev[n]:S.val[n];S.val[n]=x;S.when[n]=S.now;S.last[n]=E.length/5;E.push(n,x,S.now,cause,ix);for(let k=S.fo[n];k<S.fo[n+1];k++)mark(S.fi[k])}
  let dirty=[],hot=[],isD=null;
  const mark=i=>{if(!isD[i]){isD[i]=1;(S.isClk[i]?hot:dirty).push(i)}};
  function cause(u){let b=-1,c=-1;const y=u.y;for(const l of y.inp){const n=u.nets[l],e=S.last[n];if(S.clkNet[n]){if(e>c)c=e}else if(e>b)b=e}return b>=0?b:c}
  function settle(init){
    let steps=0,ev=0;S.t0??=0;
    while(hot.length||dirty.length){
      while(hot.length){const i=hot.pop();isD[i]=0;const u=S.inst[i],y=evalInst(i);ev++;const ch=[];for(const l of y.free)if(S.val[u.nets[l]]!==v[l])ch.push(u.nets[l],v[l],y.kind[l]);const c=cause(u);for(let k=0;k<ch.length;k+=3)setNet(ch[k],ch[k+1],c,i)}
      const D=dirty,ch=[];dirty=[];for(const i of D)isD[i]=0;
      for(const i of D){const u=S.inst[i],y=evalInst(i,init);ev++;let c=-2;for(const l of y.free){const n=u.nets[l];if(S.val[n]!==v[l]&&(S.drv[n]===i||y.kind[l]===3||y.kind[l]===2)){if(c===-2)c=cause(u);ch.push(n,v[l],c,i)}}}
      S.now++;for(let k=0;k<ch.length;k+=4)setNet(ch[k],ch[k+1],ch[k+2],ch[k+3]);
      if(++steps>3000){hot=[];for(const i of dirty)isD[i]=0;dirty=[];S.osc=1;break}
    }
    S.evals=(S.evals||0)+ev;return steps;
  }
  function trimEv(){/* keep the history bounded: drop it when very long, keep one event per net */
    if(S.ev.length<4e7)return;const E=S.ev,o=[];for(let n=0;n<S.M;n++)if(S.last[n]>=0){const e=S.last[n]*5;S.last[n]=o.length/5;o.push(E[e],E[e+1],E[e+2],-1,E[e+4])}S.ev=o}
  const port=q=>S.ports.find(p=>p.s===q);
  function setClock(q){const p=port(q);S.clkNet.fill(0);S.isClk=new Uint8Array(S.inst.length);S.clk=p?p.n:-1;S.clkName=p?q:'';if(!p)return;const st=[p.n];S.clkNet[p.n]=1;
    while(st.length){const n=st.pop();for(let k=S.fo[n];k<S.fo[n+1];k++){const i=S.fi[k],u=S.inst[i];if(S.isClk[i]||u.y.inp.length!==1)continue;S.isClk[i]=1;for(const l of u.y.free){const m=u.nets[l];if(u.y.kind[l]===2&&!S.clkNet[m]){S.clkNet[m]=1;st.push(m)}}}}}
  const begin=()=>{S.t0=S.now+1;S.now++;trimEv()};
  function drive(o){for(const k in o){const p=port(k);if(p&&!p.out&&S.sup[p.n]<0)setNet(p.n,o[k],-1,-1)}}
  function clock(n){for(let i=0;i<n;i++){if(S.clk<0)break;begin();setNet(S.clk,1,-1,-1);settle();S.now+=2;setNet(S.clk,0,-1,-1);settle();S.cyc++}}
  function reset(clk,rst){
    isD=new Uint8Array(S.inst.length);dirty=[];hot=[];S.isClk=new Uint8Array(S.inst.length);S.now=0;S.cyc=0;S.t0=0;S.ev=[];S.last.fill(-1);S.when.fill(-1);S.osc=0;
    for(let i=0;i<S.M;i++)S.val[i]=S.prev[i]=S.sup[i]>=0?S.sup[i]:2;setClock(clk);
    const p=port(rst),low=/(_n|_ni|n|_b|_l|bar)$/i.test(rst||'')&&!/^(rst|reset)_?in?$/i.test(rst),o={};for(const q of S.ports)if(!q.out)o[q.s]=0;if(p)o[rst]=low?0:1;
    for(let i=0;i<S.inst.length;i++)mark(i);for(const k in o){const q=port(k);if(S.sup[q.n]<0)setNet(q.n,o[k],-1,-1)}settle();
    if(p){clock(2);begin();drive({[rst]:low?1:0});settle()}
    let bad=0;for(let i=0;i<S.inst.length;i++)if(S.inst[i].y.seq&&S.inst[i].y.out.some(l=>S.val[S.inst[i].nets[l]]===2)){mark(i);bad++}
    if(bad){settle(1)}S.guess=bad;S.low=low;S.rst=p?rst:'';
  }
  function trace(q){const p=port(q);if(!p)return null;let e=S.last[p.n];const o=[];while(e>=0&&o.length<4000){const E=S.ev,k=e*5,ix=E[k+4],r={n:E[k],v:E[k+1],t:E[k+2],ix,name:S.name.get(E[k])||''};if(ix>=0){const u=S.inst[ix],y=u.y,m=u.i*6,V=y.t.v;r.cell=y.name;r.pin=y.lab.get([...u.nets].indexOf(E[k]))||'';r.x=V[m+4];r.y=V[m+5];let P=0,N=0;for(const d of y.dev){const g=S.val[u.nets[d.g]];if(g!==2&&g!==d.p)d.p?P++:N++}r.on=[N,P];r.of=y.dev.length;r.d0=u.d0;r.seq=!!y.seq;const c=y.t.c.own;r.x+=V[m]*(c[0]+c[2])/2+V[m+1]*(c[1]+c[3])/2;r.y+=V[m+2]*(c[0]+c[2])/2+V[m+3]*(c[1]+c[3])/2}o.push(r);e=E[k+3]}return o.reverse()}
  function counts(){let on=0,sw=0;for(const u of S.inst)for(const d of u.y.dev){const n=u.nets[d.g],g=S.val[n];if(g!==2&&g!==d.p)on++;if(S.when[n]>=S.t0)sw++}return[on,sw]}
  function state(){const st=new Float32Array(S.M*4);for(let i=0;i<S.M;i++){st[i*4]=S.val[i];st[i*4+1]=S.prev[i];st[i*4+2]=S.when[i]>=S.t0?S.when[i]-S.t0+1:-1;st[i*4+3]=S.clkNet[i]}
    const[on,sw]=counts();post({t:'sstate',st,steps:S.now-S.t0+1,on,sw,cyc:S.cyc,vals:S.ports.map(p=>S.val[p.n]),osc:S.osc},[st.buffer]);S.osc=0}
  /* geometry for the viewer: wires, then transistor channels */
  function geometry(){
    const nd=S.tr,X=new Float32Array((S.nb+nd)*4),A=new Uint32Array((S.nb+nd)*2);let k=0;
    const lv=S.lvl;for(let i=0;i<S.nb;i++){const n=S.comp[S.N[i]];if(S.sup[n]>=0||S.L[i]===0)continue;X[k*4]=S.B[i*4];X[k*4+1]=S.B[i*4+1];X[k*4+2]=S.B[i*4+2];X[k*4+3]=S.B[i*4+3];A[k*2]=n;A[k*2+1]=lv[S.L[i]];k++}
    const wires=k;for(const u of S.inst){u.d0=k;const m=u.i*6,V=u.y.t.v,a=V[m],b=V[m+1],c=V[m+2],d=V[m+3],x=V[m+4],y=V[m+5];for(const e of u.y.dev){const p=e.box,X0=a*p[0]+b*p[1]+x,Y0=c*p[0]+d*p[1]+y,X1=a*p[2]+b*p[3]+x,Y1=c*p[2]+d*p[3]+y;X[k*4]=Math.min(X0,X1);X[k*4+1]=Math.min(Y0,Y1);X[k*4+2]=Math.max(X0,X1);X[k*4+3]=Math.max(Y0,Y1);A[k*2]=u.nets[e.g];A[k*2+1]=lv[1]|(e.p?131072:65536);k++}}
    const x=X.slice(0,k*4),a=A.slice(0,k*2);post({t:'sgeo',X:x,A:a,wires,n:k,M:S.M},[x.buffer,a.buffer]);
  }
  return m=>{
    if(m.do==='extract'){extract(m.roles);S.lvl=m.roles.reduce((o,r,i)=>{if(r&&r.k==='cond'&&!r.pin&&o[r.n]===undefined)o[r.n]=i;return o},[]);
      const seq=()=>S.inst.filter(u=>u.y.seq).length,ck=S.ports.find(p=>!p.out&&/^(clk|clock|ck)|(_clk|clock|clk)(_i|_in)?$/i.test(p.s))?.s||'',rs=S.ports.find(p=>!p.out&&/rst|reset/i.test(p.s))?.s||'';
      prog('Powering up',0);reset(ck,rs);geometry();post({t:'sinfo',tr:S.tr,cells:S.inst.length,nets:S.M,seq:seq(),types:S.T.length,ports:S.ports.map(p=>({s:p.s,out:p.out,n:p.n,x:p.x,y:p.y})),clk:ck,rst:rs,guess:S.guess});state()}
    else if(m.do==='reset'){reset(m.clk,m.rst);if(!m.quiet)state()}
    else if(m.do==='run'){if(m.set){begin();drive(m.set);settle()}if(m.clock){const c=m.until?0:m.clock;clock(c);if(m.until){const p=port(m.until);let k=0;while(k++<m.clock){clock(1);if(S.val[p.n]===1)break}}}if(!m.quiet)state()}
    else if(m.do==='trace')post({t:'strace',q:m.q,path:trace(m.q)});
  };
}
