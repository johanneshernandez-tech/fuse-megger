// Lectura y evaluación de mediciones del Fluke 1736 (archivo de proyecto .fca2 de Energy Analyze Plus)
import {parquetReadObjects, parquetMetadataAsync} from './hyparquet.mjs'

// ---------- Contenedor OLE / CFB ----------
function cfb(ab){
  const u8=new Uint8Array(ab),dv=new DataView(ab);
  if(dv.getUint32(0,true)!==0xE011CFD0||dv.getUint32(4,true)!==0xE11AB1A1)throw new Error('El archivo no es un proyecto de Energy Analyze (.fca2).')
  const ssz=1<<dv.getUint16(0x1E,true),msz=1<<dv.getUint16(0x20,true),cut=dv.getUint32(0x38,true)
  const nFat=dv.getUint32(0x2C,true),dir0=dv.getUint32(0x30,true),mf0=dv.getUint32(0x3C,true),dif0=dv.getUint32(0x44,true)
  const off=s=>(s+1)*ssz,E=0xFFFFFFFE
  const fatSecs=[];for(let i=0;i<109&&fatSecs.length<nFat;i++){const s=dv.getUint32(0x4C+i*4,true);if(s<0xFFFFFFFA)fatSecs.push(s)}
  for(let d=dif0,g=0;d<0xFFFFFFFA&&fatSecs.length<nFat&&g<1e6;g++){const o=off(d),n=ssz/4-1;for(let i=0;i<n&&fatSecs.length<nFat;i++){const s=dv.getUint32(o+i*4,true);if(s<0xFFFFFFFA)fatSecs.push(s)}d=dv.getUint32(o+n*4,true)}
  const per=ssz/4,fat=new Uint32Array(fatSecs.length*per);fatSecs.forEach((s,i)=>{const o=off(s);for(let j=0;j<per;j++)fat[i*per+j]=dv.getUint32(o+j*4,true)})
  const chain=(s,t)=>{const r=[];while(s<0xFFFFFFFA&&r.length<=t.length){r.push(s);s=t[s]}return r}
  const readBig=(s,size)=>{const out=new Uint8Array(size);let p=0;for(const c of chain(s,fat)){const n=Math.min(ssz,size-p);if(n<=0)break;out.set(u8.subarray(off(c),off(c)+n),p);p+=n}return out}
  const dirSecs=chain(dir0,fat),ents=[]
  for(const s of dirSecs)for(let o=off(s);o<off(s)+ssz;o+=128){const nl=dv.getUint16(o+0x40,true);let name='';for(let i=0;i<Math.max(0,nl/2-1);i++)name+=String.fromCharCode(dv.getUint16(o+i*2,true))
    ents.push({name,type:u8[o+0x42],l:dv.getUint32(o+0x44,true),r:dv.getUint32(o+0x48,true),c:dv.getUint32(o+0x4C,true),start:dv.getUint32(o+0x74,true),size:dv.getUint32(o+0x78,true)+dv.getUint32(o+0x7C,true)*2**32})}
  const root=ents[0],files={}
  const walk=(i,pre,seen)=>{if(i>=ents.length||i===0xFFFFFFFF||seen.has(i))return;seen.add(i);const e=ents[i];walk(e.l,pre,seen);walk(e.r,pre,seen);const p=pre+e.name;if(e.type===2)files[p]=e;else if(e.type===1)walk(e.c,p+'/',seen)}
  walk(root.c,'',new Set())
  let mini=null,minifat=null
  const get=p=>{const e=files[p];if(!e)return null
    if(e.size>=cut)return readBig(e.start,e.size)
    if(!mini){mini=readBig(root.start,root.size);const mc=chain(mf0,fat);minifat=new Uint32Array(mc.length*per);mc.forEach((s,i)=>{for(let j=0;j<per;j++)minifat[i*per+j]=dv.getUint32(off(s)+j*4,true)})}
    const out=new Uint8Array(e.size);let p2=0;for(const c of chain(e.start,minifat)){const n=Math.min(msz,e.size-p2);if(n<=0)break;out.set(mini.subarray(c*msz,c*msz+n),p2);p2+=n}return out}
  return{names:Object.keys(files),get}
}

// ---------- utilidades ----------
const FT=t=>Number(BigInt(t)/10000n)-11644473600000 // FILETIME (100 ns desde 1601) -> ms Unix
const num=v=>v==null||Number.isNaN(+v)?null:+v
const r=(v,d=2)=>v==null||!isFinite(v)?null:Math.round(v*10**d)/10**d
const pct=(a,p)=>{const b=a.filter(v=>v!=null&&isFinite(v)).sort((x,y)=>x-y);if(!b.length)return null;return b[Math.min(b.length-1,Math.floor(p*(b.length-1)))]}
const st=a=>{let mn=Infinity,mx=-Infinity,s=0,n=0;for(const v of a)if(v!=null&&isFinite(v)){if(v<mn)mn=v;if(v>mx)mx=v;s+=v;n++}return n?{min:mn,max:mx,avg:s/n,n}:{min:null,max:null,avg:null,n:0}}
const ab2=u=>u.buffer.slice(u.byteOffset,u.byteOffset+u.byteLength)
async function pq(u8,want){const file=ab2(u8),md=await parquetMetadataAsync(file),have=new Set(md.schema.map(s=>s.name)),columns=want.filter(c=>have.has(c));return{rows:await parquetReadObjects({file,metadata:md,columns}),have}}
const NOMS=[100,110,115,120,127,208,220,230,240,277,347,380,400,480,600]
export const PHN=p=>{const a=[];if(p&1)a.push('L1');if(p&2)a.push('L2');if(p&4)a.push('L3');return (a.join('-')||'N')+(p&8?' (polifásico)':'')}
export function evType(e,nom){const[,,,val]=e;return val<0.1*nom?'Interrupción':val<nom?'Hueco (sag)':'Sobretensión (swell)'}
export function evCat(e,nom){const d=e[1]/1000,c=1/60,t=evType(e,nom)
  if(d<0.5*c)return 'Transitorio (< ½ ciclo)'
  if(t==='Interrupción')return d<=3?'Momentánea':d<=60?'Temporal':'Sostenida'
  return d<=0.5?'Instantáneo':d<=3?'Momentáneo':d<=60?'Temporal':'Larga duración (> 1 min)'}
export const fmtDur=ms=>ms<1000?(Math.round(ms*10)/10).toLocaleString('es')+' ms':ms<60000?(Math.round(ms/100)/10).toLocaleString('es')+' s':ms<3600000?Math.floor(ms/60000)+' min '+Math.round(ms%60000/1000)+' s':ms<86400000?Math.floor(ms/3600000)+' h '+Math.round(ms%3600000/60000)+' min':Math.floor(ms/86400000)+' d '+Math.round(ms%86400000/3600000)+' h'

// ---------- lectura principal ----------
export async function parseFluke(ab,onStep=()=>{}){
  onStep('Abriendo el archivo…')
  const c=cfb(ab),txt=u=>new TextDecoder().decode(u)
  const xml=c.get('project.xml'),px=xml?new DOMParser().parseFromString(txt(xml),'application/xml'):null
  const ms=px?[...px.querySelectorAll('measurement')]:[]
  const m0=ms[0],stream=m0?m0.querySelector('streamName')?.textContent:(c.names.find(n=>n.endsWith('.fel'))||'').split('/')[0]
  if(!stream)throw new Error('No se encontró ninguna medición dentro del archivo.')
  const pqs=m0?[...m0.querySelectorAll('parquet')].map(p=>({id:+p.getAttribute('Id'),s:p.getAttribute('StreamName')})):c.names.filter(n=>n.startsWith(stream+'/')&&n.endsWith('.parquet')).map(n=>({id:+n.match(/_(\d+)\.parquet$/)[1],s:n.split('/').pop()}))
  // metadatos del equipo (texto UTF-16 dentro del .fel)
  const fel=c.get(stream+'/'+stream+'.fel')||new Uint8Array(0)
  const u16=[];{let cur='';for(let i=0;i+1<fel.length;i+=2){const ch=fel[i]|(fel[i+1]<<8);if(ch>=32&&ch<127){cur+=String.fromCharCode(ch)}else{if(cur.length>=3)u16.push(cur.trim());cur=''}}if(cur.length>=3)u16.push(cur.trim())}
  const a8=[];{let cur='';for(const b of fel){if(b>=32&&b<127)cur+=String.fromCharCode(b);else{if(cur.length>=6)a8.push(cur);cur=''}}}
  const tz=u16.find(s=>/^[A-Z][a-z]+\/[A-Za-z_]+/.test(s))||'America/Puerto_Rico'
  const modelo=(u16.find(s=>/^FLUKE\s*17\d\d$/i.test(s))||'FLUKE 1736').replace(/\s+/,' ')
  const serie=(u16.join(' ').match(/<(\d{6,})>/)||[])[1]||(a8.join(' ').match(/\b(\d{8})\b/)||[])[1]||''
  const sondas=[...new Set(a8.map(s=>s.match(/i[A-Za-z]+\d+[-\d]*/)?.[0]).filter(Boolean))]
  const nombreEq=u16.find(s=>/^[A-Z]{1,4}\.\d{2,4}$/.test(s))||''
  const fileName=m0?.querySelector('fileName')?.textContent||''
  // tendencias (intervalo de registro)
  const trend=pqs.find(p=>p.id===70)
  if(!trend)throw new Error('El archivo no tiene datos de tendencia del registrador.')
  onStep('Leyendo tendencias…')
  const P=['an','bn','cn'],L=['a','b','c']
  const want=['timestamp_start','timestamp_end','trend_period',...P.flatMap(p=>['min','max','avg'].map(k=>`voltage_rms_${p}_${k}`)),'voltage_rms_ab_avg','voltage_rms_bc_avg','voltage_rms_ca_avg',
    ...L.flatMap(p=>['min','max','avg'].map(k=>`current_rms_${p}_${k}`)),'current_rms_n_avg','current_rms_n_max',...L.flatMap(p=>[`voltage_thd_${p}_avg`,`voltage_thd_${p}_max`,`current_thd_${p}_avg`]),
    'frequency_min','frequency_max','frequency_avg','power_rms_active_total_avg','power_rms_active_total_max','power_rms_apparent_total_avg','power_rms_nonactive_total_avg','powfac_pf_total_avg',
    'energy_active_total','energy_apparent_total','energy_nonactive_total','voltage_symm_comp_negative','voltage_symm_comp_positive']
  const {rows:T}=await pq(c.get(stream+'/'+trend.s),want)
  if(!T.length)throw new Error('La medición no tiene registros.')
  onStep('Calculando resultados…')
  const col=k=>T.map(x=>num(x[k])),t0=FT(T[0].timestamp_start),t1=FT(T[T.length-1].timestamp_end),per=num(T[0].trend_period)||60
  const tt=T.map(x=>FT(x.timestamp_start))
  // eventos
  const evp=pqs.find(p=>p.id===73);let EV=[]
  if(evp){const {rows}=await pq(c.get(stream+'/'+evp.s),['timestamp_start','timestamp_end','id','type','phase','value','depth','severity'])
    EV=rows.map(e=>[FT(e.timestamp_start),Math.round((Number(BigInt(e.timestamp_end)-BigInt(e.timestamp_start))/1e4)*1000)/1000,Number(e.phase),r(num(e.value),2),r(num(e.depth),2),Number(e.type),Number(e.severity)]).sort((a,b)=>a[0]-b[0])}
  // tensión nominal
  const vmed=pct(col('voltage_rms_an_avg'),0.5)
  let nom=null;if(EV.length){const ns=EV.map(e=>e[3]+e[4]).filter(v=>v>0);nom=r(pct(ns,0.5),0)}
  if(!nom||!NOMS.includes(nom))nom=NOMS.reduce((b,v)=>Math.abs(v-vmed)<Math.abs(b-vmed)?v:b,NOMS[0])
  const vll=pct(col('voltage_rms_ab_avg'),0.5)
  const fases=P.filter(p=>T.some(x=>num(x[`voltage_rms_${p}_avg`])>0.05*nom)).length
  const sistema=fases===3?`Trifásico estrella ${nom}/${r(nom*Math.sqrt(3),0)} V`:fases===2?`Bifásico ${nom}/${r(vll,0)} V`:`Monofásico ${nom} V`
  // estadísticas por fase
  const okV=T.map(x=>fases<3||P.every(p=>num(x[`voltage_rms_${p}_avg`])>0.5*nom))
  const lo=nom*0.95,hi=nom*1.05,loB=nom*0.917,hiB=nom*1.058
  const V=P.map((p,i)=>{const a=col(`voltage_rms_${p}_avg`),mn=st(col(`voltage_rms_${p}_min`)),mx=st(col(`voltage_rms_${p}_max`)),s=st(a)
    const inA=a.filter(v=>v!=null&&v>=lo&&v<=hi).length/a.length*100,inB=a.filter(v=>v!=null&&v>=loB&&v<=hiB).length/a.length*100
    // pérdida de tensión: tramos con promedio < 50 % de la nominal
    const loss=[];let s0=null;for(let k=0;k<a.length;k++){const bad=a[k]!=null&&a[k]<0.5*nom;if(bad&&s0==null)s0=k;if((!bad||k===a.length-1)&&s0!=null){const e=bad?k:k-1;loss.push([tt[s0],FT(T[e].timestamp_end)]);s0=null}}
    const ic=col(`current_rms_${L[i]}_avg`),li=a.map((v,k)=>v!=null&&v<0.5*nom?ic[k]:null).filter(v=>v!=null),lossI=li.length?r(li.reduce((x,y)=>x+y,0)/li.length):null,lossMs=loss.reduce((x,[a1,b1])=>x+b1-a1,0),on=a.filter(v=>v!=null&&v>=0.5*nom),inOn=on.length?on.filter(v=>v>=lo&&v<=hi).length/on.length*100:null
    return{f:'L'+(i+1),min:r(mn.min),max:r(mx.max),avg:r(s.avg),p5:r(pct(a,0.05)),p95:r(pct(a,0.95)),inA:r(inA,1),inB:r(inB,1),inOn:r(inOn,1),loss,lossMs,lossI}})
  const I=L.map((p,i)=>{const s=st(col(`current_rms_${p}_avg`)),mx=st(col(`current_rms_${p}_max`)),mn=st(col(`current_rms_${p}_min`));return{f:'L'+(i+1),min:r(mn.min),max:r(mx.max),avg:r(s.avg),p95:r(pct(col(`current_rms_${p}_avg`),0.95))}})
  const In=st(col('current_rms_n_avg')),Inx=st(col('current_rms_n_max'))
  const THDv=L.map((p,i)=>{const vv=col(`voltage_rms_${P[i]}_avg`),ok=k=>vv[k]!=null&&vv[k]>0.5*nom,a=col(`voltage_thd_${p}_avg`).map((v,k)=>ok(k)?v:null),s=st(a),mx=st(col(`voltage_thd_${p}_max`).map((v,k)=>ok(k)?v:null));return{f:'L'+(i+1),avg:r(s.avg),p95:r(pct(a,0.95)),max:r(mx.max)}})
  const THDi=L.map((p,i)=>{const a=col(`current_thd_${p}_avg`),s=st(a);return{f:'L'+(i+1),avg:r(s.avg),p95:r(pct(a,0.95)),max:r(s.max)}})
  const fq={min:r(st(col('frequency_min')).min,3),max:r(st(col('frequency_max')).max,3),avg:r(st(col('frequency_avg')).avg,3)}
  const Pw=col('power_rms_active_total_avg'),Ps=st(Pw),Pmx=st(col('power_rms_active_total_max')),S=st(col('power_rms_apparent_total_avg')),Q=st(col('power_rms_nonactive_total_avg'))
  // demanda máxima en ventanas de 15 min
  const w=Math.max(1,Math.round(900/per));let dem=null,demT=null,sum=0,cnt=0
  for(let k=0;k<Pw.length;k++){sum+=Pw[k]||0;cnt++;if(k>=w){sum-=Pw[k-w]||0;cnt--}if(cnt===w&&(dem==null||sum/w>dem)){dem=sum/w;demT=tt[k-w+1]}}
  const pfA=col('powfac_pf_total_avg').map(v=>v==null?null:Math.abs(v)),pf=st(pfA)
  const sumc=k=>col(k).reduce((x,v)=>x+(v||0),0)
  const E={kwh:r(sumc('energy_active_total')/1000,1),kvah:r(sumc('energy_apparent_total')/1000,1),kvarh:r(sumc('energy_nonactive_total')/1000,1)}
  const ub=T.map((x,k)=>{if(!okV[k])return null;const n=num(x.voltage_symm_comp_negative),p=num(x.voltage_symm_comp_positive);return n!=null&&p>0?n/p*100:null})
  const ubS={avg:r(st(ub).avg),p95:r(pct(ub,0.95)),max:r(st(ub).max)}
  // series reducidas para gráficas (≤ ~1500 puntos)
  const bk=Math.max(1,Math.ceil(T.length/1500)),ser={t:[],va:[],vb:[],vc:[],ia:[],ib:[],ic:[],kw:[],pf:[],ta:[],tb:[],tc:[]}
  const keys=[['va','voltage_rms_an_avg'],['vb','voltage_rms_bn_avg'],['vc','voltage_rms_cn_avg'],['ia','current_rms_a_avg'],['ib','current_rms_b_avg'],['ic','current_rms_c_avg'],['kw','power_rms_active_total_avg'],['pf','powfac_pf_total_avg'],['ta','voltage_thd_a_avg'],['tb','voltage_thd_b_avg'],['tc','voltage_thd_c_avg']]
  for(let k=0;k<T.length;k+=bk){ser.t.push(tt[k]);for(const[s,cn]of keys){let sm=0,n=0;for(let j=k;j<Math.min(T.length,k+bk);j++){const v=num(T[j][cn]);const vref=s[0]==='t'?num(T[j]['voltage_rms_'+{ta:'an',tb:'bn',tc:'cn'}[s]+'_avg']):null;if(v!=null&&!(vref!=null&&vref<0.5*nom)){sm+=s==='pf'?Math.abs(v):v;n++}}ser[s].push(n?r(s==='kw'?sm/n/1000:sm/n,s==='pf'?3:2):null)}}
  return{v:1,tipo:'fluke1736',archivo:fileName.split(/[\\/]/).pop()||'',modelo,serie,equipo:nombreEq,sondas,tz,inicio:t0,fin:t1,periodo:per,registros:T.length,nom,sistema,fases,
    V,I,In:{avg:r(In.avg),max:r(Inx.max)},THDv,THDi,f:fq,P:{avg:r(Ps.avg/1000),max:r(Pmx.max/1000),min:r(Ps.min/1000),dem:r(dem/1000),demT},S:{avg:r(S.avg/1000),max:r(S.max/1000)},Q:{avg:r(Q.avg/1000)},pf:{avg:r(pf.avg,3),min:r(pf.min,3)},E,ub:ubS,ser,ev:EV}
}

// ---------- evaluación ----------
export function evaluar(s){const out=[],add=(l,t)=>out.push([l,t]),f1=v=>v==null?'–':(+v).toLocaleString('es',{maximumFractionDigits:2})
  for(const v of s.V){if(v.lossMs>0){add(2,`${v.f}: pérdida de tensión (menos del 50 % de la nominal) durante ${fmtDur(v.lossMs)} en ${v.loss.length} tramo(s).`+(v.lossI!=null&&v.lossI>1?` Durante ese tiempo la corriente de ${v.f} siguió circulando (promedio ${f1(v.lossI)} A), lo que indica que probablemente se soltó o desconectó la punta de tensión del equipo y no que la fase se quedó sin servicio; verificar la conexión del equipo.`:' Revisar fusible, breaker y conexiones de esa fase.')+(v.inOn!=null?` Cuando tuvo tensión, estuvo dentro del Rango A el ${f1(v.inOn)} % del tiempo.`:''));continue}
    if(v.avg==null)continue
    add(v.inA>=95?0:v.inB>=95?1:2,`${v.f}: tensión dentro de ANSI C84.1 Rango A (±5 %) el ${f1(v.inA)} % del tiempo (mín. ${f1(v.min)} V, máx. ${f1(v.max)} V).`)}
  if(s.fases===3&&s.ub.p95!=null)add(s.ub.p95<=2?0:s.ub.p95<=3?1:2,`Desbalance de tensión (P95): ${f1(s.ub.p95)} %${s.V.some(v=>v.lossMs)?', calculado solo con las tres fases con tensión':''}. ANSI C84.1 recomienda menos de 3 %.`)
  const tv=Math.max(...s.THDv.filter((x,i)=>s.V[i].avg>0.5*s.nom&&x.p95!=null).map(x=>x.p95),-Infinity)
  if(isFinite(tv))add(tv<=5?0:tv<=8?1:2,`Distorsión armónica de tensión (THDv P95) máxima: ${f1(tv)} %. Límite IEEE 519-2022 para ≤ 1 kV: 8 %.`)
  if(s.pf.avg!=null)add(s.pf.avg>=0.9?0:s.pf.avg>=0.85?1:2,`Factor de potencia promedio: ${f1(s.pf.avg)} (referencia típica ≥ 0,90).`)
  if(s.f.min!=null)add(s.f.min>=59.5&&s.f.max<=60.5?0:1,`Frecuencia entre ${f1(s.f.min)} y ${f1(s.f.max)} Hz.`)
  const n=s.ev.length;add(n===0?0:1,n?`${n.toLocaleString('es')} evento(s) de tensión registrados (detalle completo en la lista de eventos).`:'No se registraron eventos de tensión.')
  return out}
export const nivel=w=>w.reduce((m,[l])=>Math.max(m,l),0)

// ---------- gráfica de líneas (SVG en texto, sirve para pantalla y PDF) ----------
export function lineSvg(t,series,o={}){const W=o.w||700,H=o.h||260,ml=48,mr=10,mt=10,mb=34,pw=W-ml-mr,ph=H-mt-mb
  let lo=Infinity,hi=-Infinity;for(const s of series)for(const v of s.d)if(v!=null){lo=Math.min(lo,v);hi=Math.max(hi,v)}
  if(o.band){lo=Math.min(lo,o.band[0]);hi=Math.max(hi,o.band[1])}
  if(!isFinite(lo)){lo=0;hi=1}if(o.zero)lo=Math.min(0,lo);if(hi===lo){hi+=1;lo-=1}
  const span=hi-lo;lo-=span*0.05;hi+=span*0.05
  const step=(()=>{const raw=(hi-lo)/5,p=10**Math.floor(Math.log10(raw)),m=raw/p;return(m<1.5?1:m<3?2:m<7?5:10)*p})()
  const x0=t[0],x1=t[t.length-1]||x0+1,X=v=>ml+(v-x0)/(x1-x0||1)*pw,Y=v=>mt+(hi-v)/(hi-lo)*ph
  let g=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="Helvetica, Arial, sans-serif" font-size="10">`
  g+=`<rect x="${ml}" y="${mt}" width="${pw}" height="${ph}" fill="#ffffff" stroke="#cfd3d6"/>`
  if(o.band)g+=`<rect x="${ml}" y="${Y(o.band[1]).toFixed(1)}" width="${pw}" height="${(Y(o.band[0])-Y(o.band[1])).toFixed(1)}" fill="#0eff51" fill-opacity="0.12"/>`
  for(let v=Math.ceil(lo/step)*step;v<=hi;v+=step){const y=Y(v).toFixed(1);g+=`<line x1="${ml}" x2="${ml+pw}" y1="${y}" y2="${y}" stroke="#e4e7ea"/><text x="${ml-4}" y="${+y+3}" text-anchor="end" fill="#5f666d">${(+v.toFixed(6)).toLocaleString('es')}</text>`}
  const days=(x1-x0)/864e5,dstep=days>20?7:days>8?2:1,fmt=new Intl.DateTimeFormat('es',{timeZone:o.tz,day:'2-digit',month:'2-digit'}),fmtH=new Intl.DateTimeFormat('es',{timeZone:o.tz,hour:'2-digit',minute:'2-digit'})
  if(days>=1.5){const d=new Date(x0);d.setUTCHours(4,0,0,0);for(let v=+d;v<=x1;v+=dstep*864e5)if(v>=x0){const x=X(v).toFixed(1);g+=`<line x1="${x}" x2="${x}" y1="${mt}" y2="${mt+ph}" stroke="#eef0f2"/><text x="${x}" y="${H-mb+14}" text-anchor="middle" fill="#5f666d">${fmt.format(v)}</text>`}}
  else for(let k=0;k<=6;k++){const v=x0+(x1-x0)*k/6,x=X(v).toFixed(1);g+=`<text x="${x}" y="${H-mb+14}" text-anchor="middle" fill="#5f666d">${fmtH.format(v)}</text>`}
  if(o.unit)g+=`<text x="${ml}" y="${H-4}" fill="#5f666d">${o.unit}</text>`
  let lx=ml+pw
  for(const s of [...series].reverse()){const w=s.n.length*6+22;lx-=w;g+=`<rect x="${lx}" y="${H-12}" width="10" height="3" fill="${s.c}"/><text x="${lx+13}" y="${H-8}" fill="#1b1f23">${s.n}</text>`}
  for(const s of series){let d='',pen=false;s.d.forEach((v,i)=>{if(v==null){pen=false;return}d+=(pen?'L':'M')+X(t[i]).toFixed(1)+' '+Y(v).toFixed(1);pen=true});g+=`<path d="${d}" fill="none" stroke="${s.c}" stroke-width="1.1" stroke-linejoin="round"/>`}
  return g+'</svg>'}
export const COL=['#0a9e36','#1f6fd1','#d62828','#2d2d2d']
export function charts(s,w,h){const o={tz:s.tz,w,h},T=s.ser.t,ph=[0,1,2].filter(i=>s.V[i].avg!=null)
  const nm=i=>'L'+(i+1)
  return[
   ['Tensión por fase (V) · banda verde = ±5 % de la nominal',lineSvg(T,ph.map(i=>({n:nm(i),c:COL[i],d:s.ser['v'+'abc'[i]]})),{...o,band:[s.nom*0.95,s.nom*1.05],unit:'V'})],
   ['Corriente por fase (A)',lineSvg(T,ph.map(i=>({n:nm(i),c:COL[i],d:s.ser['i'+'abc'[i]]})),{...o,zero:true,unit:'A'})],
   ['Potencia activa total (kW)',lineSvg(T,[{n:'kW',c:COL[3],d:s.ser.kw}],{...o,zero:true,unit:'kW'})],
   ['Distorsión armónica de tensión THDv (%)',lineSvg(T,ph.map(i=>({n:nm(i),c:COL[i],d:s.ser['t'+'abc'[i]]})),{...o,zero:true,unit:'%'})]]}

// ---------- informe PDF (pdfmake) ----------
export function flukePdf(s,h,LOGO){
  const G='#0a9e36',D='#2d2d2d',RC=['#137a3a','#a35a00','#b3261e'],lay={hLineWidth:()=>0.5,vLineWidth:()=>0,hLineColor:()=>'#cfd3d6',paddingTop:()=>2,paddingBottom:()=>2},thl={...lay,fillColor:i=>i===0?D:null}
  const n=(v,d=2)=>v==null?'–':(+v).toLocaleString('es',{maximumFractionDigits:d,minimumFractionDigits:0})
  const dt=new Intl.DateTimeFormat('es',{timeZone:s.tz,day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',second:'2-digit',hour12:false})
  const dtm=ms=>dt.format(ms)+'.'+String(Math.floor(ms%1000)).padStart(3,'0')
  const kv=(pairs,cols=2)=>{const body=[];for(let i=0;i<pairs.length;i+=cols){const row=[];for(let j=0;j<cols;j++){const p=pairs[i+j]||['',''];row.push({text:p[0],style:'k'},{text:p[1]==null||p[1]===''?'–':String(p[1])})}body.push(row)}return{table:{widths:Array(cols).fill(['auto','*']).flat(),body},layout:lay,margin:[0,0,0,10]}}
  const tbl=(head,rows,widths)=>({table:{headerRows:1,widths:widths||head.map((_,i)=>i?'auto':'*'),body:[head.map((t,i)=>({text:t,style:'th',alignment:i?'right':'left'}))].concat(rows.map(r=>r.map((c,i)=>typeof c==='object'&&c?c:{text:c==null?'–':String(c),alignment:i?'right':'left'})))},layout:thl,fontSize:9,margin:[0,0,0,10]})
  const W=evaluar(s),lv=nivel(W),verd=['Condiciones aceptables','Revisar observaciones','Requiere atención'][lv]
  const ph=[0,1,2]
  const c=[
   {text:'Informe de estudio de calidad de energía',style:'h1'},
   {text:'Datos del cliente',style:'h2'},
   kv([['Cliente',h.cli],['Proyecto / obra',h.pro],['Dirección / sitio',h.dir],['Atención',h.con],['Punto de medición',h.pto],['N.º de informe',h.num],['Fecha del informe',h.fec],['Realizado por',h.tec]]),
   {text:'Equipo y medición',style:'h2'},
   kv([['Equipo',s.modelo+(s.equipo?' ('+s.equipo+')':'')],['N.º de serie',s.serie],['Sondas de corriente',s.sondas.join(', ')],['Sistema',s.sistema],['Inicio',dt.format(s.inicio)],['Fin',dt.format(s.fin)],['Duración',fmtDur(s.fin-s.inicio)],['Intervalo de registro',n(s.periodo,0)+' s ('+s.registros.toLocaleString('es')+' registros)'],['Tensión nominal',s.nom+' V'],['Zona horaria',s.tz]]),
   {text:'Resultado general',style:'h2'},
   {text:verd,bold:true,fontSize:15,color:RC[lv],margin:[0,0,0,6]},
   {ul:W.map(([l,t])=>({text:t,color:RC[l]})),margin:[0,0,0,10]},
   {text:'Conclusiones y recomendaciones',style:'h2'},{text:h.conc||'–',margin:[0,0,0,10]},
   {text:'Tensión',style:'h2',pageBreak:'before'},
   tbl(['Fase','Mínima V','Promedio V','Máxima V','P5 V','P95 V','En rango A ±5 %','Pérdida de tensión'],s.V.map(v=>[v.f,n(v.min),n(v.avg),n(v.max),n(v.p5),n(v.p95),n(v.inA,1)+' %',v.lossMs?fmtDur(v.lossMs):'No'])),
   {text:'Corriente',style:'h2'},
   tbl(['Fase','Mínima A','Promedio A','P95 A','Máxima A'],s.I.map(v=>[v.f,n(v.min),n(v.avg),n(v.p95),n(v.max)]).concat([['Neutro','–',n(s.In.avg),'–',n(s.In.max)]])),
   {text:'Potencia y energía',style:'h2'},
   kv([['Potencia activa promedio',n(s.P.avg)+' kW'],['Potencia activa máxima',n(s.P.max)+' kW'],['Demanda máxima (15 min)',n(s.P.dem)+' kW'+(s.P.demT?' · '+dt.format(s.P.demT):'')],['Potencia aparente máxima',n(s.S.max)+' kVA'],['Factor de potencia promedio',n(s.pf.avg,3)],['Factor de potencia mínimo',n(s.pf.min,3)],['Energía activa',n(s.E.kwh,1)+' kWh'],['Energía reactiva',n(s.E.kvarh,1)+' kvarh'],['Energía aparente',n(s.E.kvah,1)+' kVAh'],['Frecuencia (mín / prom / máx)',`${n(s.f.min,3)} / ${n(s.f.avg,3)} / ${n(s.f.max,3)} Hz`]]),
   {text:'Calidad de la tensión',style:'h2'},
   tbl(['Fase','THDv prom. %','THDv P95 %','THDv máx. %','THDi prom. %','THDi P95 %'],ph.map(i=>[s.V[i].f,n(s.THDv[i].avg),n(s.THDv[i].p95),n(s.THDv[i].max),n(s.THDi[i].avg),n(s.THDi[i].p95)])),
   kv([['Desbalance de tensión promedio',n(s.ub.avg)+' %'],['Desbalance de tensión P95',n(s.ub.p95)+' %'],['Desbalance de tensión máximo',n(s.ub.max)+' %']])]
  for(const v of s.V)if(v.loss.length)c.push({text:`Tramos con pérdida de tensión en ${v.f}`,style:'h2'},tbl(['Desde','Hasta','Duración'],v.loss.map(([a,b])=>[dt.format(a),dt.format(b),fmtDur(b-a)]),['*','*','auto']))
  c.push({text:'Gráficas',style:'h1',pageBreak:'before'})
  for(const[tt,svg]of charts(s,515,215))c.push({unbreakable:true,stack:[{text:tt,style:'h2'},{svg,width:515,margin:[0,0,0,8]}]})
  // eventos
  const EV=s.ev
  c.push({text:`Eventos registrados (${EV.length.toLocaleString('es')})`,style:'h1',pageBreak:'before'})
  if(!EV.length)c.push({text:'El equipo no registró eventos de tensión durante la medición.'})
  else{
    const agg={};for(const e of EV){const k=evType(e,s.nom)+'|'+PHN(e[2]&7)+'|'+evCat(e,s.nom);agg[k]=(agg[k]||0)+1}
    const fases=[...new Set(EV.map(e=>PHN(e[2]&7)))].sort(),tipos=[...new Set(Object.keys(agg).map(k=>k.split('|')[0]+'|'+k.split('|')[2]))]
    c.push({text:'Resumen por tipo, duración (IEEE 1159) y fase',style:'h2'},
     tbl(['Tipo · duración',...fases,'Total'],tipos.map(tc=>{const[t,ca]=tc.split('|');const cs=fases.map(f=>agg[t+'|'+f+'|'+ca]||0);return[t+' · '+ca,...cs.map(v=>v?v.toLocaleString('es'):'–'),cs.reduce((a,b)=>a+b,0).toLocaleString('es')]})))
    const mn=EV.reduce((a,e)=>e[3]<a[3]?e:a,EV[0]),lg=EV.reduce((a,e)=>e[1]>a[1]?e:a,EV[0])
    c.push(kv([['Tensión más baja registrada',`${n(mn[3])} V (${PHN(mn[2])}, ${dt.format(mn[0])})`],['Evento más largo',`${fmtDur(lg[1])} (${PHN(lg[2])}, ${dt.format(lg[0])})`],['Polifásico','El mismo evento visto en más de una fase lo registra el equipo también como evento polifásico; se listan todos tal como fueron registrados.']],1))
    c.push({text:'Lista completa de eventos',style:'h2'},
     {table:{headerRows:1,dontBreakRows:true,widths:[26,'*','auto','auto','auto','auto','auto','auto'],body:[['#','Inicio','Fase','Tipo','Tensión V','Prof. %','Duración','Categoría'].map((t,i)=>({text:t,style:'th',alignment:i>3&&i<7?'right':'left'}))].concat(EV.map((e,i)=>[String(i+1),dtm(e[0]),PHN(e[2]),evType(e,s.nom),{text:n(e[3]),alignment:'right'},{text:n(e[4]/s.nom*100,1),alignment:'right'},{text:fmtDur(e[1]),alignment:'right'},evCat(e,s.nom)]))},layout:thl,fontSize:7,margin:[0,0,0,10]})}
  c.push({text:'Criterios de evaluación',style:'h2',pageBreak:'before'},
   {ul:['Tensión: ANSI C84.1 Rango A, ±5 % de la nominal; se considera aceptable si el promedio de cada intervalo está en rango al menos 95 % del tiempo. Rango B: −8,3 % / +5,8 %.','Pérdida de tensión: intervalos con tensión promedio menor al 50 % de la nominal. Durante esos intervalos no se calculan el desbalance ni el THD de esa fase.','Desbalance de tensión: componente de secuencia negativa ÷ positiva; ANSI C84.1 recomienda menos de 3 %.','Armónicos: IEEE 519-2022, THD de tensión ≤ 8 % para sistemas de hasta 1 kV (P95).','Factor de potencia: referencia típica de las distribuidoras ≥ 0,90.','Eventos: tipo según la tensión registrada (hueco < nominal, interrupción < 10 % de la nominal, sobretensión > nominal); duración según IEEE 1159 (instantáneo ½ a 30 ciclos, momentáneo hasta 3 s, temporal hasta 1 min).','Demanda máxima: mayor promedio de potencia activa en 15 minutos consecutivos.'],fontSize:9,margin:[0,0,0,10]},
   {text:'Firmas',style:'h2',margin:[0,30,0,30]},{columns:[['Preparado por',h.pre],['Revisado / aprobado por',h.rev],['Recibido conforme (cliente)','']].map(([a,b])=>({stack:[{canvas:[{type:'line',x1:0,y1:0,x2:150,y2:0,lineWidth:0.7,lineColor:'#888'}]},{text:a,style:'k',margin:[0,4,0,0]},{text:b||' ',fontSize:9}]})),columnGap:20,unbreakable:true})
  return{pageSize:'A4',pageMargins:[40,92,40,50],info:{title:`Informe ${h.num} – ${h.cli}`},
   header:()=>({stack:[{canvas:[{type:'rect',x:0,y:0,w:595.28,h:72,color:D},{type:'line',x1:0,y1:73,x2:595.28,y2:73,lineWidth:3,lineColor:'#0eff51'}]},{image:LOGO,width:118,absolutePosition:{x:40,y:10}},{text:'Estudio de calidad de energía · Fluke 1736',color:'#ffffff',bold:true,fontSize:13,absolutePosition:{x:185,y:20}},{text:`${h.num}  ·  ${h.cli}`,color:'#0eff51',fontSize:10,absolutePosition:{x:185,y:40}}]}),
   footer:(cp,pc)=>({columns:[{text:'FUSE Electrical Contractors · Tel. 787-674-5550'},{text:`Página ${cp} de ${pc}`,alignment:'right'}],margin:[40,18,40,0],fontSize:8,color:'#666'}),
   content:c,defaultStyle:{fontSize:10,lineHeight:1.15,color:'#1b1f23'},
   styles:{h1:{fontSize:17,bold:true,margin:[0,0,0,10]},h2:{fontSize:12,bold:true,color:G,margin:[0,6,0,5]},k:{color:'#5f666d',fontSize:9},th:{bold:true,color:'#ffffff',fontSize:8}}}}

export function eventsCsv(s){const dt=new Intl.DateTimeFormat('es',{timeZone:s.tz,day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',second:'2-digit',hour12:false}),q=v=>String(v).replace('.',',')
  return '﻿'+['N.º;Inicio;Milisegundos;Fase;Tipo;Tensión V;Profundidad V;Profundidad %;Duración ms;Categoría'].concat(s.ev.map((e,i)=>[i+1,dt.format(e[0]),String(Math.floor(e[0]%1000)).padStart(3,'0'),PHN(e[2]),evType(e,s.nom),q(e[3]),q(e[4]),q(Math.round(e[4]/s.nom*1000)/10),q(e[1]),evCat(e,s.nom)].join(';'))).join('\r\n')}
