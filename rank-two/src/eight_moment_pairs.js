// Newton traces group the two Gram deviations. Every retained mask respects
// zero row intersections and the first four diagonal intertwining equations.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const root=path.join(__dirname,"../results");
const load=name=>JSON.parse(fs.readFileSync(path.join(root,name)));
const old=load("signed-energy8-certificate.json").classes.map(v=>v.matrix);
const data=old.concat(load("eight-large-support-stage99.json").levels.flat());
function spectral(e){
    const n=e.length,adj=e.map(row=>row.flatMap((v,j)=>v?[[j,v]]:[]));
    let p=e,trace=[],coeff=[1n];
    const diag=e.map(()=>[]);
    for(let h=1;h<=n;h++){
        if(h<=5) p.forEach((row,i)=>diag[i].push(row[i]));
        trace.push(BigInt(p.reduce((s,row,i)=>s+row[i],0)));
        let acc=0n;
        for(let j=1;j<=h;j++)acc-=coeff[h-j]*trace[j-1];
        if(acc%BigInt(h))throw Error("Newton division");
        coeff.push(acc/BigInt(h));
        if(h<n) p=adj.map(edges=>{
            const row=Array(n).fill(0);
            for(const [i,v] of edges) for(let j=0;j<n;j++)row[j]+=v*p[i][j];
            if(!row.every(Number.isSafeInteger))throw Error("power precision");
            return row;
        });
    }
    while(coeff.at(-1)===0n)coeff.pop();
    return {diag,coeff};
}
const records=data.map(spectral);
function square(n){
    if(n<=0n)return n===0n;
    let a=n,b=(a+1n)>>1n;
    while(b<a){a=b;b=(a+n/a)>>1n;}
    return a*a===n;
}
function dot(x,y){return x.reduce((s,v,i)=>s+v*y[i],0);}
function options(e){
    const n=e.length,opts=new Map();
    const bad=e.map(row=>row.reduce((s,v,j)=>v<0?s|(1<<j):s,0));
    for(let mask=0;mask<(1<<n);mask++){
        if(bad.some((r,i)=>(mask&(1<<i)) && (r&mask)))continue;
        const x=e.map((_,i)=>(mask>>i)&1);
        const y=e.map(row=>dot(row,x)),z=e.map(row=>dot(row,y));
        const key=[dot(x,y),dot(y,y),dot(y,z),dot(z,z)].join();
        const wt=x.reduce((s,v)=>s+v,0);
        opts.set(key,Math.min(wt,opts.get(key)??Infinity));
    }
    return opts;
}
const groups=new Map();
for(const [i,r] of records.entries()){
    const key=r.coeff.join();
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push(i);
}
const opts=new Map();
function passes(q,i,j){
    if(!opts.has(i))opts.set(i,options(data[i]));
    return records[j].diag.every(d=>(opts.get(i).get(d.slice(0,4).map((v,h)=>q*v+d[h+1]).join())??Infinity)<=q+1);
}
const report={};
for(let q=4;q<=13;q++){
    let eligible=0,pairs=0;
    const survivors=[];
    for(const indices of groups.values()){
        const coeff=records[indices[0]].coeff;
        let value=coeff.reduce((s,c,k)=>s*BigInt(q)+(k%2?-c:c),0n);
        if((coeff.length-1)%2)value*=BigInt(q);
        if(!square(value))continue;
        pairs+=indices.length**2;eligible+=indices.length;
        for(const i of indices)for(const j of indices)
            if(passes(q,i,j)&&passes(q,j,i))survivors.push([i,j]);
    }
    report[q]={square_patterns:eligible,spectral_pairs:pairs,survivors};
    console.log(q,eligible,pairs,survivors.length,JSON.stringify(survivors.slice(0,12)));
}
fs.writeFileSync(path.join(root,"eight-moment-pairs-stage99.json"),JSON.stringify(report,null,2));
