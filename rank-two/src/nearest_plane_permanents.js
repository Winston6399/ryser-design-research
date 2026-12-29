// Group the exact Ryser sum by the histogram of selected-column row sums.
"use strict";
const fs=require("node:fs"), path=require("node:path");
const base=path.join(__dirname,"../results");
function count(rows) {
    const n=rows.length, pop=new Uint8Array(1<<n);
    for(let m=1;m<pop.length;m++)pop[m]=pop[m>>1]+(m&1);
    const k=pop[rows[0]], radix=n+1;
    const powers=Array.from({length:k+1},(_,i)=>radix**i);
    if (n*powers[k]>=Number.MAX_SAFE_INTEGER) throw Error("histogram precision");
    const groups=new Map();
    for(let m=0;m<pop.length;m++) {
        let key=0;
        for(const r of rows) key+=powers[pop[m&r]];
        groups.set(key,(groups.get(key)??0)+1);
    }
    let sparse=0n,dense=0n;
    for(const [original,count] of groups) {
        let code=original, incidences=0;
        const h=[];
        for(let j=0;j<=k;j++){
            h.push(code%radix);
            code=Math.floor(code/radix);
            incidences+=j*h[j];
        }
        const t=incidences/k;
        if (!Number.isInteger(t) || h.reduce((a,b)=>a+b)!==n)throw Error("invalid histogram");
        let a=BigInt((n-t)%2?-count:count), b=a;
        for(let j=0;j<=k;j++)if(h[j]){
            a*=BigInt(j)**BigInt(h[j]);
            b*=BigInt(t-j)**BigInt(h[j]);
        }
        sparse+=a;dense+=b;
    }
    return {sparse:sparse.toString(),dense:dense.toString(),histograms:groups.size};
}
if(require.main===module){
    const data=JSON.parse(fs.readFileSync(path.join(base,"nearest-plane-orbits-stage96.json")));
    const result={};
    for(const plane of Object.values(data.planes)){
        const design=count(plane.design_rows);
        const endpoints=plane.classes.map(row=>({...count(row.rows),parameter:row.parameter}));
        result[plane.q]={design,endpoints};
    }
    fs.writeFileSync(path.join(base,"nearest-plane-permanents-stage96.json"),JSON.stringify(result,null,2));
    console.log(JSON.stringify(result));
}
module.exports={count};
