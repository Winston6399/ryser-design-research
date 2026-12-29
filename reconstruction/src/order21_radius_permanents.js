// Two exact permanent evaluations on every representative.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const {count}=require("./nearest_plane_permanents");
const base=path.join(__dirname,"../results");
const census=JSON.parse(fs.readFileSync(path.join(base,"order21-radius-two-stage96.json")));
function subsetPermanent(rows) {
    const limit=1<<rows.length, radix=2**32;
    const low=new Uint32Array(limit), high=new Uint32Array(limit), degree=new Uint8Array(limit);
    low[0]=1;
    for(let m=1;m<limit;m++)degree[m]=degree[m>>1]+(m&1);
    for(let m=0;m<limit-1;m++){
        const l=low[m],h=high[m];
        if(!(l||h))continue;
        for(let available=rows[degree[m]]&~m;available;available&=available-1){
            const dst=m|(available&-available), sum=l+low[dst];
            const upper=h+high[dst]+Number(sum>=radix);
            if(upper>=radix)throw Error("extend integer representation");
            low[dst]=sum;high[dst]=upper;
        }
    }
    return (BigInt(high[limit-1])*BigInt(radix)+BigInt(low[limit-1])).toString();
}
const records=census.classes.map((entry,index)=>{
    const {sparse,dense}=count(entry.rows);
    if(subsetPermanent(entry.rows)!==sparse || subsetPermanent(entry.rows.map(r=>2097151^r))!==dense)
        throw Error("permanent disagreement");
    return {index,depth:entry.depth,sparse,dense};
});
const minima={};
for(let d=0;d<=2;d++){
    const layer=records.filter(x=>x.depth===d);
    const min=key=>layer.reduce((x,y)=>BigInt(x[key])<BigInt(y[key])?x:y)[key];
    minima[d]={classes:layer.length,sparse:min("sparse"),dense:min("dense")};
}
fs.writeFileSync(path.join(base,"order21-radius-values-stage96.json"),JSON.stringify({minima,records},null,2));
console.log(minima);
