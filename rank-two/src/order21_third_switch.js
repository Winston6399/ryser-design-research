// Exact 19-row minors. A fixed 2-(21,5,1) block cover shares 16 DP levels
// between the ten deleted row pairs in each block, for arbitrary input rows.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const root=path.join(__dirname,"../results"), n=21, full=(1<<n)-1;
const input=JSON.parse(fs.readFileSync(path.join(root,"order21-radius-two-stage96.json")));
const values=JSON.parse(fs.readFileSync(path.join(root,"order21-radius-values-stage96.json"))).records;
const layers=Array.from({length:n+1},()=>[]);
for(let k=0;k<=n;k++){
    const list=[];
    if(!k)list.push(0);
    else for(let s=(1<<k)-1;s<=full;){
        list.push(s);
        const low=s&-s,next=s+low;
        s=next+(((next^s)/low)>>>2);
    }
    layers[k]=Uint32Array.from(list);
}
const dp=new Float64Array(full+1);
dp[0]=1;
function addRow(row,k){
    for(const s of layers[k]){
        let total=0;
        for(let ports=s&row;ports;ports&=ports-1)total+=dp[s^(ports&-ports)];
        dp[s]=total;
    }
}
const indices=Array.from({length:n},(_,i)=>i);
const bits=r=>indices.filter(x=>r&(1<<x));

function neighbourValues(rows,base){
    const result=new Map(), pairs=new Set();
    for(const block of input.classes[0].rows){
        const inside=bits(block),outside=bits(full^block);
        for(let k=0;k<outside.length;k++)addRow(rows[outside[k]],k+1);
        for(let b=1;b<inside.length;b++)for(let a=0;a<b;a++){
            const i=inside[a],j=inside[b];
            if(pairs.has(i*n+j))throw Error("overlapping cover");
            pairs.add(i*n+j);
            let level=outside.length;
            for(const r of inside)if(r!==i && r!==j)addRow(rows[r],++level);
            // Up through level 18 every value is at most 18!. Level 19
            // uses nonnegative additions; checking its final entries suffices.
            const minor=Array.from({length:n},()=>Array(n).fill(0n));
            for(let y=1;y<n;y++)for(let x=0;x<y;x++){
                const v=dp[full^(1<<x)^(1<<y)];
                if(!Number.isSafeInteger(v))throw Error("increase arithmetic precision");
                minor[y][x]=minor[x][y]=BigInt(v);
            }
            const ci=indices.map(x=>bits(rows[j]).reduce((s,y)=>s+minor[x][y],0n));
            const cj=indices.map(y=>bits(rows[i]).reduce((s,x)=>s+minor[y][x],0n));
            if(bits(rows[i]).reduce((s,x)=>s+ci[x],0n)!==base ||
               bits(rows[j]).reduce((s,y)=>s+cj[y],0n)!==base)throw Error("Laplace check");
            for(const x of bits(rows[i]&~rows[j]))for(const y of bits(rows[j]&~rows[i])){
                const key=((i*n+j)*n+x)*n+y;
                result.set(key,base-ci[x]+ci[y]+cj[x]-cj[y]+2n*minor[x][y]);
            }
        }
    }
    if(pairs.size!==210)throw Error("incomplete row-pair cover");
    return result;
}
function compute(parent){
    const rows=input.classes[parent].rows;
    const sparse=neighbourValues(rows,BigInt(values[parent].sparse));
    const dense=neighbourValues(rows.map(r=>r^full),BigInt(values[parent].dense));
    const output=Buffer.alloc(sparse.size*16);
    let offset=0;
    for(const key of [...sparse.keys()].sort((a,b)=>a-b)){
        const y=key%n,x=Math.floor(key/n)%n,j=Math.floor(key/n**2)%n,i=Math.floor(key/n**3);
        const q=dense.get(((i*n+j)*n+y)*n+x);
        output.set([i,j,x,y],offset);
        output.writeUInt32LE(Number(sparse.get(key)),offset+4);
        output.writeBigUInt64LE(q,offset+8);
        offset+=16;
    }
    return output;
}
const dest=path.join(root,"order21-third-stage97");
fs.mkdirSync(dest,{recursive:true});
for(const arg of process.argv.slice(2)){
    const parent=Number(arg);
    if(!Number.isInteger(parent) || parent<0 || parent>=input.classes.length)throw Error("invalid parent");
    const start=Date.now(), output=compute(parent);
    const file=path.join(dest,`parent-${parent}.bin`);
    fs.writeFileSync(file+".tmp",output);
    fs.renameSync(file+".tmp",file);
    console.log(parent,output.length/16,(Date.now()-start)/1000);
}
