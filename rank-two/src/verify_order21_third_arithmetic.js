// Direct positive two-column expansion, checked modulo two coprime integers
// whose product exceeds 21!. The DP propagates toward larger row subsets.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const base=path.join(__dirname,"../results"),dir=path.join(base,"order21-third-stage97");
const reps=JSON.parse(fs.readFileSync(path.join(base,"order21-radius-two-stage96.json"))).classes;
const n=21,limit=1<<n,all=limit-1,p=2**32,q=2**34-1;
const ids=Array.from({length:n},(_,i)=>i);
const pop=new Uint8Array(limit),size=new Uint32Array(n+1);
for(let m=0;m<limit;m++){pop[m]=pop[m>>1]+(m&1);size[pop[m]]++;}
const subsets=Array.from(size,k=>new Uint32Array(k)),pos=new Uint32Array(n+1);
for(let m=0;m<limit;m++)subsets[pop[m]][pos[pop[m]]++]=m;
const lo=new Uint32Array(limit),hi=new Float64Array(limit);
lo[0]=hi[0]=1;
function insert(mask,k){
    for(const s of subsets[k])lo[s]=hi[s]=0;
    for(const s of subsets[k-1]){
        const a=lo[s],b=hi[s]<q?hi[s]:hi[s]%q;
        if(!(a||b))continue;
        for(let choices=mask&~s;choices;choices&=choices-1){
            const dst=s|(choices&-choices);
            lo[dst]+=a;hi[dst]+=b;
        }
    }
}
function verify(rows,reference,complement){
    const cols=ids.map(j=>rows.reduce((m,r,i)=>m|(((r>>j)&1)<<i),0));
    const data=complement?cols.map(x=>all^x):cols;
    let cases=0;
    for(let rotation=0;rotation<n;rotation++){
        const marked=[0,1,4,14,16].map(j=>(j+rotation)%n).sort((a,b)=>a-b);
        const outside=ids.filter(j=>!marked.includes(j)).reverse();
        outside.forEach((j,i)=>insert(data[j],i+1));
        for(let h=0;h<4;h++)for(let k=h+1;k<5;k++){
            const x=marked[h],y=marked[k];
            marked.filter(j=>j!==x&&j!==y).reverse().forEach((j,i)=>insert(data[j],17+i));
            for(const u of ids)if(((cols[x]&~cols[y])>>u)&1)
                for(const v of ids)if(((cols[y]&~cols[x])>>v)&1){
                    const flip=(1<<u)|(1<<v),left=data[x]^flip,right=data[y]^flip;
                    let a=0,b=0;
                    for(let i=left;i;i&=i-1)for(let j=right&~(i&-i);j;j&=j-1){
                        const m=all^(i&-i)^(j&-j);
                        a+=lo[m];b+=hi[m];
                    }
                    const key=u<v?((u*n+v)*n+x)*n+y:((v*n+u)*n+y)*n+x;
                    const expected=reference.get(key),at=complement?2:0;
                    if(!expected || a%p!==expected[at] || b%q!==expected[at+1])throw Error("modular cofactor mismatch");
                    cases++;
                }
        }
    }
    if(cases!==reference.size)throw Error("incomplete independent traversal");
}
const P=BigInt(p),Q=BigInt(q);
let fact=1n;
for(let i=2n;i<=21n;i++)fact*=i;
if(P*Q<=fact)throw Error("insufficient CRT range");
for(const arg of process.argv.slice(2)){
    const parent=Number(arg),raw=fs.readFileSync(path.join(dir,`parent-${parent}.bin`));
    const reference=new Map();
    for(let offset=0;offset<raw.length;offset+=16){
        const [i,j,x,y]=raw.subarray(offset,offset+4);
        const s=BigInt(raw.readUInt32LE(offset+4)),d=raw.readBigUInt64LE(offset+8);
        if(s>fact||d>fact)throw Error("invalid range");
        reference.set(((i*n+j)*n+x)*n+y,[Number(s%P),Number(s%Q),Number(d%P),Number(d%Q)]);
    }
    if(reference.size*16!==raw.length)throw Error("repeated move");
    const start=Date.now();
    verify(reps[parent].rows,reference,false);
    verify(reps[parent].rows,reference,true);
    console.log(parent,reference.size,"pairs verified",(Date.now()-start)/1000);
}
