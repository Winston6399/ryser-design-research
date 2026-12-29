// A universal exterior flag reduces the four-C4 Gram support to four
// partitions on a 4 by 4 grid.  Enumerate three ordered arrays of symbols.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const out=path.join(__dirname,"../results");
const E=JSON.parse(fs.readFileSync(path.join(out,"eight-large-support-stage99.json"))).levels[0][0];
const P=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)for(let l=0;l<4;l++){
    const p=[i,j,k,l];if(new Set(p).size===4)P.push(p);
}
const pop=new Uint8Array(65536);
for(let m=1;m<65536;m++)pop[m]=pop[m>>1]+(m&1);
const all=[];
for(let i=0;i<24;i++)for(let j=0;j<24;j++)for(let k=0;k<24;k++)for(let l=0;l<24;l++){
    const word=[i,j,k,l],masks=[0,0,0,0];
    for(let a=0;a<4;a++)for(let b=0;b<4;b++)masks[P[word[a]][b]]|=1<<(4*a+b);
    all.push({masks,ordered:i<=j&&j<=k&&k<=l});
}
const twins=Array.from({length:8},(_,i)=>[4*(i>>1)+(i%2),4*(i>>1)+(i%2)+2]);
const groupings=[[[0,2],[1,3],[4,6],[5,7]],[[0,2],[3,4],[5,6],[7,1]]];
const reports=[];
for(const grouping of groupings){
    const rows=grouping.map(g=>g.flatMap(a=>twins[a]));
    const matches=(X,g,Y,h)=>{
        for(let a=0;a<4;a++)for(let b=0;b<4;b++)
            if(pop[X[a]&Y[b]]!==1+E[rows[g][a]][rows[h][b]])return false;
        return true;
    };
    const root=[0x1111,0x2222,0x4444,0x8888];
    const lists=[1,2,3].map(g=>all.filter(v=>(g!==1||v.ordered)&&matches(root,0,v.masks,g)).map(v=>v.masks));
    let total=0;
    const examples=[];
    for(const a of lists[0]){
        const Bs=lists[1].filter(b=>matches(a,1,b,2));
        const Cs=lists[2].filter(c=>matches(a,1,c,3));
        for(const b of Bs)for(const c of Cs)if(matches(b,2,c,3)){
            total++;
            examples.push([root,a,b,c]);
        }
    }
    reports.push({grouping,list_sizes:lists.map(v=>v.length),solutions:total,examples});
}
console.log(reports.map(r=>[r.list_sizes,r.solutions]));
fs.writeFileSync(path.join(out,"four-cycles-grid-stage99.json"),JSON.stringify(reports,null,2));
