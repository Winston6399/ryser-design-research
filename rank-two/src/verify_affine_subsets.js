// Independent orbit-stabilizer check using every invertible affine map.
"use strict";
const fs=require("node:fs"), path=require("node:path");
const dir=path.join(__dirname,"../results"),report={};
for (const q of [2,3,5]) {
    const reps=JSON.parse(fs.readFileSync(path.join(dir,"affine-subsets-q"+q+"-stage98.json")));
    const keys=new Set(reps.map(([key])=>key));
    if(keys.size!==reps.length) throw Error("repeated representative");
    const fixes=new Uint32Array(reps.length), chunk=(1<<q)-1;
    let order=0;
    for(let a=0;a<q;a++) for(let b=0;b<q;b++)
    for(let c=0;c<q;c++) for(let d=0;d<q;d++) if((a*d-b*c)%q)
    for(let h=0;h<q;h++) for(let k=0;k<q;k++) {
        order++;
        const tabs=Array.from({length:q},(_,y)=>{
            const tab=new Uint32Array(1<<q);
            for(let s=1;s<tab.length;s++) {
                const bit=s&-s,x=31-Math.clz32(bit);
                tab[s]=tab[s-bit]|(1<<((a*x+b*y+h)%q+q*((c*x+d*y+k)%q)));
            }
            return tab;
        });
        for(let i=0;i<reps.length;i++) {
            const key=reps[i][0];
            let value=key,image=0;
            for(const tab of tabs){image|=tab[value&chunk];value>>>=q;}
            if(image===key) fixes[i]++;
            else if(keys.has(image)) throw Error("overlapping orbits");
        }
    }
    if(!reps.every((r,i)=>r[1]*fixes[i]===order) ||
       reps.reduce((s,r)=>s+r[1],0)!==2**(q*q)) throw Error("orbit size");
    report[q]={group_order:order,orbits:reps.length,subsets:2**(q*q)};
}
fs.writeFileSync(path.join(dir,"affine-orbit-audit-stage98.json"),JSON.stringify(report,null,2));
console.log(report);
