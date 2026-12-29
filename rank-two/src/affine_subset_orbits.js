// Affine subsets for prime q <= 5. BFS with a visited array proves coverage.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
for (const q of [2,3,5]) {
    const permutations = [
        (x,y)=>[(x+1)%q,y], (x,y)=>[y,x], (x,y)=>[(x+y)%q,y],
        (x,y)=>[((q===2 ? 1 : 2)*x)%q,y]
    ];
    const tables = permutations.map(transform => Array.from({length:q},(_,y) => {
        const table = [];
        for (let mask=0;mask<1<<q;mask++) {
            let image=0;
            for (let x=0;x<q;x++) if (mask & (1<<x)) {
                const [a,b]=transform(x,y);
                image |= 1<<(a+q*b);
            }
            table.push(image);
        }
        return table;
    }));
    const seen=new Uint8Array(2**(q*q)), queue=new Uint32Array(q*q*(q*q-1)*(q*q-q));
    const reps=[], chunk=(1<<q)-1;
    let total=0;
    for (let root=0; root<seen.length; root++) {
        if (seen[root]) continue;
        seen[root]=1;queue[0]=root;
        let end=1;
        for (let head=0;head<end;head++) {
            const current=queue[head];
            for (const lookup of tables) {
                let src=current, image=0;
                for (const tab of lookup) {image |= tab[src&chunk]; src>>>=q;}
                if (!seen[image]) {
                    if (end>=queue.length) throw Error("orbit larger than affine group");
                    seen[image]=1;queue[end++]=image;
                }
            }
        }
        reps.push([root,end]);total+=end;
    }
    if (total!==seen.length) throw Error("incomplete partition");
    console.log(q,reps.length,total);
    fs.writeFileSync(path.join(__dirname,"../results/affine-subsets-q"+q+"-stage98.json"),JSON.stringify(reps));
}
