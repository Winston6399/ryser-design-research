// A lower bound from every possible first move and a matching constructive path.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const {count}=require("./nearest_plane_permanents");
const dir=path.join(__dirname,"../results");
const get=name=>JSON.parse(fs.readFileSync(path.join(dir,name)));
const census=get("eight-order21-stage99.json");
const neighbours=get("eight-neighbours-stage99.json")[2];
const classValues=census.classes.map(c=>{
    const v=count(c.rows);
    if(v.sparse!==String(c.sparse)||v.dense!==c.dense)throw Error("class permanent mismatch");
    return v;
});
function apply(rows,move){
    const [i,j,x,y]=move;
    const mask=1<<x|1<<y;
    if((rows[i]&mask)!==(1<<x)||(rows[j]&mask)!==(1<<y))throw Error("illegal repair");
    rows[i]^=mask;rows[j]^=mask;
}
const paths=[],scores=new Map();
for(const repair of census.grid_four_step_repairs.all_repairs){
    const levels=[];
    for(let mask=0;mask<16;mask++){
        const rows=[...census.classes[2].rows];
        for(let t=0;t<4;t++)if(mask>>t&1)apply(rows,repair[t]);
        if(mask===15){
            for(const a of rows)for(const b of rows)if(a!==b && ((a&b)===0||((a&b)&((a&b)-1))))throw Error("endpoint not a plane");
            if(new Set(rows).size!==21)throw Error("repeated row");
        }
        const tag=rows.join();
        if(!scores.has(tag))scores.set(tag,count(rows));
        levels.push(scores.get(tag));
    }
    function walk(mask,moves,route){
        if(mask===15){
            const peaks={};
            for(const k of ["sparse","dense"])peaks[k]=String(route.reduce((m,v)=>BigInt(v[k])>m?BigInt(v[k]):m,0n));
            paths.push({moves,route,peaks});
        }else for(let i=0;i<4;i++)if(!(mask>>i&1)){
            const next=mask|(1<<i);
            walk(next,[...moves,repair[i]],[...route,levels[next]]);
        }
    }
    walk(0,[],[levels[0]]);
}
const best={},lower={};
for(const k of ["sparse","dense"]){
    best[k]=paths.reduce((a,b)=>BigInt(a.peaks[k])<BigInt(b.peaks[k])?a:b).peaks[k];
    lower[k]=String(neighbours["min_"+k]);
}
const witness=paths.find(p=>p.peaks.sparse===best.sparse && p.peaks.dense===best.dense);
if(paths.length!==96 || !witness || best.sparse!==lower.sparse || best.dense!==lower.dense)
    throw Error("Shortest repairs do not certify the claimed escape peaks");
console.log(paths.length,lower,best,witness?.moves);
fs.writeFileSync(path.join(dir,"eight-escape-barrier-stage99.json"),JSON.stringify({shortest_paths:paths.length,
    first_step_lower:lower,best_four_move_peak:best,witness,distinct_peaks:[...new Set(paths.map(p=>JSON.stringify(p.peaks)))]},null,2));
