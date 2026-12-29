// Independent labelled-shore audit. No projective group or path-search imports.
"use strict";
const fs=require("node:fs"), path=require("node:path");
const results=path.join(__dirname,"../results");
const cert=JSON.parse(fs.readFileSync(path.join(results,"design-cut-distances-stage95.json")));
const rows=cert.root_rows, full=8191;
const pop=Array.from({length:8192},(_,i)=>i.toString(2).replaceAll("0","").length);
const masks=Array.from({length:14},(_,n)=>pop.flatMap((k,i)=>k===n?[i]:[]));
function requireTrue(test) { if (!test) throw Error("cut-distance certificate"); }
function mask(indices) { return indices.reduce((m,i)=>m | (1<<i),0); }
function entries(m) {
    const list=[];
    for (let j=0;j<13;j++) if ((m>>j)&1) list.push(j);
    return list;
}
const points=[];
for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)
    if((x||y||z)===1)points.push([x,y,z]);
for(let i=0;i<13;i++)for(let j=0;j<13;j++)
    requireTrue(((rows[i]>>j)&1)===Number(points[i].reduce((s,x,k)=>s+x*points[j][k],0)%3===0));

// Every monotone switch consumes four distinct cells: two initial ones
// across the cut and two initial zeros in the diagonal blocks. A set of
// switches with disjoint cell supports can be made in any order.
function permitsPacking(rs,cs,needed) {
    const ports=[], om=full^cs;
    for(const i of entries(rs)) for(const x of entries(rows[i]&om)) {
        const options=[];
        for(const j of entries(full^rs)) if (!(rows[j]&(1<<x)))
            for(const y of entries(rows[j]&~rows[i]&cs))
                options.push([j,(1<<x)|(1<<y)]);
        ports.push([i,options]);
    }
    ports.sort((a,b)=>a[1].length-b[1].length);
    const used=new Int32Array(13);
    function solve(pos,need) {
        if (!need) return true;
        if (ports.length-pos<need) return false;
        const [i,options]=ports[pos];
        for(const [j,bit] of options) if (!((used[i]|used[j])&bit)) {
            used[i]^=bit;used[j]^=bit;
            if(solve(pos+1,need-1)) return true;
            used[i]^=bit;used[j]^=bit;
        }
        return solve(pos+1,need);
    }
    return solve(0,needed);
}

const profiles={}, global={};
for(const cell of cert.cells) {
    const {r,c,cut,distance}=cell, key=r+"x"+c, given=cell.max_plane_incidences;
    if (!profiles[key]) {
        let max=-1, densest=[];
        for(const cm of masks[c]) {
            const degrees=rows.map(m=>pop[m&cm]), sums=new Uint8Array(8192);
            for(let m=1;m<=full;m++) {
                const low=m&-m;
                sums[m]=sums[m-low]+degrees[31-Math.clz32(low)];
            }
            for(const rm of masks[r]) {
                if(sums[rm]>max){max=sums[rm];densest=[];}
                if(sums[rm]===max)densest.push([rm,cm]);
            }
        }
        profiles[key]={max,densest};
    }
    const {max,densest}=profiles[key];
    const rm=mask(cell.rows),cm=mask(cell.cols),target=2*(r+c)-cut/2;
    requireTrue(given===max && pop[rm]===r && pop[cm]===c);
    const lower=target-max;
    requireTrue(distance===lower || distance===lower+1);
    if(distance>lower) for(const [x,y] of densest) requireTrue(!permitsPacking(x,y,lower));
    const matrix=rows.slice();
    for(const [i,j,x,y] of cell.switches) {
        const bits=(1<<x)|(1<<y);
        requireTrue(i!==j && x!==y && (matrix[i]&bits)===(1<<x) && (matrix[j]&bits)===(1<<y));
        matrix[i]^=bits;matrix[j]^=bits;
    }
    requireTrue(distance===cell.switches.length && entries(rm).reduce((s,i)=>s+pop[matrix[i]&cm],0)===target);
    global[cut]=Math.min(distance,global[cut]??Infinity);
}
const expected=[];
for(let r=1;r<=13;r++) for(let c=1;c<=r;c++) if(r+c<=13 && r+c>=3)
    for(const cut of [0,2,4,6]){
        const target=2*(r+c)-cut/2;
        if(cut>=4*(r-c) && target<=Math.min(r*c,4*c))expected.push([r,c,cut].join(","));
    }
const actual=cert.cells.map(o=>[o.r,o.c,o.cut].join(","));
requireTrue(expected.sort().join("|")===actual.sort().join("|"));
const report={checked_cells:actual.length,min_switches:global,largest_shores:{},AI_assisted:true};
for(const [key,p] of Object.entries(profiles))report.largest_shores[key]={incidences:p.max,labelled_shores:p.densest.length};
fs.writeFileSync(path.join(results,"design-cut-distances-audit-stage95.json"),JSON.stringify(report,null,2));
console.log(report);
