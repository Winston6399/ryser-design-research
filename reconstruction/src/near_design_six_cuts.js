// Scan the previously certified radius-four ball for cyclic cuts of size six.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const readline = require("node:readline");
const crypto = require("node:crypto");
const base = path.join(__dirname, "../results");
const pop = Uint8Array.from({length:8192}, (_, i) => i.toString(2).replaceAll("0","").length);
const choose2 = n => n*(n-1)/2;
const choose3 = n => n*(n-1)*(n-2)/6;

function cuts(rows, includeSquares) {
    const triples = new Set(), fours = new Set(rows);
    for (const row of fours)
        for (let left=row; left; left&=left-1) triples.add(row ^ (left & -left));
    let small=0, rectangular=0, square=0;
    for (const cols of triples) {
        let full=0, two=0;
        for (const row of rows) {
            const degree=pop[cols & row];
            if (degree===3) full++;
            if (degree===2) two++;
        }
        small+=choose3(full);
        rectangular+=choose3(full)*two;
    }
    if (includeSquares) for (const cols of fours) {
        const h=[0,0,0,0,0];
        for (const row of rows) h[pop[cols & row]]++;
        square+=choose3(h[4])*h[1] + choose2(h[4])*h[3]*h[2] + h[4]*choose3(h[3]);
    }
    return [small,rectangular,square];
}

function update(groups,label,counts,record) {
    const item=groups[label]??={classes:0,marked_shores:0};
    item.classes++;
    item.marked_shores+=counts;
    for (const [i,field] of ["permanent","complement_permanent"].entries()) {
        const key=i===0?"sparse":"dense";
        if (!item[key] || record[field]<item[key].value)
            item[key]={value:record[field],record_key:record.key,equality_classes:1};
        else if (record[field]===item[key].value) item[key].equality_classes++;
    }
}

async function main() {
    const input=path.join(base,"orbit-bfs-certified-r4","orbit_ball.json");
    const stream=fs.createReadStream(input), digest=crypto.createHash("sha256");
    stream.on("data",chunk=>digest.update(chunk));
    const reader=readline.createInterface({input:stream,crlfDelay:Infinity});
    const groups={}, layers={}, signatures={};
    let count=0,record=null;
    for await (const line of reader) {
        if (line.includes('"key":')) {
            if (record) throw Error("unfinished record");
            record={key:line.split('"')[3]};
        } else if (record) {
            const field=line.match(/"(distance|permanent|complement_permanent|four_cycles)": (\d+)/);
            if (!field) continue;
            record[field[1]]=Number(field[2]);
            if (field[1]!=="four_cycles") continue;
            const raw=Buffer.from(record.key,"hex"),rows=new Uint16Array(13),cols=new Uint16Array(13);
            if (raw.length!==169 || !Number.isInteger(record.complement_permanent)) throw Error("record");
            for (let i=0;i<13;i++) for (let j=0;j<13;j++) if (raw[13*i+j]) {
                rows[i]|=1<<j;
                cols[j]|=1<<i;
            }
            const [s,r,q]=cuts(rows,true),[t,u]=cuts(cols,false);
            if (s!==t) throw Error("transpose");
            count++;
            const d=record.distance;
            layers[d]=(layers[d]??0)+1;
            if (s+r+q+u) {
                const signature=[s,r+u,q].map(v=>Number(v>0)).join("");
                signatures[d+":"+signature]=(signatures[d+":"+signature]??0)+1;
                for (const [label,n] of [["3x3",s],["4x3",r+u],["4x4",q],["union",s+r+u+q]])
                    if (n) update(groups,d+":"+label,n,record);
            }
            record=null;
        }
    }
    const validHashes=["df0b6c9f76a6242f84e0cb57fbd3f7164e505b21bd6332c0a229dddae185c1c5",
        "a2f7542e59b0bae9f8b41fcc940dbd65fb7f43e8b585dc2d7404ea48d6542120"];
    if (record || count!==380532 || !validHashes.includes(digest.digest("hex")))
        throw Error("incomplete or unrecognized radius-four certificate");
    const result={classes_checked:count,layers,signatures,groups,AI_assisted:true};
    fs.writeFileSync(path.join(base,"near-design-six-cuts-stage95.json"),JSON.stringify(result,null,2));
    console.log(count,signatures);
}
main().catch(error=>{console.error(error);process.exitCode=1;});
