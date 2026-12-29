// All q >= 5. Each possible order is recovered exactly from a second moment.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const results = path.join(__dirname, "../results");
const families = JSON.parse(fs.readFileSync(path.join(results, "order21-low-gram-patterns-stage97.json")));
const dot = (a, b) => a.reduce((total, x, i) => total + x * b[i], 0);
const mul = (matrix, v) => matrix.map(row => dot(row, v));

function summarize(matrix) {
    const n = matrix.length;
    const diagonal = matrix.map((row, i) => {
        const square = mul(matrix, row), cube = mul(matrix, square);
        return [0, dot(row,row), dot(row,square), dot(square,square), dot(square,cube)];
    });
    const options = new Map(), first = new Map();
    const forbid = matrix.map(row => row.reduce((s,x,j) => x<0 ? s | (1<<j) : s, 0));
    for (let mask=0; mask<1<<n; mask++) {
        if (forbid.some((m,i) => (mask & (1<<i)) && (mask & m))) continue;
        const x = matrix.map((_,i) => (mask>>i)&1);
        const y = mul(matrix,x), z = mul(matrix,y);
        const values = [dot(x,y),dot(y,y),dot(y,z),dot(z,z)];
        const key = values.join(), weight = x.reduce((s,v) => s+v,0);
        if (!options.has(key) || options.get(key)>weight) options.set(key,weight);
        if (!first.has(values[0])) first.set(values[0],new Set());
        first.get(values[0]).add(values[1]);
    }
    return {diagonal, options, first,
        trace: [1,2,3,4].map(h=>diagonal.reduce((s,d)=>s+d[h],0)).join()};
}

function passes(q, e, f) {
    return f.diagonal.every(d => {
        const key = d.slice(0,4).map((v,h) => q*v+d[h+1]).join();
        return (e.options.get(key) ?? Infinity) <= q+1;
    });
}

const report = {};
for (const [energy, patterns] of Object.entries(families)) {
    const catalog = patterns.map(summarize);
    const groups = new Map(), pairs = [];
    for (const [i,e] of catalog.entries()) {
        if (!groups.has(e.trace)) groups.set(e.trace,[]);
        groups.get(e.trace).push(i);
    }
    for (const indices of groups.values()) for (const i of indices) for (const j of indices) {
        const e=catalog[i], f=catalog[j], d=f.diagonal[0];
        for (const second of e.first.get(d[1]) ?? []) {
            const q=(second-d[2])/d[1];
            if (Number.isInteger(q) && q>=5 && passes(q,e,f) && passes(q,f,e))
                pairs.push([q,i,j]);
        }
    }
    report[energy]={patterns:patterns.length, moment_survivors:pairs};
    console.log(energy,JSON.stringify(pairs));
}
fs.writeFileSync(path.join(results,"all-orders-small-cycles-stage98.json"),JSON.stringify(report,null,2)+"\n");
