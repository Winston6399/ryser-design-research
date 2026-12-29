// Ryser sum for a plane and the average of the one-switch increments
// over two distinct points at infinity and one affine line through each.
"use strict";
const fs=require("node:fs"),path=require("node:path");
const dir=path.join(__dirname,"../results");
function product(v){return v.reduce((a,b)=>a*b,1);}
function run(q) {
    const reps=JSON.parse(fs.readFileSync(path.join(dir,"affine-subsets-q"+q+"-stage98.json")));
    const n=q*q+q+1, dirs=q+1;
    const line=Array.from({length:dirs},(_,d)=>Array.from({length:q},(_,b)=>{
        let mask=0;
        for (let x=0;x<q;x++) for (let y=0;y<q;y++)
            if (d===q ? x===b : y===(d*x+b)%q) mask|=1<<(x+q*y);
        return mask;
    }));
    function count(mask){let n=0;while(mask){mask&=mask-1;n++;}return n;}
    const out=[];
    for (const dense of [false,true]) {
        let base=0n,delta=0n;
        for (const [mask,mass] of reps) {
            const k=count(mask);
            const meets=line.map(parallel=>parallel.map(m=>count(m&mask)));
            for (let at=0;at<1<<dirs;at++) {
                const inf=count(at), size=k+inf;
                const infinityValue=dense ? k : inf;
                if (!infinityValue) continue;
                const z=[], l=[];
                for (let d=0;d<dirs;d++) {
                    const row=meets[d].map(a=>dense ? size-a-((at>>d)&1) : a+((at>>d)&1));
                    z.push(BigInt(product(row)));
                    l.push(BigInt(row.reduce((sum,_,i)=>sum+product(row.filter((_,j)=>i!==j)),0)));
                }
                const weight=BigInt(((n-size)%2 ? -1 : 1)*mass*infinityValue);
                let partial=1n,zeros=0;
                for (const a of z) if (a) partial*=a; else zeros++;
                if (!zeros) base+=weight*partial;
                if (zeros>2) continue;
                for (let u=0;u<dirs;u++) if (at&(1<<u))
                    for (let v=0;v<dirs;v++) if (!(at&(1<<v))) {
                        if (zeros!==Number(!z[u])+Number(!z[v])) continue;
                        const others=partial/((z[u]||1n)*(z[v]||1n));
                        const change=BigInt(dense ? -q : q)*(z[u]*l[v]-l[u]*z[v])-l[u]*l[v];
                        delta+=weight*others*change;
                    }
            }
        }
        const switches=BigInt(dirs*(dirs-1)/2*q*q);
        if (delta%switches) throw Error("non-integral averaged increment");
        const step=delta/switches;
        const values=[];
        for(let h=0;h<=Math.floor(q/2);h++){
            const numerator=step*BigInt(h*(q-h));
            if (numerator%BigInt(q-1)) throw Error("non-integral shuffle value");
            values.push(String(base+numerator/BigInt(q-1)));
        }
        out.push({degree:dense ? q*q : q+1, base:String(base), one_switch_increment:String(step),values});
    }
    return out;
}
const report={};
for(const q of [2,3,5]){report[q]=run(q);console.log(q,report[q]);}
fs.writeFileSync(path.join(dir,"plane-shuffle-ryser-stage98.json"),JSON.stringify(report,null,2));
