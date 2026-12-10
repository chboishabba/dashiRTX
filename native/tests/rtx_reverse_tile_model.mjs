// Independent integer incidence and binary support model, not native timing or physical geometry.
function run(){
 let seed=369; const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 const check=(v)=>{if(!v)throw Error("assertion");checks++};
 let checks=0,denseScans=0,notifications=0,stableReplays=0,links=0,guardVisits=0,leafScans=0,retained=0,edits=0;
 for(let trial=0;trial<40;trial++){
  const N=128,R=256,fields=Array.from({length:N},()=>BigInt(rand(1000)));
  const cuts=Array.from({length:R},()=>new Set());
  const inverse=Array.from({length:N},()=>new Set());
  const pending=new Set(), totals=Array(R).fill(0n);
  for(let i=0;i<R;i++){while(cuts[i].size<8)cuts[i].add(rand(N));for(const j of cuts[i]){inverse[j].add(i);totals[i]+=fields[j];}}
  for(let t=0;t<200;t++){
   const source=rand(N);fields[source]+=BigInt(1+rand(8));
   let expected=new Set();
   for(let i=0;i<R;i++){denseScans++;if(cuts[i].has(source))expected.add(i)}
   notifications+=inverse[source].size;
   check(expected.size===inverse[source].size&&[...expected].every(i=>inverse[source].has(i)));
   for(const i of inverse[source])pending.add(i);
   // Topology mutation is independently re-indexed, and must schedule its row.
   const row=rand(R), old=[...cuts[row]][rand(8)];let fresh=rand(N);
   while(cuts[row].has(fresh))fresh=rand(N);
   cuts[row].delete(old);inverse[old].delete(row);cuts[row].add(fresh);inverse[fresh].add(row);pending.add(row);links+=2;
   for(let i=0;i<R;i++){
    let oracle=0n;for(const j of cuts[i])oracle+=fields[j];
    if(pending.has(i)){totals[i]=oracle;pending.delete(i)}else stableReplays++;
    check(totals[i]===oracle);
   }
  }
 }
 // Binary screen interval cover: two moved blocker supports, negative
 // certificate on parent excludes all descendants. Geometry only.
 for(let trial=0;trial<100;trial++){
  const n=4096, width=1+rand(64),a=rand(n-width),b=rand(n-width);
  const overlap=(l,r,x)=>l<x+width&&x<r;
  const oracle=new Set();for(let i=0;i<n;i++){leafScans++;if(overlap(i,i+1,a)||overlap(i,i+1,b))oracle.add(i)}
  let actual=new Set(),stack=[[0,n]];
  while(stack.length){const [l,r]=stack.pop();guardVisits++;
   if(!overlap(l,r,a)&&!overlap(l,r,b)){retained++;continue}
   if(r-l===1)actual.add(l);else{const m=(l+r)>>1;stack.push([l,m],[m,r])}
  }
  check(actual.size===oracle.size&&[...oracle].every(i=>actual.has(i)));edits++;
 }
 return {checks,denseScans,notifications,stableReplays,links,guardVisits,leafScans,retained,edits};
}
console.log(JSON.stringify(run()));
