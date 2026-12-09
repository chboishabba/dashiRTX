// Exact independent model of the byte-pinned CIE table and display admission.
// Synthetic input energy spectra, actual CIE 2019 matching coefficients.
// Not native or monitor calibration. See ../data/README.md.
function calibrated(raw) {
  const S=1n<<40n,D=10n**16n,E=1n<<80n;
  const check=(b,m)=>{if(!b)throw Error(m)};
  const floor=(n,d)=>n/d-(n<0n&&n%d!==0n?1n:0n);
  const ceil=(n,d)=>-floor(-n,d);
  const decimal=s=>{const [a,b=""]=s.split(".");check(/^\d+$/.test(a)&&/^\d*$/.test(b)&&b.length<=16,"decimal");return BigInt(a)*D+BigInt(b.padEnd(16,"0"));};
  const rows=raw.trimEnd().split(/\r?\n/).map((l,i)=>{const [nm,...v]=l.split(",");check(+nm===i+360&&v.length===3,"row");return v.map(decimal)});
  check(rows.length===471,"extent");
  check(rows[119].every((v,j)=>v===decimal(["0.104297900000","0.1334528000000","0.856619300000"][j])),"metadata sample");
  const regrid=(n,d)=>[floor(n*S,d),ceil(n*S,d)];
  const matrix=[[[25662n,-12173n,-3948n],7918n],[[-851781n,1648619n,36519n],878810n],[[705n,-2585n,13395n],12673n]];
  const max0=x=>x>0n?x:0n;
  const code=(n,d)=>{
    n=max0(n);if(n>=d)return 255;
    const above=j=>{
      const t=BigInt(2*j+1);
      if(n*10000000n<=31308n*d)return 323n*n*510n>=25n*d*t;
      return n**5n*(211n*510n)**12n>=d**5n*(200n*t+11n*510n)**12n;
    };
    let l=0,h=255;while(l<h){const j=(l+h)>>1;if(above(j))l=j+1;else h=j;}return l;
  };
  const cuts=Array.from({length:255},(_,j)=>{let l=0n,h=S;while(l<h){let m=(l+h)/2n;if(code(m,S)>j)h=m;else l=m+1n;}return l});
  const gridcode=x=>cuts.filter(t=>t<=x).length;
  const admit=(lo,hi,den)=>{
    const clip=n=>n<0n?0n:n>den?den:n;
    const l=gridcode(floor(clip(lo)*S,den)),h=gridcode(ceil(clip(hi)*S,den));
    return l===h?l:null;
  };
  const w=rows.map(row=>row.map(v=>regrid(v,D)));
  const hull=w.map((r,i)=>r.map((v,j)=>{
    const a=[v,w[i-1]?.[j]??[0n,0n],w[i+1]?.[j]??[0n,0n]];
    return [a.reduce((x,y)=>x<y[0]?x:y[0],v[0]),a.reduce((x,y)=>x>y[1]?x:y[1],v[1])];
  }));
  let seed=369;const random=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
  let xyzChecks=0,cellChecks=0,colourChecks=0,admitted=0;
  for(let k=0;k<160;k++){
    const energy=Array(471).fill(0n);
    const atoms=[];
    for(let i=0;i<24;i++){const j=random(471),e=BigInt(random(100000))*(1n<<57n);energy[j]+=e;atoms.push([j,e,random(1001)-500]);}
    const eg=energy.map(e=>regrid(e,E));
    for(const cells of [false,true]){
      const bounds=cells?hull:w;
      const xyz=[0,1,2].map(j=>{
        let lo=0n,hi=0n,truth=0n;
        for(let i=0;i<471;i++){lo+=bounds[i][j][0]*eg[i][0];hi+=bounds[i][j][1]*eg[i][1];}
        for(const [i,e,t0] of atoms){
          const t=cells?t0:0,n=i+(t<0?-1:1),v=BigInt(Math.abs(t));
          const interp=n<0||n>=471?(t===0?rows[i][j]*1000n:0n):rows[i][j]*(1000n-v)+rows[n][j]*v;
          check(bounds[i][j][0]*D*1000n<=interp*S&&interp*S<=bounds[i][j][1]*D*1000n,"cell hull");
          if(cells)cellChecks++;
          truth+=e*interp;
        }
        const l=floor(lo,S),h=ceil(hi,S);
        check(l*E*D*1000n<=truth*S&&truth*S<=h*E*D*1000n,"XYZ bound");
        xyzChecks++;return {l,h,truth};
      });
      for(const [row,d] of matrix){
        let l=0n,h=0n,t=0n;
        for(let i=0;i<3;i++){const v=xyz[i],a=row[i];l+=a*(a>=0n?v.l:v.h);h+=a*(a>=0n?v.h:v.l);t+=a*v.truth;}
        check(l*E*D*1000n<=t*S&&t*S<=h*E*D*1000n,"RGB linear bound");
        const q=admit(l,h,d*S);
        if(q!==null){check(q===code(t,d*E*D*1000n),"sRGB code");admitted++;}
        colourChecks++;
      }
    }
  }
  return {rows:rows.length,xyzChecks,cellChecks,colourChecks,admitted,
    sample479:rows[119].map(v=>v.toString())};
}
const fs=require("node:fs"),crypto=require("node:crypto"),path=require("node:path");
const raw=fs.readFileSync(path.join(__dirname,"../data/CIE_xyz_1931_2deg.csv"));
if(crypto.createHash("sha256").update(raw).digest("hex")!=="fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1")throw Error("official checksum");
console.log(calibrated(raw.toString("ascii")));
