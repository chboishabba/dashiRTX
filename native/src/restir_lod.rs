//! Finite source-attributed ReSTIR LoD comparator and residual estimator.
//! Wang et al. SIGGRAPH 2026 DOI 10.1145/3799902.3811100, Sec 4;
//! Lin et al. GRIS DOI 10.1145/3528223.3530158.
//! This is NOT a full ReSTIR PT implementation: supplied exact UV point
//! fibres, discrete area masses, and contribution factors. No UV BVH,
//! material evaluation, continuous path-space or random generator here.
use std::collections::{BTreeMap,BTreeSet};
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Point {
    pub id:u32,pub instance:u32,pub uv:[i64;2],pub position:[i64;3],
    /// Positive discrete area measure in common units; not inferred from
    /// point distance. Continuous area Jacobian needs actual tangents.
    pub area:u64,
    /// Source-owned persistent sheet identifier, if genuinely available.
    pub sheet:Option<u32>,
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Shift {
    pub from:u32,pub to:u32,pub jacobian_num:u64,pub jacobian_den:u64,
}
#[derive(Debug)]
pub struct Mapping {
    forward:BTreeMap<u32,Shift>,reverse:BTreeMap<u32,Shift>,
    pub unmatched_from:usize,pub unmatched_to:usize,pub pair_tests:usize,
}
impl Mapping {
    pub fn forward(&self,id:u32)->Option<Shift>{self.forward.get(&id).copied()}
    pub fn reverse(&self,id:u32)->Option<Shift>{self.reverse.get(&id).copied()}
    fn insert(&mut self,a:Point,b:Point){
        self.forward.insert(a.id,Shift{from:a.id,to:b.id,jacobian_num:b.area,jacobian_den:a.area});
        self.reverse.insert(b.id,Shift{from:b.id,to:a.id,jacobian_num:a.area,jacobian_den:b.area});
    }
}
fn groups(p:&[Point])->Result<BTreeMap<(u32,[i64;2]),Vec<Point>>,&'static str>{
    let mut g=BTreeMap::<_,Vec<Point>>::new();let mut ids=BTreeSet::new();
    for &v in p{
        if v.area==0||!ids.insert(v.id)||v.position.iter().any(|&x|!(-1_000_000..=1_000_000).contains(&x)){
            return Err("invalid surface point")
        }
        g.entry((v.instance,v.uv)).or_default().push(v);
    }
    Ok(g)
}
fn distance(a:Point,b:Point)->i128{
    (0..3).map(|k|(a.position[k] as i128-b.position[k] as i128).pow(2)).sum()
}
/// Exact discrete version of paper Algorithm 1. Sort all candidate
/// edges once, then greedy consume. Canonical frame ordering fixes ties;
/// inverse always comes from the SAME retained matching, not a new search.
/// Budget charges candidate edge acquisition; groups are paid setup.
pub fn match_uv(a:&[Point],b:&[Point],frame_a:u64,frame_b:u64,budget:usize)
    ->Result<Mapping,&'static str>{
    if frame_a==frame_b{return Err("distinct charts required")}
    let ga=groups(a)?;let gb=groups(b)?;
    let mut out=Mapping{forward:BTreeMap::new(),reverse:BTreeMap::new(),
        unmatched_from:a.len(),unmatched_to:b.len(),pair_tests:0};
    for (key,xs) in ga{
        let Some(ys)=gb.get(&key)else{continue};
        let n=xs.len().checked_mul(ys.len()).ok_or("matching work range")?;
        out.pair_tests=out.pair_tests.checked_add(n).ok_or("matching work range")?;
        if out.pair_tests>budget{return Err("matching budget")}
        let mut edges=Vec::with_capacity(n);
        for &x in &xs{for &y in ys{
            let tie=if frame_a<frame_b{(x.id,y.id)}else{(y.id,x.id)};
            edges.push((distance(x,y),tie,x,y));
        }}
        edges.sort_unstable_by_key(|e|(e.0,e.1));
        for (_,_,x,y) in edges{
            if !out.forward.contains_key(&x.id)&&!out.reverse.contains_key(&y.id){out.insert(x,y);}
        }
    }
    out.unmatched_from-=out.forward.len();out.unmatched_to-=out.reverse.len();Ok(out)
}
/// DASHI alternative: persistent source-owned (instance,UV,sheet) key.
/// No nearest-neighbour search; unmatched keys remain unresolved.
/// Caller must establish same physical source identity; equality of IDs
/// alone does not certify visibility, material or continuous geometry.
pub fn match_sections(a:&[Point],b:&[Point])->Result<Mapping,&'static str>{
    groups(a)?;groups(b)?;
    let key=|p:Point|p.sheet.map(|s|(p.instance,p.uv,s)).ok_or("missing sheet identity");
    let mut old=BTreeMap::new();let mut new=BTreeMap::new();
    for &p in a{if old.insert(key(p)?,p).is_some(){return Err("ambiguous old sheet")}}
    for &p in b{if new.insert(key(p)?,p).is_some(){return Err("ambiguous new sheet")}}
    let mut out=Mapping{forward:BTreeMap::new(),reverse:BTreeMap::new(),unmatched_from:a.len(),
        unmatched_to:b.len(),pair_tests:0};
    for (k,x) in old{if let Some(&y)=new.get(&k){out.insert(x,y);}}
    out.unmatched_from-=out.forward.len();out.unmatched_to-=out.reverse.len();Ok(out)
}
/// Finite GRIS conditional resampling. factor is a nonnegative integer
/// numerator of the ALREADY corrected contribution weight (MIS * UCW *
/// Jacobian), all sharing a caller-declared positive denominator.
/// target is a nonnegative integer importance proxy. A zero target with
/// positive factor is refused conservatively: support cannot be inferred.
#[derive(Clone,Copy,Debug)]
pub struct Candidate{pub target:u64,pub factor:u64}
#[derive(Debug)]
pub struct Reservoir{
    cumulative:Vec<u128>,total:u128,den:u64,targets:Vec<u64>,
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Estimate{pub numerator:i128,pub denominator:u128}
impl Reservoir{
    pub fn new(candidates:&[Candidate],den:u64)->Result<Self,&'static str>{
        if den==0{return Err("zero factor denominator")}
        let mut cumulative=Vec::new();let mut total=0u128;let mut targets=Vec::new();
        for &c in candidates{
            if c.target==0&&c.factor!=0{return Err("missing target support")}
            total=total.checked_add(c.target as u128*c.factor as u128).ok_or("weight overflow")?;
            cumulative.push(total);targets.push(c.target);
        }
        Ok(Self{cumulative,total,den,targets})
    }
    pub fn total(&self)->u128{self.total}
    /// Caller supplies a UNIFORM integer ticket in [0,total). No modulo
    /// biased RNG. Evaluates only the chosen signed integrand/residual.
    /// Estimate expectation conditional on candidates = sum(f_i factor_i/den).
    pub fn estimate(&self,ticket:u128,mut evaluate:impl FnMut(usize)->Result<i64,&'static str>)
        ->Result<Estimate,&'static str>{
        if self.total==0||ticket>=self.total{return Err("invalid reservoir ticket")}
        let i=self.cumulative.partition_point(|&end|end<=ticket);
        let f=evaluate(i)? as i128;
        let n=i128::try_from(self.total).map_err(|_|"weight range")?.checked_mul(f).ok_or("estimate overflow")?;
        Ok(Estimate{numerator:n,denominator:self.den as u128*self.targets[i] as u128})
    }
    /// Known exact deterministic contribution B plus a sampled signed
    /// residual in the SAME units. No claim that B is free to acquire.
    pub fn residual_estimate(&self,ticket:u128,baseline:i64,evaluate:impl FnMut(usize)->Result<i64,&'static str>)
        ->Result<Estimate,&'static str>{
        let e=self.estimate(ticket,evaluate)?;
        let d=i128::try_from(e.denominator).map_err(|_|"denominator range")?;
        let numerator=(baseline as i128).checked_mul(d).and_then(|v|v.checked_add(e.numerator)).ok_or("residual overflow")?;
        Ok(Estimate{numerator,denominator:e.denominator})
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    fn p(id:u32,x:i64,sheet:u32,area:u64)->Point{
        Point{id,instance:1,uv:[0;2],position:[x,0,0],area,sheet:Some(sheet)}
    }
    #[test]fn cross_lod_inverse_and_stable_identity(){
        let a=[p(1,0,0,2),p(2,10,1,3)];
        let b=[p(3,9,0,5),p(4,1,1,7)];
        let g=match_uv(&a,&b,1,2,4).unwrap();
        assert_eq!(g.forward(1).unwrap().to,4);assert_eq!(g.reverse(4).unwrap().to,1);
        assert!(match_uv(&a,&b,1,2,3).is_err());
        let s=match_sections(&a,&b).unwrap();
        assert_eq!(s.forward(1),Some(Shift{from:1,to:3,jacobian_num:5,jacobian_den:2}));
        assert_eq!(s.reverse(3).unwrap().jacobian_num,2);
    }
    #[test]fn signed_conditional_resampling_exact(){
        let r=Reservoir::new(&[Candidate{target:2,factor:3},Candidate{target:3,factor:2}],1).unwrap();
        assert_eq!(r.total(),12);
        let e=r.residual_estimate(0,10,|_|Ok(-1)).unwrap();
        assert_eq!(e,Estimate{numerator:8,denominator:2});
        let e=r.residual_estimate(6,10,|_|Ok(4)).unwrap();
        assert_eq!(e,Estimate{numerator:78,denominator:3});
        // Half of 4 + half of 26 = 15 = 10 + (-3 + 8).
        assert!(Reservoir::new(&[Candidate{target:0,factor:1}],1).is_err());
    }
}


// Guided ReSTIR FG+ (Kern, Brüll, Kastning, Grosch, EGSR 2026,
// DOI 10.2312/SR20261001) and Hong, Duan, Wang, Yuksel, Zeltner, Lin
// (SIGGRAPH Asia 2025) motivate retained proposals and spatially
// partitioned search. This is a finite conditional importance
// adapter, NOT their photon/manifold/resampling algorithms.
impl Reservoir {
    /// Combine a current importance proxy and a retained prior on
    /// the SAME enumerated candidate IDs. Positive exploration floor
    /// on every candidate with nonzero correction factor.
    /// Reevaluate the selected signed current integrand via estimate().
    /// Factors must be freshly supplied in current measure; stale
    /// visibility/Jacobians and missing candidates are not repaired.
    pub fn guided(candidates:&[Candidate],prior:&[u64],floor:u64,den:u64)
        ->Result<Self,&'static str>{
        if floor==0||prior.len()!=candidates.len()||candidates.len()>1_000_000{
            return Err("guided candidate support")
        }
        let mut c=Vec::with_capacity(candidates.len());
        for (&x,&p) in candidates.iter().zip(prior){
            let t=x.target.checked_add(p).and_then(|v|v.checked_add(floor))
                .ok_or("guided target range")?;
            c.push(Candidate{target:t,factor:x.factor});
        }
        Self::new(&c,den)
    }
}
#[cfg(test)]
mod guided_tests{
    use super::*;
    #[test]fn prior_does_not_suppress_new_support(){
        let r=Reservoir::guided(&[Candidate{target:0,factor:2},Candidate{target:3,factor:1}],
            &[0,9],1,1).unwrap();
        assert_eq!(r.total(),15);
        // first has two tickets, second thirteen; weighted means
        // sum the current corrected integrand, irrespective of prior.
        let a=r.estimate(0,|i|Ok(if i==0{-4}else{7})).unwrap();
        let b=r.estimate(2,|i|Ok(if i==0{-4}else{7})).unwrap();
        assert_eq!(a,Estimate{numerator:-60,denominator:1});
        assert_eq!(b,Estimate{numerator:105,denominator:13});
        assert_eq!(2*a.numerator*13+13*b.numerator, -15*13);
    }
}
