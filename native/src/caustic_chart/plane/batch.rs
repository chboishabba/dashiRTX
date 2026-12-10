//! Shared source/demand traversal. Each pending pair owns a complete
//! source cover for EVERY descendant demand. Demand hull overlap is
//! harmless: observations are separate, not summed across pixels.
use super::{PlaneDetector,PlaneWork,R};
use std::collections::BinaryHeap;
type Rect=[[i128;2];2];
type Flux=[u128;2];
#[derive(Clone,Debug)]
struct Demand{hull:Rect,common:Rect,children:Option<[usize;2]>,index:Option<usize>,count:usize}
#[derive(Clone,Debug,Default)]
pub struct BatchWork{
    pub build_nodes:usize,pub build_visits:usize,pub sort_comparisons:usize,
    pub pairs:usize,pub rejected_pairs:usize,pub accepted_pairs:usize,
    pub source_splits:usize,pub demand_splits:usize,pub leaf_pairs:usize,
    pub pending_pairs:usize,pub peak_pending:usize,pub snapshot_nodes:usize,pub optical:PlaneWork,
}
impl BatchWork{
    pub fn steps(&self)->usize{self.pairs+self.optical.root_guards+self.optical.clip_steps+self.optical.subdivision_nodes}
}
/// Same-source generation only; not a cache of stale revision data.
/// Lazy demand-tree sums carry settled intervals AND unresolved upper
/// contributions. Splitting a pair replaces its contribution; every
/// descendant receives exactly one copy, not its sibling's mass.
pub struct BatchPull{
    owner:u64,generation:u64,den:u128,tree:Vec<Demand>,root:usize,
    sums:Vec<Flux>,queue:BinaryHeap<(u128,usize,usize)>,count:usize,
}
fn hull(a:Rect,b:Rect)->Rect{std::array::from_fn(|k|[a[k][0].min(b[k][0]),a[k][1].max(b[k][1])])}
fn common(a:Rect,b:Rect)->Rect{std::array::from_fn(|k|[a[k][0].max(b[k][0]),a[k][1].min(b[k][1])])}
fn extent(r:Rect)->i128{(r[0][1]-r[0][0]).max(r[1][1]-r[1][0])}
fn build(tree:&mut Vec<Demand>,items:&mut [(usize,Rect)],w:&mut BatchWork,budget:usize)->R<usize>{
    w.build_visits+=items.len();
    if w.build_visits+w.sort_comparisons>budget{return Err("batch demand build budget")}
    let h=items.iter().map(|x|x.1).reduce(hull).ok_or("empty batch demand")?;
    let c=items.iter().map(|x|x.1).reduce(common).unwrap();
    let (children,index)=if items.len()==1{(None,Some(items[0].0))}
    else{
        let k=(h[1][1]-h[1][0]>h[0][1]-h[0][0]) as usize;
        items.sort_unstable_by(|a,b|{w.sort_comparisons+=1;
            (a.1[k][0]+a.1[k][1],a.0).cmp(&(b.1[k][0]+b.1[k][1],b.0))});
        if w.build_visits+w.sort_comparisons>budget{return Err("batch demand sort budget")}
        let mid=items.len()/2;let (a,b)=items.split_at_mut(mid);
        (Some([build(tree,a,w,budget)?,build(tree,b,w,budget)?]),None)
    };
    let id=tree.len();tree.push(Demand{hull:h,common:c,children,index,count:items.len()});
    w.build_nodes+=1;Ok(id)
}
impl BatchPull{
    pub fn new(d:&PlaneDetector,rects:&[Rect],budget:usize)->R<(Self,BatchWork)>{
        if rects.is_empty()||rects.len()>1_000_000||rects.len()>budget{return Err("batch demand count")}
        let mut items=Vec::with_capacity(rects.len());
        for (i,r) in rects.iter().enumerate(){
            if r.iter().any(|r|!PlaneDetector::partition(r)){return Err("batch rectangle")}
            items.push((i,r.map(|r|r.map(|v|v*d.projection_scale))));
        }
        let mut tree=Vec::new();let mut w=BatchWork::default();
        let root=build(&mut tree,&mut items,&mut w,budget)?;
        let mut p=Self{owner:d.owner,generation:d.generation,den:d.denominator(),
            sums:vec![[0;2];tree.len()],tree,root,queue:BinaryHeap::new(),count:rects.len()};
        p.enqueue(d,d.regions.root,root);w.pending_pairs=1;Ok((p,w))
    }
    fn check(&self,d:&PlaneDetector)->R<()>{
        if self.owner!=d.owner||self.generation!=d.generation||self.den!=d.denominator(){
            return Err("batch source revision mismatch")
        }Ok(())
    }
    fn upper(d:&PlaneDetector,s:usize)->u128{
        d.regions.nodes[s].sum.t[1]*(1u128<<(2*d.depth))
    }
    fn enqueue(&mut self,d:&PlaneDetector,s:usize,q:usize){
        let upper=Self::upper(d,s);
        if upper==0{return}
        self.sums[q][1]+=upper;
        self.queue.push((upper*self.tree[q].count as u128,s,q));
    }
    pub fn pending(&self)->usize{self.queue.len()}
    /// Process at most pair_limit pairs. A failed integration leaves
    /// that pair in the queue and its conservative upper intact.
    /// Earlier completed pairs stay committed to this private cut.
    pub fn advance(&mut self,d:&PlaneDetector,pair_limit:usize,budget:usize)->R<BatchWork>{
        self.check(d)?;
        let mut w=BatchWork{peak_pending:self.pending(),..BatchWork::default()};
        let scale=1u128<<(2*d.depth);
        while w.pairs<pair_limit&&w.steps()<budget{
            let Some(&(_,s,q))=self.queue.peek()else{break};
            let source=&d.regions.nodes[s];let demand=&self.tree[q];
            let sum=source.sum;let upper=Self::upper(d,s);
            let sh=std::array::from_fn(|k|[sum.lo[k],sum.hi[k]]);
            w.pairs+=1;
            enum Action{Drop,Accept(Flux),SplitSource,SplitDemand}
            let action=if sum.outside(demand.hull){w.rejected_pairs+=1;Action::Drop}
            else if sum.inside(demand.common){w.accepted_pairs+=1;Action::Accept([sum.t[0]*scale,upper])}
            else if let (Some(cell),Some(_))=(source.cell,demand.index){
                w.leaf_pairs+=1;let mut v=[0;2];
                let left=budget.checked_sub(w.pairs).ok_or("batch pair budget")?;
                for id in [2*cell,2*cell+1]{
                    w.optical.facets+=1;
                    let z=d.integrate(d.facets[id],demand.hull,&mut w.optical,left)?;
                    for k in 0..2{v[k]+=z[k];}
                }
                Action::Accept(v)
            }else if demand.children.is_some()&&(source.cell.is_some()||extent(demand.hull)>=extent(sh)){
                w.demand_splits+=1;Action::SplitDemand
            }else{w.source_splits+=1;Action::SplitSource};
            // Every task adds an upper once; no mutation until its
            // full action was determined. Upper never grows per leaf.
            let children=match &action{Action::SplitSource=>source.children.len(),Action::SplitDemand=>2,_=>0};
            if self.queue.len()-1+children>2_000_000{return Err("batch pending pair cap")}
            self.queue.pop();self.sums[q][1]-=upper;
            match action{
                Action::Drop=>{},
                Action::Accept(v)=>{self.sums[q][0]+=v[0];self.sums[q][1]+=v[1];},
                Action::SplitSource=>{for &child in &source.children{self.enqueue(d,child,q);}},
                Action::SplitDemand=>{for child in self.tree[q].children.unwrap(){self.enqueue(d,s,child);}},
            }
            w.peak_pending=w.peak_pending.max(self.pending());
        }
        w.pending_pairs=self.pending();Ok(w)
    }
    /// Materialize a finite output vector only on request. Counts
    /// all demand-node visits; no implicit full-frame copy in advance.
    pub fn snapshot(&self,d:&PlaneDetector)->R<(Vec<Flux>,usize)>{
        self.check(d)?;
        let mut out=vec![[0;2];self.count];let mut visits=0;
        let mut stack=vec![(self.root,[0u128;2])];
        while let Some((q,mut v))=stack.pop(){
            visits+=1;
            for k in 0..2{v[k]+=self.sums[q][k];}
            let n=&self.tree[q];
            if let Some(i)=n.index{out[i]=v;}
            else{for child in n.children.unwrap(){stack.push((child,v));}}
        }
        Ok((out,visits))
    }
}
impl PlaneDetector{
    /// Full shared query comparator to observe_rect. No partial result
    /// promoted to exact completed acquisition on budget exhaustion.
    pub fn observe_batch(&self,rects:&[Rect],budget:usize)->R<(Vec<Flux>,BatchWork)>{
        if rects.is_empty(){return Ok((vec![],BatchWork::default()))}
        let (mut p,b)=BatchPull::new(self,rects,budget)?;
        let mut w=p.advance(self,budget,budget)?;
        if p.pending()!=0{return Err("batch pair budget")}
        let (v,n)=p.snapshot(self)?;
        w.build_nodes=b.build_nodes;w.build_visits=b.build_visits;w.sort_comparisons=b.sort_comparisons;
        w.snapshot_nodes=n;Ok((v,w))
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    use crate::coarse_flow::{DispersiveSurface,SurfaceMode};
    #[test]fn shared_cut_monotone_and_exact(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let (mut d,_)=PlaneDetector::new_selected_precise(s,0.,3,4,5,100000,64).unwrap();
        let rects:Vec<_>=(-2..12).flat_map(|x|(-2..12).map(move |y|[[x*2000,(x+1)*2000],[y*2000,(y+1)*2000]])).collect();
        let (mut p,_)=BatchPull::new(&d,&rects,1000000).unwrap();
        let truth:Vec<_>=rects.iter().map(|&r|d.observe_rect(r,100000).unwrap().0).collect();
        let mut old=p.snapshot(&d).unwrap().0;
        while p.pending()!=0{
            p.advance(&d,37,1000000).unwrap();let new=p.snapshot(&d).unwrap().0;
            for ((a,b),t) in old.iter().zip(&new).zip(&truth){
                assert!(a[0]<=b[0]&&b[0]<=t[0]&&t[1]<=b[1]&&b[1]<=a[1]);
            }old=new;
        }
        assert_eq!(old,truth);
        d.advance(0.,0).unwrap();assert!(p.snapshot(&d).is_err());
    }
}
