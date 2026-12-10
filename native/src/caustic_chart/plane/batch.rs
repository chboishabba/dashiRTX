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
        let mid=items.len()/2;
        items.select_nth_unstable_by(mid,|a,b|{w.sort_comparisons+=1;
            (a.1[k][0]+a.1[k][1],a.0).cmp(&(b.1[k][0]+b.1[k][1],b.0))});
        if w.build_visits+w.sort_comparisons>budget{return Err("batch demand sort budget")}
        let (a,b)=items.split_at_mut(mid);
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


/// Regular translated detector lattices: use source hulls to locate
/// actual selected demand keys directly, without building/sorting a
/// second hierarchy or enumerating absent cells. One group per
/// distinct lattice residue; footprint width and height both pitch.
#[derive(Clone,Debug,Default)]
pub struct LatticeWork{
    pub index_links:usize,pub groups:usize,pub source_nodes:usize,
    pub row_visits:usize,pub key_visits:usize,pub accepted:usize,
    pub leaf_pairs:usize,pub refined_facets:usize,pub optical:PlaneWork,
}
impl LatticeWork{
    pub fn steps(&self)->usize{self.source_nodes+self.row_visits+self.key_visits+self.refined_facets+
        self.optical.root_guards+self.optical.clip_steps+self.optical.subdivision_nodes}
}
impl PlaneDetector{
    pub fn observe_lattice(&self,keys:&[[i128;2]],pitch:i128,budget:usize)->R<(Vec<Flux>,LatticeWork)>{
        self.observe_lattice_at(keys,pitch,self.projection_scale,budget)
    }
    /// Reproject only opened physical facets at a finer arithmetic
    /// grid. Coarse hulls remain a complete source support witness.
    /// Same nodal heights, transmission and source measure. The
    /// local reprojection cache is shared by all selected demands.
    pub fn observe_lattice_at(&self,keys:&[[i128;2]],pitch:i128,precision:i128,budget:usize)
        ->R<(Vec<Flux>,LatticeWork)>{
        use std::collections::BTreeMap;
        if precision<self.projection_scale||precision>1024||precision%self.projection_scale!=0{
            return Err("lattice projection precision")
        }
        let ratio=precision/self.projection_scale;
        let (n,dx,depth)=self.surface.extent();
        let mut fine=BTreeMap::<usize,super::Facet>::new();
        if pitch<=0||pitch>1_000_000_000_000||keys.len()>1_000_000||keys.len()>budget{
            return Err("lattice demand range")
        }
        type Rows=BTreeMap<i128,BTreeMap<i128,usize>>;
        let mut groups=BTreeMap::<[i128;2],Rows>::new();
        let mut w=LatticeWork::default();
        for (i,&k) in keys.iter().enumerate(){
            if k.iter().any(|&v|v.abs_diff(0)>1_000_000_000_000||
                (v+pitch).abs_diff(0)>1_000_000_000_000){return Err("lattice footprint extent")}
            let r=k.map(|v|v.rem_euclid(pitch));
            let [x,y]=k.map(|v|v.div_euclid(pitch));
            if groups.entry(r).or_default().entry(y).or_default().insert(x,i).is_some(){
                return Err("duplicate lattice footprint")
            }
            w.index_links+=1;
        }
        w.groups=groups.len();
        let mut out=vec![[0u128;2];keys.len()];
        let scale=1u128<<(2*self.depth);
        let p=pitch*self.projection_scale;
        for (r,rows) in groups{
            let r=r.map(|v|v*self.projection_scale);
            let rect=|x:i128,y:i128|[[r[0]+p*x,r[0]+p*(x+1)],[r[1]+p*y,r[1]+p*(y+1)]];
            let mut stack=vec![self.regions.root];
            while let Some(id)=stack.pop(){
                w.source_nodes+=1;if w.steps()>budget{return Err("lattice node budget")}
                let node=&self.regions.nodes[id];let s=node.sum;
                let [x0,y0]=std::array::from_fn(|k|(s.lo[k]-r[k]).div_euclid(p));
                let [x1,y1]=std::array::from_fn(|k|(s.hi[k]-r[k]).div_euclid(p));
                // A complete source region inside one half-open pixel
                // can settle its exact summed interval. Every other
                // footprint in the same lattice is disjoint.
                if x0==x1&&y0==y1{
                    w.key_visits+=1;if w.steps()>budget{return Err("lattice key budget")}
                    let Some(&i)=rows.get(&y0).and_then(|m|m.get(&x0))else{continue};
                    if s.inside(rect(x0,y0)){
                        w.accepted+=1;
                        for k in 0..2{out[i][k]+=scale*s.t[k];}continue
                    }
                }
                if let Some(cell)=node.cell{
                    for (&y,row) in rows.range(y0..=y1){
                        w.row_visits+=1;if w.steps()>budget{return Err("lattice row budget")}
                        for (&x,&i) in row.range(x0..=x1){
                            w.key_visits+=1;w.leaf_pairs+=1;
                            let query=rect(x,y).map(|v|v.map(|t|t*ratio));
                            for j in [2*cell,2*cell+1]{
                                w.optical.facets+=1;
                                let facet=if ratio==1{self.facets[j]}else if let Some(&f)=fine.get(&j){f}
                                else{
                                    w.refined_facets+=1;if w.steps()>budget{return Err("lattice refinement budget")}
                                    let f=super::Facet::new(n,j,dx,depth,&self.heights,self.a,self.b,precision)?;
                                    fine.insert(j,f);f
                                };
                                let left=budget.checked_sub(w.source_nodes+w.row_visits+w.key_visits+w.refined_facets)
                                    .ok_or("lattice integration budget")?;
                                let v=self.integrate(facet,query,&mut w.optical,left)?;
                                for k in 0..2{out[i][k]+=v[k];}
                            }
                        }
                    }
                }else{
                    // Existence only at coarse levels: do not enumerate
                    // every candidate key until the physical leaf.
                    let mut any=false;
                    for (_,row) in rows.range(y0..=y1){
                        w.row_visits+=1;w.key_visits+=1;
                        if w.steps()>budget{return Err("lattice existence budget")}
                        if row.range(x0..=x1).next().is_some(){any=true;break}
                    }
                    if any{stack.extend(node.children.iter().copied());}
                }
            }
        }
        Ok((out,w))
    }
}
#[cfg(test)]
mod lattice_tests{
    use super::*;
    use crate::coarse_flow::{DispersiveSurface,SurfaceMode};
    #[test]fn lattice_matches_scalar_on_sparse_translated_keys(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let (d,_)=PlaneDetector::new_selected_precise(s,0.,3,4,8,100000,64).unwrap();
        let mut keys=vec![];
        for y in -3..12{for x in -3..12{
            if (x+y)%3!=0{keys.push([x*2000,y*2000]);}
            if (x-y)%5==0{keys.push([x*2000+333,y*2000+777]);}
        }}
        let (v,_)=d.observe_lattice(&keys,2000,1000000).unwrap();
        for (k,a) in keys.iter().zip(v){
            assert_eq!(a,d.observe_rect([[k[0],k[0]+2000],[k[1],k[1]+2000]],100000).unwrap().0);
        }
        assert!(d.observe_lattice(&[[0,0],[0,0]],2000,100).is_err());
    }
}
