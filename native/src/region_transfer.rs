//! Geometry-derived interval for diffuse transfer between parallel rectangles.
//! Classical radiosity form-factor kernel, without the constant 1/pi.
//! For every receiver point, enclose the integral of z²/r⁴ over the source.
//! Only parallel opaque rectangular blockers in the open slab are modeled.
//! Closed projected footprints, exact integer arithmetic, outward Q40 bounds.
//! No sampling-based visibility admission or physical general-scene claim.
use std::collections::BinaryHeap;
use std::cmp::Ordering;
const LIMIT:i64=1_000_000;
pub const SCALE:i128=1_i128<<40;
#[derive(Clone,Copy,Debug,PartialEq,Eq,PartialOrd,Ord)]
pub struct Rect {pub lo:[i64;2],pub hi:[i64;2]}
impl Rect {
    fn valid(self)->bool {(0..2).all(|i| self.lo[i]>=-LIMIT && self.hi[i]<=LIMIT && self.lo[i]<=self.hi[i])}
    fn area(self)->i128 {(self.hi[0]-self.lo[0]) as i128*(self.hi[1]-self.lo[1]) as i128}
    pub fn split(self)->Option<(Self,Self)> {
        let w=self.hi[0]-self.lo[0];let h=self.hi[1]-self.lo[1];
        let i=if w>=h {0}else{1};
        if self.hi[i]-self.lo[i]<2{return None}
        let mid=self.lo[i]+(self.hi[i]-self.lo[i])/2;
        let mut a=self;let mut b=self;a.hi[i]=mid;b.lo[i]=mid;Some((a,b))
    }
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Blocker {pub z:i64,pub rect:Rect}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum Visibility { Clear, Blocked, Unresolved }
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Bound {pub lo:i128,pub hi:i128}
impl Bound {pub fn width(self)->i128 {self.hi-self.lo}}
#[derive(Clone,Copy,Debug)]
struct Cell {src:Rect,bound:Bound,serial:usize}
impl PartialEq for Cell {fn eq(&self,b:&Self)->bool {self.serial==b.serial}}
impl Eq for Cell {}
impl Ord for Cell {fn cmp(&self,b:&Self)->Ordering {
    self.bound.width().cmp(&b.bound.width()).then_with(||self.serial.cmp(&b.serial))
}}
impl PartialOrd for Cell {fn partial_cmp(&self,b:&Self)->Option<Ordering>{Some(self.cmp(b))}}
#[derive(Clone,Debug)]
pub struct Region {receiver:Rect,source:Rect,gap:i64,blockers:Vec<Blocker>}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Receipt {pub bound:Bound,pub cells_evaluated:usize,pub blocker_tests:usize,pub tolerance_met:bool}
impl Region {
    /// Receiver z=0; source z=gap; all coordinates share the same unit.
    /// Reject unsupported blockers rather than silently interpreting them.
    pub fn new(receiver:Rect,source:Rect,gap:i64,blockers:Vec<Blocker>)->Result<Self,&'static str>{
        if !receiver.valid()||!source.valid()||source.area()==0||gap<=0||gap>2*LIMIT||
            blockers.len()>4096||blockers.iter().any(|b|b.z<=0||b.z>=gap||!b.rect.valid()||b.rect.area()==0){
            return Err("unsupported region geometry")
        }
        Ok(Self{receiver,source,gap,blockers})
    }
    /// Areas in the common integer geometry unit (squared).
    pub fn patch_areas(&self)->(i128,i128){(self.receiver.area(),self.source.area())}
    fn visibility_at(&self,receiver:Rect,s:Rect,tests:&mut usize)->Visibility {
        let mut clear=true;let d=self.gap as i128;
        for b in &self.blockers{
            *tests+=1;let z=b.z as i128;let q=d-z;
            let lo:[i128;2]=std::array::from_fn(|i|q*receiver.lo[i] as i128+z*s.lo[i] as i128);
            let hi:[i128;2]=std::array::from_fn(|i|q*receiver.hi[i] as i128+z*s.hi[i] as i128);
            if (0..2).any(|i|hi[i]<d*b.rect.lo[i] as i128||lo[i]>d*b.rect.hi[i] as i128){continue}
            if (0..2).all(|i|lo[i]>=d*b.rect.lo[i] as i128&&hi[i]<=d*b.rect.hi[i] as i128){
                return Visibility::Blocked
            }
            clear=false;
        }
        if clear{Visibility::Clear}else{Visibility::Unresolved}
    }
    fn cell(&self,s:Rect,tests:&mut usize)->Bound{self.cell_at(self.receiver,s,tests)}
    fn cell_at(&self,receiver:Rect,s:Rect,tests:&mut usize)->Bound{
        let vis=self.visibility_at(receiver,s,tests);
        if vis==Visibility::Blocked{return Bound{lo:0,hi:0}}
        let z=self.gap as i128;let mut near=z*z;let mut far=z*z;
        for i in 0..2 {
            let a=s.lo[i] as i128-receiver.hi[i] as i128;
            let b=s.hi[i] as i128-receiver.lo[i] as i128;
            let low=if a<=0&&b>=0{0}else{a.abs().min(b.abs())};
            let high=a.abs().max(b.abs());
            near+=low*low;far+=high*high;
        }
        // Range: area <=4e12, z²<=4e12, scale=2^40; numerator <2^124.
        let num=s.area()*z*z*SCALE;
        let dn=near*near;let df=far*far;
        Bound{lo:if vis==Visibility::Clear{num/df}else{0},hi:num/dn+((num%dn!=0) as i128)}
    }
    /// Best-first split of source regions; each leaf bounds the integral for
    /// ALL receiver points. A budget failure returns a valid interval, not
    /// a fabricated admitted approximation. Receiver may itself be split
    /// by a caller using the same bound and per-tile tolerance.
    pub fn acquire(&self,tolerance:i128,max_cells:usize)->Result<Receipt,&'static str>{
        if tolerance<0||max_cells==0||max_cells>1_000_000{return Err("budget")}
        let mut heap=BinaryHeap::new();let mut tests=0;
        let root=self.cell(self.source,&mut tests);let mut bound=root;let mut n=1;
        if self.source.split().is_some()&&root.width()>0 {heap.push(Cell{src:self.source,bound:root,serial:0});}
        while bound.width()>tolerance&&n+2<=max_cells {
            let Some(cell)=heap.pop() else{break};
            let (a,b)=cell.src.split().expect("splittable");
            let aa=self.cell(a,&mut tests);let bb=self.cell(b,&mut tests);
            // Intersecting a parent's bound with its children's sum would
            // require retaining that dependency. Simple leaf sum is sound.
            bound.lo=bound.lo-cell.bound.lo+aa.lo+bb.lo;
            bound.hi=bound.hi-cell.bound.hi+aa.hi+bb.hi;
            for (src,v) in [(a,aa),(b,bb)] {
                if src.split().is_some()&&v.width()>0 {heap.push(Cell{src,bound:v,serial:n});}
                n+=1;
            }
        }
        Ok(Receipt{bound,cells_evaluated:n,blocker_tests:tests,tolerance_met:bound.width()<=tolerance})
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn rect(x:i64,y:i64,X:i64,Y:i64)->Rect{Rect{lo:[x,y],hi:[X,Y]}}
    #[test] fn clear_blocked_unresolved(){
        let p=rect(0,0,0,0);let s=rect(-8,-8,8,8);
        let clear=Region::new(p,s,16,vec![]).unwrap().acquire(0,1).unwrap();
        assert!(clear.bound.lo>0&&clear.bound.hi>=clear.bound.lo);
        let full=Blocker{z:8,rect:rect(-4,-4,4,4)};
        let zero=Region::new(p,s,16,vec![full]).unwrap().acquire(0,1).unwrap();
        assert_eq!(zero.bound,Bound{lo:0,hi:0});assert!(zero.tolerance_met);
        let half=Blocker{z:8,rect:rect(-4,-4,0,4)};
        let r=Region::new(p,s,16,vec![half]).unwrap();
        let coarse=r.acquire(0,1).unwrap();let fine=r.acquire(0,511).unwrap();
        assert_eq!(coarse.bound.lo,0);assert!(fine.bound.lo>0);
        assert!(fine.bound.width()<coarse.bound.width());
        assert!(!fine.tolerance_met);
    }
    #[test] fn every_receiver_point_enclosed(){
        let rec=rect(-2,-3,2,3);let src=rect(-8,-7,9,8);
        let v=Region::new(rec,src,40,vec![]).unwrap().acquire(0,1000).unwrap().bound;
        for x in -2..=2 {for y in -3..=3 {
            let point=Region::new(rect(x,y,x,y),src,40,vec![]).unwrap().acquire(0,1000).unwrap().bound;
            assert!(v.lo<=point.lo&&v.hi>=point.hi);
        }}
    }
}


// Same source-owned radix sections as the optical box filter. Coarse
// diffuse rows are acquired from geometry and exact source mass, not by
// first constructing a fine radiance or transport matrix.
use crate::optical_chart::{SourceCell,SourceTexture};
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct TexturedReceipt {
    pub rgb:[Bound;3],pub cells_evaluated:usize,pub blocker_tests:usize,
    pub source_reads:usize,pub source_node_visits:usize,pub tolerance_met:bool,
    pub source_generation:u64,
}
#[derive(Clone,Copy,Debug)]
struct TexturedCell {cell:SourceCell,rgb:[Bound;3],serial:usize}
fn rgb_width(rgb:[Bound;3])->i128{rgb.iter().map(|b|b.width()).max().unwrap()}
impl PartialEq for TexturedCell{fn eq(&self,b:&Self)->bool{self.serial==b.serial}}
impl Eq for TexturedCell{}
impl Ord for TexturedCell{
    fn cmp(&self,b:&Self)->Ordering{rgb_width(self.rgb).cmp(&rgb_width(b.rgb)).then_with(||self.serial.cmp(&b.serial))}
}
impl PartialOrd for TexturedCell{fn partial_cmp(&self,b:&Self)->Option<Ordering>{Some(self.cmp(b))}}
fn mul_mean(v:i128,sum:i128,count:i128,ceil:bool)->i128{
    // v <= area*SCALE, mean <=255; split quotient to avoid v*sum
    // overflow. Remainder product <=255*9^24 <2^85.
    let tail=(v%count)*sum;
    (v/count)*sum+tail/count+if ceil&&tail%count!=0{1}else{0}
}
impl Region{
    fn textured_cell(&self,texture:&SourceTexture,c:SourceCell,step:[i64;2],receipt:&mut TexturedReceipt)
        ->Result<[Bound;3],&'static str>{
        receipt.cells_evaluated+=1;
        let s=Rect{lo:[self.source.lo[0]+c.x as i64*step[0],self.source.lo[1]+c.y as i64*step[1]],
            hi:[self.source.lo[0]+(c.x+c.side) as i64*step[0],self.source.lo[1]+(c.y+c.side) as i64*step[1]]};
        let b=self.cell(s,&mut receipt.blocker_tests);
        if b.hi==0{return Ok([Bound{lo:0,hi:0};3])}
        let (sum,visits)=texture.sum(c)?;
        receipt.source_reads+=1;receipt.source_node_visits+=visits;
        let count=c.side as i128*c.side as i128;
        // b.lo/area and b.hi/area bound pointwise scaled transport
        // weight. Exact nonnegative source mass = area*sum/count.
        // Thus the interval includes nonuniform, correlated source/weight.
        Ok(sum.map(|m|Bound{lo:mul_mean(b.lo,m as i128,count,false),
            hi:mul_mean(b.hi,m as i128,count,true)}))
    }
    /// Integral of piecewise-constant byte radiance times the existing
    /// parallel-plane kernel, in Q40 units, omitting 1/pi. The texture
    /// covers exactly the source rectangle; caller owns that physical
    /// mapping. Bounds hold for every point in the receiver rectangle.
    /// Integer texel geometry required. Unresolved visibility is bounded
    /// conservatively. No assumption of spatially uniform source values.
    pub fn acquire_textured(&self,texture:&SourceTexture,tolerance:i128,max_cells:usize)
        ->Result<TexturedReceipt,&'static str>{
        if tolerance<0||max_cells==0||max_cells>1_000_000{return Err("budget")}
        let side=3u32.pow(texture.depth() as u32);
        let extent=[self.source.hi[0]-self.source.lo[0],self.source.hi[1]-self.source.lo[1]];
        if extent.iter().any(|&v|v%side as i64!=0){return Err("unaligned diffuse texels")}
        let step=extent.map(|v|v/side as i64);
        let mut r=TexturedReceipt{rgb:[Bound{lo:0,hi:0};3],cells_evaluated:0,blocker_tests:0,
            source_reads:0,source_node_visits:0,tolerance_met:false,source_generation:texture.generation()};
        let root=SourceCell{x:0,y:0,side};
        r.rgb=self.textured_cell(texture,root,step,&mut r)?;
        let mut heap=BinaryHeap::new();
        if side>1&&rgb_width(r.rgb)>0{heap.push(TexturedCell{cell:root,rgb:r.rgb,serial:0});}
        while rgb_width(r.rgb)>tolerance&&r.cells_evaluated+9<=max_cells{
            let Some(parent)=heap.pop()else{break};
            let s=parent.cell.side/3;
            let mut next=[Bound{lo:0,hi:0};3];
            for j in 0..3{for i in 0..3{
                let c=SourceCell{x:parent.cell.x+i*s,y:parent.cell.y+j*s,side:s};
                let rgb=self.textured_cell(texture,c,step,&mut r)?;
                for k in 0..3{next[k].lo+=rgb[k].lo;next[k].hi+=rgb[k].hi;}
                if s>1&&rgb_width(rgb)>0{heap.push(TexturedCell{cell:c,rgb,serial:r.cells_evaluated});}
            }}
            for k in 0..3{r.rgb[k].lo+=next[k].lo-parent.rgb[k].lo;
                r.rgb[k].hi+=next[k].hi-parent.rgb[k].hi;}
        }
        r.tolerance_met=rgb_width(r.rgb)<=tolerance;Ok(r)
    }
}
#[cfg(test)]
mod textured_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test] fn constant_and_blocked_source(){
        let rec=Rect{lo:[0,0],hi:[0,0]};let src=Rect{lo:[-9,-9],hi:[9,9]};
        let t=SourceTexture::new(7,2,&[TextureNode::Uniform([3,0,255])],0).unwrap();
        let r=Region::new(rec,src,18,vec![]).unwrap();
        let a=r.acquire(0,1).unwrap().bound;let b=r.acquire_textured(&t,0,1).unwrap();
        assert_eq!(b.rgb,[Bound{lo:a.lo*3,hi:a.hi*3},Bound{lo:0,hi:0},Bound{lo:a.lo*255,hi:a.hi*255}]);
        assert_eq!(b.source_reads,1);
        let c=r.acquire_textured(&t,0,91).unwrap();
        assert!(c.rgb[0].width()<b.rgb[0].width());
        let block=Blocker{z:9,rect:Rect{lo:[-5,-5],hi:[5,5]}};
        let zero=Region::new(rec,src,18,vec![block]).unwrap().acquire_textured(&t,0,1).unwrap();
        assert_eq!(zero.rgb,[Bound{lo:0,hi:0};3]);assert_eq!(zero.source_reads,0);
    }
}


// Joint source/receiver frontier. The receiver is the inclusive integer
// sample lattice in Region.receiver, not a continuous pixel-area filter.
// Every pair is a rectangle of that lattice times a disjoint source cell.
// Contributions are accumulated at receiver-tree nodes, then propagated
// once along the tree. No per-pair expansion into all covered pixels.
use std::collections::{BTreeMap,BTreeSet};
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct ReceiverPatch {
    pub receiver:Rect,pub rgb:[Bound;3],pub tolerance_met:bool,
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct JointWork {
    pub pair_tests:usize,pub blocker_tests:usize,pub source_references:usize,
    pub source_reads:usize,pub source_node_visits:usize,pub receiver_nodes:usize,
    pub source_splits:usize,pub receiver_splits:usize,pub retained_pairs:usize,
    pub budget_stops:usize,pub irreducible_pairs:usize,
    pub envelope_checks:usize,pub envelope_conflicts:usize,
}
#[derive(Debug)]
pub struct JointReceipt {
    pub patches:Vec<ReceiverPatch>,pub work:JointWork,
    pub source_generation:u64,pub geometry_generation:u64,pub tolerance_met:bool,
}
#[derive(Clone,Copy)]
struct ReceiverNode {
    rect:Rect,local:[Bound;3],children:Option<[usize;2]>,envelope:Option<ReceiverEnvelope>,
}
#[derive(Clone,Copy)]
struct ReceiverEnvelope{revision:[u64;2],rgb:[Bound;3]}
fn intersect_rgb(a:[Bound;3],b:[Bound;3])->Option<[Bound;3]>{
    let v=std::array::from_fn(|i|Bound{lo:a[i].lo.max(b[i].lo),hi:a[i].hi.min(b[i].hi)});
    if v.iter().all(|b|b.lo<=b.hi){Some(v)}else{None}
}
fn zero_rgb()->[Bound;3]{[Bound{lo:0,hi:0};3]}
fn add_rgb(a:[Bound;3],b:[Bound;3])->[Bound;3]{
    std::array::from_fn(|i|Bound{lo:a[i].lo+b[i].lo,hi:a[i].hi+b[i].hi})
}
fn split_samples(r:Rect)->Option<[Rect;2]>{
    let span=[r.hi[0]-r.lo[0],r.hi[1]-r.lo[1]];
    let k=if span[0]>=span[1]{0}else{1};
    if span[k]==0{return None}
    let m=r.lo[k]+span[k]/2;let mut a=r;let mut b=r;
    a.hi[k]=m;b.lo[k]=m+1;Some([a,b])
}
impl Region {
    /// Width tolerance is per receiver sample, in the original Q40 byte
    /// radiance units. A pair receives its source-area fraction of the
    /// total budget. Failed budget/leaf refinement retains its sound
    /// interval, never treats it as zero or admitted.
    /// Geometry/source are borrowed immutably for the entire acquisition.
    /// Source mapping and physical limits are those of acquire_textured.
    pub fn acquire_joint(&self,texture:&SourceTexture,tolerance:i128,max_pairs:usize)
        ->Result<JointReceipt,&'static str>{
        let (cut,work)=self.build_joint(texture,tolerance,max_pairs)?;
        Ok(cut.publish(tolerance,texture.generation(),0,work))
    }
    fn build_joint(&self,texture:&SourceTexture,tolerance:i128,max_pairs:usize)
        ->Result<(JointCut,JointWork),&'static str>{
        if tolerance<0||max_pairs==0||max_pairs>1_000_000{return Err("joint budget")}
        let side=3u32.pow(texture.depth() as u32);
        let extent=[self.source.hi[0]-self.source.lo[0],self.source.hi[1]-self.source.lo[1]];
        if extent.iter().any(|&v|v%side as i64!=0){return Err("unaligned diffuse texels")}
        let step=extent.map(|v|v/side as i64);
        let root_count=side as i128*side as i128;
        let mut nodes=vec![ReceiverNode{rect:self.receiver,local:zero_rgb(),children:None,envelope:None}];
        let mut support=vec![PairSupport{receiver:self.receiver,source:self.source,first:0,children:0,pair:0}];
        let mut pending=vec![(0usize,SourceCell{x:0,y:0,side},0usize)];
        let mut cache=BTreeMap::<SourceCell,[u128;3]>::new();
        let mut w=JointWork::default();
        let mut pairs=Vec::new();
        while let Some((id,c,task))=pending.pop(){
            w.pair_tests+=1;
            let p=nodes[id].rect;
            let s=Rect{lo:[self.source.lo[0]+c.x as i64*step[0],self.source.lo[1]+c.y as i64*step[1]],
                hi:[self.source.lo[0]+(c.x+c.side) as i64*step[0],self.source.lo[1]+(c.y+c.side) as i64*step[1]]};
            support[task].receiver=p;support[task].source=s;
            let bound=self.cell_at(p,s,&mut w.blocker_tests);
            let count=c.side as i128*c.side as i128;
            let rgb=if bound.hi==0{zero_rgb()}else{
                w.source_references+=1;
                let sum=if let Some(v)=cache.get(&c){*v}else{
                    let (v,n)=texture.sum(c)?;w.source_reads+=1;w.source_node_visits+=n;
                    cache.insert(c,v);v
                };
                sum.map(|m|Bound{lo:mul_mean(bound.lo,m as i128,count,false),
                    hi:mul_mean(bound.hi,m as i128,count,true)})
            };
            // Floor(area fraction * tolerance), computed without overflow.
            let allowance=mul_mean(tolerance,count,root_count,false);
            if rgb_width(rgb)>allowance{
                let rec=split_samples(p);
                let ps=(p.hi[0]-p.lo[0]).max(p.hi[1]-p.lo[1]);
                let ss=(s.hi[0]-s.lo[0]).max(s.hi[1]-s.lo[1]);
                let can_rec=rec.is_some();
                let can_src=c.side>1;
                let free=max_pairs-w.pair_tests-pending.len();
                // Prefer the larger physical span; if its split does not
                // fit the budget, the other valid split may still fit.
                let choose_rec=can_rec&&free>=2&&(!can_src||ps>=ss||free<9);
                if choose_rec{
                    let kids=if let Some(k)=nodes[id].children{k}else{
                        let k=[nodes.len(),nodes.len()+1];
                        for rect in rec.expect("splittable receiver"){nodes.push(ReceiverNode{rect,local:zero_rgb(),children:None,envelope:None});}
                        nodes[id].children=Some(k);k
                    };
                    let first=support.len();let seed=support[task];
                    support[task].first=first;support[task].children=2;
                    support.extend([seed;2]);
                    pending.push((kids[1],c,first+1));pending.push((kids[0],c,first));w.receiver_splits+=1;
                    continue
                }
                if can_src&&free>=9{
                    let t=c.side/3;
                    let first=support.len();let seed=support[task];
                    support[task].first=first;support[task].children=9;
                    support.extend([seed;9]);
                    for j in (0..3).rev(){for i in (0..3).rev(){
                        pending.push((id,SourceCell{x:c.x+i*t,y:c.y+j*t,side:t},first+(j*3+i) as usize));
                    }}
                    w.source_splits+=1;continue
                }
                if can_rec||can_src{w.budget_stops+=1}else{w.irreducible_pairs+=1}
            }
            nodes[id].local=add_rgb(nodes[id].local,rgb);w.retained_pairs+=1;
            support[task].pair=pairs.len();
            pairs.push(RetainedPair{receiver:id,cell:c,source:s,kernel:bound,rgb,task});
        }
        // Accumulate all ancestor contributions once, producing a disjoint
        // receiver cover; no dense image is needed to publish this receipt.
        w.receiver_nodes=nodes.len();
        Ok((JointCut{nodes,pairs,cache,support},w))
    }
}
impl JointCut{
    // A retained envelope describes the COMPLETE source contribution,
    // not this node's additive local term. Descendants restrict the same
    // observation; intersect only after all current terms are accumulated.
    fn walk_bounds(&self,revision:[u64;2],w:&mut JointWork)->Vec<(usize,[Bound;3],bool)>{
        let mut todo=vec![(0usize,zero_rgb(),None::<[Bound;3]>,false)];
        let mut leaves=Vec::new();
        while let Some((id,parent,mut envelope,mut conflict))=todo.pop(){
            let v=self.nodes[id];let raw=add_rgb(parent,v.local);
            if let Some(e)=v.envelope.filter(|e|e.revision==revision){
                w.envelope_checks+=1;
                if let Some(prior)=envelope{
                    if let Some(meet)=intersect_rgb(prior,e.rgb){envelope=Some(meet)}
                    else{conflict=true;w.envelope_conflicts+=1;envelope=None;}
                }else{envelope=Some(e.rgb);}
            }
            if let Some(k)=v.children{
                todo.push((k[1],raw,envelope,conflict));todo.push((k[0],raw,envelope,conflict));
            }else{
                let rgb=if let Some(e)=envelope{
                    w.envelope_checks+=1;
                    if let Some(meet)=intersect_rgb(raw,e){meet}
                    else{conflict=true;w.envelope_conflicts+=1;raw}
                }else{raw};
                // On contradictory certificates refuse admission and expose
                // the raw bound as diagnostic data, never silently certify.
                leaves.push((id,rgb,conflict));
            }
        }
        leaves
    }
    fn publish(&self,tolerance:i128,generation:u64,geometry_generation:u64,mut w:JointWork)->JointReceipt{
        let mut admitted=true;
        let patches=self.walk_bounds([generation,geometry_generation],&mut w).into_iter().map(|(id,rgb,conflict)|{
            let ok=!conflict&&rgb_width(rgb)<=tolerance;admitted&=ok;
            ReceiverPatch{receiver:self.nodes[id].rect,rgb,tolerance_met:ok}
        }).collect();
        JointReceipt{patches,work:w,source_generation:generation,geometry_generation,tolerance_met:admitted}
    }
}
#[cfg(test)]
mod joint_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn coarse_blocked_and_budget_sound(){
        let p=Rect{lo:[-3,-3],hi:[3,3]};let s=Rect{lo:[-9,-9],hi:[9,9]};
        let t=SourceTexture::new(1,2,&[TextureNode::Uniform([10,20,30])],0).unwrap();
        let b=Blocker{z:10,rect:Rect{lo:[-10,-10],hi:[10,10]}};
        let r=Region::new(p,s,20,vec![b]).unwrap().acquire_joint(&t,0,1).unwrap();
        assert!(r.tolerance_met);assert_eq!(r.patches.len(),1);assert_eq!(r.work.source_reads,0);
        assert_eq!(r.patches[0].rgb,zero_rgb());
        let region=Region::new(p,s,20,vec![]).unwrap();
        for budget in [1,2,10,25,100,1000]{
            let joint=region.acquire_joint(&t,0,budget).unwrap();
            assert!(joint.work.pair_tests<=budget);
            assert_eq!(joint.work.retained_pairs,1+8*joint.work.source_splits+joint.work.receiver_splits);
            let mut covered=0;
            for patch in joint.patches{
                for y in patch.receiver.lo[1]..=patch.receiver.hi[1]{
                    for x in patch.receiver.lo[0]..=patch.receiver.hi[0]{
                        covered+=1;
                        // Independent exact point sample at the source centre
                        // is not an integral oracle; instead compare to the
                        // existing fully refined point interval by overlap.
                        let q=Region::new(Rect{lo:[x,y],hi:[x,y]},s,20,vec![]).unwrap()
                            .acquire_textured(&t,0,91).unwrap().rgb;
                        for i in 0..3{assert!(patch.rgb[i].lo<=q[i].hi&&q[i].lo<=patch.rgb[i].hi);}
                    }
                }
            }
            assert_eq!(covered,49);
        }
    }
}


// Fixed-cut resident: retain structural pairs (including zero/blocked)
// and the exact mass cache. Geometry changes keep the cut sound, but may
// make its previous tolerance inadmissible. Rebuild/refine is explicit.
#[derive(Clone,Copy)]
struct RetainedPair{receiver:usize,cell:SourceCell,source:Rect,kernel:Bound,rgb:[Bound;3],task:usize}
// Acquisition task tree: parent support encloses every descendant. No
// separate spatial index build or per-blocker link materialization.
#[derive(Clone,Copy)]
struct PairSupport{receiver:Rect,source:Rect,first:usize,children:usize,pair:usize}
struct JointCut{
    nodes:Vec<ReceiverNode>,pairs:Vec<RetainedPair>,cache:BTreeMap<SourceCell,[u128;3]>,support:Vec<PairSupport>,
}
fn weighted_rgb(kernel:Bound,mass:[u128;3],cell:SourceCell)->[Bound;3]{
    let n=cell.side as i128*cell.side as i128;
    mass.map(|m|Bound{lo:mul_mean(kernel.lo,m as i128,n,false),
        hi:mul_mean(kernel.hi,m as i128,n,true)})
}
fn replace_rgb(total:[Bound;3],old:[Bound;3],new:[Bound;3])->[Bound;3]{
    std::array::from_fn(|i|Bound{lo:total[i].lo-old[i].lo+new[i].lo,
        hi:total[i].hi-old[i].hi+new[i].hi})
}
pub fn intersects_footprint(p:Rect,s:Rect,gap:i64,b:Blocker)->bool{
    let d=gap as i128;let z=b.z as i128;let q=d-z;
    (0..2).all(|i|{
        let lo=q*p.lo[i] as i128+z*s.lo[i] as i128;
        let hi=q*p.hi[i] as i128+z*s.hi[i] as i128;
        hi>=d*b.rect.lo[i] as i128&&lo<=d*b.rect.hi[i] as i128
    })
}
#[derive(Clone,Copy,Debug,Default)]
pub struct ResidentWork{
    pub source_node_visits:usize,pub source_reads:usize,pub new_source_nodes:usize,
    pub incidence_lookups:usize,pub affected_pairs:usize,pub replaced_pairs:usize,
    pub footprint_tests:usize,pub support_nodes:usize,pub pruned_subtrees:usize,
    pub blocker_tests:usize,pub blocker_records:usize,
}
pub struct JointResident{
    region:Region,texture:SourceTexture,cut:JointCut,tolerance:i128,
    incidence:BTreeMap<SourceCell,BTreeSet<usize>>,dirty:BTreeSet<usize>,geometry_generation:u64,
    colour_admission:Option<([u64;2],u128)>,
}
impl JointResident{
    pub fn new(region:Region,texture:SourceTexture,tolerance:i128,max_pairs:usize)
        ->Result<(Self,JointWork),&'static str>{
        let (cut,w)=region.build_joint(&texture,tolerance,max_pairs)?;
        let mut x=Self{region,texture,cut,tolerance,incidence:BTreeMap::new(),dirty:BTreeSet::new(),geometry_generation:0,colour_admission:None};
        x.index_cut();Ok((x,w))
    }
    pub fn geometry_generation(&self)->u64{self.geometry_generation}
    pub fn source_generation(&self)->u64{self.texture.generation()}
    pub fn pair_count(&self)->usize{self.cut.pairs.len()}
    /// Publication visits the receiver tree once; this cost is separate
    /// from sparse edits. No pixel materialization required.
    pub fn publish(&self)->JointReceipt{
        let w=JointWork{receiver_nodes:self.cut.nodes.len(),retained_pairs:self.cut.pairs.len(),..JointWork::default()};
        self.cut.publish(self.tolerance,self.texture.generation(),self.geometry_generation,w)
    }
    fn replace_pair(&mut self,id:usize,kernel:Bound,rgb:[Bound;3]){
        let p=&mut self.cut.pairs[id];let n=&mut self.cut.nodes[p.receiver];
        n.local=replace_rgb(n.local,p.rgb,rgb);p.kernel=kernel;p.rgb=rgb;
        self.refresh_dirty(id);
    }
    /// One source texel edit, no geometry re-evaluation. Update every
    /// cached ancestor (including nonterminal cached queries) and every
    /// affected terminal pair. Blocked pairs stay structurally retained.
    pub fn edit_texel(&mut self,x:u32,y:u32,rgb:[u8;3])->Result<ResidentWork,&'static str>{
        let (old,visits)=self.texture.sum(SourceCell{x,y,side:1})?;
        let new=rgb.map(|v|v as u128);
        let mut w=ResidentWork{source_node_visits:visits,source_reads:1,..ResidentWork::default()};
        if old==new{return Ok(w)}
        let mut cache_updates=Vec::new();let mut pair_updates=Vec::new();let mut side=1;
        for _ in 0..=self.texture.depth(){
            let c=SourceCell{x:x/side*side,y:y/side*side,side};
            w.incidence_lookups+=1;
            let mass=if let Some(m)=self.cut.cache.get(&c){
                let mut v=*m;
                for k in 0..3{v[k]=v[k].checked_sub(old[k]).and_then(|a|a.checked_add(new[k])).ok_or("resident mass range")?;}
                cache_updates.push((c,v));Some(v)
            }else{None};
            if let Some(ids)=self.incidence.get(&c){
                w.affected_pairs+=ids.len();
                for &id in ids{
                    let p=self.cut.pairs[id];
                    if p.kernel.hi==0{continue}
                    let m=mass.ok_or("missing live source mass")?;
                    pair_updates.push((id,p.kernel,weighted_rgb(p.kernel,m,c)));
                }
            }
            side*=3;
        }
        // SourceTexture preflights capacity and generation before mutation.
        w.new_source_nodes=self.texture.edit_texel(x,y,rgb)?;
        // edit_texel performs a second lookup; charge its known traversal.
        w.source_reads+=1;w.source_node_visits+=visits;
        for (c,m) in cache_updates{self.cut.cache.insert(c,m);}
        w.replaced_pairs=pair_updates.len();
        for (id,k,rgb) in pair_updates{self.replace_pair(id,k,rgb);}
        Ok(w)
    }
    /// Replace/delete a blocker by current slot; append at len. Walk the
    /// original acquisition support tree, pruning disjoint subtrees.
    /// Only old OR new intersections need kernel reacquisition.
    /// All changes staged before publication.
    pub fn edit_blocker(&mut self,slot:usize,new:Option<Blocker>)->Result<ResidentWork,&'static str>{
        let n=self.region.blockers.len();
        if slot>n||(slot==n&&new.is_none()){return Err("blocker slot")}
        let old=self.region.blockers.get(slot).copied();
        if old==new{return Ok(ResidentWork::default())}
        let mut blockers=self.region.blockers.clone();
        match (old,new){
            (Some(_),Some(b))=>blockers[slot]=b,
            (Some(_),None)=>{blockers.remove(slot);},
            (None,Some(b))=>blockers.push(b),
            (None,None)=>unreachable!(),
        }
        let region=Region::new(self.region.receiver,self.region.source,self.region.gap,blockers)?;
        let generation=self.geometry_generation.checked_add(1).ok_or("geometry generation")?;
        let mut w=ResidentWork{blocker_records:n+region.blockers.len(),..ResidentWork::default()};
        let mut cache=BTreeMap::new();let mut updates=Vec::new();
        let mut pending=vec![0usize];
        while let Some(task)=pending.pop(){
            let v=self.cut.support[task];w.support_nodes+=1;
            let mut affected=false;
            for b in [old,new].into_iter().flatten(){
                w.footprint_tests+=1;
                affected|=intersects_footprint(v.receiver,v.source,region.gap,b);
            }
            if !affected{w.pruned_subtrees+=1;continue}
            if v.children>0{pending.extend(v.first..v.first+v.children);continue}
            let id=v.pair;let p=&self.cut.pairs[id];
            let rec=self.cut.nodes[p.receiver].rect;
            w.affected_pairs+=1;
            let k=region.cell_at(rec,p.source,&mut w.blocker_tests);
            if k==p.kernel{continue}
            let rgb=if k.hi==0{zero_rgb()}else{
                let m=if let Some(m)=self.cut.cache.get(&p.cell).or_else(||cache.get(&p.cell)){*m}else{
                    let (m,v)=self.texture.sum(p.cell)?;w.source_reads+=1;w.source_node_visits+=v;
                    cache.insert(p.cell,m);m
                };
                weighted_rgb(k,m,p.cell)
            };
            updates.push((id,k,rgb));
        }
        self.region=region;self.geometry_generation=generation;
        self.cut.cache.extend(cache);
        w.replaced_pairs=updates.len();
        for (id,k,rgb) in updates{self.replace_pair(id,k,rgb);}
        Ok(w)
    }
    /// Explicit cold rebuild/comparator, including index setup.
    pub fn rebuild(&mut self,max_pairs:usize)->Result<JointWork,&'static str>{
        let (cut,w)=self.region.build_joint(&self.texture,self.tolerance,max_pairs)?;
        self.cut=cut;self.index_cut();Ok(w)
    }
}
#[cfg(test)]
mod joint_resident_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn blocked_zero_reopens_with_current_source(){
        let p=Rect{lo:[0,0],hi:[0,0]};let s=Rect{lo:[-3,-3],hi:[6,6]};
        let b=Blocker{z:10,rect:Rect{lo:[-3,-3],hi:[6,6]}};
        let r=Region::new(p,s,20,vec![b]).unwrap();
        let t=SourceTexture::new(1,2,&[TextureNode::Uniform([0;3])],0).unwrap();
        let(mut x,_)=JointResident::new(r,t,0,1).unwrap();
        assert_eq!(x.publish().patches[0].rgb,zero_rgb());
        assert_eq!(x.pair_count(),1);
        let e=x.edit_texel(0,0,[255;3]).unwrap();
        assert_eq!(e.blocker_tests,0);assert_eq!(e.replaced_pairs,0);
        let g=x.edit_blocker(0,None).unwrap();
        assert_eq!(g.replaced_pairs,1);assert_eq!(g.source_reads,1);
        let v=x.publish();assert!(v.patches[0].rgb[0].lo>0);
        assert!(!v.tolerance_met);
        let old=v.patches[0].rgb;
        x.edit_texel(0,0,[0;3]).unwrap();
        assert_eq!(x.publish().patches[0].rgb,zero_rgb());
        assert!(old[0].hi>0);
    }
}


#[cfg(test)]
mod joint_resident_replay_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    fn replay(x:&JointResident){
        let mut totals=vec![zero_rgb();x.cut.nodes.len()];
        for p in &x.cut.pairs{
            let mut tests=0;
            let k=x.region.cell_at(x.cut.nodes[p.receiver].rect,p.source,&mut tests);
            assert_eq!(k,p.kernel);
            let (mass,_)=x.texture.sum(p.cell).unwrap();
            let rgb=weighted_rgb(k,mass,p.cell);
            assert_eq!(rgb,p.rgb);
            totals[p.receiver]=add_rgb(totals[p.receiver],rgb);
        }
        for (i,n) in x.cut.nodes.iter().enumerate(){assert_eq!(n.local,totals[i]);}
        for (cell,mass) in &x.cut.cache{assert_eq!(*mass,x.texture.sum(*cell).unwrap().0);}
    }
    #[test]fn multi_pair_source_and_blocker_replay(){
        let p=Rect{lo:[-3,-3],hi:[3,3]};let s=Rect{lo:[-3,-3],hi:[6,6]};
        let t=SourceTexture::new(1,2,&[TextureNode::Uniform([10,20,30])],0).unwrap();
        let r=Region::new(p,s,20,vec![]).unwrap();
        let(mut x,_)=JointResident::new(r,t,0,400).unwrap();
        assert!(x.pair_count()>1);replay(&x);
        for i in 0..18u32{
            let e=x.edit_texel(i%9,i/2,[i as u8,255,0]).unwrap();
            assert_eq!(e.blocker_tests,0);replay(&x);
            let a=i as i64-8;
            let b=Blocker{z:10,rect:Rect{lo:[a,-1],hi:[a+2,1]}};
            let old=x.region.blockers.first().copied();
            let expected=x.cut.pairs.iter().filter(|q|{
                let p=x.cut.nodes[q.receiver].rect;
                [old,Some(b)].into_iter().flatten().any(|b|intersects_footprint(p,q.source,20,b))
            }).count();
            let w=x.edit_blocker(0,Some(b)).unwrap();
            assert_eq!(w.affected_pairs,expected);assert!(w.support_nodes<=x.cut.support.len());
            replay(&x);
        }
        x.edit_blocker(0,None).unwrap();replay(&x);
        let receipt=x.publish();
        assert_eq!(receipt.geometry_generation,x.geometry_generation());
        assert_eq!(receipt.source_generation,x.source_generation());
    }
    #[test]fn fixed_physical_scene_root_bound_independent_of_sample_density(){
        let mut baseline=None;
        for n in [16i64,64,256,1024,4096]{
            let u=n-1;
            let p=Rect{lo:[0,0],hi:[u,u]};let s=Rect{lo:[0,0],hi:[9*u,9*u]};
            let r=Region::new(p,s,100*u,vec![]).unwrap();
            let t=SourceTexture::new(1,2,&[TextureNode::Uniform([100;3])],0).unwrap();
            let v=r.acquire_joint(&t,SCALE/20,1).unwrap();
            assert_eq!(v.work.pair_tests,1);assert_eq!(v.work.source_reads,1);
            assert_eq!(v.patches.len(),1);assert!(v.tolerance_met);
            let rgb=v.patches[0].rgb;
            assert!(rgb[0].width()<=rgb[0].lo/20);
            if let Some(b)=baseline{assert_eq!(rgb,b);}else{baseline=Some(rgb);}
        }
    }
}



// Local refinement of the existing acquisition tree, with stable pair slots.
// The first child reuses the removed pair's slot; every other child appends.
// No tombstones, no whole-cut reindex, no re-evaluation of the old parent.
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct RefineWork {
    pub candidates:usize,pub new_pair_tests:usize,pub blocker_tests:usize,
    pub source_reads:usize,pub source_node_visits:usize,pub source_references:usize,
    pub source_splits:usize,pub receiver_splits:usize,pub new_receiver_nodes:usize,
    pub pending_refinable:usize,pub retained_pairs:usize,pub support_nodes:usize,
    pub snapshot_nodes:usize,pub snapshot_patches:usize,pub envelope_checks:usize,
    pub envelope_conflicts:usize,pub already_admitted:bool,
    pub admitted_candidates_skipped:usize,pub admission_fold_nodes:usize,pub admission_cache_hits:usize,
}
impl JointResident {
    fn allowance(&self,c:SourceCell)->i128{
        let root=3i128.pow(self.texture.depth() as u32);
        mul_mean(self.tolerance,c.side as i128*c.side as i128,root*root,false)
    }
    fn refresh_dirty(&mut self,id:usize){
        let p=self.cut.pairs[id];
        let splittable=p.cell.side>1||split_samples(self.cut.nodes[p.receiver].rect).is_some();
        if splittable&&rgb_width(p.rgb)>self.allowance(p.cell){self.dirty.insert(id);}
        else{self.dirty.remove(&id);}
    }
    fn index_cut(&mut self){
        self.incidence.clear();self.dirty.clear();
        for id in 0..self.cut.pairs.len(){
            let p=self.cut.pairs[id];self.incidence.entry(p.cell).or_default().insert(id);
            self.refresh_dirty(id);
        }
    }
    pub fn pending_refinement(&self)->usize{self.dirty.len()}
    /// max_pairs is the total retained acquisition-tree capacity, not a
    /// demand to spend that many new tests. A smaller budget never evicts
    /// a sound existing cut. Irreducible leaves stay retained and can fail
    /// publication tolerance even when this queue is empty.
    pub fn refine(&mut self,max_pairs:usize)->Result<RefineWork,&'static str>{
        if max_pairs==0||max_pairs>1_000_000{return Err("joint budget")}
        let mut w=RefineWork::default();let mut deferred=Vec::new();
        let mut admitted_nodes=Vec::new();
        if self.cut.support.len()<max_pairs&&!self.dirty.is_empty(){
            let revision=[self.texture.generation(),self.geometry_generation];
            let mut measure=JointWork::default();
            let leaves=self.cut.walk_bounds(revision,&mut measure);
            w.snapshot_nodes=self.cut.nodes.len();w.snapshot_patches=leaves.len();
            w.envelope_checks=measure.envelope_checks;w.envelope_conflicts=measure.envelope_conflicts;
            if measure.envelope_conflicts!=0{return Err("contradictory receiver envelopes")}
            w.already_admitted=leaves.iter().all(|(_,rgb,_)|rgb_width(*rgb)<=self.tolerance);
            if w.already_admitted{
                w.pending_refinable=self.dirty.len();w.retained_pairs=self.cut.pairs.len();
                w.support_nodes=self.cut.support.len();return Ok(w)
            }
            admitted_nodes=vec![false;self.cut.nodes.len()];
            for (id,rgb,_) in leaves{
                admitted_nodes[id]=rgb_width(rgb)<=self.tolerance;
                self.cut.nodes[id].envelope=Some(ReceiverEnvelope{revision,rgb});
            }
            // Parent nodes precede their children in the append-only tree.
            // Mark a receiver region admitted iff every current leaf in it
            // is admitted. Its same-revision envelopes remain valid for
            // the whole round, even if another region is refined.
            for id in (0..self.cut.nodes.len()).rev(){
                if let Some(k)=self.cut.nodes[id].children{admitted_nodes[id]=admitted_nodes[k[0]]&&admitted_nodes[k[1]];}
                w.admission_fold_nodes+=1;
            }
        }
        while self.cut.support.len()<max_pairs{
            let Some(id)=self.dirty.pop_first()else{break};
            w.candidates+=1;
            let receiver=self.cut.pairs[id].receiver;
            if admitted_nodes.get(receiver).copied().unwrap_or(false){
                w.admitted_candidates_skipped+=1;deferred.push(id);continue
            }
            let free=max_pairs-self.cut.support.len();
            match self.split_retained(id,free,&mut w){
                Ok(true)=>{},
                Ok(false)=>deferred.push(id),
                Err(e)=>{
                    self.dirty.insert(id);self.dirty.extend(deferred);
                    return Err(e)
                }
            }
        }
        self.dirty.extend(deferred);
        w.pending_refinable=self.dirty.len();w.retained_pairs=self.cut.pairs.len();
        w.support_nodes=self.cut.support.len();Ok(w)
    }
    fn split_retained(&mut self,id:usize,free:usize,w:&mut RefineWork)->Result<bool,&'static str>{
        let old=self.cut.pairs[id];let p=self.cut.nodes[old.receiver].rect;let c=old.cell;
        let rec=split_samples(p);
        let ps=(p.hi[0]-p.lo[0]).max(p.hi[1]-p.lo[1]);
        let ss=(old.source.hi[0]-old.source.lo[0]).max(old.source.hi[1]-old.source.lo[1]);
        let can_src=c.side>1;
        let choose_rec=rec.is_some()&&free>=2&&(!can_src||ps>=ss||free<9);
        let mut items=Vec::new();let mut new_nodes=Vec::new();
        if choose_rec{
            let rects=rec.expect("receiver split");
            let ids=if let Some(ids)=self.cut.nodes[old.receiver].children{ids}else{
                let k=self.cut.nodes.len();new_nodes.extend(rects);[k,k+1]
            };
            for j in 0..2{items.push((ids[j],rects[j],c));}
        }else if can_src&&free>=9{
            let t=c.side/3;
            for j in 0..3{for i in 0..3{
                items.push((old.receiver,p,SourceCell{x:c.x+i*t,y:c.y+j*t,side:t}));
            }}
        }else{return Ok(false)}
        let side=3u32.pow(self.texture.depth() as u32);
        let step=std::array::from_fn::<_,2,_>(|i|(self.region.source.hi[i]-self.region.source.lo[i])/side as i64);
        let first=self.cut.support.len();let mut staged=Vec::new();let mut cache=BTreeMap::new();
        // Stage the complete child cover before removing the parent.
        // An error leaves this individual split unchanged.
        for (j,(receiver,rect,cell)) in items.into_iter().enumerate(){
            let src=Rect{lo:std::array::from_fn(|i|self.region.source.lo[i]+[cell.x,cell.y][i] as i64*step[i]),
                hi:std::array::from_fn(|i|self.region.source.lo[i]+([cell.x,cell.y][i]+cell.side) as i64*step[i])};
            w.new_pair_tests+=1;
            let kernel=self.region.cell_at(rect,src,&mut w.blocker_tests);
            let rgb=if kernel.hi==0{zero_rgb()}else{
                w.source_references+=1;
                let mass=if let Some(v)=self.cut.cache.get(&cell).or_else(||cache.get(&cell)){*v}else{
                    let (v,n)=self.texture.sum(cell)?;w.source_reads+=1;w.source_node_visits+=n;
                    cache.insert(cell,v);v
                };
                weighted_rgb(kernel,mass,cell)
            };
            staged.push((rect,RetainedPair{receiver,cell,source:src,kernel,rgb,task:first+j}));
        }
        // Commit exact additive replacement, update only local incidence.
        // A changed cut requires a fresh conflict check before admission.
        self.colour_admission=None;
        self.cut.nodes[old.receiver].local=replace_rgb(self.cut.nodes[old.receiver].local,old.rgb,zero_rgb());
        let ids=self.incidence.get_mut(&old.cell).expect("retained incidence");
        assert!(ids.remove(&id));
        if ids.is_empty(){self.incidence.remove(&old.cell);}
        if !new_nodes.is_empty(){
            let k=self.cut.nodes.len();self.cut.nodes[old.receiver].children=Some([k,k+1]);
            w.new_receiver_nodes+=new_nodes.len();
            for rect in new_nodes{self.cut.nodes.push(ReceiverNode{rect,local:zero_rgb(),children:None,envelope:None});}
        }
        self.cut.support[old.task].first=first;
        self.cut.support[old.task].children=staged.len();
        self.cut.cache.extend(cache);
        if choose_rec{w.receiver_splits+=1}else{w.source_splits+=1}
        for (j,(rect,p)) in staged.into_iter().enumerate(){
            let slot=if j==0{self.cut.pairs[id]=p;id}else{
                let slot=self.cut.pairs.len();self.cut.pairs.push(p);slot
            };
            self.cut.support.push(PairSupport{receiver:rect,source:p.source,first:0,children:0,pair:slot});
            self.cut.nodes[p.receiver].local=add_rgb(self.cut.nodes[p.receiver].local,p.rgb);
            self.incidence.entry(p.cell).or_default().insert(slot);
            self.refresh_dirty(slot);
        }
        Ok(true)
    }
}
#[cfg(test)]
mod local_refinement_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn local_refinement_preserves_cover_and_reopens_after_edits(){
        let p=Rect{lo:[0,0],hi:[7,0]};let s=Rect{lo:[-3,-3],hi:[6,6]};
        let t=SourceTexture::new(1,2,&[TextureNode::Uniform([0;3])],0).unwrap();
        let r=Region::new(p,s,20,vec![]).unwrap();
        let(mut x,_)=JointResident::new(r,t,SCALE/1000,1).unwrap();
        assert_eq!(x.pending_refinement(),0);
        x.edit_texel(0,0,[255;3]).unwrap();
        assert_eq!(x.pending_refinement(),1);
        x.refine(29).unwrap();
        x.edit_texel(8,8,[255;3]).unwrap();
        let old_count=x.cut.support.len();
        let old=x.cut.pairs.clone();let stable:Vec<_>=(0..old.len()).filter(|&i|
            rgb_width(old[i].rgb)<=x.allowance(old[i].cell)).collect();
        let w=x.refine(old_count+20).unwrap();
        assert!(w.new_pair_tests<=20);assert_eq!(x.cut.support.len(),old_count+w.new_pair_tests);
        for i in stable{
            assert_eq!(old[i].cell,x.cut.pairs[i].cell);
            assert_eq!(old[i].task,x.cut.pairs[i].task);
            assert_eq!(old[i].rgb,x.cut.pairs[i].rgb);
        }
        for j in 0..3{
            if j==1{x.edit_blocker(0,Some(Blocker{z:10,rect:Rect{lo:[0,0],hi:[2,2]}})).unwrap();}
            if j==2{x.edit_blocker(0,None).unwrap();x.edit_texel(8,8,[0;3]).unwrap();}
            let mut seen=BTreeSet::new();let mut totals=vec![zero_rgb();x.cut.nodes.len()];
            for (i,q) in x.cut.pairs.iter().enumerate(){
                let p=x.cut.nodes[q.receiver].rect;
                assert_eq!(x.cut.support[q.task].pair,i);assert_eq!(x.cut.support[q.task].children,0);
                assert!(x.incidence[&q.cell].contains(&i));
                let k=x.region.cell_at(p,q.source,&mut 0);
                assert_eq!(k,q.kernel);assert_eq!(q.rgb,weighted_rgb(k,x.texture.sum(q.cell).unwrap().0,q.cell));
                totals[q.receiver]=add_rgb(totals[q.receiver],q.rgb);
                for px in p.lo[0]..=p.hi[0]{for py in p.lo[1]..=p.hi[1]{
                    for sx in q.cell.x..q.cell.x+q.cell.side{for sy in q.cell.y..q.cell.y+q.cell.side{
                        assert!(seen.insert((px,py,sx,sy)));
                    }}
                }}
            }
            assert_eq!(seen.len(),8*81);
            assert_eq!(x.incidence.values().map(|v|v.len()).sum::<usize>(),x.pair_count());
            for (i,n) in x.cut.nodes.iter().enumerate(){assert_eq!(n.local,totals[i]);}
            x.refine(x.cut.support.len()+20).unwrap();
        }
    }
}


#[cfg(test)]
mod refinement_rounding_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn outward_rounding_can_widen_after_refinement(){
        let p=Rect{lo:[0,0],hi:[0,0]};let s=Rect{lo:[0,0],hi:[3,3]};
        let r=Region::new(p,s,2_000_000,vec![]).unwrap();
        let t=SourceTexture::new(1,1,&[TextureNode::Uniform([1;3])],0).unwrap();
        let(mut resident,_)=JointResident::new(r,t,0,1).unwrap();
        assert_eq!(resident.publish().patches[0].rgb,[Bound{lo:2,hi:3};3]);
        let w=resident.refine(10).unwrap();
        assert_eq!(w.new_pair_tests,9);
        let receipt=resident.publish();
        assert_eq!(resident.cut.nodes[0].local,[Bound{lo:0,hi:9};3]);
        assert_eq!(receipt.patches[0].rgb,[Bound{lo:2,hi:3};3]);
        assert_eq!(receipt.work.envelope_conflicts,0);
        assert!(!receipt.tolerance_met);
        assert_eq!(resident.pending_refinement(),0);
    }
}


#[cfg(test)]
mod receiver_envelope_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn literal_rounding_envelope_rejects_both_stale_revisions(){
        let p=Rect{lo:[0,0],hi:[0,0]};let s=Rect{lo:[0,0],hi:[3,3]};
        let r=Region::new(p,s,2_000_000,vec![]).unwrap();
        let t=SourceTexture::new(1,1,&[TextureNode::Uniform([1;3])],0).unwrap();
        let(mut x,_)=JointResident::new(r,t,0,1).unwrap();
        x.refine(10).unwrap();
        assert_eq!(x.publish().patches[0].rgb,[Bound{lo:2,hi:3};3]);
        x.edit_texel(0,0,[255;3]).unwrap();
        let v=x.publish();assert_eq!(v.work.envelope_checks,0);
        assert_eq!(v.patches[0].rgb,[Bound{lo:0,hi:263};3]);
        assert_eq!(v.work.envelope_conflicts,0);
        // Independent geometry-only edit on a fresh unchanged-source owner.
        let r=Region::new(p,s,2_000_000,vec![]).unwrap();
        let t=SourceTexture::new(1,1,&[TextureNode::Uniform([1;3])],0).unwrap();
        let(mut y,_)=JointResident::new(r,t,0,1).unwrap();
        y.refine(10).unwrap();
        y.edit_blocker(0,Some(Blocker{z:1_000_000,rect:Rect{lo:[-1,-1],hi:[3,3]}})).unwrap();
        assert_eq!(y.publish().patches[0].rgb,zero_rgb());
        assert_eq!(y.publish().work.envelope_checks,0);
        assert!(y.publish().tolerance_met);
    }
    #[test]fn nested_refinement_monotone_on_same_revision(){
        let p=Rect{lo:[0,0],hi:[15,3]};let s=Rect{lo:[0,0],hi:[9,9]};
        let r=Region::new(p,s,20,vec![]).unwrap();
        let t=SourceTexture::new(1,2,&[TextureNode::Uniform([255;3])],0).unwrap();
        let(mut x,_)=JointResident::new(r,t,0,1).unwrap();
        for budget in [3,12,32,70,200]{
            let old=x.publish();
            x.refine(budget).unwrap();
            let new=x.publish();assert_eq!(new.work.envelope_conflicts,0);
            for q in new.patches{
                let a=old.patches.iter().find(|a|(0..2).all(|k|
                    a.receiver.lo[k]<=q.receiver.lo[k]&&q.receiver.hi[k]<=a.receiver.hi[k])).unwrap();
                for k in 0..3{assert!(a.rgb[k].lo<=q.rgb[k].lo&&q.rgb[k].hi<=a.rgb[k].hi);}
            }
        }
    }
    #[test]fn conflicting_envelope_refuses_admission(){
        let p=Rect{lo:[0,0],hi:[0,0]};let s=Rect{lo:[0,0],hi:[3,3]};
        let r=Region::new(p,s,20,vec![]).unwrap();
        let t=SourceTexture::new(1,1,&[TextureNode::Uniform([0;3])],0).unwrap();
        let(mut x,_)=JointResident::new(r,t,0,1).unwrap();
        x.cut.nodes[0].envelope=Some(ReceiverEnvelope{revision:[0,0],rgb:[Bound{lo:1,hi:1};3]});
        let v=x.publish();assert!(!v.tolerance_met);assert!(v.work.envelope_conflicts>0);
    }
}


#[cfg(test)]
mod receiver_admission_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn local_quota_excess_does_not_force_global_refinement(){
        let p=Rect{lo:[0,0],hi:[7,0]};let s=Rect{lo:[-3,-3],hi:[0,0]};
        let r=Region::new(p,s,10,vec![]).unwrap();
        let nodes=[TextureNode::Uniform([0;3]),TextureNode::Uniform([255;3]),
            TextureNode::Branch([1,0,0,0,0,0,0,0,0])];
        let t=SourceTexture::new(1,1,&nodes,2).unwrap();
        let(mut x,_)=JointResident::new(r,t,SCALE/2,50).unwrap();
        assert!(x.pending_refinement()>0);assert!(x.publish().tolerance_met);
        let old=x.pair_count();let w=x.refine(100).unwrap();
        assert!(w.already_admitted);assert_eq!(w.new_pair_tests,0);
        assert_eq!(x.pair_count(),old);assert!(x.publish().tolerance_met);
    }

    #[test]fn mixed_admission_defers_only_sufficient_receiver_regions(){
        let p=Rect{lo:[0,0],hi:[15,0]};let s=Rect{lo:[-3,-3],hi:[0,0]};
        let r=Region::new(p,s,10,vec![]).unwrap();
        let nodes=[TextureNode::Uniform([0;3]),TextureNode::Uniform([255;3]),
            TextureNode::Branch([1,0,0,0,0,0,0,0,0])];
        let t=SourceTexture::new(1,1,&nodes,2).unwrap();
        let(mut x,_)=JointResident::new(r,t,SCALE/10,90).unwrap();
        let old=x.publish();assert!(!old.tolerance_met);
        assert!(old.patches.iter().any(|p|p.tolerance_met));
        let w=x.refine(120).unwrap();
        assert!(w.admitted_candidates_skipped>0);assert!(w.new_pair_tests>0);
        let new=x.publish();assert_eq!(new.work.envelope_conflicts,0);
        for q in new.patches{
            let a=old.patches.iter().find(|a|(0..2).all(|k|
                a.receiver.lo[k]<=q.receiver.lo[k]&&q.receiver.hi[k]<=a.receiver.hi[k])).unwrap();
            if a.tolerance_met{assert!(q.tolerance_met);}
        }
    }

}


/// Explicit radiometric normalization for the restricted RGB-linear
/// regional producer. A value of white_numerator in the Q40 source
/// radiance units maps to display-linear one. No implicit CIE conversion,
/// 1/pi factor, exposure choice or monitor calibration is inferred.
#[derive(Clone,Copy,Debug)]
pub struct RegionalDisplay{white_numerator:u128}
impl RegionalDisplay{
    pub fn new(white_numerator:u128)->Result<Self,&'static str>{
        if white_numerator==0{return Err("regional white normalization")}
        Ok(Self{white_numerator})
    }
    fn code(self,rgb:[Bound;3])->Result<Option<[u8;3]>,&'static str>{
        use crate::operator_chart::{EnergyInterval,admit_linear_srgb};
        let mut v=[EnergyInterval::exact(0);3];
        for (i,b) in rgb.into_iter().enumerate(){
            if b.lo<0||b.hi<b.lo{return Err("regional display interval")}
            v[i]=EnergyInterval::new(b.lo as u128,b.hi as u128)?;
        }
        admit_linear_srgb(v,self.white_numerator)
    }
}
#[derive(Clone,Copy,Debug)]
pub struct ColourPatch{pub receiver:Rect,pub code:Option<[u8;3]>}
#[derive(Debug)]
pub struct ColourReceipt{
    pub patches:Vec<ColourPatch>,pub source_generation:u64,pub geometry_generation:u64,
    pub complete:bool,pub work:JointWork,
}
impl JointResident{
    /// Publish the exact display code of each retained receiver leaf when
    /// its entire enclosure agrees. A conflicting envelope refuses even
    /// if its diagnostic raw bound would otherwise yield a colour.
    pub fn publish_colour(&self,display:RegionalDisplay)->Result<ColourReceipt,&'static str>{
        let revision=[self.texture.generation(),self.geometry_generation];
        let mut w=JointWork{receiver_nodes:self.cut.nodes.len(),retained_pairs:self.cut.pairs.len(),..JointWork::default()};
        let mut patches=Vec::new();let mut complete=true;
        for (id,rgb,conflict) in self.cut.walk_bounds(revision,&mut w){
            let code=if conflict{None}else{display.code(rgb)?};
            complete&=code.is_some();
            patches.push(ColourPatch{receiver:self.cut.nodes[id].rect,code});
        }
        Ok(ColourReceipt{patches,source_generation:revision[0],geometry_generation:revision[1],complete,work:w})
    }

    /// Colour-driven refinement uses the actual terminal-code test, not
    /// the old per-pair radiometric quota. Reuse the original support
    /// split, cache, incidence and same-revision envelope ownership.
    /// Snapshot admission once per call: newly resolved leaves can incur
    /// extra splits before the next round. All such work is charged.
    pub fn refine_colour(&mut self,display:RegionalDisplay,max_pairs:usize)
        ->Result<RefineWork,&'static str>{
        if max_pairs==0||max_pairs>1_000_000{return Err("joint budget")}
        let revision=[self.texture.generation(),self.geometry_generation];
        let stamp=(revision,display.white_numerator);
        if self.colour_admission==Some(stamp){
            return Ok(RefineWork{already_admitted:true,admission_cache_hits:1,
                pending_refinable:self.dirty.len(),retained_pairs:self.cut.pairs.len(),
                support_nodes:self.cut.support.len(),..RefineWork::default()})
        }
        let mut measure=JointWork::default();
        let leaves=self.cut.walk_bounds(revision,&mut measure);
        if measure.envelope_conflicts!=0{return Err("contradictory receiver envelopes")}
        let mut w=RefineWork{snapshot_nodes:self.cut.nodes.len(),snapshot_patches:leaves.len(),
            envelope_checks:measure.envelope_checks,..RefineWork::default()};
        let mut admitted=vec![false;self.cut.nodes.len()];
        for (id,rgb,_) in leaves{
            admitted[id]=display.code(rgb)?.is_some();
            self.cut.nodes[id].envelope=Some(ReceiverEnvelope{revision,rgb});
        }
        for id in (0..self.cut.nodes.len()).rev(){
            if let Some(k)=self.cut.nodes[id].children{admitted[id]=admitted[k[0]]&&admitted[k[1]];}
            w.admission_fold_nodes+=1;
        }
        w.already_admitted=admitted[0];
        if w.already_admitted{self.colour_admission=Some(stamp);}
        if !w.already_admitted{
            // The existing dirty set is tied to the radiometric quota.
            // A narrow interval straddling a code threshold still needs
            // refinement, even if the original dirty set is empty.
            let mut queue:BTreeSet<usize>=(0..self.cut.pairs.len()).collect();
            while self.cut.support.len()<max_pairs{
                let Some(id)=queue.pop_first()else{break};
                let p=self.cut.pairs[id];w.candidates+=1;
                if admitted.get(p.receiver).copied().unwrap_or(false){
                    w.admitted_candidates_skipped+=1;continue
                }
                if rgb_width(p.rgb)==0{continue}
                let old_len=self.cut.pairs.len();let free=max_pairs-self.cut.support.len();
                if self.split_retained(id,free,&mut w)?{
                    queue.insert(id);queue.extend(old_len..self.cut.pairs.len());
                }
            }
        }
        w.pending_refinable=self.dirty.len();w.retained_pairs=self.cut.pairs.len();
        w.support_nodes=self.cut.support.len();Ok(w)
    }
}
#[cfg(test)]
mod colour_refinement_tests{
    use super::*;
    use crate::optical_chart::TextureNode;
    #[test]fn already_determined_and_geometry_reopening(){
        let p=Rect{lo:[0,0],hi:[0,0]};let s=Rect{lo:[0,0],hi:[3,3]};
        let r=Region::new(p,s,10,vec![Blocker{z:5,rect:Rect{lo:[-10,-10],hi:[10,10]}}]).unwrap();
        let t=SourceTexture::new(1,1,&[TextureNode::Uniform([255;3])],0).unwrap();
        let (mut x,_)=JointResident::new(r,t,0,1).unwrap();
        let d=RegionalDisplay::new(255*SCALE as u128).unwrap();
        let before=x.publish_colour(d).unwrap();assert!(before.complete);
        assert_eq!(before.patches[0].code,Some([0;3]));
        assert_eq!(x.refine_colour(d,20).unwrap().new_pair_tests,0);
        let repeat=x.refine_colour(d,20).unwrap();
        assert_eq!(repeat.admission_cache_hits,1);assert_eq!(repeat.snapshot_nodes,0);
        let changed_display=RegionalDisplay::new(2*255*SCALE as u128).unwrap();
        assert_eq!(x.refine_colour(changed_display,20).unwrap().admission_cache_hits,0);
        x.edit_blocker(0,None).unwrap();
        assert_eq!(x.refine_colour(d,1).unwrap().admission_cache_hits,0);
        let after=x.publish_colour(d).unwrap();
        assert_ne!(before.geometry_generation,after.geometry_generation);
        assert_ne!(after.patches[0].code,Some([0;3]));
    }
    #[test]fn code_policy_refines_even_when_radiometric_queue_empty(){
        let p=Rect{lo:[0,0],hi:[7,0]};let s=Rect{lo:[-3,-3],hi:[0,0]};
        let r=Region::new(p,s,10,vec![]).unwrap();
        let t=SourceTexture::new(1,1,&[TextureNode::Uniform([255;3])],0).unwrap();
        let(mut x,_)=JointResident::new(r,t,255*SCALE,1).unwrap();
        let d=RegionalDisplay::new(255*SCALE as u128).unwrap();
        assert_eq!(x.pending_refinement(),0);
        assert!(!x.publish_colour(d).unwrap().complete);
        let w=x.refine_colour(d,20).unwrap();assert!(w.new_pair_tests>0);
        assert_eq!(x.publish_colour(d).unwrap().work.envelope_conflicts,0);
    }
}
