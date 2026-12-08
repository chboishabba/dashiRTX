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
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Rect {pub lo:[i64;2],pub hi:[i64;2]}
impl Rect {
    fn valid(self)->bool {(0..2).all(|i| self.lo[i]>=-LIMIT && self.hi[i]<=LIMIT && self.lo[i]<=self.hi[i])}
    fn area(self)->i128 {(self.hi[0]-self.lo[0]) as i128*(self.hi[1]-self.lo[1]) as i128}
    fn split(self)->Option<(Self,Self)> {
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
    fn visibility(&self,s:Rect,tests:&mut usize)->Visibility {
        let mut clear=true;let d=self.gap as i128;
        for b in &self.blockers{
            *tests+=1;let z=b.z as i128;let q=d-z;
            let lo:[i128;2]=std::array::from_fn(|i|q*self.receiver.lo[i] as i128+z*s.lo[i] as i128);
            let hi:[i128;2]=std::array::from_fn(|i|q*self.receiver.hi[i] as i128+z*s.hi[i] as i128);
            if (0..2).any(|i|hi[i]<d*b.rect.lo[i] as i128||lo[i]>d*b.rect.hi[i] as i128){continue}
            if (0..2).all(|i|lo[i]>=d*b.rect.lo[i] as i128&&hi[i]<=d*b.rect.hi[i] as i128){
                return Visibility::Blocked
            }
            clear=false;
        }
        if clear{Visibility::Clear}else{Visibility::Unresolved}
    }
    fn cell(&self,s:Rect,tests:&mut usize)->Bound{
        let vis=self.visibility(s,tests);
        if vis==Visibility::Blocked{return Bound{lo:0,hi:0}}
        let z=self.gap as i128;let mut near=z*z;let mut far=z*z;
        for i in 0..2 {
            let a=s.lo[i] as i128-self.receiver.hi[i] as i128;
            let b=s.hi[i] as i128-self.receiver.lo[i] as i128;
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
