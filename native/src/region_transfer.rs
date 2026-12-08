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
        Bound{lo:if vis==Visibility::Clear{num/df}else{0},hi:num/dn+i128::from(num%dn!=0)}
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
