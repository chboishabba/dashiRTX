//! Bounded oriented planar transport on the existing Q40 carrier.
//! Integer orthogonal rectangle charts, front-side Lambertian transfer,
//! conservative opaque axis-aligned rectangle visibility. No assertion
//! of arbitrary-scene discovery or curved/glossy surface closure.
use dashi_native_fourier::selected_bounds::{Interval as I,ComplexBox as C,SCALE};
use dashi_rtx::optical_chart::{Surface,Material};
use super::bounded_material::{BoundedInterface,BoundedJones,RefractionRegime};
use std::collections::BTreeMap;
type R<T>=Result<T,&'static str>;
pub type Vector=[I;3];
pub type Domain=[I;2];
const LIMIT:i64=1_000_000;
fn zero()->I{I::exact(0)}
fn one()->I{I::exact(SCALE)}
fn clip(x:I,lo:i128,hi:i128)->R<I>{
    let [a,b]=x.endpoints();I::new(a.max(lo),b.min(hi))
}
fn unit(x:I)->R<I>{clip(x,0,SCALE)}
fn dot(a:Vector,b:Vector)->R<I>{
    a[0].mul(b[0])?.add(a[1].mul(b[1])?)?.add(a[2].mul(b[2])?)
}
fn length(a:Vector)->R<I>{
    a[0].square()?.add(a[1].square()?)?.add(a[2].square()?)?.sqrt()
}
fn add(a:Vector,b:Vector)->R<Vector>{Ok([a[0].add(b[0])?,a[1].add(b[1])?,a[2].add(b[2])?])}
fn sub(a:Vector,b:Vector)->R<Vector>{Ok([a[0].sub(b[0])?,a[1].sub(b[1])?,a[2].sub(b[2])?])}
fn scale(a:Vector,s:I)->R<Vector>{Ok([a[0].mul(s)?,a[1].mul(s)?,a[2].mul(s)?])}
fn cross(a:Vector,b:Vector)->R<Vector>{
    Ok([a[1].mul(b[2])?.sub(a[2].mul(b[1])?)?,
        a[2].mul(b[0])?.sub(a[0].mul(b[2])?)?,
        a[0].mul(b[1])?.sub(a[1].mul(b[0])?)?])
}
fn integer(v:[i64;3])->Vector{v.map(|x|I::exact(x as i128*SCALE))}
fn raw(v:[i64;3])->[i128;3]{v.map(|x|x as i128)}
fn raw_cross(a:[i128;3],b:[i128;3])->[i128;3]{
    [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
}
fn raw_dot(a:[i128;3],b:[i128;3])->i128{(0..3).map(|i|a[i]*b[i]).sum()}
fn direction(v:[i128;3])->R<Vector>{
    // Scale before norm; raw normal/cross products may be much larger
    // than the original geometry unit. All raw operands are bounded by
    // validated integer charts and incident directions.
    let m=v.iter().map(|x|x.abs()).max().unwrap_or(0);
    if m==0{return Err("oriented zero direction")}
    let q=[I::ratio(v[0],m)?,I::ratio(v[1],m)?,I::ratio(v[2],m)?];
    let n=length(q)?;
    Ok([clip(q[0].quotient(n)?,-SCALE,SCALE)?,
        clip(q[1].quotient(n)?,-SCALE,SCALE)?,
        clip(q[2].quotient(n)?,-SCALE,SCALE)?])
}
fn valid_coords(a:[i64;3])->bool{a.iter().all(|x|(-LIMIT..=LIMIT).contains(x))}
fn valid_domain(uv:Domain)->bool{
    uv.iter().all(|x|{let [l,h]=x.endpoints();0<=l&&h<=SCALE})
}
pub fn full_domain()->Domain{[I::new(0,SCALE).expect("unit domain");2]}
/// Integer orthogonal rectangle. Edge ordering defines the outward
/// normal; arbitrary integer orientation, not only axis-aligned planes.
#[derive(Clone,Copy,Debug)]
pub struct OrientedPatch{
    origin:[i64;3],u:[i64;3],v:[i64;3],corners:[[i64;3];4],
    normal_raw:[i128;3],normal:Vector,area:I,
}
impl OrientedPatch{
    pub fn new(origin:[i64;3],u:[i64;3],v:[i64;3])->R<Self>{
        if !valid_coords(origin)||!valid_coords(u)||!valid_coords(v)||
            raw_dot(raw(u),raw(v))!=0{return Err("oriented orthogonal chart")}
        let normal_raw=raw_cross(raw(u),raw(v));
        if normal_raw==[0;3]{return Err("oriented degenerate chart")}
        let corners=[origin,std::array::from_fn(|i|origin[i]+u[i]),
            std::array::from_fn(|i|origin[i]+v[i]),
            std::array::from_fn(|i|origin[i]+u[i]+v[i])];
        if corners.iter().any(|&p|!valid_coords(p)){return Err("oriented chart extent")}
        let normal=direction(normal_raw)?;
        let area=length(integer(u))?.mul(length(integer(v))?)?;
        if area.endpoints()[0]<=0{return Err("oriented chart area")}
        Ok(Self{origin,u,v,corners,normal_raw,normal,area})
    }
    pub fn normal(&self)->Vector{self.normal}
    pub fn area(&self)->I{self.area}
    pub fn points(&self,uv:Domain)->R<Vector>{
        if !valid_domain(uv){return Err("oriented parameter domain")}
        add(integer(self.origin),add(scale(integer(self.u),uv[0])?,scale(integer(self.v),uv[1])?)?)
    }
    fn plane_separates(&self,other:&Self)->bool{
        let signed=other.corners.map(|p|raw_dot(self.normal_raw,
            std::array::from_fn(|i|p[i] as i128-self.origin[i] as i128)));
        signed.iter().all(|&x|x>0)||signed.iter().all(|&x|x<0)
    }
}
fn disjoint(a:&OrientedPatch,b:&OrientedPatch)->bool{
    a.plane_separates(b)||b.plane_separates(a)||(0..3).any(|i|{
        let amin=a.corners.iter().map(|p|p[i]).min().unwrap();
        let amax=a.corners.iter().map(|p|p[i]).max().unwrap();
        let bmin=b.corners.iter().map(|p|p[i]).min().unwrap();
        let bmax=b.corners.iter().map(|p|p[i]).max().unwrap();
        amax<bmin||bmax<amin
    })
}
fn valid_blocker(b:Surface)->bool{
    b.axis<3&&b.material==Material::Opaque&&valid_coords(b.bounds.lo)&&valid_coords(b.bounds.hi)&&
        (0..3).all(|i|if i==b.axis{b.bounds.lo[i]==b.bounds.hi[i]}
            else{b.bounds.lo[i]<b.bounds.hi[i]})
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
enum Visibility{Clear,Blocked,Unresolved}
fn visibility(r:Vector,s:Vector,b:Surface)->R<Visibility>{
    // Segment lies in the convex hull of the two endpoint boxes.
    if (0..3).any(|i|{
        let [a,c]=r[i].endpoints();let [d,e]=s[i].endpoints();
        c.max(e)<b.bounds.lo[i] as i128*SCALE||a.min(d)>b.bounds.hi[i] as i128*SCALE
    }){return Ok(Visibility::Clear)}
    let axis=b.axis;let z=I::exact(b.bounds.lo[axis] as i128*SCALE);
    let [rl,rh]=r[axis].endpoints();let [sl,sh]=s[axis].endpoints();
    let q=z.endpoints()[0];
    // Only strict opposite sides certify a crossing of the open leg.
    // Coplanar, grazing or mixed crossings remain unresolved.
    let t=if rh<q&&sl>q{z.sub(r[axis])?.quotient(s[axis].sub(r[axis])?)?}
        else if sh<q&&rl>q{r[axis].sub(z)?.quotient(r[axis].sub(s[axis])?)?}
        else{return Ok(Visibility::Unresolved)};
    let t=unit(t)?;
    let footprint=add(r,scale(sub(s,r)?,t)?)?;
    let mut inside=true;
    for i in 0..3{if i!=axis{
        let [l,h]=footprint[i].endpoints();
        let lo=b.bounds.lo[i] as i128*SCALE;let hi=b.bounds.hi[i] as i128*SCALE;
        if h<lo||l>hi{return Ok(Visibility::Clear)}
        inside&=l>=lo&&h<=hi;
    }}
    Ok(if inside{Visibility::Blocked}else{Visibility::Unresolved})
}
fn width(x:I)->i128{let [l,h]=x.endpoints();h-l}
fn split(uv:Domain)->R<Option<[Domain;2]>>{
    let axis=usize::from(width(uv[1])>width(uv[0]));
    if width(uv[axis])<=1{return Ok(None)}
    let [l,h]=uv[axis].endpoints();let m=l+(h-l)/2;
    let mut a=uv;let mut b=uv;a[axis]=I::new(l,m)?;b[axis]=I::new(m,h)?;
    Ok(Some([a,b]))
}
fn meet(a:I,b:I)->R<I>{let [l,h]=a.endpoints();let [m,n]=b.endpoints();I::new(l.max(m),h.min(n))}
/// Receiver and source charts must have a strict affine separation
/// certificate. Supplied blockers are the complete declared opaque
/// geometry for this pair. Other geometry must not be silently omitted.
pub struct OrientedRegion{receiver:OrientedPatch,source:OrientedPatch,blockers:Vec<Surface>}
#[derive(Clone,Copy,Debug,Default)]
pub struct OrientedWork{pub cells:usize,pub blocker_tests:usize,pub unresolved_cells:usize}
#[derive(Clone,Copy,Debug)]
pub struct OrientedReceipt{pub mass:I,pub work:OrientedWork,pub tolerance_met:bool}
impl OrientedRegion{
    pub fn new(receiver:OrientedPatch,source:OrientedPatch,blockers:Vec<Surface>)->R<Self>{
        if !disjoint(&receiver,&source)||blockers.len()>4096||blockers.iter().any(|&b|!valid_blocker(b)){
            return Err("oriented region separation or blockers")
        }
        Ok(Self{receiver,source,blockers})
    }
    fn cell(&self,r:Vector,uv:Domain,w:&mut OrientedWork)->R<I>{
        w.cells+=1;
        let s=self.source.points(uv)?;let d=sub(s,r)?;
        let nr=dot(self.receiver.normal,d)?;
        let ns=dot(self.source.normal,scale(d,I::exact(-SCALE))?)?;
        if nr.endpoints()[1]<=0||ns.endpoints()[1]<=0{return Ok(zero())}
        let mut clear=true;
        for &b in &self.blockers{
            w.blocker_tests+=1;
            match visibility(r,s,b)?{
                Visibility::Blocked=>return Ok(zero()),
                Visibility::Unresolved=>clear=false,
                Visibility::Clear=>(),
            }
        }
        let rr=d[0].square()?.add(d[1].square()?)?.add(d[2].square()?)?;
        // The affine charts are disjoint, but their enclosing boxes
        // may overlap. A planar source subtends at most a hemisphere:
        // cosine-weighted solid-angle mass <=1. Do not divide by a
        // range containing zero or fabricate an exact clear answer.
        if rr.endpoints()[0]<=0{
            w.unresolved_cells+=1;return I::new(0,SCALE)
        }
        let distance=rr.sqrt()?;
        let cosine=|x:I|->R<I>{
            let [l,h]=x.endpoints();unit(I::new(l.max(0),h.max(0))?.quotient(distance)?)
        };
        let area=self.source.area.mul(I::exact(width(uv[0])))?.mul(I::exact(width(uv[1])))?;
        let pi=I::new(3454217652357,3454217652358)?;
        let mass=unit(area.quotient(rr)?.mul(cosine(nr)?)?.mul(cosine(ns)?)?.quotient(pi)?)?;
        if clear{Ok(mass)}else{w.unresolved_cells+=1;I::new(0,mass.endpoints()[1])}
    }
    /// Complete source partition; every mass bound holds for EVERY
    /// receiver point in the requested normalized rectangle. Keep
    /// the raw active endpoint sum separately from its bounded meet.
    pub fn acquire(&self,receiver:Domain,tolerance:i128,max_cells:usize)->R<OrientedReceipt>{
        if tolerance<0||max_cells==0||max_cells>1_000_000{return Err("oriented region budget")}
        let r=self.receiver.points(receiver)?;
        let mut w=OrientedWork::default();let uv=full_domain();
        let mut total=self.cell(r,uv,&mut w)?;let mut best=total;
        let mut queue=BTreeMap::new();
        if width(total)>0{queue.insert((width(total),0usize),(uv,total));}
        while width(best)>tolerance&&w.cells+2<=max_cells{
            let Some((_,(uv,old)))=queue.pop_last() else{break};
            let Some(children)=split(uv)? else{continue};
            let a=self.cell(r,children[0],&mut w)?;
            let b=self.cell(r,children[1],&mut w)?;
            let [l,h]=total.endpoints();let [m,n]=old.endpoints();
            total=I::new(l.checked_sub(m).ok_or("oriented lower replacement")?,
                h.checked_sub(n).ok_or("oriented upper replacement")?)?.add(a)?.add(b)?;
            best=meet(best,unit(total)?)?;
            for (i,(uv,z)) in children.into_iter().zip([a,b]).enumerate(){
                if width(z)>0{queue.insert((width(z),w.cells-1+i),(uv,z));}
            }
        }
        Ok(OrientedReceipt{mass:best,work:w,tolerance_met:width(best)<=tolerance})
    }
    pub fn density_coefficient(&self,receiver:Domain,reflectance:I,tolerance:i128,max_cells:usize)
        ->R<(I,OrientedReceipt)>{
        if reflectance.endpoints()[0]<0||reflectance.endpoints()[1]>SCALE{return Err("oriented reflectance")}
        let receipt=self.acquire(receiver,tolerance,max_cells)?;
        Ok((receipt.mass.mul(reflectance)?,receipt))
    }
    /// Uniform integrated-power approximation ONLY. The density
    /// coefficient above does not assume uniform outgoing density.
    pub fn uniform_energy_coefficient(&self,reflectance:I,tolerance:i128,max_cells:usize)
        ->R<(I,OrientedReceipt)>{
        let (density,receipt)=self.density_coefficient(full_domain(),reflectance,tolerance,max_cells)?;
        // The exact uniform-source average cannot transfer more than
        // all its energy to one receiver. Bound by reciprocity.
        Ok((unit(density.mul(self.receiver.area.quotient(self.source.area)?)?)?,receipt))
    }
}
/// Geometry-derived common s/p coordinates of an individual ray branch.
/// The sign convention keeps s fixed, p=s cross direction; reflected
/// p reverses at normal incidence, matching the existing Fresnel signs.
#[derive(Clone,Copy,Debug)]
pub struct RayFrame{direction:Vector,s:Vector,p:Vector}
impl RayFrame{
    fn new(direction:Vector,s:Vector)->R<Self>{
        Ok(Self{direction,s,p:cross(s,direction)?})
    }
    pub fn direction(&self)->Vector{self.direction}
    pub fn basis(&self)->[Vector;2]{[self.s,self.p]}
}
#[derive(Clone,Copy,Debug)]
pub struct OrientedInterface{
    incident_raw:[i128;3],incident:RayFrame,reflected:RayFrame,
    transmitted:Option<RayFrame>,fresnel:BoundedInterface,cosine:I,
}
impl OrientedInterface{
    pub fn new(patch:&OrientedPatch,ray:[i64;3],ni:I,nt:I)->R<Self>{
        if !valid_coords(ray)||ray==[0;3]{return Err("oriented incident direction")}
        let raw_ray=raw(ray);
        if raw_dot(raw_ray,patch.normal_raw)>=0{return Err("oriented backface incidence")}
        let d=direction(raw_ray)?;let n=patch.normal;
        let cross_raw=raw_cross(raw_ray,patch.normal_raw);
        let normal_incidence=cross_raw==[0;3];
        // At exact normal incidence the chart's first tangent gives
        // a reproducible gauge. For nonnormal rays use the exact raw
        // cross product before normalization, not a guessed angle.
        let s=direction(if normal_incidence{raw(patch.u)}else{cross_raw})?;
        let ci=if normal_incidence{one()}else{unit(dot(d,n)?.neg()?)?};
        let fresnel=BoundedInterface::new(ni,nt,ci)?;
        let reflected=if normal_incidence{scale(d,I::exact(-SCALE))?}
            else{add(d,scale(n,ci.times_integer(2)?)?)?};
        let transmitted=if let Some(ct)=fresnel.transmitted_cosine(){
            let t=if normal_incidence{d}else{
                sub(scale(add(d,scale(n,ci)?)?,ni.quotient(nt)?)?,scale(n,ct)?)?
            };
            Some(RayFrame::new(t,s)?)
        }else{None};
        Ok(Self{incident_raw:raw_ray,incident:RayFrame::new(d,s)?,
            reflected:RayFrame::new(reflected,s)?,transmitted,fresnel,cosine:ci})
    }
    pub fn incident(&self)->RayFrame{self.incident}
    pub fn reflected(&self)->RayFrame{self.reflected}
    pub fn transmitted(&self)->Option<RayFrame>{self.transmitted}
    pub fn fresnel(&self)->BoundedInterface{self.fresnel}
    pub fn cosine(&self)->I{self.cosine}
    pub fn regime(&self)->RefractionRegime{self.fresnel.regime()}
    /// Exact shared incident direction is checked before projecting
    /// one geometrically acquired basis into another. No equal-box
    /// shortcut for unrelated directions. This does not yet discover
    /// or bind the next actual geometric hit.
    pub fn incident_basis_change(&self,next:&Self)->R<BoundedJones>{
        if raw_cross(self.incident_raw,next.incident_raw)!=[0;3]||
            raw_dot(self.incident_raw,next.incident_raw)<=0{return Err("oriented frame direction mismatch")}
        let a=self.incident.basis();let b=next.incident.basis();
        let mut rows=[[C::ZERO;2];2];
        for i in 0..2{for j in 0..2{
            rows[i][j]=C{re:clip(dot(b[i],a[j])?,-SCALE,SCALE)?,im:zero()};
        }}
        Ok(BoundedJones::new(rows))
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    use dashi_rtx::optical_chart::Box3;
    fn contains(v:I,x:f64){
        let [l,h]=v.endpoints();assert!(l as f64/SCALE as f64-1e-12<=x&&x<=h as f64/SCALE as f64+1e-12);
    }
    #[test]fn oriented_nonparallel_mass_visibility_and_budget(){
        let a=OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap();
        let b=OrientedPatch::new([10,0,2],[0,0,4],[0,4,0]).unwrap();
        let point=[I::ratio(1,2).unwrap();2];
        let r=OrientedRegion::new(a,b,vec![]).unwrap();
        let old=r.acquire(point,0,1).unwrap();let fine=r.acquire(point,0,31).unwrap();
        assert!(old.mass.endpoints()[0]>0);assert!(old.mass.endpoints()[1]<=SCALE);
        assert!(fine.work.cells<=31);
        let [l,h]=fine.mass.endpoints();let [m,n]=old.mass.endpoints();assert!(m<=l&&h<=n);
        let blocker=Surface{id:1,axis:0,bounds:Box3{lo:[5,-1,-1],hi:[5,5,8]},material:Material::Opaque};
        let r=OrientedRegion::new(a,b,vec![blocker]).unwrap();
        assert_eq!(r.acquire(point,0,1).unwrap().mass,zero());
        let wrong=OrientedPatch::new([10,4,2],[0,0,4],[0,-4,0]).unwrap();
        assert_eq!(OrientedRegion::new(a,wrong,vec![]).unwrap().acquire(point,0,1).unwrap().mass,zero());
        assert!(OrientedRegion::new(a,a,vec![]).is_err());
        assert!(OrientedPatch::new([0;3],[1,0,0],[1,1,0]).is_err());
    }
    #[test]fn geometry_derived_fresnel_frames(){
        let p=OrientedPatch::new([0;3],[3,0,4],[0,2,0]).unwrap();
        let glass=I::ratio(3,2).unwrap();
        let normal=OrientedInterface::new(&p,[4,0,-3],one(),glass).unwrap();
        assert_eq!(normal.cosine(),one());
        let r=normal.reflected().direction();contains(r[0],-0.8);contains(r[2],0.6);
        let t=normal.transmitted().unwrap().direction();contains(t[0],0.8);contains(t[2],-0.6);
        let horizontal=OrientedPatch::new([0;3],[1,0,0],[0,1,0]).unwrap();
        let angle=OrientedInterface::new(&horizontal,[3,0,-4],one(),glass).unwrap();
        contains(angle.cosine(),0.8);let r=angle.reflected().direction();contains(r[0],0.6);contains(r[2],0.8);
        let t=angle.transmitted().unwrap().direction();contains(t[0],0.4);contains(t[2],-0.84f64.sqrt());
        let tir=OrientedInterface::new(&horizontal,[4,0,-3],glass,one()).unwrap();
        assert_eq!(tir.regime(),RefractionRegime::TotalInternalReflection);assert!(tir.transmitted().is_none());
        assert!(angle.incident_basis_change(&tir).is_err());
        let q=OrientedInterface::new(&horizontal,[6,0,-8],one(),glass).unwrap();
        let j=angle.incident_basis_change(&q).unwrap().rows();contains(j[0][0].re,1.);contains(j[1][1].re,1.);
        assert!(OrientedInterface::new(&horizontal,[0,0,1],one(),glass).is_err());
    }
}
