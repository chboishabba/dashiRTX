//! Bounded oriented planar transport on the existing Q40 carrier.
//! Integer orthogonal rectangle charts, front-side Lambertian transfer,
//! conservative opaque axis-aligned rectangle visibility. No assertion
//! of arbitrary-scene discovery or curved/glossy surface closure.
use dashi_native_fourier::selected_bounds::{Interval as I,ComplexBox as C,SCALE};
use dashi_rtx::optical_chart::{Surface,Material};
use super::bounded_material::{BoundedInterface,BoundedJones,RefractionRegime};
use std::collections::{BTreeMap,BTreeSet};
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

fn patch_coordinates(p:&OrientedPatch,x:Vector)->R<Domain>{
    let a=sub(x,integer(p.origin))?;
    let u=integer(p.u);let v=integer(p.v);
    Ok([dot(a,u)?.quotient(I::ratio(raw_dot(raw(p.u),raw(p.u)),1)?)?,
        dot(a,v)?.quotient(I::ratio(raw_dot(raw(p.v),raw(p.v)),1)?)?])
}
fn outside(uv:Domain)->bool{
    uv.iter().any(|x|{let [l,h]=x.endpoints();h<0||l>SCALE})
}
fn inside(uv:Domain)->bool{valid_domain(uv)}
/// Two-sided opaque open-segment test. Even a back-facing patch
/// occludes transport. Mixed/grazing cases remain unresolved.
fn oriented_segment(r:Vector,s:Vector,p:&OrientedPatch)->R<Visibility>{
    let o=integer(p.origin);
    let a=dot(p.normal,sub(r,o)?)?;
    let b=dot(p.normal,sub(s,o)?)?;
    let [al,ah]=a.endpoints();let [bl,bh]=b.endpoints();
    if (al>0&&bl>0)||(ah<0&&bh<0){return Ok(Visibility::Clear)}
    if !((ah<0&&bl>0)||(bh<0&&al>0)){return Ok(Visibility::Unresolved)}
    let t=signed_quotient(a,a.sub(b)?)?;
    let x=add(r,scale(sub(s,r)?,unit(t)?)?)?;
    let uv=patch_coordinates(p,x)?;
    Ok(if outside(uv){Visibility::Clear}else if inside(uv){Visibility::Blocked}else{Visibility::Unresolved})
}


fn signed_quotient(a:I,b:I)->R<I>{
    let [l,h]=b.endpoints();
    if l>0{a.quotient(b)}else if h<0{a.neg()?.quotient(b.neg()?)}
    else{Err("oriented ambiguous denominator")}
}
#[derive(Clone,Copy,Debug)]
pub enum FirstHit{
    Surface{index:usize,domain:Domain},Absorbed,Escape,Unresolved
}
#[derive(Clone,Copy,Debug)]
enum RayCandidate{Miss,Maybe,Hit{time:I,domain:Domain,front:bool}}
fn ray_candidate(origin:Vector,ray:Vector,p:&OrientedPatch)->R<RayCandidate>{
    let numerator=dot(p.normal,sub(integer(p.origin),origin)?)?;
    let denominator=dot(p.normal,ray)?;
    let [l,h]=denominator.endpoints();
    if l<=0&&h>=0{
        if l==0&&h==0{
            let [a,b]=numerator.endpoints();
            if a>0||b<0{return Ok(RayCandidate::Miss)}
        }
        return Ok(RayCandidate::Maybe)
    }
    let time=signed_quotient(numerator,denominator)?;
    let [a,b]=time.endpoints();
    if b<=0{return Ok(RayCandidate::Miss)}
    if a<=0{return Ok(RayCandidate::Maybe)}
    let domain=patch_coordinates(p,add(origin,scale(ray,time)?)?)?;
    if outside(domain){return Ok(RayCandidate::Miss)}
    if !inside(domain){return Ok(RayCandidate::Maybe)}
    Ok(RayCandidate::Hit{time,domain,front:h<0})
}
fn blocker_patch(b:Surface)->R<OrientedPatch>{
    let a=(b.axis+1)%3;let c=(b.axis+2)%3;
    let mut u=[0;3];let mut v=[0;3];
    u[a]=b.bounds.hi[a]-b.bounds.lo[a];v[c]=b.bounds.hi[c]-b.bounds.lo[c];
    OrientedPatch::new(b.bounds.lo,u,v)
}
/// A conservative negative certificate for an entire camera ray
/// bundle. Both old and new blocker misses suffice to retain a
/// nearest-hit receipt when no other geometry changed.
pub fn blocker_misses_ray(blocker:Surface,origin:Vector,ray:Vector)->R<bool>{
    if !valid_blocker(blocker){return Err("camera blocker chart")}
    Ok(matches!(ray_candidate(origin,ray,&blocker_patch(blocker)?)?,RayCandidate::Miss))
}
fn nearest_hit(surfaces:&[OrientedSurface],blockers:&[Surface],
    exclude:Option<usize>,origin:Vector,ray:Vector,tests:&mut usize)->R<FirstHit>{
    let mut hits=Vec::new();
    for (i,s) in surfaces.iter().enumerate(){
        if Some(i)==exclude{continue}
        *tests+=1;
        match ray_candidate(origin,ray,&s.patch)?{
            RayCandidate::Miss=>(),
            RayCandidate::Maybe=>return Ok(FirstHit::Unresolved),
            RayCandidate::Hit{time,domain,front}=>hits.push((time,
                if front{FirstHit::Surface{index:i,domain}}else{FirstHit::Absorbed})),
        }
    }
    for &b in blockers{
        *tests+=1;
        match ray_candidate(origin,ray,&blocker_patch(b)?)?{
            RayCandidate::Miss=>(),
            RayCandidate::Maybe=>return Ok(FirstHit::Unresolved),
            RayCandidate::Hit{time,..}=>hits.push((time,FirstHit::Absorbed)),
        }
    }
    if hits.is_empty(){return Ok(FirstHit::Escape)}
    let k=(0..hits.len()).min_by_key(|&i|hits[i].0.endpoints()[1]).expect("nonempty hits");
    let hi=hits[k].0.endpoints()[1];
    if (0..hits.len()).any(|i|i!=k&&hits[i].0.endpoints()[0]<=hi){
        return Ok(FirstHit::Unresolved)
    }
    Ok(hits[k].1)
}
/// Five cube faces cover the open outward hemisphere up to
/// measure-zero seams. Each chart uses an unnormalized direction
/// (x,y,z) in the receiver's orthonormal frame, z>=0.
/// Cosine-weighted solid-angle Jacobian is z/(pi |d|^4).
#[derive(Clone,Copy,Debug)]
struct AngularCell{face:usize,uv:Domain,mass:I,hit:FirstHit}
#[derive(Clone,Debug)]
struct AngularCut{cells:Vec<AngularCell>}
#[derive(Clone,Copy,Debug)]
pub struct AngularReceipt{pub acquired:usize,pub active_cells:usize,
    pub unresolved_mass:I,pub incoming:I,pub field:I,
    pub hit_tests:usize,pub term_evaluations:usize,pub priority_entries:usize,
    pub domain_nodes:usize,pub copied_cells:usize,pub cut_inventory_scans:usize,pub field_writes:usize,pub reverse_notifications:usize}
fn angular_cell(surfaces:&[OrientedSurface],blockers:&[Surface],receiver:usize,
    origin:Vector,face:usize,uv:Domain,tests:&mut usize)->R<AngularCell>{
    let [a,b]=uv;
    let minus=I::exact(-SCALE);
    let d=match face{
        0=>[a,b,one()],1=>[one(),a,b],2=>[minus,a,b],
        3=>[a,one(),b],4=>[a,minus,b],_=>return Err("angular face")};
    let p=&surfaces[receiver].patch;
    let u=direction(raw(p.u))?;let v=direction(raw(p.v))?;
    let ray=add(add(scale(u,d[0])?,scale(v,d[1])?)?,scale(p.normal,d[2])?)?;
    let pi=I::new(3454217652357,3454217652358)?;
    let norm2=d[0].square()?.add(d[1].square()?)?.add(d[2].square()?)?;
    let area=I::exact(width(a)).mul(I::exact(width(b)))?;
    let mass=unit(area.mul(d[2])?.quotient(pi.mul(norm2.square()?)?)?)?;
    let hit=nearest_hit(surfaces,blockers,Some(receiver),origin,ray,tests)?;
    Ok(AngularCell{face,uv,mass,hit})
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
pub struct OrientedRegion{receiver:OrientedPatch,source:OrientedPatch,blockers:Vec<Surface>,occluders:Vec<OrientedPatch>}
#[derive(Clone,Copy,Debug,Default)]
pub struct OrientedWork{pub cells:usize,pub blocker_tests:usize,pub unresolved_cells:usize}
#[derive(Clone,Copy,Debug)]
pub struct OrientedReceipt{pub mass:I,pub work:OrientedWork,pub tolerance_met:bool}
impl OrientedRegion{
    pub fn new(receiver:OrientedPatch,source:OrientedPatch,blockers:Vec<Surface>)->R<Self>{
        if !disjoint(&receiver,&source)||blockers.len()>4096||blockers.iter().any(|&b|!valid_blocker(b)){
            return Err("oriented region separation or blockers")
        }
        Ok(Self{receiver,source,blockers,occluders:vec![]})
    }
    fn with_occluders(mut self,occluders:Vec<OrientedPatch>)->Self{
        self.occluders=occluders;self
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
        for b in &self.occluders{
            w.blocker_tests+=1;
            match oriented_segment(r,s,b)?{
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


/// General separated oriented diffuse scene. All distinct patch pairs
/// are present; same planar patch has exactly zero self transfer.
/// The declared blocker list defines visibility (not automatic first-hit
/// discovery). Admission uses a certified COMBINED row bound, never the
/// sum-of-hemispheres shortcut. Fields are pointwise density enclosures.
#[derive(Clone,Copy,Debug)]
pub struct OrientedSurface {pub patch:OrientedPatch,pub emission:I,pub reflectance:I}
#[derive(Clone,Copy,Debug)]
struct FieldNode {surface:usize, domain:Domain, parent:Option<usize>,
    children:Option<[usize;2]>, field:I}
#[derive(Clone,Copy,Debug)]
struct SceneTerm {mass:I, hull:I, contribution:I, dirty:bool}
#[derive(Clone,Debug)]
struct SceneCut {terms:BTreeMap<usize,SceneTerm>, total:I,best:I,generation:u64,can_open:bool}
#[derive(Clone,Copy,Debug,Default)]
pub struct OrientedSceneWork {pub acquired:usize,pub refreshed:usize,
    pub opened:usize,pub blocker_tests:usize,pub dependency_rows:usize,
    pub kernel_cells:usize,pub root_mass_hits:usize,pub copied_terms:usize,
    pub dirty_scan_terms:usize,pub refresh_scan_terms:usize,pub priority_scan_terms:usize,
    pub sweep_nodes:usize,pub cut_inventory_scans:usize,pub field_writes:usize,
    pub reverse_notifications:usize,pub reverse_links_added:usize,pub reverse_links_removed:usize,
    pub stable_row_hits:usize,pub priority_pops:usize,pub pending_candidates:usize}
impl OrientedSceneWork{
    fn accumulate(&mut self,b:Self){
        self.acquired+=b.acquired;self.refreshed+=b.refreshed;self.opened+=b.opened;
        self.blocker_tests+=b.blocker_tests;self.dependency_rows+=b.dependency_rows;
        self.kernel_cells+=b.kernel_cells;self.root_mass_hits+=b.root_mass_hits;
        self.copied_terms+=b.copied_terms;self.dirty_scan_terms+=b.dirty_scan_terms;
        self.refresh_scan_terms+=b.refresh_scan_terms;self.priority_scan_terms+=b.priority_scan_terms;
        self.sweep_nodes+=b.sweep_nodes;self.cut_inventory_scans+=b.cut_inventory_scans;
        self.field_writes+=b.field_writes;
        self.reverse_notifications+=b.reverse_notifications;self.reverse_links_added+=b.reverse_links_added;
        self.reverse_links_removed+=b.reverse_links_removed;self.stable_row_hits+=b.stable_row_hits;
        self.priority_pops+=b.priority_pops;self.pending_candidates+=b.pending_candidates;
    }
}
#[derive(Clone,Copy,Debug,Default)]
pub struct OrientedSceneRevisionWork{pub recertified_pairs:usize,pub retained_pairs:usize,
    pub dirty_terms:usize,pub kernel_cells:usize,pub blocker_tests:usize,
    pub transported_nodes:usize,pub pair_scan:usize,pub term_scan:usize,
    pub angular_cells_discarded:usize,pub copied_occluders:usize,pub certificate_entries:usize,
    pub revision_pending_rows:usize}
/// Checked positive diagonal scaling of the complete root comparison.
#[derive(Clone,Debug)]
struct SceneCertificate{q:I,weights:Vec<I>,row_upper:Vec<I>,caps:Vec<I>,matrix:Vec<Vec<I>>,
    entries:usize}
#[derive(Clone,Copy,Debug,Default)]
pub struct OrientedSceneBuildWork{pub pairs:usize,pub kernel_cells:usize,pub blocker_tests:usize,
    pub copied_occluders:usize,pub certificate_entries:usize}
pub struct OrientedSceneResident {
    blockers:Vec<Surface>, first_hit:bool, surfaces:Vec<OrientedSurface>, regions:BTreeMap<(usize,usize),OrientedRegion>,
    root_mass:BTreeMap<(usize,usize),I>, nodes:Vec<FieldNode>,
    roots:Vec<usize>, cuts:BTreeMap<usize,SceneCut>, angular:BTreeMap<usize,AngularCut>, certificate:SceneCertificate,
    generation:u64, node_limit:usize, term_limit:usize, sweep_cursor:usize,
    build_work:OrientedSceneBuildWork,
    // Exactly one reverse link for each retained (receiver, source) term.
    subscribers:BTreeMap<usize,BTreeSet<usize>>, pending:BTreeSet<usize>, term_count:usize,
    // Monotone within a scene, including same-generation field changes.
    field_epoch:u64,
}
fn field_hull(a:I,b:I)->R<I>{
    let [l,h]=a.endpoints();let [m,n]=b.endpoints();I::new(l.min(m),h.max(n))
}
fn endpoint_replace(total:I,old:I,new:I)->R<I>{
    let [l,h]=total.endpoints();let [a,b]=old.endpoints();
    let [c,d]=new.endpoints();
    I::new(l.checked_sub(a).and_then(|v|v.checked_add(c)).ok_or("scene lower replacement")?,
        h.checked_sub(b).and_then(|v|v.checked_add(d)).ok_or("scene upper replacement")?)
}
impl OrientedSceneResident {
    // Candidate search is bounded and is NOT a spectral-radius
    // decision procedure. Every admitted candidate is checked afresh
    // with outward Q40 arithmetic against the complete upper matrix.
    fn prior(surfaces:&[OrientedSurface],mass:&BTreeMap<(usize,usize),I>,first_hit:bool)->R<SceneCertificate>{
        let n=surfaces.len();
        let mut a=vec![vec![zero();n];n];
        for (i,s) in surfaces.iter().enumerate(){
            if s.emission.endpoints()[0]<0||s.reflectance.endpoints()[0]<0||
                s.reflectance.endpoints()[1]>SCALE{return Err("scene material")}
            for j in 0..n{if i!=j{
                let m=*mass.get(&(i,j)).ok_or("scene missing interaction")?;
                if m.endpoints()[0]<0||m.endpoints()[1]>SCALE{return Err("scene mass")}
                a[i][j]=I::exact(m.mul(s.reflectance)?.endpoints()[1]);
            }}
        }
        let mut weights=vec![one();n];let mut entries=n*n;
        for step in 0..=64{
            let mut q=0;let mut rows=Vec::with_capacity(n);let mut e=0;
            entries+=n*n;
            let largest=weights.iter().map(|w|w.endpoints()[1]).max().unwrap_or(SCALE);
            for i in 0..n{
                let mut row=zero();
                for j in 0..n{row=row.add(a[i][j].mul(weights[j])?)?;}
                // Only the closed opaque first-hit model has exclusive
                // angular support. Its weighted mass is <= max(w_j).
                let upper=if first_hit{
                    let joint=surfaces[i].reflectance.mul(I::exact(largest))?.endpoints()[1];
                    I::exact(row.endpoints()[1].min(joint))
                }else{I::exact(row.endpoints()[1])};
                q=q.max(upper.quotient(weights[i])?.endpoints()[1]);
                e=e.max(I::exact(surfaces[i].emission.endpoints()[1])
                    .quotient(weights[i])?.endpoints()[1]);
                rows.push(upper);
            }
            if q<SCALE{
                let r=I::exact(e).quotient(I::exact(SCALE-q))?;
                let caps=weights.iter().map(|&w|Ok(I::exact(w.mul(r)?.endpoints()[1])))
                    .collect::<R<Vec<_>>>()?;
                return Ok(SceneCertificate{q:I::new(0,q)?,weights,row_upper:rows,caps,matrix:a,entries})
            }
            if step==64{break}
            // Truncated positive Neumann candidate: w <- 1+A w.
            // The cap refuses excessive dynamic range before growth.
            let next=rows.iter().map(|&x|Ok(I::exact(x.add(one())?.endpoints()[1])))
                .collect::<R<Vec<_>>>()?;
            if next.iter().any(|x|x.endpoints()[1]>SCALE*(1i128<<20)){break}
            weights=next;
        }
        Err("scene combined weighted row contraction not certified")
    }
    // Signed residual of a revision evaluated on the OLD solution:
    // delta = (I-T_new)^-1 defect. Nonnegative T_new and the checked
    // weighted contraction give a signed global box, then a local row
    // constraint. Never meet old and new physical witnesses directly.
    fn transport_fields(&self,materials:&[OrientedSurface],cert:&SceneCertificate,
        defect:&[I])->R<Vec<I>>{
        let mut lo=0;let mut hi=0;
        for (i,&d) in defect.iter().enumerate(){
            let [l,h]=d.quotient(cert.weights[i])?.endpoints();
            lo=lo.min(l);hi=hi.max(h);
        }
        let normalized=I::new(lo,hi)?.quotient(I::exact(SCALE-cert.q.endpoints()[1]))?;
        let mut shifts=Vec::with_capacity(defect.len());
        for i in 0..defect.len(){
            let global=normalized.mul(cert.weights[i])?;
            let local=defect[i].add(normalized.mul(I::new(0,cert.row_upper[i].endpoints()[1])?)?)?;
            shifts.push(meet(global,local)?);
        }
        self.nodes.iter().map(|n|{
            let i=n.surface;
            let prior=I::new(materials[i].emission.endpoints()[0],cert.caps[i].endpoints()[1])?;
            meet(prior,n.field.add(shifts[i])?)
        }).collect()
    }
    pub fn new(surfaces:Vec<OrientedSurface>,blockers:Vec<Surface>,
        pair_cells:usize,node_limit:usize,term_limit:usize)->R<Self>{
        Self::new_impl(surfaces,blockers,pair_cells,node_limit,term_limit,false)
    }
    /// All supplied patches are opaque, including their back faces.
    /// Distinct patch pairs must be strictly separated. Every other
    /// patch is included as a two-sided occluder on each open leg.
    pub fn new_first_hit(surfaces:Vec<OrientedSurface>,blockers:Vec<Surface>,
        pair_cells:usize,node_limit:usize,term_limit:usize)->R<Self>{
        Self::new_impl(surfaces,blockers,pair_cells,node_limit,term_limit,true)
    }
    fn new_impl(surfaces:Vec<OrientedSurface>,blockers:Vec<Surface>,
        pair_cells:usize,node_limit:usize,term_limit:usize,first_hit:bool)->R<Self>{
        if surfaces.is_empty()||surfaces.len()>64||node_limit<surfaces.len()||
            node_limit>4096||term_limit<surfaces.len()-1||term_limit>262144||
            pair_cells==0||pair_cells>4095||blockers.len()>4096||
            surfaces.len()*(surfaces.len()-1)*blockers.len()>1_000_000||
            surfaces.len()*(surfaces.len()-1)*pair_cells>4_000_000||
            blockers.iter().any(|&b|!valid_blocker(b)){return Err("scene limits")}
        // Ensure angular and pair consumers admit the same blocker
        // geometry; do not discover an unsupported chart at render time.
        if first_hit{for &b in &blockers{blocker_patch(b)?;}}
        let mut regions=BTreeMap::new();let mut root_mass=BTreeMap::new();
        let mut build_work=OrientedSceneBuildWork::default();
        for i in 0..surfaces.len(){for j in 0..surfaces.len(){if i!=j{
            let mut r=OrientedRegion::new(surfaces[i].patch,surfaces[j].patch,blockers.clone())?;
            if first_hit{r=r.with_occluders(surfaces.iter().enumerate()
                .filter(|(k,_)|*k!=i&&*k!=j).map(|(_,s)|s.patch).collect());}
            let a=r.acquire(full_domain(),0,pair_cells)?;
            build_work.pairs+=1;build_work.kernel_cells+=a.work.cells;
            build_work.blocker_tests+=a.work.blocker_tests;
            build_work.copied_occluders+=r.blockers.len()+r.occluders.len();
            root_mass.insert((i,j),a.mass);regions.insert((i,j),r);
        }}}
        let certificate=Self::prior(&surfaces,&root_mass,first_hit)?;
        build_work.certificate_entries=certificate.entries;
        let nodes=surfaces.iter().enumerate().map(|(surface,s)|Ok(FieldNode{
            surface,domain:full_domain(),parent:None,children:None,
            field:I::new(s.emission.endpoints()[0],certificate.caps[surface].endpoints()[1])?
        })).collect::<R<Vec<_>>>()?;
        let roots=(0..surfaces.len()).collect();
        Ok(Self{blockers,first_hit,surfaces,regions,root_mass,nodes,roots,cuts:BTreeMap::new(),angular:BTreeMap::new(),
            certificate,generation:0,node_limit,term_limit,sweep_cursor:0,build_work,
            subscribers:BTreeMap::new(),pending:BTreeSet::new(),term_count:0,field_epoch:0})
    }
    pub fn build_work(&self)->OrientedSceneBuildWork{self.build_work}
    pub fn roots(&self)->&[usize]{&self.roots}
    pub fn generation(&self)->u64{self.generation}
    pub fn contraction(&self)->I{self.certificate.q}
    pub fn contraction_weights(&self)->&[I]{&self.certificate.weights}
    pub fn field(&self,node:usize)->R<I>{Ok(self.nodes.get(node).ok_or("scene node")?.field)}
    pub fn domain(&self,node:usize)->R<Domain>{Ok(self.nodes.get(node).ok_or("scene node")?.domain)}
    pub fn logical_inventory(&self)->[usize;6]{
        [self.surfaces.len(),self.nodes.len(),self.regions.len(),self.cuts.len(),
            self.retained_terms(),self.angular.values().map(|c|c.cells.len()).sum()]
    }
    pub fn retained_terms(&self)->usize{self.term_count}
    pub fn field_epoch(&self)->u64{self.field_epoch}
    pub fn reverse_inventory(&self)->[usize;3]{
        [self.subscribers.len(),self.subscribers.values().map(|r|r.len()).sum(),self.pending.len()]
    }
    fn notify_source(&mut self,source:usize)->usize{
        if let Some(rows)=self.subscribers.get(&source){
            let n=rows.len();self.pending.extend(rows.iter().copied());n
        }else{0}
    }
    fn add_link(&mut self,source:usize,row:usize){
        let fresh=self.subscribers.entry(source).or_default().insert(row);
        debug_assert!(fresh);self.term_count+=1;
    }
    fn remove_link(&mut self,source:usize,row:usize){
        let rows=self.subscribers.get_mut(&source).expect("indexed source");
        assert!(rows.remove(&row),"indexed row");
        if rows.is_empty(){self.subscribers.remove(&source);}
        self.term_count-=1;
    }
    fn term(&self,receiver:usize,source:usize,w:&mut OrientedSceneWork)->R<SceneTerm>{
        let r=self.nodes[receiver];let s=self.nodes[source];
        let key=(r.surface,s.surface);
        let region=self.regions.get(&key).ok_or("scene missing pair")?;
        let mass=if r.parent.is_none()&&s.parent.is_none(){
            w.root_mass_hits+=1;
            *self.root_mass.get(&key).ok_or("scene missing root mass")?
        }else{
            let mut work=OrientedWork::default();
            let m=region.cell(region.receiver.points(r.domain)?,s.domain,&mut work)?;
            w.blocker_tests+=work.blocker_tests;w.kernel_cells+=work.cells;m
        };
        w.acquired+=1;
        Ok(SceneTerm{mass,hull:s.field,contribution:mass.mul(s.field)?,dirty:false})
    }
    fn publish_field(&mut self,mut id:usize,field:I)->R<(usize,usize)>{
        // Prepare ancestor hulls before publication; every sibling
        // enclosure stays unchanged.
        let mut pending=vec![(id,field)];let mut current=field;
        while let Some(p)=self.nodes[id].parent{
            let [a,b]=self.nodes[p].children.ok_or("scene parent topology")?;
            let sibling=if a==id{b}else{a};
            current=field_hull(current,self.nodes[sibling].field)?;
            pending.push((p,current));id=p;
        }
        let changed=pending.iter().any(|&(i,x)|self.nodes[i].field!=x);
        let epoch=if changed{self.field_epoch.checked_add(1).ok_or("scene field epoch")?}
            else{self.field_epoch};
        let mut writes=0;let mut notices=0;
        for (i,x) in pending{
            if self.nodes[i].field!=x{
                self.nodes[i].field=x;writes+=1;notices+=self.notify_source(i);
            }
        }
        self.field_epoch=epoch;
        Ok((writes,notices))
    }
    /// A complete two-child cover inherits the same physical field.
    /// Source cuts referencing the parent remain valid and can open it.
    pub fn refine(&mut self,id:usize)->R<[usize;2]>{
        self.refine_counted(id).map(|(children,_)|children)
    }
    pub fn refine_counted(&mut self,id:usize)->R<([usize;2],OrientedSceneWork)>{
        let mut w=OrientedSceneWork::default();
        let p=*self.nodes.get(id).ok_or("scene node")?;
        if p.children.is_some()||self.nodes.len()+2>self.node_limit{return Err("scene split limit")}
        let [a,b]=split(p.domain)?.ok_or("scene indivisible domain")?;
        let children=[self.nodes.len(),self.nodes.len()+1];
        for domain in [a,b]{self.nodes.push(FieldNode{
            surface:p.surface,domain,parent:Some(id),children:None,field:p.field});}
        self.nodes[id].children=Some(children);
        if let Some(c)=self.cuts.remove(&id){
            for j in c.terms.keys(){self.remove_link(*j,id);w.reverse_links_removed+=1;}
        }
        self.pending.remove(&id);
        // Existing terms naming this source become eligible to open.
        w.reverse_notifications+=self.notify_source(id);
        self.angular.remove(&id);Ok((children,w))
    }
    /// Resume the receiver's complete forest cut. Budget counts newly
    /// acquired terms (including root terms on a cold row); refreshes
    /// scan retained hulls but do not reacquire physical geometry.
    pub fn tighten(&mut self,id:usize,budget:usize,tolerance:i128)->R<(I,OrientedSceneWork)>{
        let r=*self.nodes.get(id).ok_or("scene node")?;
        if r.children.is_some()||tolerance<0||budget>8191{return Err("scene receiver or budget")}
        let mut w=OrientedSceneWork::default();
        // A stable row with no changed upstream hull/topology and
        // no new geometry reservation has no work to replay.
        if let Some(c)=self.cuts.get(&id){
            if c.generation==self.generation&&!self.pending.contains(&id)&&
                (width(r.field)<=tolerance||budget<2||self.term_count>=self.term_limit||!c.can_open){
                w.stable_row_hits=1;return Ok((r.field,w))
            }
        }
        let other=self.retained_terms()-self.cuts.get(&id).map_or(0,|c|c.terms.len());
        let mut added=BTreeSet::new();let mut removed=Vec::new();
        let mut cut=if let Some(c)=self.cuts.get(&id){w.copied_terms+=c.terms.len();c.clone()}else{
            let needed=self.roots.len()-1;
            if budget<needed||other+needed>self.term_limit{return Err("scene complete roots budget")}
            let mut terms=BTreeMap::new();let mut total=zero();
            for &j in &self.roots{if self.nodes[j].surface!=r.surface{
                let t=self.term(id,j,&mut w)?;total=total.add(t.contribution)?;terms.insert(j,t);added.insert(j);
            }}
            SceneCut{terms,total,best:total,generation:self.generation,can_open:false}
        };
        // Dirty geometry must be refreshed as a complete cut before
        // its total is usable. Insufficient budget retains the current
        // generation's certified field prior and leaves the cut pending.
        w.dirty_scan_terms+=cut.terms.len();
        let dirty=cut.terms.values().filter(|t|t.dirty).count();
        if w.acquired+dirty>budget{return Ok((r.field,w))}
        w.refresh_scan_terms+=cut.terms.len();
        for (&j,t) in cut.terms.iter_mut(){
            if t.dirty{
                let next=self.term(id,j,&mut w)?;
                cut.total=endpoint_replace(cut.total,t.contribution,next.contribution)?;
                *t=next;w.refreshed+=1;continue
            }
            let h=self.nodes[j].field;
            if h!=t.hull{
                let next=t.mass.mul(h)?;
                cut.total=endpoint_replace(cut.total,t.contribution,next)?;
                t.hull=h;t.contribution=next;w.refreshed+=1;
            }
        }
        if cut.generation==self.generation{cut.best=meet(cut.best,cut.total)?;}
        else{cut.best=cut.total;cut.generation=self.generation;}
        let material=self.surfaces[r.surface];
        let mut bound=meet(r.field,material.emission.add(material.reflectance.mul(cut.best)?)?)?;
        // Source topology and term widths are frozen during this row.
        // Build one ordered queue, then update only opened children.
        let mut queue=BTreeSet::new();
        w.priority_scan_terms+=cut.terms.len();
        for (&j,t) in &cut.terms{
            if self.nodes[j].children.is_some(){queue.insert((width(t.contribution),j));}
        }
        while width(bound)>tolerance&&w.acquired+2<=budget&&other+cut.terms.len()<self.term_limit{
            let Some((_,j))=queue.pop_last() else{break};
            w.priority_pops+=1;
            let t=cut.terms[&j];
            let [a,b]=self.nodes[j].children.ok_or("scene source topology")?;
            let l=self.term(id,a,&mut w)?;let h=self.term(id,b,&mut w)?;
            cut.total=endpoint_replace(cut.total,t.contribution,l.contribution.add(h.contribution)?)?;
            cut.terms.remove(&j);cut.terms.insert(a,l);cut.terms.insert(b,h);
            // Cancel transient links if a newly opened child is opened again.
            if !added.remove(&j){removed.push(j);}
            added.extend([a,b]);
            for (k,t) in [(a,l),(b,h)]{
                if self.nodes[k].children.is_some(){queue.insert((width(t.contribution),k));}
            }
            cut.best=meet(cut.best,cut.total)?;w.opened+=1;
            bound=meet(bound,material.emission.add(material.reflectance.mul(cut.best)?)?)?;
        }
        cut.can_open=!queue.is_empty();
        let (writes,notices)=self.publish_field(id,bound)?;
        w.field_writes+=writes;w.reverse_notifications+=notices;
        for j in removed{self.remove_link(j,id);w.reverse_links_removed+=1;}
        for j in added{self.add_link(j,id);w.reverse_links_added+=1;}
        self.pending.remove(&id);
        self.cuts.insert(id,cut);Ok((bound,w))
    }

    /// Bounded fair row sweep. The cursor persists across calls and
    /// skips internal nodes. A row may acquire at most per_row terms.
    /// No global solve or unbounded convergence loop is hidden here.
    pub fn advance(&mut self,max_rows:usize,per_row:usize,tolerance:i128)
        ->R<(usize,OrientedSceneWork)>{
        if max_rows>4096||per_row>8191||tolerance<0{return Err("scene sweep budget")}
        let mut total=OrientedSceneWork::default();let mut rows=0;
        let n=self.nodes.len();let mut visited=0;
        while rows<max_rows&&visited<n{
            let id=self.sweep_cursor%n;self.sweep_cursor=(id+1)%n;visited+=1;total.sweep_nodes+=1;
            if self.nodes[id].children.is_some(){continue}
            // Cold rows need the complete root cut; never omit a root
            // merely because the per-row or total term cap is exhausted.
            let need=self.roots.len()-1;
            if !self.cuts.contains_key(&id){
                if per_row<need{continue}
                if self.retained_terms()+need>self.term_limit{continue}
            }
            let (_,w)=self.tighten(id,per_row,tolerance)?;
            total.accumulate(w);rows+=1;
        }
        Ok((rows,total))
    }
    /// Process only already resident rows explicitly notified by a
    /// changed source or physical revision. Bounded snapshot; a row
    /// notified again during the pass remains queued. Explicit fair
    /// sweeps are still needed for cold rows and optional refinement.
    pub fn advance_pending(&mut self,max_rows:usize,per_row:usize,tolerance:i128)
        ->R<(usize,OrientedSceneWork)>{
        if max_rows>4096||per_row>8191||tolerance<0{return Err("scene pending budget")}
        let ids=self.pending.iter().take(max_rows).copied().collect::<Vec<_>>();
        let mut work=OrientedSceneWork::default();let mut rows=0;
        for id in ids{
            work.pending_candidates+=1;
            work.dirty_scan_terms+=self.cuts.get(&id).map_or(0,|c|c.terms.len());
            if !self.row_budget_ready(id,per_row){continue}
            let (_,w)=self.tighten(id,per_row,tolerance)?;
            work.accumulate(w);rows+=1;
        }
        Ok((rows,work))
    }
    /// Four-hop reverse influence on normalized root coordinates.
    /// This is a bounded ordering heuristic, NOT a certified error
    /// attribution or completeness claim. All admitted row equations
    /// continue to consume complete cuts and the checked certificate.
    fn dependency_leaf(&self,target:usize,splittable:bool)->R<Option<usize>>{
        let cert=&self.certificate;let n=self.surfaces.len();
        let mut frontier=vec![zero();n];frontier[target]=one();
        let mut influence=vec![zero();n];
        for _ in 0..4{
            let mut next=vec![zero();n];
            for i in 0..n{for j in 0..n{
                let a=cert.matrix[i][j].mul(cert.weights[j])?.quotient(cert.weights[i])?;
                next[j]=next[j].add(frontier[i].mul(a)?)?;
            }}
            for j in 0..n{influence[j]=influence[j].add(next[j])?;}
            frontier=next;
        }
        let mut best=None;let mut score=0;
        for (id,node) in self.nodes.iter().enumerate(){
            let j=node.surface;
            if j==target||node.children.is_some()||influence[j].endpoints()[1]==0{continue}
            if splittable&&(self.nodes.len()+2>self.node_limit||split(node.domain)?.is_none()){continue}
            let x=I::exact(width(node.field)).quotient(cert.weights[j])?
                .mul(influence[j])?.endpoints()[1];
            if x>score{score=x;best=Some(id);}
        }
        Ok(best)
    }
    fn row_budget_ready(&self,id:usize,budget:usize)->bool{
        if let Some(c)=self.cuts.get(&id){
            c.terms.values().filter(|t|t.dirty).count()<=budget
        }else{
            let need=self.roots.len()-1;
            budget>=need&&self.retained_terms()+need<=self.term_limit
        }
    }

    /// Return a sound exact-point constraint from one containing leaf.
    /// A closed-boundary point belongs to both leaves; either enclosure
    /// is valid for the point. Global observe still returns their hull.
    pub fn probe_point(&mut self,surface:usize,point:Domain,budget:usize,tolerance:i128)
        ->R<(I,Option<usize>,OrientedSceneWork,bool)>{
        if !valid_domain(point)||point.iter().any(|&x|width(x)!=0)||budget>8191||tolerance<0{
            return Err("scene point or budget")
        }
        let root=*self.roots.get(surface).ok_or("scene surface")?;
        let mut stack=vec![root];let mut selected:Option<usize>=None;
        while let Some(i)=stack.pop(){
            let n=self.nodes[i];
            if !(0..2).all(|a|{let [l,h]=n.domain[a].endpoints();let x=point[a].endpoints()[0];l<=x&&x<=h}){continue}
            if let Some([a,b])=n.children{stack.push(a);stack.push(b);}
            else if selected.map_or(true,|j|width(n.field)>width(self.nodes[j].field)){selected=Some(i);}
        }
        let id=selected.ok_or("scene missing point")?;
        let mut hint=if self.nodes.len()+2<=self.node_limit&&split(self.nodes[id].domain)?.is_some(){Some(id)}else{None};
        let need=self.roots.len()-1;
        if !self.cuts.contains_key(&id){
            if self.retained_terms()+need>self.term_limit{
                return Ok((self.nodes[id].field,hint,OrientedSceneWork::default(),false))
            }
            if budget<need{return Ok((self.nodes[id].field,hint,OrientedSceneWork::default(),true))}
        }
        let (mut z,mut w)=self.tighten(id,budget,tolerance)?;
        let mut more=self.cuts[&id].terms.values().any(|t|t.dirty)||
            (width(z)>tolerance&&self.retained_terms()<self.term_limit&&
             self.cuts[&id].terms.keys().any(|&j|self.nodes[j].children.is_some()));
        if width(z)>tolerance&&!self.cuts[&id].terms.values().any(|t|t.dirty){
            // At most one upstream row per probe; share the same
            // acquisition reservation with the receiver. A subsequent
            // zero-acquisition receiver refresh consumes new hulls.
            // If scoring arithmetic refuses, retain the ordinary path.
            if let Ok(Some(j))=self.dependency_leaf(surface,false){
                let left=budget-w.acquired;
                if self.row_budget_ready(j,left){
                    let (_,dep)=self.tighten(j,left,tolerance)?;
                    w.accumulate(dep);w.dependency_rows+=1;
                    let (new,refresh)=self.tighten(id,0,tolerance)?;
                    z=new;w.accumulate(refresh);
                }else{more=true;}
            }
            // Alternate target and upstream split opportunities as
            // acquisition progresses. The caller's split budget remains
            // authoritative; a hint is never an observation certificate.
            if width(z)>tolerance&&(hint.is_none()||self.sweep_cursor%2==0){
                if let Ok(Some(j))=self.dependency_leaf(surface,true){hint=Some(j);}
            }
            self.sweep_cursor=(self.sweep_cursor+1)%self.nodes.len();
        }
        Ok((z,hint,w,more))
    }


    /// Common first-hit observer for opaque camera rays. The caller
    /// supplies a physical origin and nonzero ray (not necessarily
    /// unit length). Unresolved ordering is never rendered as a hit.
    pub fn first_hit_ray(&self,origin:Vector,ray:Vector)->R<FirstHit>{
        self.first_hit_ray_counted(origin,ray).map(|(hit,_)|hit)
    }
    pub fn first_hit_ray_counted(&self,origin:Vector,ray:Vector)->R<(FirstHit,usize)>{
        if !self.first_hit||ray.iter().all(|v|{let [l,h]=v.endpoints();l<=0&&h>=0}){
            return Err("scene first-hit ray")
        }
        let mut tests=0;
        let hit=nearest_hit(&self.surfaces,&self.blockers,None,origin,ray,&mut tests)?;
        Ok((hit,tests))
    }
    /// Complete normalized receiver-domain observation; hull all
    /// intersecting leaf bounds. Useful when a ray hit is an interval.
    pub fn observe_domain(&self,surface:usize,domain:Domain)->R<I>{
        self.observe_domain_counted(surface,domain).map(|(field,_)|field)
    }
    pub fn observe_domain_counted(&self,surface:usize,domain:Domain)->R<(I,usize)>{
        if !valid_domain(domain){return Err("scene receiver domain")}
        let root=*self.roots.get(surface).ok_or("scene surface")?;
        let mut stack=vec![root];let mut result:Option<I>=None;let mut visits=0;
        while let Some(i)=stack.pop(){
            visits+=1;
            let n=self.nodes[i];
            if !(0..2).all(|a|{
                let [l,h]=n.domain[a].endpoints();let [x,y]=domain[a].endpoints();
                l<=y&&x<=h
            }){continue}
            if let Some([a,b])=n.children{stack.push(a);stack.push(b);}
            else{result=Some(match result{None=>n.field,Some(x)=>field_hull(x,n.field)?});}
        }
        Ok((result.ok_or("scene missing domain")?,visits))
    }
    /// Persistent complete angular cut, independent explicit cell
    /// acquisition reservation. Unresolved cells contribute [0, mass
    /// upper * max source field], never zero by omission. First-hit
    /// exclusivity also caps the COMPLETE integral by max source field.
    /// Retained geometry survives material edits; blocker changes clear
    /// these angular cuts (pair cuts still use selective reopening).
    pub fn angular_probe(&mut self,id:usize,budget:usize,tolerance:i128)->R<AngularReceipt>{
        let n=*self.nodes.get(id).ok_or("scene angular node")?;
        if !self.first_hit||n.children.is_some()||budget>8191||tolerance<0{
            return Err("scene angular budget or model")
        }
        let origin=self.surfaces[n.surface].patch.points(n.domain)?;
        let cut_inventory_scans=self.angular.len();
        let other=self.angular.values().map(|c|c.cells.len()).sum::<usize>()
            -self.angular.get(&id).map_or(0,|c|c.cells.len());
        let mut acquired=0;let mut hit_tests=0;let mut term_evaluations=0;
        let mut priority_entries=0;let mut domain_nodes=0;
        let copied_cells=self.angular.get(&id).map_or(0,|c|c.cells.len());
        let mut cut=if let Some(c)=self.angular.get(&id){c.clone()}else{
            if budget<5||other+5>262144{return Err("scene angular complete faces budget")}
            let wide=I::new(-SCALE,SCALE)?;let pos=I::new(0,SCALE)?;
            let mut cells=Vec::new();
            for face in 0..5{
                cells.push(angular_cell(&self.surfaces,&self.blockers,n.surface,origin,face,
                    if face==0{[wide,wide]}else{[wide,pos]},&mut hit_tests)?);
            }
            acquired=5;AngularCut{cells}
        };
        // Freeze the current source field witness during this query.
        // Refresh each retained contribution once, then replace only
        // the opened cell's endpoints. No full integral per split.
        let cap=self.roots.iter().enumerate().filter(|(j,_)|*j!=n.surface)
            .map(|(_,&j)|self.nodes[j].field.endpoints()[1]).max().unwrap_or(0);
        let contribution=|c:&AngularCell,visits:&mut usize|->R<(I,I)>{
            match c.hit{
                FirstHit::Surface{index,domain}=>{
                    let (f,v)=self.observe_domain_counted(index,domain)?;*visits+=v;
                    Ok((c.mass.mul(f)?,zero()))
                },
                FirstHit::Unresolved=>Ok((
                    I::new(0,c.mass.mul(I::exact(cap))?.endpoints()[1])?,
                    I::new(0,c.mass.endpoints()[1])?)),
                _=>Ok((zero(),zero())),
            }
        };
        let priority=|c:&AngularCell|->R<i128>{
            if split(c.uv)?.is_none(){return Ok(0)}
            Ok(match c.hit{FirstHit::Unresolved=>c.mass.endpoints()[1],
                FirstHit::Surface{..}=>width(c.mass),_=>0})
        };
        let mut terms=Vec::with_capacity(cut.cells.len());
        let mut queue=BTreeMap::new();let mut total=zero();let mut unknown_total=zero();
        for (j,c) in cut.cells.iter().enumerate(){
            let (x,u)=contribution(c,&mut domain_nodes)?;term_evaluations+=1;
            total=total.add(x)?;unknown_total=unknown_total.add(u)?;terms.push((x,u));
            let score=priority(c)?;priority_entries+=1;
            // Reverse index preserves the previous first-in-vector tie break.
            if score>0{queue.insert((score,std::cmp::Reverse(j)),j);}
        }
        let mut incoming=clip(total,0,cap)?;
        let mut unknown=unit(unknown_total)?;
        let material=self.surfaces[n.surface];
        let mut field=meet(n.field,material.emission.add(material.reflectance.mul(incoming)?)?)?;
        while width(field)>tolerance&&acquired+2<=budget&&cut.cells.len()<8191&&other+cut.cells.len()<262144{
            let Some((_,k))=queue.pop_last() else{break};
            let c=cut.cells[k];let [a,b]=split(c.uv)?.ok_or("angular split")?;
            let l=angular_cell(&self.surfaces,&self.blockers,n.surface,origin,c.face,a,&mut hit_tests)?;
            let r=angular_cell(&self.surfaces,&self.blockers,n.surface,origin,c.face,b,&mut hit_tests)?;
            let left=contribution(&l,&mut domain_nodes)?;let right=contribution(&r,&mut domain_nodes)?;
            term_evaluations+=2;
            total=endpoint_replace(total,terms[k].0,left.0.add(right.0)?)?;
            unknown_total=endpoint_replace(unknown_total,terms[k].1,left.1.add(right.1)?)?;
            let j=cut.cells.len();
            cut.cells[k]=l;cut.cells.push(r);terms[k]=left;terms.push(right);acquired+=2;
            for (idx,cell) in [(k,l),(j,r)]{
                let score=priority(&cell)?;priority_entries+=1;
                if score>0{queue.insert((score,std::cmp::Reverse(idx)),idx);}
            }
            incoming=meet(incoming,clip(total,0,cap)?)?;unknown=unit(unknown_total)?;
            field=meet(field,material.emission.add(material.reflectance.mul(incoming)?)?)?;
        }
        let active_cells=cut.cells.len();
        let (field_writes,reverse_notifications)=self.publish_field(id,field)?;self.angular.insert(id,cut);
        Ok(AngularReceipt{acquired,active_cells,unresolved_mass:unknown,incoming,field,
            hit_tests,term_evaluations,priority_entries,domain_nodes,copied_cells,cut_inventory_scans,field_writes,reverse_notifications})
    }

    /// Observe a normalized exact chart point. Boundary points take
    /// the hull over all containing leaves, not an arbitrary side.
    pub fn observe(&self,surface:usize,point:Domain)->R<I>{
        if !valid_domain(point)||point.iter().any(|&x|width(x)!=0){return Err("scene point")}
        let root=*self.roots.get(surface).ok_or("scene surface")?;
        let mut stack=vec![root];let mut result:Option<I>=None;
        while let Some(i)=stack.pop(){
            let n=self.nodes[i];
            if !(0..2).all(|a|{let [l,h]=n.domain[a].endpoints();let x=point[a].endpoints()[0];l<=x&&x<=h}){continue}
            if let Some([a,b])=n.children{stack.push(a);stack.push(b);}
            else{result=Some(match result{None=>n.field,Some(x)=>field_hull(x,n.field)?});}
        }
        result.ok_or("scene missing point")
    }
    /// Material edits change the physical witness. Re-certify the
    /// combined weighted contraction and transport old fields by a
    /// signed residual enclosure, intersected with the new prior.
    /// Preserve all source partitions and geometry terms; old best
    /// meets are discarded lazily after complete term refresh.
    pub fn edit_material(&mut self,surface:usize,emission:I,reflectance:I)->R<()>{
        let mut materials=self.surfaces.clone();
        let s=materials.get_mut(surface).ok_or("scene surface")?;
        s.emission=emission;s.reflectance=reflectance;
        let cert=Self::prior(&materials,&self.root_mass,self.first_hit)?;
        let generation=self.generation.checked_add(1).ok_or("scene generation")?;
        let old=self.surfaces[surface];
        let mut incoming=zero();
        for j in 0..materials.len(){if j!=surface{
            incoming=incoming.add(self.root_mass[&(surface,j)].mul(self.nodes[self.roots[j]].field)?)?;
        }}
        let mut defect=vec![zero();materials.len()];
        defect[surface]=emission.sub(old.emission)?.add(reflectance.sub(old.reflectance)?.mul(incoming)?)?;
        let epoch=self.field_epoch.checked_add(1).ok_or("scene field epoch")?;
        let fields=self.transport_fields(&materials,&cert,&defect)?;
        for (n,f) in self.nodes.iter_mut().zip(fields){n.field=f;}
        self.pending.extend(self.cuts.keys().copied());
        self.surfaces=materials;self.certificate=cert;self.generation=generation;self.field_epoch=epoch;Ok(())
    }

    /// Replace, remove, or append one explicit opaque blocker. Reopen
    /// only terms whose old/new projected segment boxes cannot certify
    /// clearance. Pair contraction is re-certified before publication.
    /// The scene is still restricted to declared axis-aligned blockers.
    pub fn edit_blocker(&mut self,slot:usize,replacement:Option<Surface>,pair_cells:usize)
        ->R<OrientedSceneRevisionWork>{
        if slot>self.blockers.len()||(slot==self.blockers.len()&&replacement.is_none())||
            replacement.is_some_and(|b|!valid_blocker(b))||pair_cells==0||pair_cells>4095||
            self.regions.len()*pair_cells>4_000_000{return Err("scene blocker revision")}
        if self.first_hit{if let Some(b)=replacement{blocker_patch(b)?;}}
        let old=self.blockers.get(slot).copied();
        let mut blockers=self.blockers.clone();
        match replacement{
            Some(b)=>if slot==blockers.len(){blockers.push(b)}else{blockers[slot]=b},
            None=>{blockers.remove(slot);}
        }
        if blockers.len()>4096||self.regions.len()*blockers.len()>1_000_000{
            return Err("scene blocker limits")
        }
        let affected=|r:Vector,s:Vector,w:&mut OrientedSceneRevisionWork|->R<bool>{
            let mut result=false;
            for b in [old,replacement].into_iter().flatten(){
                w.blocker_tests+=1;
                if !matches!(visibility(r,s,b)?,Visibility::Clear){result=true;}
            }
            Ok(result)
        };
        let mut work=OrientedSceneRevisionWork::default();
        let mut regions=BTreeMap::new();let mut root_mass=self.root_mass.clone();
        let mut defect=vec![zero();self.surfaces.len()];
        for (&(i,j),region) in &self.regions{
            work.pair_scan+=1;
            work.copied_occluders+=blockers.len()+region.occluders.len();
            let r=region.receiver.points(full_domain())?;
            let s=region.source.points(full_domain())?;
            let next=OrientedRegion::new(region.receiver,region.source,blockers.clone())?
                .with_occluders(region.occluders.clone());
            if affected(r,s,&mut work)?{
                let a=next.acquire(full_domain(),0,pair_cells)?;
                // Difference of two integrals of the SAME old field;
                // independent signed interval subtraction is conservative.
                let x=self.nodes[self.roots[j]].field;
                let mut d=a.mass.mul(x)?.sub(self.root_mass[&(i,j)].mul(x)?)?;
                // Insertion/removal of an opaque blocker is globally
                // monotone on the unchanged physical scene. Replacement
                // need not be monotone; retain its full signed interval.
                let [l,h]=d.endpoints();
                if old.is_none(){d=I::new(l,h.min(0))?;}
                else if replacement.is_none(){d=I::new(l.max(0),h)?;}
                defect[i]=defect[i].add(self.surfaces[i].reflectance.mul(d)?)?;
                root_mass.insert((i,j),a.mass);work.recertified_pairs+=1;
                work.kernel_cells+=a.work.cells;work.blocker_tests+=a.work.blocker_tests;
            }else{work.retained_pairs+=1;}
            regions.insert((i,j),next);
        }
        let cert=Self::prior(&self.surfaces,&root_mass,self.first_hit)?;
        work.certificate_entries=cert.entries;
        let generation=self.generation.checked_add(1).ok_or("scene generation")?;
        let epoch=self.field_epoch.checked_add(1).ok_or("scene field epoch")?;
        let fields=self.transport_fields(&self.surfaces,&cert,&defect)?;
        work.transported_nodes=fields.len();
        // Stage the complete dirty set; do not change live state on a
        // failed geometry test or failed combined contraction check.
        let mut dirty=Vec::new();
        for (&i,cut) in &self.cuts{
            let r=self.nodes[i];let rp=self.surfaces[r.surface].patch.points(r.domain)?;
            for (&j,t) in &cut.terms{
                work.term_scan+=1;
                let n=self.nodes[j];let sp=self.surfaces[n.surface].patch.points(n.domain)?;
                // Cached root mass may have been re-certified using
                // a different partition even if an individual box clears.
                if t.dirty||affected(rp,sp,&mut work)?{
                    dirty.push((i,j));
                }
            }
        }
        work.dirty_terms=dirty.len();
        for (i,j) in dirty{
            self.cuts.get_mut(&i).expect("staged cut").terms.get_mut(&j).expect("staged term").dirty=true;
        }
        for (n,f) in self.nodes.iter_mut().zip(fields){n.field=f;}
        self.blockers=blockers;self.regions=regions;self.root_mass=root_mass;
        work.angular_cells_discarded=self.angular.values().map(|c|c.cells.len()).sum();
        self.angular.clear();
        work.revision_pending_rows=self.cuts.len();self.pending.extend(self.cuts.keys().copied());
        self.certificate=cert;self.generation=generation;self.field_epoch=epoch;Ok(work)
    }
}
#[cfg(test)]
mod scene_tests{
    use super::*;
    #[test]fn reverse_source_links_and_stable_row_replay(){
        let a=OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap();
        let b=OrientedPatch::new([0,4,10],[4,0,0],[0,-4,0]).unwrap();
        let surfaces=[a,b].into_iter().map(|patch|OrientedSurface{
            patch,emission:one(),reflectance:I::ratio(1,2).unwrap()}).collect();
        let mut scene=OrientedSceneResident::new(surfaces,vec![],3,64,128).unwrap();
        scene.tighten(0,1,0).unwrap();
        assert_eq!(scene.reverse_inventory(),[1,1,0]);
        let (_,w)=scene.tighten(0,0,0).unwrap();
        assert_eq!(w.stable_row_hits,1);assert_eq!(w.copied_terms,0);
        let children=scene.refine(1).unwrap();
        assert!(scene.pending.contains(&0));
        let (_,w)=scene.tighten(0,2,0).unwrap();
        assert_eq!(w.reverse_links_removed,1);assert_eq!(w.reverse_links_added,2);
        assert_eq!(scene.reverse_inventory(),[2,2,0]);
        for j in children{assert!(scene.subscribers[&j].contains(&0));}
        scene.refine(0).unwrap();
        assert_eq!(scene.reverse_inventory(),[0,0,0]);
    }
    #[test]fn first_hit_backface_occludes_far_emitter_and_angular_cut_retains(){
        let receiver=OrientedPatch::new([0,0,0],[2,0,0],[0,2,0]).unwrap();
        let near=OrientedPatch::new([-2,-2,2],[8,0,0],[0,8,0]).unwrap();
        let far=OrientedPatch::new([0,2,4],[2,0,0],[0,-2,0]).unwrap();
        let p=[receiver,near,far];
        let surfaces=p.into_iter().enumerate().map(|(i,patch)|OrientedSurface{
            patch,emission:if i==2{one()}else{zero()},
            reflectance:I::ratio(1,2).unwrap()}).collect();
        let mut scene=OrientedSceneResident::new_first_hit(surfaces,vec![],7,64,128).unwrap();
        let hit=scene.first_hit_ray([one(),one(),zero()],[zero(),zero(),one()]).unwrap();
        assert!(matches!(hit,FirstHit::Absorbed));
        let hidden=scene.regions[&(0,2)].acquire([I::ratio(1,2).unwrap();2],0,1).unwrap();
        assert_eq!(hidden.mass,zero());
        let a=scene.angular_probe(0,5,0).unwrap();
        let b=scene.angular_probe(0,8,0).unwrap();
        assert!(b.acquired<=8&&b.active_cells>=a.active_cells);
        assert_eq!(a.term_evaluations,a.acquired);
        assert_eq!(b.term_evaluations,b.copied_cells+b.acquired);
        assert_eq!(b.priority_entries,b.term_evaluations);
        assert!(b.field.endpoints()[0]>=a.field.endpoints()[0]);
        assert!(b.field.endpoints()[1]<=a.field.endpoints()[1]);
        assert_eq!(scene.angular_probe(0,0,0).unwrap().acquired,0);
        scene.edit_material(2,zero(),I::ratio(1,2).unwrap()).unwrap();
        assert_eq!(scene.angular_probe(0,0,0).unwrap().acquired,0);
    }
    #[test]fn closed_opaque_joint_cap_is_not_legacy_pair_sum(){
        let p=OrientedPatch::new([0,0,0],[2,0,0],[0,2,0]).unwrap();
        let surfaces=[OrientedSurface{patch:p,emission:one(),reflectance:I::ratio(3,4).unwrap()};3];
        let mut m=BTreeMap::new();
        for i in 0..3{for j in 0..3{if i!=j{m.insert((i,j),one());}}}
        assert!(OrientedSceneResident::prior(&surfaces,&m,false).is_err());
        let c=OrientedSceneResident::prior(&surfaces,&m,true).unwrap();
        assert_eq!(c.weights,vec![one();3]);assert_eq!(c.q.endpoints()[1],3*SCALE/4);
    }
    #[test]fn blocker_revision_reopens_only_intersecting_terms(){
        use dashi_rtx::optical_chart::Box3;
        let patches=[
            OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap(),
            OrientedPatch::new([10,0,2],[0,0,4],[0,4,0]).unwrap(),
            OrientedPatch::new([0,4,10],[4,0,0],[0,-4,0]).unwrap()];
        let rho=I::ratio(1,4).unwrap();
        let surfaces=patches.into_iter().map(|patch|OrientedSurface{
            patch,emission:one(),reflectance:rho}).collect();
        let mut scene=OrientedSceneResident::new(surfaces,vec![],3,64,128).unwrap();
        scene.tighten(0,2,0).unwrap();
        let far=Surface{id:1,axis:0,bounds:Box3{lo:[100,100,100],hi:[100,110,110]},material:Material::Opaque};
        let work=scene.edit_blocker(0,Some(far),3).unwrap();
        assert_eq!(work.recertified_pairs,0);assert_eq!(work.dirty_terms,0);
        let crossing=Surface{id:1,axis:0,bounds:Box3{lo:[5,-1,-1],hi:[5,5,8]},material:Material::Opaque};
        let work=scene.edit_blocker(0,Some(crossing),3).unwrap();
        assert!(work.recertified_pairs>0&&work.retained_pairs>0);
        assert_eq!(work.dirty_terms,1);
        let prior=scene.field(0).unwrap();
        let (z,w)=scene.tighten(0,0,0).unwrap();assert_eq!(z,prior);assert_eq!(w.acquired,0);
        let (_,w)=scene.tighten(0,1,0).unwrap();assert_eq!(w.acquired,1);
        assert_eq!(scene.retained_terms(),2);
        let (_,w)=scene.tighten(0,0,0).unwrap();assert_eq!(w.acquired,0);
        let before=scene.field(0).unwrap();
        scene.edit_blocker(0,None,3).unwrap();
        assert!(scene.field(0).unwrap().endpoints()[0]>=before.endpoints()[0]);
        assert_eq!(scene.tighten(0,1,0).unwrap().1.acquired,1);
        let before=scene.field(0).unwrap();
        scene.edit_blocker(0,Some(crossing),3).unwrap();
        assert!(scene.field(0).unwrap().endpoints()[1]<=before.endpoints()[1]);
    }
    #[test]fn dependency_probe_shares_term_budget(){
        let a=OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap();
        let b=OrientedPatch::new([0,4,10],[4,0,0],[0,-4,0]).unwrap();
        let surfaces=[a,b].into_iter().map(|patch|OrientedSurface{
            patch,emission:one(),reflectance:I::ratio(1,2).unwrap()}).collect();
        let mut scene=OrientedSceneResident::new(surfaces,vec![],3,64,128).unwrap();
        let old=scene.field(0).unwrap();
        let (z,hint,w,_)=scene.probe_point(0,[I::ratio(1,2).unwrap();2],2,0).unwrap();
        assert!(w.acquired<=2);
        assert_eq!(w.dependency_rows,1);
        assert_eq!(hint,Some(1));
        assert!(z.endpoints()[0]>=old.endpoints()[0]&&z.endpoints()[1]<=old.endpoints()[1]);
    }
    #[test]fn weighted_admission_and_signed_emission_revision(){
        let p=OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap();
        let surfaces=[OrientedSurface{patch:p,emission:one(),reflectance:one()};3];
        let mut m=BTreeMap::new();
        for i in 0..3{for j in 0..3{if i!=j{
            let a=if i==0{I::ratio(3,4).unwrap()}else if j==0{I::ratio(1,8).unwrap()}else{zero()};
            m.insert((i,j),a);
        }}}
        let c=OrientedSceneResident::prior(&surfaces,&m,false).unwrap();
        assert!(c.q.endpoints()[1]<SCALE&&c.weights[0]!=one());
        let mut scene=OrientedSceneResident::new(vec![surfaces[0]],vec![],1,8,8).unwrap();
        let (old,_)=scene.tighten(0,0,0).unwrap();assert_eq!(old,one());
        let two=I::exact(2*SCALE);
        scene.edit_material(0,two,one()).unwrap();assert_eq!(scene.field(0).unwrap(),two);
        scene.edit_material(0,zero(),one()).unwrap();assert_eq!(scene.field(0).unwrap(),zero());
    }
    #[test]fn combined_admission_does_not_assume_unit_scene_mass(){
        let p=OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap();
        let surfaces=[OrientedSurface{patch:p,emission:one(),reflectance:one()};3];
        let mut m=BTreeMap::new();
        for i in 0..3{for j in 0..3{if i!=j{m.insert((i,j),one());}}}
        assert!(OrientedSceneResident::prior(&surfaces,&m,false).is_err());
    }
    #[test]fn three_surface_complete_cut_continues(){
        let patches=[
            OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap(),
            OrientedPatch::new([10,0,2],[0,0,4],[0,4,0]).unwrap(),
            OrientedPatch::new([0,4,10],[4,0,0],[0,-4,0]).unwrap()];
        let rho=I::ratio(1,4).unwrap();
        let surfaces=patches.into_iter().map(|patch|OrientedSurface{
            patch,emission:one(),reflectance:rho}).collect();
        let mut scene=OrientedSceneResident::new(surfaces,vec![],7,128,128).unwrap();
        assert!(scene.contraction().endpoints()[1]<SCALE);
        assert!(scene.tighten(0,1,0).is_err());
        let (first,w)=scene.tighten(0,2,0).unwrap();assert_eq!(w.acquired,2);
        let kids=scene.refine(1).unwrap();
        assert_eq!(scene.field(kids[0]).unwrap(),scene.field(1).unwrap());
        let (second,w)=scene.tighten(0,2,0).unwrap();
        assert!(w.acquired<=2);assert!(first.endpoints()[0]<=second.endpoints()[0]);
        assert!(second.endpoints()[1]<=first.endpoints()[1]);
        let (_,w)=scene.tighten(0,0,0).unwrap();assert_eq!(w.acquired,0);
        let old=scene.generation();let retained=scene.retained_terms();
        scene.edit_material(1,zero(),rho).unwrap();assert_eq!(scene.generation(),old+1);
        assert_eq!(scene.retained_terms(),retained);
        let (_,w)=scene.tighten(0,0,0).unwrap();assert_eq!(w.acquired,0);
        assert!(scene.observe(1,[I::ratio(1,2).unwrap();2]).is_ok());
    }
}

/// One calibrated spectral diffuse owner; the common mixed observer
/// consumes its energy, never promotes it to complex amplitude.
pub struct OrientedSurfaceBand{
    bin:usize,gain:I,scene:OrientedSceneResident,
}
impl OrientedSurfaceBand{
    pub fn new(bin:usize,gain:I,scene:OrientedSceneResident)->R<Self>{
        if bin>=dashi_rtx::operator_chart::Cie1931Samples::BINS||gain.endpoints()[0]<0{
            return Err("oriented band calibration")
        }
        Ok(Self{bin,gain,scene})
    }
    pub fn bin(&self)->usize{self.bin}
    pub fn scene_mut(&mut self)->&mut OrientedSceneResident{&mut self.scene}
    pub fn generation(&self)->u64{self.scene.generation()}
    pub fn observe_density(&self,surface:usize,point:Domain)->R<I>{self.scene.observe(surface,point)}
    pub fn detector_energy_q80(&self,density:I)->R<dashi_rtx::operator_chart::EnergyInterval>{
        super::bounded_material::density_energy_q80(density,self.gain)
    }
}
