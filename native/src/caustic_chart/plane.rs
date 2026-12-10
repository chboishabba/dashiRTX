//! Two-dimensional continuation of the original bounded caustic owner.
//! Classical planar Snell/Fresnel, source-domain triangle integration.
//! A smooth-wave sample is a proposal; only its quantized planar mesh
//! has the geometric enclosure below. No wave/continuum certification.
use super::{R,SNELL_Q,sqrt_bracket,ceil_div,reflect_bounds};
use crate::coarse_flow::DispersiveSurface;
use std::collections::{BTreeMap,BTreeSet};
type Point=[i128;2];
type Triangle=[Point;3];
mod clip;
mod region;
pub mod batch;
pub mod camera;
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum IntegrationMethod{CheckedClip,Dyadic}

/// Conditional interpolation witness for an underlying C² periodic
/// height graph. Caller must establish the bounds for the SAME nodal
/// samples and physical time, including phase/rounding error. This
/// does not certify the floating DispersiveSurface producer.
#[derive(Clone,Copy,Debug)]
pub struct SmoothError{owner:u64,generation:u64,dx:i64,depth:i64,map:i128,trans:u128}
impl SmoothError{
    /// Lengths in mesh integer units; hessian_q is an upper bound
    /// on ||D²h|| in inverse length units times Q20. Slope_q bounds
    /// the global smooth gradient norm times Q20, strictly below one.
    fn conditional(owner:u64,generation:u64,dx:i64,depth:i64,height_bound:u64,hessian_q:u64,
        nodal_error:u64,slope_q:u64)->R<Self>{
        if !(1..=1_000_000).contains(&dx)||!(1..=1_000_000).contains(&depth)||
            height_bound>=depth as u64||hessian_q>1_000_000_000||
            nodal_error>1_000_000||u128::from(slope_q)>=SNELL_Q{
            return Err("conditional smooth regime")
        }
        let d=i128::from(dx);let q=SNELL_Q as i128;let l=i128::from(hessian_q);
        let eh=ceil_div(l*d*d,q)+i128::from(nodal_error);
        let eg=2*d*l+ceil_div(3*i128::from(nodal_error)*q,d);
        // Slope map p -> s(p) is nonexpansive for 0<eta<1:
        // s radial tan(theta-asin(eta sin theta)), theta=atan |p|.
        // The planar slope norm <= sqrt(1/2) and smooth slope <1.
        let map=eh+ceil_div((i128::from(depth)+i128::from(height_bound))*eg,q);
        // Conservative Fresnel power Lipschitz bound 12 on |p|<=1,
        // derived from denominators >= cos(theta) >= 1/sqrt(2).
        let trans=(12*eg).min(q) as u128;
        Ok(Self{owner,generation,dx,depth,map,trans})
    }
    pub fn map_radius(self)->i128{self.map}
    pub fn transmission_radius(self)->u128{self.trans}
    fn expand(self,mut f:Facet,projection_scale:i128)->Facet{
        f.e+=self.map*projection_scale;
        f.t=[f.t[0].saturating_sub(self.trans),(f.t[1]+self.trans).min(SNELL_Q)];f
    }
}

#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Facet{p:Triangle,e:i128,t:[u128;2]}
fn vertices(n:usize,id:usize)->[[usize;2];3]{
    let x=(id/2)%n;let y=(id/2)/n;
    if id%2==0{[[x,y],[x+1,y],[x,y+1]]}
    else{[[x+1,y+1],[x,y+1],[x+1,y]]}
}
impl Facet{
    fn new(n:usize,id:usize,dx:i64,depth:i64,heights:&[i64],a:i64,b:i64,projection_scale:i128)->R<Self>{
        if a<=0||a>=b||b>16{return Err("plane indices")}
        let v=vertices(n,id);
        let h=v.map(|[x,y]|heights[(y%n)*n+x%n]);
        if h.iter().any(|z|z.unsigned_abs()>(dx/4) as u64||
            z.unsigned_abs()>(depth/10) as u64){return Err("plane slope regime")}
        let sign=if id%2==0{1}else{-1};
        let g=[i128::from(sign*(h[1]-h[0])),i128::from(sign*(h[2]-h[0]))];
        let (d,a,b)=(i128::from(dx),i128::from(a),i128::from(b));let q=SNELL_Q as i128;
        let gg=g[0]*g[0]+g[1]*g[1];
        let rad=(b*b*d*d+(b*b-a*a)*gg) as u128;
        let [rl,rh]=sqrt_bracket(rad*SNELL_Q*SNELL_Q).map(|x|x as i128);
        let mut p=[[0;2];3];let mut e=0;
        for j in 0..3{for k in 0..2{
            let num=|r|i128::from(depth+h[j])*g[k]*(r-a*d*q)*projection_scale;
            let den=|r|d*r+a*gg*q;
            let lo=num(rl).div_euclid(den(rl)).min(num(rh).div_euclid(den(rh)));
            let hi=ceil_div(num(rl),den(rl)).max(ceil_div(num(rh),den(rh)));
            p[j][k]=v[j][k] as i128*d*projection_scale+lo;e=e.max(hi-lo);
        }}
        let s=reflect_bounds([a*d*q-rh,a*d*q-rl],[a*d*q+rl,a*d*q+rh]);
        let r=reflect_bounds([b*b*d*q-a*rh,b*b*d*q-a*rl],
            [b*b*d*q+a*rl,b*b*d*q+a*rh]);
        let t=[SNELL_Q-(s[1]+r[1]+1)/2,SNELL_Q-(s[0]+r[0])/2];
        Ok(Self{p,e,t})
    }
    /// Coordinates in the detector owner's projection subunits.
    /// Divide by PlaneDetector::projection_scale() for world units.
    pub fn projected(&self)->(Triangle,i128){(self.p,self.e)}
    fn support(&self,edges:&[i128],axis:usize)->(usize,usize){
        let lo=self.p.iter().map(|v|v[axis]).min().unwrap()-self.e;
        let hi=self.p.iter().map(|v|v[axis]).max().unwrap()+self.e;
        (edges.partition_point(|&v|v<=lo).saturating_sub(1),
         edges.partition_point(|&v|v<=hi).min(edges.len()-1))
    }
    /// Split the source triangle into four equal-area subtriangles.
    /// Each child inherits the SAME affine map and uniform source
    /// measure. Terminal ambiguous area contributes only to upper.
    /// No divide by projected determinant, including collapsed maps.
    fn mass(&self,rect:[[i128;2];2],depth:u8,work:&mut usize,budget:usize)->R<[u128;2]>{
        let s=1i128<<depth;
        let q=self.p.map(|v|v.map(|x|x*s));
        let rect=rect.map(|v|v.map(|x|x*s));let e=self.e*s;
        let mut stack=vec![(q,depth)];let mut out=[0u128;2];
        while let Some((p,left))=stack.pop(){
            *work=work.checked_add(1).ok_or("plane work range")?;
            if *work>budget{return Err("plane subdivision budget")}
            let mut inside=true;let mut outside=false;
            for k in 0..2{
                let l=p.iter().map(|v|v[k]).min().unwrap();
                let h=p.iter().map(|v|v[k]).max().unwrap();
                let low=l-e;let high=h+e;let [a,b]=rect[k];
                // Equality at a nonconstant affine extreme is a
                // zero-source-area set, even with bounded map error.
                if high<a||(high==a&&l<h)||low>=b{outside=true;break}
                inside &= low>=a&&(high<b||(high==b&&l<h));
            }
            if outside{continue}
            let weight=1u128<<(2*left);
            if inside{out[0]+=weight;out[1]+=weight;continue}
            if left==0{out[1]+=1;continue}
            let mid=|a:Point,b:Point|[(a[0]+b[0])/2,(a[1]+b[1])/2];
            let [a,b,c]=p;let ab=mid(a,b);let bc=mid(b,c);let ca=mid(c,a);
            for child in [[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]]{
                stack.push((child,left-1));
            }
        }
        Ok([out[0]*self.t[0],out[1]*self.t[1]])
    }
}
#[derive(Clone,Debug,Default,PartialEq,Eq)]
pub struct PlaneWork{
    pub mode_terms:usize,pub samples:usize,pub facets:usize,pub incidences:usize,
    pub subdivision_nodes:usize,pub touched_bins:usize,
    pub facet_candidates:usize,pub retained_term_reads:usize,pub retained_terms:usize,
    pub root_guards:usize,pub clip_attempts:usize,pub clip_steps:usize,pub clip_fallbacks:usize,
    pub region_nodes:usize,pub region_refreshes:usize,
}
#[derive(Clone,Debug)]
pub struct PlanePatch{
    pub owner:u64,pub parent:u64,pub generation:u64,
    pub changes:Vec<(usize,[u128;2])>,pub work:PlaneWork,
    // Complete old/new conservative support of changed optical facets.
    // Private producer-owned; selected consumers do not trust caller masks.
    support:Vec<([[i128;2];2],[[i128;2];2])>,
}
/// Same owner/immediate-predecessor discipline as WaterDetector and
/// Frame. One fixed detector, one physical mode owner. All semantic
/// refusals are staged before time, facets or bins change.
#[derive(Debug)]
pub struct PlaneDetector{
    surface:DispersiveSurface,time:f64,heights:Vec<i64>,facets:Vec<Facet>,
    x:Vec<i128>,y:Vec<i128>,a:i64,b:i64,depth:u8,masses:Vec<[u128;2]>,
    owner:u64,generation:u64,last:Option<PlanePatch>,
    terms:Vec<Vec<(usize,[u128;2])>>,term_count:usize,method:IntegrationMethod,
    regions:region::Tree,projection_scale:i128,
}
impl PlaneDetector{
    fn partition(e:&[i128])->bool{
        (2..=2049).contains(&e.len())&&e.iter().all(|v|v.abs_diff(0)<=1_000_000_000_000)&&
            e.windows(2).all(|w|w[0]<w[1])
    }
    pub fn projection_scale(&self)->i128{self.projection_scale}
    pub fn denominator(&self)->u128{SNELL_Q*(1u128<<(2*self.depth))}
    pub fn masses(&self)->&[[u128;2]]{&self.masses}
    pub fn facets(&self)->&[Facet]{&self.facets}
    pub fn generation(&self)->u64{self.generation}
    pub fn time(&self)->f64{self.time}
    pub fn term_count(&self)->usize{self.term_count}
    fn integrate(&self,f:Facet,rect:[[i128;2];2],work:&mut PlaneWork,budget:usize)->R<[u128;2]>{
        let scale=1u128<<(2*self.depth);
        if self.method==IntegrationMethod::CheckedClip{
            work.root_guards+=1;
            if work.root_guards+work.clip_steps+work.subdivision_nodes>budget{return Err("plane integration budget")}
            let mut inside=true;
            for k in 0..2{
                let l=f.p.iter().map(|v|v[k]).min().unwrap();
                let h=f.p.iter().map(|v|v[k]).max().unwrap();
                let [a,b]=rect[k];let low=l-f.e;let high=h+f.e;
                if high<a||(high==a&&l<h)||low>=b{return Ok([0,0])}
                inside &= low>=a&&(high<b||(high==b&&l<h));
            }
            if inside{return Ok([scale*f.t[0],scale*f.t[1]])}
            work.clip_attempts+=1;
            let mut spent=0;
            let bound=clip::bounds(f.p,f.e,rect,scale,&mut spent);
            work.clip_steps+=spent;
            if work.root_guards+work.clip_steps+work.subdivision_nodes>budget{return Err("plane clip budget")}
            if let Some([lo,hi])=bound{return Ok([lo*f.t[0],hi*f.t[1]])}
            work.clip_fallbacks+=1;
        }
        let left=budget.checked_sub(work.root_guards+work.clip_steps).ok_or("plane integration budget")?;
        f.mass(rect,self.depth,&mut work.subdivision_nodes,left)
    }
    fn visit(&self,f:Facet,work:&mut PlaneWork,budget:usize,
        mut consume:impl FnMut(usize,[u128;2])->R<()>)->R<()>{
        if self.x.is_empty(){return Ok(())}
        let (x0,x1)=f.support(&self.x,0);let(y0,y1)=f.support(&self.y,1);
        for y in y0..y1{for x in x0..x1{
            work.incidences+=1;
            let v=self.integrate(f,[[self.x[x],self.x[x+1]],[self.y[y],self.y[y+1]]],work,budget)?;
            consume(y*(self.x.len()-1)+x,v)?;
        }}
        Ok(())
    }
    pub fn new(surface:DispersiveSurface,time:f64,x:Vec<i128>,y:Vec<i128>,
        a:i64,b:i64,depth:u8,budget:usize)->R<(Self,PlaneWork)>{
        Self::new_with_method(surface,time,x,y,a,b,depth,budget,IntegrationMethod::CheckedClip)
    }
    pub fn new_with_method(surface:DispersiveSurface,time:f64,x:Vec<i128>,y:Vec<i128>,
        a:i64,b:i64,depth:u8,budget:usize,method:IntegrationMethod)->R<(Self,PlaneWork)>{
        if !Self::partition(&x)||!Self::partition(&y)||
            (x.len()-1)*(y.len()-1)>1_000_000{return Err("plane detector extent")}
        Self::build(surface,time,x,y,a,b,depth,budget,method,1)
    }
    /// Construct the retained world/source hierarchy without acquiring
    /// any dense detector bins. Selected observations use observe_rect.
    /// Physical mode sampling and facet construction remain dense.
    pub fn new_selected(surface:DispersiveSurface,time:f64,a:i64,b:i64,depth:u8,budget:usize)
        ->R<(Self,PlaneWork)>{
        Self::new_selected_precise(surface,time,a,b,depth,budget,1)
    }
    /// Refine only projected arithmetic, not the physical surface mesh.
    /// The projection scale is immutable for a retained owner; all
    /// public detector rectangles remain in original world units.
    pub fn new_selected_precise(surface:DispersiveSurface,time:f64,a:i64,b:i64,depth:u8,budget:usize,projection_scale:i128)
        ->R<(Self,PlaneWork)>{
        Self::build(surface,time,vec![],vec![],a,b,depth,budget,IntegrationMethod::CheckedClip,projection_scale)
    }
    fn build(surface:DispersiveSurface,time:f64,x:Vec<i128>,y:Vec<i128>,
        a:i64,b:i64,depth:u8,budget:usize,method:IntegrationMethod,projection_scale:i128)->R<(Self,PlaneWork)>{
        if depth>10||!(1..=1024).contains(&projection_scale){return Err("plane integration precision")}
        let x:Vec<_>=x.into_iter().map(|v|v*projection_scale).collect();
        let y:Vec<_>=y.into_iter().map(|v|v*projection_scale).collect();
        let(n,dx,h)=surface.extent();let count=2*n*n;
        if count>budget{return Err("plane facet budget")}
        let (heights,terms)=surface.sample(time)?;
        let facets=(0..count).map(|id|Facet::new(n,id,dx,h,&heights,a,b,projection_scale)).collect::<R<Vec<_>>>()?;
        let owner=crate::NEXT_OWNER.fetch_update(std::sync::atomic::Ordering::Relaxed,
            std::sync::atomic::Ordering::Relaxed,|v|v.checked_add(1)).map_err(|_|"plane owner")?;
        let regions=region::Tree::new(n,&facets);
        let mut d=Self{surface,time,heights,facets,x,y,a,b,depth,masses:vec![],
            owner,generation:0,last:None,terms:Vec::with_capacity(count),term_count:0,method,regions,projection_scale};
        let mut work=PlaneWork{mode_terms:terms,samples:n*n,facets:count,facet_candidates:count,region_refreshes:d.regions.nodes.len(),..PlaneWork::default()};
        let mut masses=vec![[0u128;2];d.x.len().saturating_sub(1)*d.y.len().saturating_sub(1)];
        for &f in &d.facets{
            let mut row=Vec::new();
            d.visit(f,&mut work,budget,|i,v|{
                if v[1]!=0{row.push((i,v));for k in 0..2{masses[i][k]+=v[k];}}Ok(())
            })?;
            d.term_count+=row.len();
            if d.term_count>2_000_000{return Err("plane retained term cap")}
            d.terms.push(row);
        }
        work.retained_terms=d.term_count;d.masses=masses;Ok((d,work))
    }
    /// Selected detector demand, not a dense bin rebuild. Region hulls
    /// are complete source covers; wholly contained regions consume
    /// their summed flux and excluded regions do not open children.
    /// new_selected avoids dense bin construction; new retains bin rows.
    pub fn observe_rect(&self,rect:[[i128;2];2],budget:usize)->R<([u128;2],PlaneWork)>{
        self.pull(rect,None,budget)
    }
    /// Bind supplied analytic evidence to this exact retained world revision.
    /// Bounds remain conditional, NOT verified properties of the floating
    /// mode generator. Old tokens are rejected even on a static revision.
    pub fn conditional_smooth_error(&self,height_bound:u64,hessian_q:u64,
        nodal_error:u64,slope_q:u64)->R<SmoothError>{
        let (_,dx,depth)=self.surface.extent();
        SmoothError::conditional(self.owner,self.generation,dx,depth,
            height_bound,hessian_q,nodal_error,slope_q)
    }
    /// Conditional smooth source query. Evidence must apply to every
    /// facet and the same time/length units. No implicit promotion of
    /// rounded modal samples to a certified smooth physical solution.
    pub fn observe_smooth_rect(&self,rect:[[i128;2];2],error:SmoothError,budget:usize)
        ->R<([u128;2],PlaneWork)>{
        let (_,dx,depth)=self.surface.extent();
        if error.owner!=self.owner||error.generation!=self.generation||error.dx!=dx||error.depth!=depth{
            return Err("smooth chart or revision mismatch")
        }
        self.pull(rect,Some(error),budget)
    }
    fn pull(&self,rect:[[i128;2];2],error:Option<SmoothError>,budget:usize)
        ->R<([u128;2],PlaneWork)>{
        if rect.iter().any(|r|!Self::partition(r)){return Err("plane pull rectangle")}
        let rect=rect.map(|r|r.map(|v|v*self.projection_scale));
        let scale=1u128<<(2*self.depth);
        let mut work=PlaneWork::default();let mut out=[0;2];
        let mut stack=vec![self.regions.root];
        while let Some(id)=stack.pop(){
            work.region_nodes+=1;
            if work.region_nodes+work.root_guards+work.clip_steps+work.subdivision_nodes>budget{
                return Err("plane pull budget")
            }
            let node=&self.regions.nodes[id];
            let sum=if let Some(e)=error{node.sum.expanded(e.map*self.projection_scale,e.trans)}else{node.sum};
            if sum.outside(rect){continue}
            if sum.inside(rect){
                for k in 0..2{out[k]+=scale*sum.t[k];}continue
            }
            if let Some(i)=node.cell{
                for j in [2*i,2*i+1]{
                    work.facets+=1;
                    let f=if let Some(e)=error{e.expand(self.facets[j],self.projection_scale)}else{self.facets[j]};
                    let left=budget-work.region_nodes;
                    let v=self.integrate(f,rect,&mut work,left)?;
                    for k in 0..2{out[k]+=v[k];}
                }
            }else{stack.extend(node.children.iter().copied());}
        }
        Ok((out,work))
    }
    pub fn advance(&mut self,time:f64,budget:usize)->R<PlanePatch>{
        if time<self.time{return Err("plane time order")}
        let next=self.generation.checked_add(1).ok_or("plane generation")?;
        // Time-addressable deterministic model and immutable physical
        // parameters: exact same address needs no sample or facet scan.
        if time==self.time{
            let patch=PlanePatch{owner:self.owner,parent:self.generation,generation:next,
                changes:vec![],work:PlaneWork{retained_terms:self.term_count,..PlaneWork::default()},support:vec![]};
            self.generation=next;self.last=Some(patch.clone());return Ok(patch)
        }
        let (n,dx,h)=self.surface.extent();
        let (heights,terms)=self.surface.sample(time)?;
        let mut dirty=BTreeSet::new();
        for j in 0..heights.len(){if heights[j]!=self.heights[j]{
            let (x,y)=(j%n,j/n);
            for yy in [y,(y+n-1)%n]{for xx in [x,(x+n-1)%n]{
                // Conservative complete incident-square cover.
                dirty.insert(2*(yy*n+xx));dirty.insert(2*(yy*n+xx)+1);
            }}
        }}
        if dirty.len()>budget{return Err("plane facet budget")}
        let mut work=PlaneWork{mode_terms:terms,samples:n*n,facet_candidates:dirty.len(),..PlaneWork::default()};
        let mut term_count=self.term_count;
        let mut totals:BTreeMap<usize,[[u128;2];2]>=BTreeMap::new();
        let mut edits=Vec::new();
        for id in dirty{
            let f=Facet::new(n,id,dx,h,&heights,self.a,self.b,self.projection_scale)?;
            if f==self.facets[id]{continue}
            work.facets+=1;
            let mut row=Vec::new();
            work.retained_term_reads+=self.terms[id].len();
            if work.retained_term_reads>budget{return Err("plane retained read budget")}
            for &(i,v) in &self.terms[id]{let a=totals.entry(i).or_default();
                for k in 0..2{a[0][k]+=v[k];}}
            self.visit(f,&mut work,budget,|i,v|{
                if v[1]!=0{row.push((i,v));let a=totals.entry(i).or_default();
                    for k in 0..2{a[1][k]+=v[k];}}Ok(())
            })?;
            term_count=term_count-self.terms[id].len()+row.len();
            if term_count>2_000_000{return Err("plane retained term cap")}
            edits.push((id,f,row));
        }
        work.touched_bins=totals.len();
        let mut changes=Vec::new();
        for (i,[a,b]) in totals{
            let mut v=[0;2];
            for k in 0..2{v[k]=self.masses[i][k].checked_sub(a[k])
                .and_then(|x|x.checked_add(b[k])).ok_or("plane endpoint replacement")?;}
            if v[0]>v[1]{return Err("plane enclosure")}
            if v!=self.masses[i]{changes.push((i,v));}
        }
        let (regions,visits)=self.regions.affected(edits.iter().map(|v|v.0),budget)?;
        work.region_nodes=visits;work.region_refreshes=regions.len();
        let hull=|f:Facet|std::array::from_fn(|k|{
            [(f.p.iter().map(|v|v[k]).min().unwrap()-f.e).div_euclid(self.projection_scale),
             ceil_div(f.p.iter().map(|v|v[k]).max().unwrap()+f.e,self.projection_scale)]
        });
        let support=edits.iter().map(|(i,f,_)|(hull(self.facets[*i]),hull(*f))).collect();
        for (i,f,row) in edits{self.facets[i]=f;self.terms[i]=row;}
        self.regions.refresh(regions,&self.facets);
        self.term_count=term_count;work.retained_terms=term_count;
        for &(i,v) in &changes{self.masses[i]=v;}
        let patch=PlanePatch{owner:self.owner,parent:self.generation,generation:next,changes,work,support};
        self.heights=heights;self.time=time;self.generation=next;self.last=Some(patch.clone());
        Ok(patch)
    }
}
pub struct PlaneView{owner:u64,generation:u64,masses:Vec<[u128;2]>}
impl PlaneView{
    pub fn checkpoint(d:&PlaneDetector)->Self{
        Self{owner:d.owner,generation:d.generation,masses:d.masses.clone()}
    }
    pub fn masses(&self)->&[[u128;2]]{&self.masses}
    pub fn apply(&mut self,d:&PlaneDetector)->R<usize>{
        let p=d.last.as_ref().ok_or("plane patch absent")?;
        if p.owner!=self.owner||p.parent!=self.generation||
            self.generation.checked_add(1)!=Some(p.generation)||p.generation!=d.generation{
            return Err("plane checkpoint required")
        }
        for &(i,v) in &p.changes{self.masses[i]=v;}
        self.generation=p.generation;Ok(p.changes.len())
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    use crate::coarse_flow::SurfaceMode;
    #[test]fn complete_source_triangle_even_if_collapsed(){
        let f=Facet{p:[[1,1];3],e:0,t:[SNELL_Q;2]};let mut w=0;
        assert_eq!(f.mass([[1,2],[1,2]],4,&mut w,100).unwrap(),[256*SNELL_Q;2]);
        assert_eq!(f.mass([[0,1],[1,2]],4,&mut w,100).unwrap(),[0,0]);
    }
    #[test]fn warm_cold_and_refusal(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let e:Vec<i128>=(-8..=18).map(|i|i*2000).collect();
        let (mut d,_)=PlaneDetector::new(s.clone(),0.,e.clone(),e.clone(),3,4,4,10_000_000).unwrap();
        let mut v=PlaneView::checkpoint(&d);
        assert!(d.advance(0.01,0).is_err());assert_eq!(d.generation(),0);
        assert_eq!(d.masses(),v.masses());
        d.advance(0.01,10_000_000).unwrap();v.apply(&d).unwrap();
        let (cold,_)=PlaneDetector::new(s,0.01,e.clone(),e,3,4,4,10_000_000).unwrap();
        assert_eq!(v.masses(),cold.masses());assert!(v.apply(&d).is_err());
        let p=d.advance(0.01,0).unwrap();assert!(p.changes.is_empty());assert_eq!(p.work.samples,0);
        assert_eq!(v.apply(&d).unwrap(),0);
    }
}

#[cfg(test)]
mod clip_comparison_tests{
    use super::*;
    use crate::coarse_flow::SurfaceMode;
    #[test]fn tighter_than_dyadic_on_same_geometry(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let e:Vec<i128>=(-8..=18).map(|i|i*2000).collect();
        let (a,_)=PlaneDetector::new(s.clone(),0.,e.clone(),e.clone(),3,4,5,10_000_000).unwrap();
        let (b,_)=PlaneDetector::new_with_method(s,0.,e.clone(),e,3,4,5,10_000_000,IntegrationMethod::Dyadic).unwrap();
        for (x,y) in a.masses().iter().zip(b.masses()){assert!(y[0]<=x[0]&&x[1]<=y[1]);}
    }
}

#[cfg(test)]
mod region_pull_tests{
    use super::*;
    use crate::coarse_flow::SurfaceMode;
    #[test]fn region_query_and_revision(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let e:Vec<i128>=(-8..=18).map(|i|i*2000).collect();
        let (mut selected,setup)=PlaneDetector::new_selected(s.clone(),0.,3,4,5,10000).unwrap();
        assert!(selected.masses().is_empty());assert_eq!(setup.incidences,0);assert_eq!(setup.clip_steps,0);
        let (mut d,_)=PlaneDetector::new(s,0.,e.clone(),e.clone(),3,4,5,10_000_000).unwrap();
        for t in [0.,0.01]{
            let p=selected.advance(t,10_000_000).unwrap();assert_eq!(p.work.incidences,0);
            d.advance(t,10_000_000).unwrap();
            let rect=[[e[5],e[6]],[e[6],e[7]]];
            let (v,_)=d.observe_rect(rect,100000).unwrap();
            assert_eq!(v,d.masses()[6*(e.len()-1)+5]);
            assert_eq!(v,selected.observe_rect(rect,100000).unwrap().0);
            let (_,w)=d.observe_rect([[-100000,100000],[-100000,100000]],10).unwrap();
            assert_eq!(w.region_nodes,1);assert_eq!(w.facets,0);
            assert!(d.observe_rect(rect,0).is_err());
            let err=d.conditional_smooth_error(400,2,1,100000).unwrap();
            assert!(selected.observe_smooth_rect(rect,err,100000).is_err());
            let (u,_)=d.observe_smooth_rect(rect,err,100000).unwrap();
            assert!(u[0]<=v[0]&&v[1]<=u[1]);
            d.advance(t,0).unwrap();
            assert!(d.observe_smooth_rect(rect,err,100000).is_err());
        }
    }
}

#[cfg(test)]
mod projection_precision_tests{
    use super::*;
    use crate::coarse_flow::{DispersiveSurface,SurfaceMode};
    #[test]fn finer_projection_keeps_world_coordinates_and_zero_replay(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let (a,_)=PlaneDetector::new_selected(s.clone(),0.,3,4,8,100000).unwrap();
        let (mut b,_)=PlaneDetector::new_selected_precise(s,0.,3,4,8,100000,64).unwrap();
        assert_eq!(b.projection_scale(),64);
        for (f,g) in a.facets().iter().zip(b.facets()){
            assert_eq!(f.t,g.t);
            for j in 0..3{for k in 0..2{
                assert!(f.p[j][k]*64<=g.p[j][k]);
                assert!(g.p[j][k]<=64*(f.p[j][k]+f.e));
            }}
        }
        let rect=[[-100000,100000],[-100000,100000]];
        assert_eq!(a.observe_rect(rect,1000).unwrap().0,b.observe_rect(rect,1000).unwrap().0);
        assert!(b.advance(0.,0).unwrap().support.is_empty());
    }
}
