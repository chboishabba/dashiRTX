//! Restricted fold normal form: selected detector bins by inverse support.
//! Integer source lattice and nonnegative uniform flux per sample, NOT a
//! full specular-path producer, continuum diffraction or a physical lens.
//! Keep both branches through the critical point; never divide by J=0.
type R<T> = Result<T, &'static str>;
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct FoldChart { radius:u64, shift:i64 }
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct FoldWork { pub predicates:u64 }
impl FoldChart {
    pub fn new(radius:u64, shift:i64)->R<Self>{
        if radius>1_000_000_000 {return Err("fold source radius")}
        Ok(Self{radius,shift})
    }
    pub fn source_count(self)->u64{2*self.radius+1}
    /// Number of integer source points with s^2+shift < edge.
    /// On |s| in [0,radius] the predicate is monotone.
    fn prefix(self,edge:i128,w:&mut FoldWork)->u64{
        let t=edge-i128::from(self.shift);
        let mut lo=0u64;let mut hi=self.radius+1;
        while lo<hi{
            let m=lo+(hi-lo)/2;w.predicates+=1;
            if i128::from(m)*i128::from(m)<t{lo=m+1}else{hi=m}
        }
        if lo==0{0}else{2*lo-1}
    }
    /// Complete half-open detector bin [left,right), both branches.
    pub fn mass(self,left:i64,right:i64)->R<(u64,FoldWork)>{
        if left>=right{return Err("fold detector bin")}
        let mut w=FoldWork::default();
        let a=self.prefix(i128::from(left),&mut w);
        let b=self.prefix(i128::from(right),&mut w);
        Ok((b-a,w))
    }
    /// If a second map g satisfies |g(s)-f(s)| <= error on the
    /// SAME finite source measure, erode/dilate the detector bin.
    /// Unlike point-Jacobian intensity, this remains valid at a fold.
    pub fn bounded_bin(self,left:i64,right:i64,error:u64)->R<([u64;2],FoldWork)>{
        if left>=right{return Err("fold detector bin")}
        let l=i128::from(left);let h=i128::from(right);let e=i128::from(error);
        let mut w=FoldWork::default();
        let upper=self.prefix(h+e,&mut w)-self.prefix(l-e,&mut w);
        let lower=if l+e>=h-e{0}else{self.prefix(h-e,&mut w)-self.prefix(l+e,&mut w)};
        Ok(([lower,upper],w))
    }
    /// Sorted contiguous detector bins: reuse adjacent prefix.
    /// Returns signed loss/gain only for changed bin masses. A detector
    /// bin scan is still charged; not a sparse discovery claim.
    pub fn delta(self,next:Self,edges:&[i64])->R<(Vec<(usize,i128)>,FoldWork)>{
        if edges.len()<2||edges.len()>1_000_001||edges.windows(2).any(|p|p[0]>=p[1]){
            return Err("fold detector edges")
        }
        let mut w=FoldWork::default();let mut patches=Vec::new();
        let mut a=self.prefix(i128::from(edges[0]),&mut w);
        let mut b=next.prefix(i128::from(edges[0]),&mut w);
        for (k,&edge) in edges[1..].iter().enumerate(){
            let x=self.prefix(i128::from(edge),&mut w);
            let y=next.prefix(i128::from(edge),&mut w);
            let d=i128::from(y-b)-i128::from(x-a);
            if d!=0{patches.push((k,d))}
            a=x;b=y;
        }
        Ok((patches,w))
    }
}
/// Continuous uniform source on [-1,1], normalized flux 1.
/// For map s^2, CDF(x)=sqrt(clamp(x,0,1)). Supply x as
/// numerator / denominator and return outward rational CDF endpoints
/// with common denominator scale. No floating root at the fold.
/// Bounded integer arithmetic: inputs <= 2^40, scale <= 2^40.
pub fn fold_cdf(n:u64,d:u64,scale:u64)->R<[u64;2]>{
    const CAP:u64=1<<40;
    if d==0||d>CAP||n>d||scale==0||scale>CAP{return Err("fold rational domain")}
    let target=u128::from(n)*u128::from(scale)*u128::from(scale);
    let mut lo=0;let mut hi=scale;
    while lo<hi{
        let m=lo+(hi-lo+1)/2;
        if u128::from(m)*u128::from(m)*u128::from(d)<=target{lo=m}else{hi=m-1}
    }
    let exact=u128::from(lo)*u128::from(lo)*u128::from(d)==target;
    Ok([lo,if exact{lo}else{lo+1}])
}
pub fn continuous_bin(left:u64,right:u64,d:u64,scale:u64)->R<[u64;2]>{
    if left>=right{return Err("continuous detector bin")}
    let a=fold_cdf(left,d,scale)?;let b=fold_cdf(right,d,scale)?;
    Ok([b[0].saturating_sub(a[1]),b[1]-a[0]])
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test] fn inverse_counts_and_critical_bin(){
        for n in 0..40{
            for shift in -4..5{
                let f=FoldChart::new(n,shift).unwrap();
                for l in -5..30{
                    let (m,_)=f.mass(l,l+3).unwrap();
                    let truth=(-(n as i64)..=n as i64).filter(|&s|l<=s*s+shift&&s*s+shift<l+3).count();
                    assert_eq!(m,truth as u64);
                }
            }
        }
        let f=FoldChart::new(100,0).unwrap();
        assert_eq!(f.mass(0,1).unwrap().0,1);
        assert_eq!(f.mass(1,2).unwrap().0,2);
        assert_eq!(f.mass(-1,10001).unwrap().0,f.source_count());
        assert_eq!(continuous_bin(0,1,16,1024).unwrap(),[256,256]);
    }
    #[test] fn perturbed_map_bound_includes_caustic(){
        let f=FoldChart::new(50,0).unwrap();
        for l in -4..200{for error in 0..=4{
            let ([lo,hi],_)=f.bounded_bin(l,l+5,error).unwrap();
            let truth=(-50i64..=50).filter(|&x|{
                let y=x*x+(x.rem_euclid(3)-1)*(error as i64);
                l<=y&&y<l+5
            }).count() as u64;
            assert!(lo<=truth&&truth<=hi);
        }}
    }
    #[test] fn signed_revision_matches_cold(){
        let a=FoldChart::new(32,0).unwrap();let b=FoldChart::new(32,4).unwrap();
        let edges:Vec<_>=(-1..=1031).collect();
        let (patches,_)=a.delta(b,&edges).unwrap();
        let mut old:Vec<_>=edges.windows(2).map(|e|i128::from(a.mass(e[0],e[1]).unwrap().0)).collect();
        assert_eq!(patches.iter().map(|p|p.1).sum::<i128>(),0);
        for (k,d) in patches{old[k]+=d}
        for (k,e) in edges.windows(2).enumerate(){assert_eq!(old[k],i128::from(b.mass(e[0],e[1]).unwrap().0))}
    }
}

/// A continuous, piecewise affine paraxial map on equally spaced
/// source intervals, each carrying one unit of incoherent flux.
/// No claim of exact Snell geometry: a physical producer must bound
/// its projection error against the actual surface and optical law.
/// Integer detector coordinates may use a common fixed denominator.
#[derive(Clone,Debug)]
pub struct HeightRayChart {
    heights:Vec<i64>,
    // y_i = base*i + gain*(h_{i+1}-h_{i-1}), clamped endpoint slopes.
    base:i64,gain:i64,projected:Vec<i128>,weights:Vec<u64>,
}
/// Retains old/new segment endpoints once, so all affected detector
/// bins may consume the same edit. Bound to this owner/edit by caller;
/// not yet a versioned cross-owner presentation packet.
#[derive(Clone,Debug,Default)]
pub struct HeightRayDelta{changed:Vec<([i128;2],[i128;2],u64)>}
impl HeightRayDelta{
    /// Old AND new support, including collapsed segments and
    /// zero-to-nonzero contributions. Edges must be validated once
    /// by the detector owner; this method checks them each call and
    /// charges that scan explicitly. Closed upper support is safe
    /// for noncollapsed segments (may reopen one extra boundary bin).
    pub fn affected_bins(&self,edges:&[i128])->R<(Vec<usize>,usize)>{
        if edges.len()<2||edges.len()>1_000_001||edges.windows(2).any(|p|p[0]>=p[1]){
            return Err("height detector partition")
        }
        Ok((self.affected_validated(edges,edges.len()-1)?,edges.len()-1))
    }
    fn affected_validated(&self,edges:&[i128],budget:usize)->R<Vec<usize>>{
        let mut ranges=Vec::new();
        for &(a,b,w) in &self.changed{
            if w==0{continue}
            for p in [a,b]{
                let lo=p[0].min(p[1]);let hi=p[0].max(p[1]);
                let start=edges.partition_point(|&v|v<=lo).saturating_sub(1);
                let end=edges.partition_point(|&v|v<=hi).min(edges.len()-1);
                if start<end{ranges.push((start,end))}
            }
        }
        // At most eight ranges for one height edit. Count the union
        // BEFORE materializing it; a rejected wide edit stays bounded.
        ranges.sort_unstable();
        let mut merged:Vec<(usize,usize)>=Vec::new();
        for (a,b) in ranges{
            if let Some(last)=merged.last_mut(){
                if a<=last.1{last.1=last.1.max(b);continue}
            }
            merged.push((a,b));
        }
        let count=merged.iter().try_fold(0usize,|n,(a,b)|
            n.checked_add(b-a).ok_or("detector support extent"))?;
        if count>budget{return Err("detector edit budget")}
        let mut out=Vec::with_capacity(count);
        for (a,b) in merged{out.extend(a..b)}
        Ok(out)
    }
    pub fn bin(&self,l:i128,h:i128,scale:u64)->R<([[u128;2];2],HeightRayWork)>{
        HeightRayChart::validate_bin(l,h,scale)?;
        let mut old=[0,0];let mut new=[0,0];
        for &(a,b,w) in &self.changed{
            let x=HeightRayChart::segment(a[0],a[1],l,h,scale);
            let y=HeightRayChart::segment(b[0],b[1],l,h,scale);
            for k in 0..2{old[k]+=x[k]*u128::from(w);new[k]+=y[k]*u128::from(w);}
        }
        Ok(([old,new],HeightRayWork{nodes:0,segments:2*self.changed.len() as u64}))
    }
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct HeightRayWork{pub nodes:u64,pub segments:u64}
impl HeightRayChart {
    pub fn new(heights:Vec<i64>,base:i64,gain:i64)->R<Self>{
        if !(2..=1_000_001).contains(&heights.len()){return Err("height ray extent")}
        let weights=vec![1;heights.len()-1];
        Self::new_weighted(heights,base,gain,weights)
    }
    /// Segment flux weights, not point intensity. Inspired by Zhou,
    /// Sun, Deng and Zhang, TVCG 2026, DOI 10.1109/TVCG.2025.3633081.
    /// The source model fit, visibility and Snell map are NOT implemented here.
    pub fn new_weighted(heights:Vec<i64>,base:i64,gain:i64,weights:Vec<u64>)->R<Self>{
        if !(2..=1_000_001).contains(&heights.len())||!(1..=1_000_000_000).contains(&base)||
            gain.unsigned_abs()>1_000_000_000||heights.iter().any(|x|x.unsigned_abs()>1_000_000_000){
            return Err("height ray chart range")
        }
        if weights.len()!=heights.len()-1||weights.iter().any(|&w|w>1_000_000_000){
            return Err("source flux weight range")
        }
        let mut s=Self{heights,base,gain,projected:vec![],weights};
        s.projected=(0..s.heights.len()).map(|j|s.node(j)).collect();
        Ok(s)
    }
    fn node(&self,j:usize)->i128{
        let a=j.saturating_sub(1);let b=(j+1).min(self.heights.len()-1);
        i128::from(self.base)*(j as i128)+i128::from(self.gain)*
            (i128::from(self.heights[b])-i128::from(self.heights[a]))
    }
    pub fn projected(&self)->&[i128]{&self.projected}
    /// Outward mass bounds in units 1/scale on a complete segment.
    /// At zero slope the segment is an atom, not a division by zero.
    fn segment(a:i128,b:i128,l:i128,h:i128,scale:u64)->[u128;2]{
        if a==b{
            let m=if l<=a&&a<h{u128::from(scale)}else{0};
            return [m,m]
        }
        let x=a.min(b);let y=a.max(b);
        let width=(y.min(h)-x.max(l)).max(0) as u128;
        let d=(y-x) as u128;
        let n=width*u128::from(scale);
        [n/d,n/d+if n%d==0{0}else{1}]
    }
    fn validate_bin(l:i128,h:i128,scale:u64)->R<()>{
        const LIM:i128=1i128<<64;
        if l>=h||l < -LIM||h>LIM||scale==0||scale>1<<40{return Err("height detector range")}
        Ok(())
    }
    pub fn mass(&self,l:i128,h:i128,scale:u64)->R<([u128;2],HeightRayWork)>{
        Self::validate_bin(l,h,scale)?;
        let mut out=[0,0];
        for (p,&w) in self.projected.windows(2).zip(&self.weights){
            let m=Self::segment(p[0],p[1],l,h,scale);
            out[0]+=m[0]*u128::from(w);out[1]+=m[1]*u128::from(w);
        }
        Ok((out,HeightRayWork{nodes:0,segments:(self.projected.len()-1) as u64}))
    }
    /// Pull a half-open detector interval back to a segment's source
    /// parameter t in [0,1]. Closed endpoints can be used for measure
    /// because single points are null, EXCEPT the collapsed map.
    /// Each endpoint gets an outward integer bracket.
    fn pull(a:i128,b:i128,l:i128,h:i128,scale:u64)->Option<[[u128;2];2]>{
        let q=u128::from(scale);
        if a==b{return if l<=a&&a<h{Some([[0,0],[q,q]])}else{None}}
        let (lo,hi,d)=if b>a{(l-a,h-a,b-a)}else{(a-h,a-l,a-b)};
        let bound=|x:i128|{
            let n=(x.clamp(0,d) as u128)*q;
            let d=d as u128;
            [n/d,n/d+if n%d==0{0}else{1}]
        };
        if hi<=0||lo>=d{return None}
        Some([bound(lo),bound(hi)])
    }
    /// Dual-plane observation of the SAME segment parameter.
    /// Inspired by Sun, Deng, Zhang arXiv:2604.00831 (2026).
    /// Uses a second gain on the same source height/flux chart.
    /// This is paired forward measurement, not their OT lens optimizer.
    pub fn joint_mass(&self,second_gain:i64,a:[i128;2],b:[i128;2],scale:u64)
        ->R<([u128;2],HeightRayWork)>{
        Self::validate_bin(a[0],a[1],scale)?;
        Self::validate_bin(b[0],b[1],scale)?;
        if second_gain.unsigned_abs()>1_000_000_000{return Err("second plane gain")}
        let node=|j:usize|{
            let l=j.saturating_sub(1);let r=(j+1).min(self.heights.len()-1);
            i128::from(self.base)*j as i128+i128::from(second_gain)*
                (i128::from(self.heights[r])-i128::from(self.heights[l]))
        };
        let mut last=node(0);let mut out=[0u128;2];
        for (j,(p,&w)) in self.projected.windows(2).zip(&self.weights).enumerate(){
            let next=node(j+1);
            if let (Some([al,ah]),Some([bl,bh]))=(
                Self::pull(p[0],p[1],a[0],a[1],scale),
                Self::pull(last,next,b[0],b[1],scale)){
                let lower=ah[0].min(bh[0]).saturating_sub(al[1].max(bl[1]));
                let upper=ah[1].min(bh[1]).saturating_sub(al[0].max(bl[0]));
                out[0]+=lower*u128::from(w);out[1]+=upper*u128::from(w);
            }
            last=next;
        }
        Ok((out,HeightRayWork{nodes:self.heights.len() as u64,segments:self.weights.len() as u64}))
    }
    /// Stage one local edit and return a reusable endpoint delta.
    /// Every dependent segment is identified by the exact stencil.
    /// Detector-side incidence and multi-owner generation binding
    /// remain external; a bin sweep is not free.
    pub fn edit_height(&mut self,j:usize,height:i64)->R<(HeightRayDelta,HeightRayWork)>{
        if j>=self.heights.len()||height.unsigned_abs()>1_000_000_000{
            return Err("height edit range")
        }
        if self.heights[j]==height{return Ok((HeightRayDelta::default(),HeightRayWork::default()))}
        let n=self.heights.len();
        let mut nodes=Vec::new();
        for k in j.saturating_sub(1)..=(j+1).min(n-1){
            if k.saturating_sub(1)==j||(k+1).min(n-1)==j{nodes.push(k)}
        }
        let mut segments=Vec::new();
        for &k in &nodes{
            if k>0{segments.push(k-1)}
            if k+1<n{segments.push(k)}
        }
        segments.sort_unstable();segments.dedup();
        let old:Vec<_>=segments.iter().map(|&k|[self.projected[k],self.projected[k+1]]).collect();
        self.heights[j]=height;
        for &k in &nodes{self.projected[k]=self.node(k)}
        let changed=segments.iter().zip(old).map(|(&k,a)|(a,[self.projected[k],self.projected[k+1]],self.weights[k])).collect();
        Ok((HeightRayDelta{changed},HeightRayWork{nodes:nodes.len() as u64,segments:segments.len() as u64}))
    }
}
#[cfg(test)]
mod height_tests{
    use super::*;
    #[test] fn weighted_joint_and_edit(){
        let mut c=HeightRayChart::new_weighted(vec![0,4,0],4,1,vec![2,5]).unwrap();
        assert_eq!(c.mass(-100,100,1024).unwrap().0,[7168,7168]);
        assert_eq!(c.joint_mass(2,[-100,100],[-100,100],1024).unwrap().0,[7168,7168]);
        let (m,_)=c.joint_mass(1,[4,5],[5,6],1024).unwrap();
        assert_eq!(m,[0,0]);
        let old=c.mass(3,5,1024).unwrap().0;
        let (d,_)=c.edit_height(1,2).unwrap();
        let ([r,a],_)=d.bin(3,5,1024).unwrap();
        assert_eq!([old[0]-r[0]+a[0],old[1]-r[1]+a[1]],c.mass(3,5,1024).unwrap().0);
    }
    #[test] fn folded_and_flat_segments_preserve_mass(){
        let c=HeightRayChart::new(vec![0,4,0,4,0],4,1).unwrap();
        let (m,_)=c.mass(-100,100,1024).unwrap();
        assert_eq!(m,[4096,4096]);
        // A collapsed segment has complete flux in exactly one bin.
        assert_eq!(HeightRayChart::segment(2,2,2,3,1024),[1024,1024]);
        assert_eq!(HeightRayChart::segment(2,2,1,2,1024),[0,0]);
    }
    #[test] fn local_height_edit_matches_cold_bin_mass(){
        let initial=vec![0,5,3,2,8,9,2,0,1];
        for j in 0..initial.len(){
            let mut c=HeightRayChart::new(initial.clone(),4,2).unwrap();
            let (old,_)=c.mass(-2,19,1024).unwrap();
            let (delta,w)=c.edit_height(j,7).unwrap();
            let ([removed,added],bw)=delta.bin(-2,19,1024).unwrap();
            let mut next=initial.clone();next[j]=7;
            let cold=HeightRayChart::new(next,4,2).unwrap();
            assert_eq!(c.projected(),cold.projected());
            assert_eq!([old[0]-removed[0]+added[0],old[1]-removed[1]+added[1]],
                cold.mass(-2,19,1024).unwrap().0);
            assert!(w.nodes<=2&&w.segments<=4&&bw.segments<=8);
            for (l,h) in [(-100,-2),(19,100)]{
                let before=HeightRayChart::new(initial.clone(),4,2).unwrap().mass(l,h,1024).unwrap().0;
                let ([removed,added],_)=delta.bin(l,h,1024).unwrap();
                assert_eq!([before[0]-removed[0]+added[0],before[1]-removed[1]+added[1]],cold.mass(l,h,1024).unwrap().0);
            }
        }
    }
}


/// Owner of a fixed, validated detector partition and the same source
/// chart. Initial construction is a dense reference acquisition, not
/// free. Edits acquire only bins intersecting old/new segment support.
/// The output is a revision-bound sparse bin receipt; CIE/pixel/frame
/// binding remains the existing presentation owner's responsibility.
#[derive(Debug)]
pub struct HeightDetector {
    chart:HeightRayChart,edges:Vec<i128>,scale:u64,
    masses:Vec<[u128;2]>,generation:u64,
}
#[derive(Debug,PartialEq,Eq)]
pub struct HeightDetectorPatch{
    pub parent:u64,pub generation:u64,
    pub changes:Vec<(usize,[u128;2])>,
    pub support_bins:usize,pub geometry:HeightRayWork,pub segment_evaluations:u64,
}
impl HeightDetector{
    pub fn new(chart:HeightRayChart,edges:Vec<i128>,scale:u64,budget:u64)->R<(Self,u64)>{
        if edges.len()<2||edges.len()>1_000_001{return Err("detector extent")}
        let work=(edges.len()-1) as u64*chart.weights.len() as u64;
        if work>budget{return Err("detector cold acquisition budget")}
        let mut masses=Vec::with_capacity(edges.len()-1);
        for p in edges.windows(2){masses.push(chart.mass(p[0],p[1],scale)?.0);}
        Ok((Self{chart,edges,scale,masses,generation:0},work))
    }
    pub fn masses(&self)->&[[u128;2]]{&self.masses}
    pub fn generation(&self)->u64{self.generation}
    /// Stage the constant-size source edit first. If bin budget or
    /// endpoint replacement fails, restore the old height before
    /// returning; no detector receipt has been published. No scene clone.
    pub fn edit(&mut self,j:usize,height:i64,budget:usize)->R<HeightDetectorPatch>{
        let old_height=*self.chart.heights.get(j).ok_or("detector height index")?;
        let parent=self.generation;
        let generation=if old_height==height{parent}
            else{parent.checked_add(1).ok_or("detector epoch")?};
        let (delta,geometry)=self.chart.edit_height(j,height)?;
        let stage=(||->R<HeightDetectorPatch>{
            let dirty=delta.affected_validated(&self.edges,budget)?;
            let mut changes=Vec::new();let mut segment_evaluations=0;
            for &i in &dirty{
                let ([removed,added],w)=delta.bin(self.edges[i],self.edges[i+1],self.scale)?;
                segment_evaluations+=w.segments;
                let mut v=[0;2];
                for k in 0..2{
                    v[k]=self.masses[i][k].checked_sub(removed[k])
                        .and_then(|x|x.checked_add(added[k])).ok_or("detector endpoint replacement")?;
                }
                if v[0]>v[1]{return Err("detector inverted interval")}
                if v!=self.masses[i]{changes.push((i,v));}
            }
            Ok(HeightDetectorPatch{parent,generation,changes,support_bins:dirty.len(),geometry,segment_evaluations})
        })();
        match stage{
            Ok(p)=>{for &(i,v) in &p.changes{self.masses[i]=v;}self.generation=generation;Ok(p)},
            Err(e)=>{self.chart.edit_height(j,old_height).expect("valid original height");Err(e)}
        }
    }
}
#[cfg(test)]
mod detector_tests{
    use super::*;
    #[test]fn weighted_resident_matches_cold_and_refusal_rolls_back(){
        let h=vec![0,4,0,6,1];let w=vec![2,5,0,8];
        let edges:Vec<i128>=(-20..=40).collect();
        let c=HeightRayChart::new_weighted(h.clone(),4,2,w.clone()).unwrap();
        let (mut d,_)=HeightDetector::new(c,edges.clone(),1024,10000).unwrap();
        let before=d.masses().to_vec();
        assert!(d.edit(1,8,0).is_err());
        assert_eq!(d.generation(),0);assert_eq!(d.masses(),before.as_slice());
        let patch=d.edit(1,8,60).unwrap();assert_eq!((patch.parent,patch.generation),(0,1));
        let mut next=h;next[1]=8;
        let c=HeightRayChart::new_weighted(next,4,2,w).unwrap();
        let (cold,_)=HeightDetector::new(c,edges,1024,10000).unwrap();
        assert_eq!(d.masses(),cold.masses());
        let mut replay=before;
        for (i,v) in patch.changes{replay[i]=v;}
        assert_eq!(replay.as_slice(),cold.masses());
    }
}
