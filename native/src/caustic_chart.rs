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
    base:i64,gain:i64,projected:Vec<i128>,
}
/// Retains old/new segment endpoints once, so all affected detector
/// bins may consume the same edit. Bound to this owner/edit by caller;
/// not yet a versioned cross-owner presentation packet.
#[derive(Clone,Debug,Default)]
pub struct HeightRayDelta{changed:Vec<([i128;2],[i128;2])>}
impl HeightRayDelta{
    pub fn bin(&self,l:i128,h:i128,scale:u64)->R<([[u128;2];2],HeightRayWork)>{
        HeightRayChart::validate_bin(l,h,scale)?;
        let mut old=[0,0];let mut new=[0,0];
        for &(a,b) in &self.changed{
            let x=HeightRayChart::segment(a[0],a[1],l,h,scale);
            let y=HeightRayChart::segment(b[0],b[1],l,h,scale);
            for k in 0..2{old[k]+=x[k];new[k]+=y[k];}
        }
        Ok(([old,new],HeightRayWork{nodes:0,segments:2*self.changed.len() as u64}))
    }
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct HeightRayWork{pub nodes:u64,pub segments:u64}
impl HeightRayChart {
    pub fn new(heights:Vec<i64>,base:i64,gain:i64)->R<Self>{
        if !(2..=1_000_001).contains(&heights.len())||!(1..=1_000_000_000).contains(&base)||
            gain.unsigned_abs()>1_000_000_000||heights.iter().any(|x|x.unsigned_abs()>1_000_000_000){
            return Err("height ray chart range")
        }
        let mut s=Self{heights,base,gain,projected:vec![]};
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
        for p in self.projected.windows(2){
            let m=Self::segment(p[0],p[1],l,h,scale);
            out[0]+=m[0];out[1]+=m[1];
        }
        Ok((out,HeightRayWork{nodes:0,segments:(self.projected.len()-1) as u64}))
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
        let changed=segments.iter().zip(old).map(|(&k,a)|(a,[self.projected[k],self.projected[k+1]])).collect();
        Ok((HeightRayDelta{changed},HeightRayWork{nodes:nodes.len() as u64,segments:segments.len() as u64}))
    }
}
#[cfg(test)]
mod height_tests{
    use super::*;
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
