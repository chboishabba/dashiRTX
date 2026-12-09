//! Scalar angular spectrum on a sampled periodic transverse plane.
//! Classical Helmholtz/angular-spectrum propagation (Goodman, Introduction
//! to Fourier Optics); not a full-vector Maxwell or arbitrary-scene solver.
//! Geometry supplies distance and sample pitch; no pairwise path enumeration.
//! Periodic wrap, bandlimit, material approximation and rounding must be
//! admitted independently before a physical observer can accept the result.
use std::f64::consts::TAU;
#[derive(Clone,Copy,Debug,Default)]
pub struct Complex { pub re:f64, pub im:f64 }
impl Complex {
    fn add(self,b:Self)->Self {Self{re:self.re+b.re,im:self.im+b.im}}
    fn sub(self,b:Self)->Self {Self{re:self.re-b.re,im:self.im-b.im}}
    fn mul(self,b:Self)->Self {Self{re:self.re*b.re-self.im*b.im,im:self.re*b.im+self.im*b.re}}
    fn scale(self,a:f64)->Self {Self{re:self.re*a,im:self.im*a}}
    fn cis(a:f64)->Self {Self{re:a.cos(),im:a.sin()}}
    fn finite(self)->bool {self.re.is_finite()&&self.im.is_finite()}
    pub fn power(self)->f64 {self.re*self.re+self.im*self.im}
}
fn fft(x:&mut [Complex],inverse:bool) {
    let n=x.len();
    let mut j=0;
    for i in 1..n {
        let mut bit=n>>1;
        while j&bit!=0 {j^=bit;bit>>=1;}
        j^=bit;
        if i<j {x.swap(i,j);}
    }
    let mut len=2;
    while len<=n {
        let root=Complex::cis(if inverse {TAU/len as f64} else {-TAU/len as f64});
        for chunk in x.chunks_exact_mut(len) {
            let mut w=Complex{re:1.,im:0.};
            for i in 0..len/2 {
                let a=chunk[i];let b=chunk[i+len/2].mul(w);
                chunk[i]=a.add(b);chunk[i+len/2]=a.sub(b);w=w.mul(root);
            }
        }
        len*=2;
    }
    if inverse {for v in x {*v=v.scale(1./n as f64);}}
}
fn fft2(x:&mut [Complex],w:usize,h:usize,inverse:bool) {
    for row in x.chunks_exact_mut(w) {fft(row,inverse);}
    let mut col=vec![Complex::default();h];
    for i in 0..w {
        for j in 0..h {col[j]=x[j*w+i];}
        fft(&mut col,inverse);
        for j in 0..h {x[j*w+i]=col[j];}
    }
}
fn signed_bin(i:usize,n:usize)->f64 {
    if i<=n/2 {i as f64} else {i as f64-n as f64}
}
#[derive(Clone,Debug)]
pub struct PlaneChart {w:usize,h:usize,transfer:Vec<Complex>}
impl PlaneChart {
    /// dx,dy,wavelength,distance use the same length unit.
    /// Evanescent modes decay forward; backward amplification is refused.
    pub fn new(w:usize,h:usize,dx:f64,dy:f64,wavelength:f64,distance:f64)->Result<Self,&'static str> {
        if !w.is_power_of_two()||!h.is_power_of_two()||w.checked_mul(h).map_or(true,|n|n>1_048_576)||
            ![dx,dy,wavelength,distance].iter().all(|v|v.is_finite())||
            dx<=0.||dy<=0.||wavelength<=0.||distance<0. {return Err("invalid periodic plane");}
        let k=TAU/wavelength;
        let lx=w as f64*dx;let ly=h as f64*dy;
        if !k.is_finite()||!(k*k).is_finite()||!lx.is_finite()||!ly.is_finite() {return Err("wave range");}
        let mut transfer=Vec::with_capacity(w*h);
        for j in 0..h {for i in 0..w {
            let kx=TAU*signed_bin(i,w)/lx;let ky=TAU*signed_bin(j,h)/ly;
            let q=k*k-kx*kx-ky*ky;
            if !q.is_finite(){return Err("frequency range");}
            let t=if q>=0. {Complex::cis(distance*q.sqrt())}
                else {Complex{re:(-distance*(-q).sqrt()).exp(),im:0.}};
            if !t.finite(){return Err("propagator range");} transfer.push(t);
        }}
        Ok(Self{w,h,transfer})
    }
    pub fn propagate(&self,input:&[Complex])->Result<Vec<Complex>,&'static str> {
        if input.len()!=self.transfer.len()||!input.iter().all(|v|v.finite()){return Err("input range");}
        let mut out=input.to_vec();
        fft2(&mut out,self.w,self.h,false);
        for (v,t) in out.iter_mut().zip(&self.transfer){*v=v.mul(*t);}
        fft2(&mut out,self.w,self.h,true);
        if !out.iter().all(|v|v.finite()){return Err("output range");}
        Ok(out)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn err(a:Complex,b:Complex)->f64{a.sub(b).power().sqrt()}
    #[test] fn plane_wave_and_identity(){
        let input:Vec<_>=(0..64).map(|i|Complex::cis(TAU*(i%8) as f64/8.)).collect();
        let same=PlaneChart::new(8,8,1.,1.,0.5,0.).unwrap().propagate(&input).unwrap();
        assert!(same.iter().zip(&input).all(|(a,b)|err(*a,*b)<1e-10));
        let d=1.25;let k=TAU/0.5;let kx=TAU/8.;
        let expected=Complex::cis(d*(k*k-kx*kx).sqrt());
        let out=PlaneChart::new(8,8,1.,1.,0.5,d).unwrap().propagate(&input).unwrap();
        assert!(out.iter().zip(&input).all(|(a,b)|err(*a,b.mul(expected))<1e-10));
    }
    #[test] fn evanescent_decay(){
        let input:Vec<_>=(0..64).map(|i|Complex{re:if i%2==0{1.}else{-1.},im:0.}).collect();
        let out=PlaneChart::new(8,8,0.1,0.1,1.,0.2).unwrap().propagate(&input).unwrap();
        let k=TAU;let kx=TAU*4./0.8;let decay=(-0.2*(kx*kx-k*k).sqrt()).exp();
        assert!(out.iter().zip(&input).all(|(a,b)|err(*a,b.scale(decay))<1e-10));
    }
}


// Regional scalar diffraction chart, sibling of the periodic FFT producer.
// Exact target: first Rayleigh-Sommerfeld half-space kernel
// - (1/2pi) d_z [exp(ikr)/r], with exp(-i omega t) convention.
// Internal moments factor out common exp(ikz) and k/(2pi z);
// observe restores both before returning physical amplitude.
// The analytical error budget does not certify floating-point rounding,
// sampling/continuum quadrature, masks, or vector Maxwell boundary data.
#[derive(Clone,Copy,Debug)]
pub struct RegionalSample {
    /// Coordinates normalized separately by the corresponding half widths.
    pub uv:[f64;2],
    /// Complex amplitude times quadrature weight (same area units as kernel).
    pub field:Complex,
}
#[derive(Debug)]
pub struct RegionalWave {
    q:f64,source:[f64;2],receiver:[f64;2],
    terms:Vec<(usize,usize,Complex)>,degree:usize,error:f64,
    scale:f64,carrier:Complex,
}
pub struct RegionalMoments<'a>{
    chart:&'a RegionalWave,values:Vec<Complex>,l1:f64,kernel_error:f64,pub source_terms:usize,
}
#[derive(Clone,Copy,Debug)]
pub struct RegionalObservation{
    pub field:Complex,
    /// Analytical bound for exact-real arithmetic, evaluated numerically.
    /// Excludes quadrature and floating-point errors; NOT a machine certificate.
    pub model_error:f64,
    pub terms:usize,
}
impl RegionalWave{
    /// Coaxial parallel rectangles with half widths (possibly zero for a
    /// line or point quadrature). Select minimal polynomial degree in this
    /// chart family using geometry alone, no pairwise kernel sampling.
    /// tolerance is normalized pointwise kernel error, not relative error
    /// of a possibly cancelled detector amplitude.
    pub fn new(source:[f64;2],receiver:[f64;2],z:f64,wavelength:f64,tolerance:f64,max_degree:usize)
      ->Result<Self,&'static str>{
        if ![z,wavelength,tolerance].iter().all(|v|v.is_finite())||z<=0.||wavelength<=0.||
            tolerance<=0.||max_degree>32||source.iter().chain(receiver.iter()).any(|v|!v.is_finite()||*v<0.){
            return Err("regional wave domain")
        }
        let q=TAU*(z/wavelength);
        let source=source.map(|x|x/z);let receiver=receiver.map(|x|x/z);
        let span=(source[0]+receiver[0]).powi(2)+(source[1]+receiver[1]).powi(2);
        let t=[q*source[0]*receiver[0],q*source[1]*receiver[1]];
        let tau=t[0]+t[1];
        let scale=(1./wavelength)/z;
        if !q.is_finite()||q<=0.||!span.is_finite()||!tau.is_finite()||
            !scale.is_finite()||scale<=0.||tau>16.||q>1e12{return Err("regional wave range")}
        // |normalized RS - normalized Fresnel| <=
        // 1/q + s/(1+s) + min(2, q*s^2/8), s=|x-y|²/z².
        let base=1./q+span/(1.+span)+(q*span*span/8.).min(2.);
        let mut degree=0;let mut tail=tau;
        while base+tail>tolerance&&degree<max_degree{
            degree+=1;tail*=tau/(degree+1) as f64;
        }
        if !base.is_finite()||base+tail>tolerance{return Err("regional wave needs refinement")}
        let mut cx=vec![Complex{re:1.,im:0.}];let mut cy=cx.clone();
        for i in 1..=degree{
            cx.push(cx[i-1].mul(Complex{re:0.,im:-t[0]/i as f64}));
            cy.push(cy[i-1].mul(Complex{re:0.,im:-t[1]/i as f64}));
        }
        let mut terms=Vec::new();
        for p in 0..=degree{for r in 0..=degree-p{terms.push((p,r,cx[p].mul(cy[r])));}}
        Ok(Self{q,source,receiver,terms,degree,error:base+tail,scale,carrier:Complex::cis(q)})
    }
    pub fn rank(&self)->usize{self.terms.len()}
    pub fn degree(&self)->usize{self.degree}
    pub fn kernel_model_error(&self)->f64{self.error}
    fn valid_uv(uv:[f64;2])->bool{uv.iter().all(|v|v.is_finite()&&v.abs()<=1.)}
    fn basis(&self,uv:[f64;2],width:[f64;2])->(Vec<f64>,Vec<f64>,Complex){
        let mut x=vec![1.;self.degree+1];let mut y=x.clone();
        for i in 1..=self.degree{x[i]=x[i-1]*uv[0];y[i]=y[i-1]*uv[1];}
        let chirp=Complex::cis(self.q*0.5*((uv[0]*width[0]).powi(2)+(uv[1]*width[1]).powi(2)));
        (x,y,chirp)
    }
    /// Source-side acquisition paid once for this chart, independent of
    /// detector count. Source moments are phase-sensitive, not RGB means.
    pub fn moments(&self,samples:&[RegionalSample])->Result<RegionalMoments<'_>,&'static str>{
        let source_terms=samples.len().checked_mul(self.rank()).ok_or("moment count")?;
        let mut values=vec![Complex::default();self.rank()];let mut l1=0.;
        for s in samples{
            if !Self::valid_uv(s.uv)||!s.field.finite(){return Err("regional source")}
            let (x,y,phase)=self.basis(s.uv,self.source);
            let field=phase.mul(s.field);l1+=s.field.re.hypot(s.field.im);
            for (v,&(p,r,_)) in values.iter_mut().zip(&self.terms){*v=v.add(field.scale(x[p]*y[r]));}
        }
        if !l1.is_finite()||!values.iter().all(|x|x.finite()){return Err("moment range")}
        Ok(RegionalMoments{chart:self,values,l1,kernel_error:self.error,source_terms})
    }
}
impl RegionalMoments<'_>{
    pub fn observe(&self,uv:[f64;2])->Result<RegionalObservation,&'static str>{
        let c=self.chart;
        if !RegionalWave::valid_uv(uv){return Err("regional receiver")}
        let (x,y,phase)=c.basis(uv,c.receiver);
        let mut out=Complex::default();
        for (&v,&(p,r,a)) in self.values.iter().zip(&c.terms){out=out.add(a.mul(v).scale(x[p]*y[r]));}
        let field=Complex{re:0.,im:-1.}.mul(phase).mul(out).mul(c.carrier).scale(c.scale);
        let model_error=self.kernel_error*self.l1*c.scale;
        if !field.finite()||!model_error.is_finite(){return Err("regional observation range")}
        Ok(RegionalObservation{field,model_error,terms:c.rank()})
    }
}
#[cfg(test)]
mod regional_wave_tests{
    use super::*;
    #[test] fn coherent_moments_vs_complete_derivative_kernel(){
        let z=10.;let lambda=0.001;let widths=[0.01,0.01];
        let c=RegionalWave::new(widths,widths,z,lambda,0.001,16).unwrap();
        let samples:Vec<_>=(0..81).map(|i|RegionalSample{uv:[(i%9) as f64/4.-1.,(i/9) as f64/4.-1.],
            field:Complex::cis(i as f64*0.7)}).collect();
        let m=c.moments(&samples).unwrap();
        for uv in [[0.,0.],[-1.,1.],[0.21,-0.56]]{
            let obs=m.observe(uv).unwrap();let mut exact=Complex::default();
            for s in &samples{
                let dx=widths[0]*(uv[0]-s.uv[0]);let dy=widths[1]*(uv[1]-s.uv[1]);
                let r=(z*z+dx*dx+dy*dy).sqrt();let k=TAU/lambda;
                let h=Complex{re:1.,im:-k*r}.mul(Complex::cis(k*r)).scale(z/(TAU*r*r*r));
                exact=exact.add(h.mul(s.field));
            }
            assert!(obs.field.sub(exact).power().sqrt()<=obs.model_error+1e-7);
        }
        assert!(RegionalWave::new([5.,5.],[5.,5.],z,lambda,0.001,16).is_err());
    }
}


// Literal vacuum Maxwell angular-spectrum source. Reuses existing FFT,
// and the source/physics discipline of dashi_agda optical-moire #1475.
// exp(-i omega t), monochromatic, homogeneous forward half-space.
// TE/TM modal amplitudes are normalized Fourier-series coefficients.
// This is not a solver for material boundary currents or arbitrary media.
#[derive(Clone,Copy,Debug)]
pub struct PolarizedMode {
    pub bin:[usize;2],
    pub te:Complex,pub tm:Complex,
}
#[derive(Clone,Copy,Debug,Default)]
pub struct VacuumField {
    pub electric:[Complex;3],
    /// c times magnetic induction, in the same units as E.
    pub cb:[Complex;3],
}
impl VacuumField{
    fn finite(self)->bool{self.electric.iter().chain(self.cb.iter()).all(|v|v.finite())}
    fn phase(self,p:Complex)->Self{
        Self{electric:self.electric.map(|x|x.mul(p)),cb:self.cb.map(|x|x.mul(p))}
    }
    fn add(self,b:Self)->Self{
        Self{electric:std::array::from_fn(|i|self.electric[i].add(b.electric[i])),
            cb:std::array::from_fn(|i|self.cb[i].add(b.cb[i]))}
    }
    /// Complex electric norm squared, not a general vector irradiance.
    pub fn electric_power(self)->f64{self.electric.iter().map(|x|x.power()).sum()}
}
fn real(x:f64)->Complex{Complex{re:x,im:0.}}
#[derive(Clone,Copy)]
struct VacuumMode{bin:[usize;2],field:VacuumField}
pub struct VacuumModes{w:usize,h:usize,modes:Vec<VacuumMode>}
impl VacuumModes{
    /// Construct selected physical Fourier modes directly; no dense source
    /// field or complete spectral grid is generated. For each dimensionless
    /// wavevector K=(u,v,wz), s is TE and p=s cross K is TM.
    /// K dot E=0; cB=K cross E; K dot K=1 (bilinear, not Hermitian).
    /// Evanescent kz is positive imaginary; grazing does not require
    /// division by kz because TE/TM are the supplied source coordinates.
    pub fn new(w:usize,h:usize,dx:f64,dy:f64,wavelength:f64,z:f64,input:&[PolarizedMode])
      ->Result<Self,&'static str>{
        if !w.is_power_of_two()||!h.is_power_of_two()||w.checked_mul(h).map_or(true,|n|n>1_048_576)||
            input.len()>w*h||![dx,dy,wavelength,z].iter().all(|x|x.is_finite())||
            dx<=0.||dy<=0.||wavelength<=0.||z<0.{return Err("vacuum plane domain")}
        let lx=w as f64*dx;let ly=h as f64*dy;let q=TAU*(z/wavelength);
        if !lx.is_finite()||!ly.is_finite()||!q.is_finite(){return Err("vacuum plane range")}
        let mut seen=std::collections::BTreeSet::new();let mut modes=Vec::with_capacity(input.len());
        for m in input{
            let [i,j]=m.bin;
            if i>=w||j>=h||!seen.insert(m.bin)||!m.te.finite()||!m.tm.finite(){return Err("vacuum mode")}
            let u=signed_bin(i,w)*(wavelength/lx);let v=signed_bin(j,h)*(wavelength/ly);
            let t=u.hypot(v);if !t.is_finite()||t>1e6{return Err("vacuum frequency range")}
            let sq=(1.-t)*(1.+t);
            let kz=if sq>=0.{real(sq.sqrt())}else{Complex{re:0.,im:(-sq).sqrt()}};
            let (ux,uy)=if t==0.{(1.,0.)}else{(u/t,v/t)};
            let s=[real(-uy),real(ux),real(0.)];
            let p=[kz.scale(ux),kz.scale(uy),real(-t)];
            let phase=if sq>=0.{Complex::cis(q*kz.re)}else{real((-q*kz.im).exp())};
            let field=VacuumField{
                electric:std::array::from_fn(|i|s[i].mul(m.te).add(p[i].mul(m.tm))),
                cb:std::array::from_fn(|i|s[i].mul(m.tm).sub(p[i].mul(m.te))),
            }.phase(phase);
            if !field.finite(){return Err("vacuum field range")}
            modes.push(VacuumMode{bin:m.bin,field});
        }
        Ok(Self{w,h,modes})
    }
    pub fn mode_count(&self)->usize{self.modes.len()}
    /// Pull a single sampled endpoint, evaluating selected modes only.
    pub fn observe(&self,x:usize,y:usize)->Result<VacuumField,&'static str>{
        if x>=self.w||y>=self.h{return Err("vacuum endpoint")}
        let mut out=VacuumField::default();
        for m in &self.modes{
            let p=Complex::cis(TAU*(signed_bin(m.bin[0],self.w)*x as f64/self.w as f64+
                signed_bin(m.bin[1],self.h)*y as f64/self.h as f64));
            out=out.add(m.field.phase(p));
        }
        if !out.finite(){return Err("vacuum endpoint range")}
        Ok(out)
    }
    /// Dense presentation alternative for many endpoints, using the
    /// ORIGINAL FFT producer, not another implementation of Fourier.
    pub fn grid(&self)->Result<Vec<VacuumField>,&'static str>{
        let n=self.w*self.h;let mut out=vec![VacuumField::default();n];
        let mut component=vec![Complex::default();n];
        for i in 0..6{
            component.fill(Complex::default());
            for m in &self.modes{
                let v=if i<3{m.field.electric[i]}else{m.field.cb[i-3]};
                component[m.bin[1]*self.w+m.bin[0]]=v.scale(n as f64);
            }
            fft2(&mut component,self.w,self.h,true);
            for (p,&v) in out.iter_mut().zip(&component){
                if i<3{p.electric[i]=v}else{p.cb[i-3]=v}
            }
        }
        if !out.iter().all(|v|v.finite()){return Err("vacuum grid range")}
        Ok(out)
    }
}
#[cfg(test)]
mod vacuum_mode_tests{
    use super::*;
    #[test] fn selected_and_fft_observers_agree_including_evanescent(){
        let inputs=[PolarizedMode{bin:[0,0],te:real(1.),tm:real(0.)},
            PolarizedMode{bin:[1,2],te:real(0.3),tm:Complex{re:0.1,im:0.7}},
            PolarizedMode{bin:[4,0],te:real(0.),tm:real(0.5)}];
        let c=VacuumModes::new(8,8,0.25,0.25,1.,0.2,&inputs).unwrap();
        let g=c.grid().unwrap();
        for y in 0..8{for x in 0..8{
            let d=c.observe(x,y).unwrap();let a=g[y*8+x];
            for i in 0..3{
                assert!(d.electric[i].sub(a.electric[i]).power().sqrt()<1e-10);
                assert!(d.cb[i].sub(a.cb[i]).power().sqrt()<1e-10);
            }
        }}
        let p=VacuumModes::new(8,8,1.,1.,1.,0.,&inputs[..1]).unwrap().observe(0,0).unwrap();
        assert_eq!(p.electric[1].re,1.);assert_eq!(p.cb[0].re,-1.);
    }
}


// Source-owned complex moment sections. Same radix-3 address geometry
// as SourceTexture; signed complex field rather than nonnegative RGB.
// Local coordinates are texel centres in [-1,1]^2. Each summary is a
// normalized mean, not an integral; caller provides total quadrature weight.
// Classical multipole moment-to-moment translation (binomial theorem).
use crate::optical_chart::SourceCell;
use std::collections::BTreeMap;
#[derive(Clone,Copy,Debug)]
pub enum WaveSection{Uniform(Complex),Branch([usize;9])}
#[derive(Clone,Debug)]
struct MomentBlock{values:Vec<Complex>,l1:f64}
#[derive(Clone,Copy,Debug,Default)]
pub struct MomentWork{pub summaries:usize,pub translation_terms:usize,pub cache_hits:usize}
pub struct MomentSource{
    nodes:Vec<WaveSection>,depth:u8,root:usize,degree:usize,
    blocks:BTreeMap<(usize,u8),MomentBlock>,work:MomentWork,generation:u64,
    materialized:bool,
}
fn translation(degree:usize,offset:f64)->Vec<Vec<f64>>{
    let mut rows=vec![vec![1.]];
    for p in 1..=degree{
        let prev=&rows[p-1];let mut next=vec![0.;p+1];
        for (j,&v) in prev.iter().enumerate(){next[j]+=offset*v;next[j+1]+=v/3.;}
        rows.push(next);
    }
    rows
}
impl MomentSource{
    /// Construct only the reachable (grammar node, placement depth) pairs.
    /// Repeated uniform and repeated branch placements share their local
    /// moments, regardless of their eventual spatial offset.
    pub fn new(nodes:&[WaveSection],root:usize,depth:u8,degree:usize)->Result<Self,&'static str>{
        Self::new_inner(nodes,root,depth,degree,true)
    }
    /// Same validated immutable source grammar, without eager floating
    /// moment construction. Only grammar consumers may use this mode;
    /// legacy section/character requests refuse missing moment blocks.
    pub fn new_grammar(nodes:&[WaveSection],root:usize,depth:u8)->Result<Self,&'static str>{
        Self::new_inner(nodes,root,depth,0,false)
    }
    fn new_inner(nodes:&[WaveSection],root:usize,depth:u8,degree:usize,materialized:bool)->Result<Self,&'static str>{
        if nodes.is_empty()||nodes.len()>1_000_000||root>=nodes.len()||depth>12||degree>24{
            return Err("moment source domain")
        }
        let mut heights=Vec::<u8>::with_capacity(nodes.len());
        for &n in nodes{
            let h=match n{
                WaveSection::Uniform(v)=>{if !v.finite(){return Err("wave source range")}0},
                WaveSection::Branch(cs)=>{
                    if cs.iter().any(|&i|i>=heights.len()){return Err("forward wave source edge")}
                    1+cs.iter().map(|&i|heights[i]).max().unwrap()
                }
            };
            if h>12{return Err("wave source height")}heights.push(h);
        }
        if heights[root]>depth{return Err("wave source placement")}
        let mut result=Self{nodes:nodes.to_vec(),depth,root,degree,blocks:BTreeMap::new(),work:MomentWork::default(),generation:0,materialized};
        if materialized{
            let trans=[translation(degree,-2./3.),translation(degree,0.),translation(degree,2./3.)];
            result.build(root,depth,&trans)?;
        }
        Ok(result)
    }
    fn build(&mut self,id:usize,h:u8,t:&[Vec<Vec<f64>>;3])->Result<(),&'static str>{
        if self.blocks.contains_key(&(id,h)){self.work.cache_hits+=1;return Ok(())}
        let n=self.degree+1;
        if (self.blocks.len()+1)*n*n>2_000_000{return Err("moment storage budget")}
        let mut b=MomentBlock{values:vec![Complex::default();n*n],l1:0.};
        if h==0{
            let WaveSection::Uniform(v)=self.nodes[id] else{return Err("branch at leaf")};
            b.values[0]=v;b.l1=v.re.hypot(v.im);
        }else{
            let cs=match self.nodes[id]{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
            for (slot,&child) in cs.iter().enumerate(){
                self.build(child,h-1,t)?;
                let v=&self.blocks[&(child,h-1)];
                let tx=&t[slot%3];let ty=&t[slot/3];
                let mut scratch=vec![Complex::default();n*n];
                for p in 0..n{for j in 0..n{for i in 0..=p{
                    scratch[p*n+j]=scratch[p*n+j].add(v.values[i*n+j].scale(tx[p][i]));
                    self.work.translation_terms+=1;
                }}}
                for p in 0..n{for q in 0..n{for j in 0..=q{
                    b.values[p*n+q]=b.values[p*n+q].add(scratch[p*n+j].scale(ty[q][j]/9.));
                    self.work.translation_terms+=1;
                }}}
                b.l1+=v.l1/9.;
            }
        }
        if !b.l1.is_finite()||!b.values.iter().all(|x|x.finite()){return Err("moment source overflow")}
        if (self.blocks.len()+1)*n*n>2_000_000{return Err("moment storage budget")}
        self.blocks.insert((id,h),b);self.work.summaries+=1;Ok(())
    }
    pub fn work(&self)->MomentWork{self.work}
    pub fn generation(&self)->u64{self.generation}
    pub fn degree(&self)->usize{self.degree}
    pub fn depth(&self)->u8{self.depth}
    /// Read-only view of the original append-only grammar. Node IDs are
    /// stable for the lifetime of this source, including copy-on-write edits.
    /// An ID from another MomentSource is not an identity witness.
    pub fn grammar_node(&self,id:usize)->Result<WaveSection,&'static str>{
        self.nodes.get(id).copied().ok_or("wave grammar node")
    }
    pub fn grammar_cell(&self,cell:SourceCell)->Result<(usize,u8,usize),&'static str>{
        let mut w=CharacterWork::default();
        let (id,h)=self.locate_character_cell(cell,&mut w)?;
        Ok((id,h,w.address_visits))
    }
    /// Read local normalized moments of any aligned placed cell.
    /// No descent into its descendants. Includes mean absolute amplitude,
    /// which must not be replaced by absolute value of the signed mean.
    pub fn section(&self,c:SourceCell)->Result<(&[Complex],f64),&'static str>{
        let span=3u32.pow(self.depth as u32);
        if c.side==0||c.side>span||c.x%c.side!=0||c.y%c.side!=0||
            c.x>span-c.side||c.y>span-c.side{return Err("moment address")}
        let target=(0..=self.depth).find(|&h|3u32.pow(h as u32)==c.side).ok_or("moment radix")?;
        let (mut id,mut h,mut s,mut x,mut y)=(self.root,self.depth,span,c.x,c.y);
        while h>target{
            s/=3;
            if let WaveSection::Branch(cs)=self.nodes[id]{id=cs[((y/s)*3+x/s) as usize];}
            x%=s;y%=s;h-=1;
        }
        let v=self.blocks.get(&(id,h)).ok_or("missing moment section")?;
        Ok((&v.values,v.l1))
    }
}
impl RegionalWave{
    /// Convert an addressable source section into this chart's chirped
    /// moments, without reading its texels. The cell's physical centre and
    /// half widths must be the chart's source geometry (caller weld).
    /// A separate Taylor budget is paid for the source quadratic chirp.
    pub fn moments_from_section<'a>(&'a self,source:&MomentSource,cell:SourceCell,
        total_weight:f64,chirp_tolerance:f64)->Result<RegionalMoments<'a>,&'static str>{
        if !total_weight.is_finite()||total_weight<0.||!chirp_tolerance.is_finite()||chirp_tolerance<=0.{
            return Err("moment weight or tolerance")
        }
        if source.degree<self.degree{return Err("insufficient source degree")}
        let a=self.source.map(|w|0.5*self.q*w*w);let tau=a[0]+a[1];
        let mut m=0;let mut tail=tau;
        while tail>chirp_tolerance&&self.degree+2*(m+1)<=source.degree{
            m+=1;tail*=tau/(m+1) as f64;
        }
        if !tail.is_finite()||tail>chirp_tolerance{return Err("source chirp needs refinement")}
        let (raw,l1)=source.section(cell)?;let n=source.degree+1;
        let mut cx=vec![real(1.)];let mut cy=cx.clone();
        for i in 1..=m{
            cx.push(cx[i-1].mul(Complex{re:0.,im:a[0]/i as f64}));
            cy.push(cy[i-1].mul(Complex{re:0.,im:a[1]/i as f64}));
        }
        let mut values=Vec::with_capacity(self.rank());let mut source_terms=0;
        for &(p,q,_) in &self.terms{
            let mut v=Complex::default();
            for i in 0..=m{for j in 0..=m-i{
                v=v.add(cx[i].mul(cy[j]).mul(raw[(p+2*i)*n+q+2*j]));
                source_terms+=1;
            }}
            values.push(v.scale(total_weight));
        }
        // Original cross polynomial has modulus <= 1+original tail <=
        // 1+self.error. Charge the product of this and the chirp error.
        let kernel_error=self.error+tail*(1.+self.error);
        let l1=l1*total_weight;
        if !l1.is_finite()||!kernel_error.is_finite()||!values.iter().all(|v|v.finite()){
            return Err("chirped moment range")
        }
        Ok(RegionalMoments{chart:self,values,l1,kernel_error,source_terms})
    }
}
#[cfg(test)]
mod source_moment_tests{
    use super::*;
    #[test]fn grammar_moments_and_chirp_match_expansion(){
        let nodes=[WaveSection::Uniform(real(1.)),WaveSection::Uniform(real(-1.)),
            WaveSection::Branch([0,1,0,1,0,1,0,1,0])];
        let src=MomentSource::new(&nodes,2,4,12).unwrap();
        let side=81;let cell=SourceCell{x:0,y:0,side};
        let (m,l1)=src.section(cell).unwrap();
        assert!((m[0].re-1./9.).abs()<1e-12);assert!((l1-1.).abs()<1e-12);
        let chart=RegionalWave::new([0.01;2],[0.01;2],10.,0.001,0.001,16).unwrap();
        let moment=chart.moments_from_section(&src,cell,1.,1e-6).unwrap();
        let samples:Vec<_>=(0..side*side).map(|i|{
            let x=i%side;let y=i/side;
            RegionalSample{uv:[(2.*x as f64+1.)/side as f64-1.,(2.*y as f64+1.)/side as f64-1.],
                field:real(if ((x/27)+(y/27))%2==0{1.}else{-1.}).scale(1./(side*side) as f64)}
        }).collect();
        let fine=chart.moments(&samples).unwrap();
        let a=moment.observe([0.4,-0.7]).unwrap();let b=fine.observe([0.4,-0.7]).unwrap();
        assert!(a.field.sub(b.field).power().sqrt()<=a.model_error+b.model_error+1e-8);
        assert!(src.work().summaries<20);
    }
}


// Persistent source-only edit: copy one placement path, with moment
// correction in each ancestor's OWN local coordinates. In exact real
// arithmetic the correction is exact; repeated f64 updates have rounding
// error and require separate numerical qualification/rebuild policy.
#[derive(Clone,Copy,Debug,Default)]
pub struct MomentEditWork{pub new_sections:usize,pub corrected_moments:usize}
impl MomentSource{
    pub fn edit_texel(&mut self,x:u32,y:u32,value:Complex)->Result<MomentEditWork,&'static str>{
        let span=3u32.pow(self.depth as u32);
        if x>=span||y>=span||!value.finite(){return Err("moment edit domain")}
        let (mut id,mut h,mut s,mut x,mut y)=(self.root,self.depth,span,x,y);
        let mut path=Vec::new();
        while h>0{
            let q=s/3;let slot=((y/q)*3+x/q) as usize;
            path.push((id,h,s,x,y,slot));
            if let WaveSection::Branch(cs)=self.nodes[id]{id=cs[slot];}
            x%=q;y%=q;s=q;h-=1;
        }
        let WaveSection::Uniform(old)=self.nodes[id] else{return Err("invalid edit leaf")};
        if old.re==value.re&&old.im==value.im{return Ok(MomentEditWork::default())}
        let n=self.degree+1;let count=path.len()+1;
        if !self.materialized{
            if self.nodes.len()+count>1_000_000{return Err("moment edit storage budget")}
            let generation=self.generation.checked_add(1).ok_or("moment generation")?;
            let base=self.nodes.len();let mut staged=vec![WaveSection::Uniform(value)];
            let mut new_id=base;
            for (id,_,_,_,_,slot) in path.into_iter().rev(){
                let mut cs=match self.nodes[id]{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
                cs[slot]=new_id;new_id=base+staged.len();staged.push(WaveSection::Branch(cs));
            }
            self.nodes.extend(staged);self.root=new_id;self.generation=generation;
            return Ok(MomentEditWork{new_sections:count,corrected_moments:0})
        }
        if self.nodes.len()+count>1_000_000||(self.blocks.len()+count)*n*n>2_000_000{
            return Err("moment edit storage budget")
        }
        let generation=self.generation.checked_add(1).ok_or("moment generation")?;
        let delta=value.sub(old);
        if !delta.finite(){return Err("moment delta range")}
        let mut b=MomentBlock{values:vec![Complex::default();n*n],l1:value.re.hypot(value.im)};
        b.values[0]=value;
        if !b.l1.is_finite(){return Err("moment edit range")}
        let mut staged=vec![(0,WaveSection::Uniform(value),b)];
        let base=self.nodes.len();let mut new_id=base;
        for (id,h,s,x,y,slot) in path.into_iter().rev(){
            let mut cs=match self.nodes[id]{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
            cs[slot]=new_id;
            let mut b=self.blocks[&(id,h)].clone();
            let uv=[(2.*x as f64+1.)/s as f64-1.,(2.*y as f64+1.)/s as f64-1.];
            let mut px=vec![1.;n];let mut py=px.clone();
            for k in 1..n{px[k]=px[k-1]*uv[0];py[k]=py[k-1]*uv[1];}
            let mass=delta.scale(1./(s as f64*s as f64));
            for p in 0..n{for q in 0..n{b.values[p*n+q]=b.values[p*n+q].add(mass.scale(px[p]*py[q]));}}
            // Recompute the nonnegative L1 summary from the nine children,
            // not by subtracting two nearly cancelling absolute masses.
            b.l1=0.;
            for &child in &cs{
                b.l1+=if child>=base{staged[child-base].2.l1/9.}
                    else{self.blocks[&(child,h-1)].l1/9.};
            }
            if !b.l1.is_finite()||!b.values.iter().all(|v|v.finite()){return Err("moment edit range")}
            new_id=base+staged.len();staged.push((h,WaveSection::Branch(cs),b));
        }
        for (h,node,b) in staged{
            let id=self.nodes.len();self.nodes.push(node);self.blocks.insert((id,h),b);
        }
        self.root=new_id;self.generation=generation;
        Ok(MomentEditWork{new_sections:count,corrected_moments:(count-1)*n*n})
    }
}
// Work selector for the SAME finite scalar Rayleigh-Sommerfeld target.
// This uses an explicit arithmetic-term proxy, not calibrated wall time.
// Periodic FFT is not silently substituted for this free-space kernel.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum RegionalMethod{Direct,Separated}
#[derive(Debug)]
pub struct RegionalBatch{
    pub method:RegionalMethod,pub observations:Vec<RegionalObservation>,
    pub direct_pairs:usize,pub selected_terms:usize,
}
pub fn observe_regional_batch(source:[f64;2],receiver:[f64;2],z:f64,wavelength:f64,
    tolerance:f64,max_degree:usize,samples:&[RegionalSample],endpoints:&[[f64;2]])
    ->Result<RegionalBatch,&'static str>{
    if z<=0.||wavelength<=0.||tolerance<=0.||max_degree>32||
        ![z,wavelength,tolerance].iter().all(|x|x.is_finite())||
        source.iter().chain(receiver.iter()).any(|x|!x.is_finite()||*x<0.)||
        samples.iter().any(|s|!RegionalWave::valid_uv(s.uv)||!s.field.finite())||
        endpoints.iter().any(|&uv|!RegionalWave::valid_uv(uv)){
        return Err("regional batch domain")
    }
    let direct_pairs=samples.len().checked_mul(endpoints.len()).ok_or("direct work range")?;
    if let Ok(chart)=RegionalWave::new(source,receiver,z,wavelength,tolerance,max_degree){
        if let Some(work)=samples.len().checked_add(endpoints.len()).and_then(|n|n.checked_mul(chart.rank())){
            if work<direct_pairs{
                let m=chart.moments(samples)?;
                let observations=endpoints.iter().map(|&uv|m.observe(uv)).collect::<Result<Vec<_>,_>>()?;
                return Ok(RegionalBatch{method:RegionalMethod::Separated,observations,direct_pairs,selected_terms:work})
            }
        }
    }
    let q=TAU*(z/wavelength);let scale=(1./wavelength)/z;
    let a=source.map(|x|x/z);let b=receiver.map(|x|x/z);
    if !q.is_finite()||q<=0.||q>1e12||!scale.is_finite()||scale<=0.{
        return Err("direct wave range")
    }
    let carrier=Complex::cis(q);
    let mut observations=Vec::with_capacity(endpoints.len());
    for &uv in endpoints{
        let mut field=Complex::default();
        for s in samples{
            let dist=(uv[0]*b[0]-s.uv[0]*a[0]).powi(2)+(uv[1]*b[1]-s.uv[1]*a[1]).powi(2);
            let r=(1.+dist).sqrt();
            let h=Complex{re:1./q/r/r/r,im:-1./r/r}
                .mul(Complex::cis(q*(dist/(r+1.)))).mul(carrier).scale(scale);
            if !h.finite(){return Err("direct kernel range")}
            field=field.add(h.mul(s.field));
        }
        if !field.finite(){return Err("direct field range")}
        // Zero analytical approximation error only. NOT zero numerical
        // error, nor any continuum quadrature or physical calibration claim.
        observations.push(RegionalObservation{field,model_error:0.,terms:samples.len()});
    }
    Ok(RegionalBatch{method:RegionalMethod::Direct,observations,direct_pairs,selected_terms:direct_pairs})
}
#[cfg(test)]
mod moment_update_tests{
    use super::*;
    #[test]fn local_edit_changes_only_placed_occurrence(){
        let mut src=MomentSource::new(&[WaveSection::Uniform(real(1.))],0,4,6).unwrap();
        let cell=SourceCell{x:0,y:0,side:81};
        let before=src.section(cell).unwrap().0.to_vec();
        let w=src.edit_texel(0,80,real(-1.)).unwrap();
        assert_eq!(w.new_sections,5);assert_eq!(src.generation(),1);
        let (after,l1)=src.section(cell).unwrap();
        assert!((l1-1.).abs()<1e-12);
        for p in 0..7{for q in 0..7{
            let expected=before[p*7+q].re-2./6561.*(-80_f64/81.).powi(p as i32)*(80_f64/81.).powi(q as i32);
            assert!((after[p*7+q].re-expected).abs()<1e-12);
        }}
        assert_eq!(src.section(SourceCell{x:0,y:80,side:1}).unwrap().0[0].re,-1.);
        assert_eq!(src.section(SourceCell{x:80,y:80,side:1}).unwrap().0[0].re,1.);
    }
    #[test]fn cost_proxy_chooses_without_dense_oracle(){
        let s=RegionalSample{uv:[0.;2],field:real(1.)};
        let one=observe_regional_batch([0.01;2],[0.01;2],10.,0.001,0.001,16,&[s],&[[0.;2]]).unwrap();
        assert_eq!(one.method,RegionalMethod::Direct);
        let many=observe_regional_batch([0.01;2],[0.01;2],10.,0.001,0.001,16,&[s;64],&[[0.;2];64]).unwrap();
        assert_eq!(many.method,RegionalMethod::Separated);
        assert!(many.selected_terms<many.direct_pairs);
        assert!(many.observations[0].field.sub(one.observations[0].field.scale(64.)).power().sqrt()
            <=many.observations[0].model_error+1e-7);
    }
}


// Directional far-field chart for the SAME finite scalar Rayleigh-Sommerfeld
// kernel as RegionalWave. Classical directional Helmholtz phase extraction
// (Engquist & Ying); the source-owned radix restriction is our integration.
// Parallel planes with arbitrary transverse centre offset. Adaptive rank one or six, no
// assertion that every high-frequency region is admissible.
#[derive(Clone,Copy,Debug)]
pub struct DirectionalWave{
    source_phase:[f64;2],receiver_phase:[f64;2],
    prefactor:Complex,scale:f64,error:f64,
    quadratic:bool, chirp:bool, chirp_phase_allowance:f64, q:f64, u:[f64;2], source:[f64;2], receiver:[f64;2], carrier:Complex,
}
impl DirectionalWave{
    pub fn new(source_half:[f64;2],receiver_half:[f64;2],offset:[f64;2],
        z:f64,wavelength:f64,tolerance:f64)->Result<Self,&'static str>{
        if ![z,wavelength,tolerance].iter().all(|x|x.is_finite()&&*x>0.)||
            !offset.iter().all(|x|x.is_finite())||
            source_half.iter().chain(receiver_half.iter()).any(|x|!x.is_finite()||*x<0.){
            return Err("directional wave domain")
        }
        let r=offset[0].hypot(offset[1]).hypot(z);
        let q=TAU*(r/wavelength);
        let a=(source_half[0]+receiver_half[0]).hypot(source_half[1]+receiver_half[1])/r;
        let scale=(z/r)*(1./wavelength)/r;
        if !q.is_finite()||q<=0.||q>1e12||!a.is_finite()||a>=0.5||
            !scale.is_finite()||scale<=0.{return Err("directional wave range")}
        let u=offset.map(|v|v/r);
        // Remove e^(ikR) and k*z/(2*pi*R^2).
        // Exact amplitude = 1/(q*t^3)-i/t^2, t=distance/R.
        // For t in [1-a,1+a], use stable expressions for
        // (1-a)^(-j)-1 and the exact-centre amplitude.
        let b=1.-a;
        let amp2=a*(2.-a)/(b*b);
        let amp3=a*(3.-3.*a+a*a)/(b*b*b);
        let centre=Complex{re:1./q,im:-1.};
        let phase=(q*a*a/(2.*b)).min(2.);
        let amp=amp2+amp3/q;
        let first=amp+centre.re.hypot(centre.im)*phase;
        let phi=q*a*a/(2.*b);
        // d=(receiver-source)/R, l=u.d, t=|R+d|/R.
        // e=t-1-l=(|d|²-l²)/(t+1+l).
        // |e-(|d|²-l²)/2| <= a³/(2b).
        // Taylor amplitude in t, retain first order in l; retain quadratic phase.
        let second=3.*a*a/b.powi(4)+a*a/b+
            (6.*a*a/b.powi(5)+1.5*a*a/b)/q+
            amp*phase+centre.re.hypot(centre.im)*(phi*phi/2.+q*a*a*a/(2.*b));
        let quadratic=first>tolerance;
        let chirp=quadratic&&second>tolerance;
        let amp_remainder=3.*a*a/b.powi(4)+a*a/b+
            (6.*a*a/b.powi(5)+1.5*a*a/b)/q;
        let amp_bound=centre.re.hypot(centre.im)+(-3./q).hypot(2.)*a;
        let chirp_error=amp_remainder+amp_bound*(q*a*a*a/(2.*b)).min(2.);
        // Spend only half of remaining tolerance on local chirp-to-character
        // restriction. If no slack is available, exact leaf queries remain.
        let chirp_phase_allowance=if chirp{((tolerance-chirp_error).max(0.)/(2.*amp_bound)).min(1.)}else{0.};
        let error=if chirp{chirp_error+amp_bound*chirp_phase_allowance}else if quadratic{second}else{first};
        if !error.is_finite()||error>tolerance{return Err("directional wave needs refinement")}
        let source_phase=std::array::from_fn(|i|-q*u[i]*(source_half[i]/r));
        let receiver_phase=std::array::from_fn(|i|q*u[i]*(receiver_half[i]/r));
        if !source_phase.iter().chain(receiver_phase.iter()).all(|v|v.is_finite()){
            return Err("directional phase range")
        }
        Ok(Self{source_phase,receiver_phase,prefactor:centre.mul(Complex::cis(q)),scale,error,
            quadratic,chirp,chirp_phase_allowance,q,u,source:source_half.map(|v|v/r),receiver:receiver_half.map(|v|v/r),carrier:Complex::cis(q)})
    }
    pub fn kernel_model_error(&self)->f64{self.error}
    pub fn source_phase(&self)->[f64;2]{self.source_phase}
    pub fn rank(&self)->usize{if self.chirp{3}else if self.quadratic{6}else{1}}
    pub fn uses_chirp(&self)->bool{self.chirp}
    fn observe(self,mean:[Complex;6],l1:f64,weight:f64,uv:[f64;2])->Result<RegionalObservation,&'static str>{
        if self.chirp{return Err("chirp needs selected source query")}
        if !RegionalWave::valid_uv(uv){return Err("directional endpoint")}
        let phase=self.receiver_phase[0]*uv[0]+self.receiver_phase[1]*uv[1];
        let value=if !self.quadratic{self.prefactor.mul(mean[0])}else{
            let a=Complex{re:1./self.q,im:-1.};
            let b=Complex{re:-3./self.q,im:2.};
            let h=Complex{re:0.,im:self.q/2.}.mul(a);
            let r=std::array::from_fn::<_,2,_>(|i|self.receiver[i]*uv[i]);
            let l=r[0]*self.u[0]+r[1]*self.u[1];
            let v=std::array::from_fn::<_,2,_>(|i|r[i]-self.u[i]*l);
            let [sx,sy]=self.source;let [ux,uy]=self.u;
            let coeff=[
                a.add(b.scale(l)).add(h.scale(r[0]*r[0]+r[1]*r[1]-l*l)),
                b.scale(ux).add(h.scale(2.*v[0])).scale(-sx),
                b.scale(uy).add(h.scale(2.*v[1])).scale(-sy),
                h.scale(sx*sx*(1.-ux*ux)),h.scale(-2.*sx*sy*ux*uy),
                h.scale(sy*sy*(1.-uy*uy))];
            coeff.iter().zip(mean).fold(Complex::default(),|s,(c,m)|s.add(c.mul(m))).mul(self.carrier)
        };
        let field=value.mul(Complex::cis(phase)).scale(weight*self.scale);
        let model_error=self.error*l1*weight*self.scale;
        if !field.finite()||!model_error.is_finite(){return Err("directional output range")}
        Ok(RegionalObservation{field,model_error,terms:self.rank()})
    }
}

/// Physical query descriptor for the existing directional chirp chart.
/// A selected backend supplies moments for this exact local source measure.
/// Numerical roundoff and external backend accuracy remain separate gates.
#[derive(Clone,Copy,Debug)]
pub struct ChirpQuery{
    frequency:[f64;2],quadratic:[f64;3],coefficients:[Complex;3],
    carrier:Complex,scale:f64,error:f64,
}
impl ChirpQuery{
    pub fn frequency(&self)->[f64;2]{self.frequency}
    pub fn quadratic(&self)->[f64;3]{self.quadratic}
    pub fn kernel_error(&self,additional_phase_error:f64)->Result<f64,&'static str>{
        if !additional_phase_error.is_finite()||additional_phase_error<0.{return Err("chirp phase error domain")}
        let amplitude=self.coefficients.iter().map(|v|v.re.hypot(v.im)).sum::<f64>();
        let e=self.error+amplitude*additional_phase_error.min(2.);
        if !e.is_finite(){return Err("chirp kernel error range")}Ok(e)
    }
    /// The moment producer owns the mean, L1 mass and phase-error witness.
    /// This method composes them; it is not validation of arbitrary moments.
    pub fn complete(&self,m:[Complex;3],l1:f64,weight:f64,additional_phase_error:f64)
      ->Result<RegionalObservation,&'static str>{
        if !l1.is_finite()||l1<0.||!weight.is_finite()||weight<=0.{return Err("chirp measure")}
        let value=self.coefficients.iter().zip(m).fold(Complex::default(),|v,(a,b)|v.add(a.mul(b)));
        let field=value.mul(self.carrier).scale(weight*self.scale);
        let model_error=self.kernel_error(additional_phase_error)?*l1*weight*self.scale;
        if !field.finite()||!model_error.is_finite(){return Err("chirp output range")}
        Ok(RegionalObservation{field,model_error,terms:3})
    }
}
impl DirectionalWave{
    // Retain the full quadratic exponential. For a fixed receiver endpoint
    // the cross phase is a selected Fourier frequency on the original
    // source grammar; the source chirp is restricted by affine radix maps.
    pub fn chirp_query(self,uv:[f64;2])->Result<ChirpQuery,&'static str>{
        if !self.chirp||!RegionalWave::valid_uv(uv){return Err("chirp endpoint")}
        let [sx,sy]=self.source;let [ux,uy]=self.u;
        let r=[self.receiver[0]*uv[0],self.receiver[1]*uv[1]];
        let l=ux*r[0]+uy*r[1];let v=[r[0]-ux*l,r[1]-uy*l];
        let frequency=[self.source_phase[0]-self.q*sx*v[0],self.source_phase[1]-self.q*sy*v[1]];
        let quadratic=[self.q/2.*sx*sx*(1.-ux*ux),-self.q*sx*sy*ux*uy,self.q/2.*sy*sy*(1.-uy*uy)];
        let a=Complex{re:1./self.q,im:-1.};let b=Complex{re:-3./self.q,im:2.};
        let coefficients=[a.add(b.scale(l)),b.scale(-ux*sx),b.scale(-uy*sy)];
        let phase=self.receiver_phase[0]*uv[0]+self.receiver_phase[1]*uv[1]
            +self.q/2.*(r[0]*r[0]+r[1]*r[1]-l*l);
        let carrier=Complex::cis(phase).mul(self.carrier);
        if !frequency.iter().chain(quadratic.iter()).all(|v|v.is_finite())||
            !coefficients.iter().all(|v|v.finite())||!carrier.finite(){return Err("chirp query range")}
        Ok(ChirpQuery{frequency,quadratic,coefficients,carrier,scale:self.scale,error:self.error})
    }
    fn observe_chirp(self,source:&MomentSource,cell:SourceCell,l1:f64,weight:f64,
        uv:[f64;2],budget:usize,work:&mut CharacterWork)->Result<RegionalObservation,&'static str>{
        let query=self.chirp_query(uv)?;
        let (id,h)=source.locate_character_cell(cell,work)?;
        let m=source.chirp_fold(id,h,query.frequency,query.quadratic,
            self.chirp_phase_allowance,budget,&mut BTreeMap::new(),work)?;
        query.complete(m,l1,weight,0.)
    }
}
// Six phase-weighted moments [1,x,y,x²,xy,y²]. Translation is the same
// radix affine map used by MomentSource, with the exact selected carrier.
fn directional_basis([x,y]:[f64;2])->[f64;6]{[1.,x,y,x*x,x*y,y*y]}
fn translate_character(m:[Complex;6],x:f64,y:f64)->[Complex;6]{
    let c=1./3.;
    [m[0],m[0].scale(x).add(m[1].scale(c)),
     m[0].scale(y).add(m[2].scale(c)),
     m[0].scale(x*x).add(m[1].scale(2.*x*c)).add(m[3].scale(c*c)),
     m[0].scale(x*y).add(m[1].scale(y*c)).add(m[2].scale(x*c)).add(m[4].scale(c*c)),
     m[0].scale(y*y).add(m[2].scale(2.*y*c)).add(m[5].scale(c*c))]
}
// Direct selected Fourier character of the EXISTING MomentSource grammar.
// A local phase frequency w maps to w/3 on every child and a separate
// placement phase. Memoization is per query (node, remaining height).
// No polynomial approximation of the potentially rapidly oscillating
// directional carrier; only f64 roundoff is unaccounted for.
#[derive(Clone,Copy,Debug,Default)]
pub struct CharacterWork{pub address_visits:usize,pub summaries:usize,pub edges:usize,pub cache_hits:usize}
impl MomentSource{
    fn locate_character_cell(&self,c:SourceCell,w:&mut CharacterWork)->Result<(usize,u8),&'static str>{
        let span=3u32.pow(self.depth as u32);
        if c.side==0||c.side>span||c.x%c.side!=0||c.y%c.side!=0||
            c.x>span-c.side||c.y>span-c.side{return Err("character cell")}
        let target=(0..=self.depth).find(|&h|3u32.pow(h as u32)==c.side).ok_or("character radix")?;
        let (mut id,mut h,mut s,mut x,mut y)=(self.root,self.depth,span,c.x,c.y);
        while h>target{
            w.address_visits+=1;s/=3;
            if let WaveSection::Branch(cs)=self.nodes[id]{id=cs[((y/s)*3+x/s) as usize];}
            x%=s;y%=s;h-=1;
        }
        Ok((id,h))
    }
    pub fn character(&self,cell:SourceCell,frequency:[f64;2],budget:usize)
        ->Result<(Complex,f64,CharacterWork),&'static str>{
        if budget==0||budget>1_000_000||frequency.iter().any(|x|!x.is_finite()||x.abs()>1e12){
            return Err("character domain")
        }
        let mut w=CharacterWork::default();
        let (id,h)=self.locate_character_cell(cell,&mut w)?;
        let mut memo=BTreeMap::new();
        let v=self.character_fold(id,h,frequency,budget,&mut memo,&mut w)?;
        let l1=self.blocks.get(&(id,h)).ok_or("character mass")?.l1;
        Ok((v,l1,w))
    }
    fn quadratic_character(&self,cell:SourceCell,frequency:[f64;2],budget:usize)
        ->Result<([Complex;6],f64,CharacterWork),&'static str>{
        if budget==0||budget>1_000_000||frequency.iter().any(|x|!x.is_finite()||x.abs()>1e12){
            return Err("character domain")
        }
        let mut w=CharacterWork::default();
        let (id,h)=self.locate_character_cell(cell,&mut w)?;
        let v=self.quadratic_fold(id,h,frequency,budget,&mut BTreeMap::new(),&mut w)?;
        let l1=self.blocks.get(&(id,h)).ok_or("character mass")?.l1;
        Ok((v,l1,w))
    }
    // Selected chirp character, with exact affine child phase and full
    // query identity. Small remaining local curvature can use the original
    // Fourier moment fold with an explicit uniform phase allowance.
    fn chirp_fold(&self,id:usize,h:u8,f:[f64;2],q:[f64;3],allowance:f64,budget:usize,
        memo:&mut BTreeMap<(usize,u8,[u64;2],[u64;3]),[Complex;3]>,
        w:&mut CharacterWork)->Result<[Complex;3],&'static str>{
        if !f.iter().chain(q.iter()).all(|x|x.is_finite()){return Err("chirp frequency range")}
        // All phases evaluate to zero at a local singleton center.
        let key=if h==0{(id,h,[0;2],[0;3])}else{(id,h,f.map(f64::to_bits),q.map(f64::to_bits))};
        if let Some(&v)=memo.get(&key){w.cache_hits+=1;return Ok(v)}
        if w.summaries>=budget{return Err("chirp character budget")}
        w.summaries+=1;
        let mut out=[Complex::default();3];
        if h==0{
            let WaveSection::Uniform(v)=self.nodes[id] else{return Err("chirp leaf")};
            out[0]=v;
        }else if q.iter().map(|x|x.abs()).sum::<f64>()<=allowance{
            let m=self.quadratic_fold(id,h,f,budget,&mut BTreeMap::new(),w)?;
            out=[m[0],m[1],m[2]];
        }else{
            let cs=match self.nodes[id]{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
            for (j,&child) in cs.iter().enumerate(){
                w.edges+=1;
                let x=((j%3) as f64-1.)*2./3.;let y=((j/3) as f64-1.)*2./3.;
                let [a,b,c]=q;
                let phase=f[0]*x+f[1]*y+a*x*x+b*x*y+c*y*y;
                let next=[(f[0]+2.*a*x+b*y)/3.,(f[1]+b*x+2.*c*y)/3.];
                let m=self.chirp_fold(child,h-1,next,q.map(|v|v/9.),allowance,budget,memo,w)?;
                let p=Complex::cis(phase).scale(1./9.);
                out[0]=out[0].add(p.mul(m[0]));
                out[1]=out[1].add(p.mul(m[0].scale(x).add(m[1].scale(1./3.))));
                out[2]=out[2].add(p.mul(m[0].scale(y).add(m[2].scale(1./3.))));
            }
        }
        if !out.iter().all(|v|v.finite()){return Err("chirp character range")}
        memo.insert(key,out);Ok(out)
    }
    fn quadratic_fold(&self,id:usize,h:u8,f:[f64;2],budget:usize,
        memo:&mut BTreeMap<(usize,u8),[Complex;6]>,w:&mut CharacterWork)->Result<[Complex;6],&'static str>{
        if let Some(&v)=memo.get(&(id,h)){w.cache_hits+=1;return Ok(v)}
        if w.summaries>=budget{return Err("character budget")}
        w.summaries+=1;
        let mut out=[Complex::default();6];
        if h==0{
            let WaveSection::Uniform(v)=self.nodes[id] else{return Err("character leaf")};
            out[0]=v;
        }else{
            let cs=match self.nodes[id]{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
            for (j,&child) in cs.iter().enumerate(){
                w.edges+=1;
                let x=((j%3) as f64-1.)*2./3.;let y=((j/3) as f64-1.)*2./3.;
                let m=self.quadratic_fold(child,h-1,f.map(|a|a/3.),budget,memo,w)?;
                let p=Complex::cis(f[0]*x+f[1]*y).scale(1./9.);
                for (v,t) in out.iter_mut().zip(translate_character(m,x,y)){*v=v.add(p.mul(t));}
            }
        }
        if !out.iter().all(|v|v.finite()){return Err("character range")}
        memo.insert((id,h),out);Ok(out)
    }
    fn character_fold(&self,id:usize,h:u8,f:[f64;2],budget:usize,
        memo:&mut BTreeMap<(usize,u8),Complex>,w:&mut CharacterWork)->Result<Complex,&'static str>{
        if let Some(&v)=memo.get(&(id,h)){w.cache_hits+=1;return Ok(v)}
        if w.summaries>=budget{return Err("character budget")}
        w.summaries+=1;
        let v=if h==0{
            let WaveSection::Uniform(v)=self.nodes[id] else{return Err("character leaf")};v
        }else{
            let cs=match self.nodes[id]{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
            let mut v=Complex::default();
            for (j,&child) in cs.iter().enumerate(){
                w.edges+=1;
                let phase=f[0]*((j%3) as f64-1.)*(2./3.)+f[1]*((j/3) as f64-1.)*(2./3.);
                let x=self.character_fold(child,h-1,f.map(|a|a/3.),budget,memo,w)?;
                v=v.add(Complex::cis(phase).mul(x).scale(1./9.));
            }
            v
        };
        if !v.finite(){return Err("character range")}
        memo.insert((id,h),v);Ok(v)
    }
}
/// Source coordinates are derived from the owning placement, never supplied
/// independently of the source cell. Fixed source/receiver planes; no
/// blockers or arbitrary material boundary claims.
#[derive(Clone,Copy,Debug)]
pub struct DirectionalDemand{
    pub cell:SourceCell,pub receiver_center:[f64;2],pub receiver_half:[f64;2],
    pub gap:f64,pub wavelength:f64,pub tolerance:f64,
}
#[derive(Clone,Copy,Debug)]
struct DirectionalRow{chart:DirectionalWave,cell:SourceCell,mean:[Complex;6],l1:f64,weight:f64}
#[derive(Clone,Copy,Debug,Default)]
pub struct DirectionalWork{
    pub demands:usize,pub unique_queries:usize,pub address_visits:usize,pub moment_coordinates:usize,
    pub deferred_chirp_rows:usize,
    /// Logical coordinate counts; summaries/edges remain the existing query budget units.
    pub summary_coordinates:usize,pub edge_coordinates:usize,
    pub summaries:usize,pub edges:usize,pub cache_hits:usize,
}
#[derive(Clone,Copy,Debug,Default)]
pub struct DirectionalEditWork{
    pub ancestor_lookups:usize,pub affected_rows:usize,pub source_nodes:usize,pub corrected_moments:usize,
}
pub struct DirectionalResident{
    source:MomentSource,rows:Vec<DirectionalRow>,incidence:BTreeMap<SourceCell,Vec<usize>>,
    query_budget:usize,
}
impl DirectionalResident{
    /// Construct a resident set of admitted rank-one or quadratic interactions. Failure
    /// refuses the whole request, never drops near or unresolved support.
    /// Caller chooses the disjoint source cover and receiver demand; joint
    /// adaptive partition/visibility integration is a separate weld.
    pub fn new(source:MomentSource,root_center:[f64;2],root_half:[f64;2],
        demands:&[DirectionalDemand],budget:usize)->Result<(Self,DirectionalWork),&'static str>{
        if budget==0||budget>1_000_000||demands.len()>1_000_000||
            root_center.iter().any(|x|!x.is_finite())||root_half.iter().any(|x|!x.is_finite()||*x<=0.){
            return Err("directional resident domain")
        }
        let span=3u32.pow(source.depth as u32) as f64;
        let mut rows=Vec::new();let mut incidence=BTreeMap::<SourceCell,Vec<usize>>::new();
        let mut cache=BTreeMap::<(SourceCell,[u64;2],bool),([Complex;6],f64)>::new();
        let mut w=DirectionalWork::default();
        for d in demands{
            w.demands+=1;
            let c=d.cell;let fraction=c.side as f64/span;
            let half=root_half.map(|v|v*fraction);
            let centre=std::array::from_fn::<_,2,_>(|i|
                root_center[i]+root_half[i]*(2.*[c.x,c.y][i] as f64/span+fraction-1.));
            let offset=std::array::from_fn(|i|d.receiver_center[i]-centre[i]);
            let chart=DirectionalWave::new(half,d.receiver_half,offset,d.gap,d.wavelength,d.tolerance)?;
            let key=(c,chart.source_phase.map(f64::to_bits),chart.quadratic);
            // Chirp frequency depends on receiver endpoint. Construction
            // admits geometry, not the deferred endpoint acquisition cost.
            if !chart.chirp{w.moment_coordinates+=chart.rank();}
            let (mean,l1)=if chart.chirp{
                let mut t=CharacterWork::default();
                let (id,h)=source.locate_character_cell(c,&mut t)?;
                let l=source.blocks.get(&(id,h)).ok_or("chirp mass")?.l1;
                w.deferred_chirp_rows+=1;w.address_visits+=t.address_visits;
                ([Complex::default();6],l)
            }else if let Some(&v)=cache.get(&key){w.cache_hits+=1;v}else{
                let remaining=budget.checked_sub(w.summaries).ok_or("resident budget")?;
                let (m,l,t)=if chart.quadratic{source.quadratic_character(c,chart.source_phase,remaining)?}else{
                    let (v,l,t)=source.character(c,chart.source_phase,remaining)?;
                    let mut m=[Complex::default();6];m[0]=v;(m,l,t)
                };
                w.unique_queries+=1;w.address_visits+=t.address_visits;w.summaries+=t.summaries;
                w.summary_coordinates+=chart.rank()*t.summaries;
                w.edge_coordinates+=chart.rank()*t.edges;
                w.edges+=t.edges;w.cache_hits+=t.cache_hits;cache.insert(key,(m,l));(m,l)
            };
            let weight=4.*half[0]*half[1];
            if !weight.is_finite()||weight<=0.||!l1.is_finite()||
                !(chart.error*l1*weight*chart.scale).is_finite(){return Err("directional cell area")}
            if !chart.chirp{chart.observe(mean,l1,weight,[0.;2])?;}
            incidence.entry(c).or_default().push(rows.len());
            rows.push(DirectionalRow{chart,cell:c,mean,l1,weight});
        }
        Ok((Self{source,rows,incidence,query_budget:budget},w))
    }
    pub fn generation(&self)->u64{self.source.generation()}
    pub fn observe(&self,row:usize,uv:[f64;2])->Result<RegionalObservation,&'static str>{
        self.observe_with_work(row,uv,self.query_budget,&mut CharacterWork::default())
    }
    fn observe_with_work(&self,row:usize,uv:[f64;2],budget:usize,w:&mut CharacterWork)
        ->Result<RegionalObservation,&'static str>{
        let r=self.rows.get(row).ok_or("directional row")?;
        if r.chart.chirp{r.chart.observe_chirp(&self.source,r.cell,r.l1,r.weight,uv,budget,w)}
        else{r.chart.observe(r.mean,r.l1,r.weight,uv)}
    }
    /// Signed source edit at one placement; no phase geometry acquisition.
    /// Conservative L1 via triangle inequality (may grow over many edits);
    /// machine rounding and periodic refresh policy not certified.
    pub fn edit_texel(&mut self,x:u32,y:u32,value:Complex)->Result<DirectionalEditWork,&'static str>{
        let (old,_)=self.source.section(SourceCell{x,y,side:1})?;
        if !value.finite(){return Err("directional edit domain")}
        let delta=value.sub(old[0]);let mut w=DirectionalEditWork::default();
        if delta.re==0.&&delta.im==0.{return Ok(w)}
        let mut staged=Vec::new();let mut s=1;
        for _ in 0..=self.source.depth(){
            let c=SourceCell{x:x/s*s,y:y/s*s,side:s};w.ancestor_lookups+=1;
            if let Some(ids)=self.incidence.get(&c){
                let uv=[(2.*(x-c.x) as f64+1.)/s as f64-1.,(2.*(y-c.y) as f64+1.)/s as f64-1.];
                let count=s as f64*s as f64;
                for &i in ids{
                    let r=self.rows[i];let f=r.chart.source_phase;
                    let mut mean=r.mean;
                    let defect=Complex::cis(f[0]*uv[0]+f[1]*uv[1]).mul(delta).scale(1./count);
                    if !r.chart.chirp{
                        for (v,b) in mean.iter_mut().zip(directional_basis(uv)).take(r.chart.rank()){
                            *v=v.add(defect.scale(b));
                        }
                    }
                    let l1=r.l1+delta.re.hypot(delta.im)/count;
                    if !l1.is_finite()||!(r.chart.error*l1*r.weight*r.chart.scale).is_finite(){
                        return Err("directional edit range")
                    }
                    if !r.chart.chirp{r.chart.observe(mean,l1,r.weight,[0.;2])?;}
                    staged.push((i,mean,l1));
                }
            }
            s*=3;
        }
        let edit=self.source.edit_texel(x,y,value)?;
        w.source_nodes=edit.new_sections;w.corrected_moments=edit.corrected_moments;w.affected_rows=staged.len();
        for (i,m,l) in staged{self.rows[i].mean=m;self.rows[i].l1=l;}
        Ok(w)
    }
}
#[cfg(test)]
mod directional_tests{
    use super::*;
    #[test]fn character_and_directional_resident(){
        let c=SourceCell{x:0,y:0,side:81};
        let source=MomentSource::new(&[WaveSection::Uniform(real(1.))],0,4,0).unwrap();
        let (m,_,w)=source.character(c,[123.,-83.],100).unwrap();
        let mut direct=Complex::default();
        for y in 0..81{for x in 0..81{
            direct=direct.add(Complex::cis(123.*((2.*x as f64+1.)/81.-1.)-83.*((2.*y as f64+1.)/81.-1.)).scale(1./6561.));
        }}
        assert!(m.sub(direct).power().sqrt()<1e-12);assert_eq!(w.summaries,5);
        let d=DirectionalDemand{cell:c,receiver_center:[10.,0.],receiver_half:[0.0001;2],gap:10.,wavelength:0.001,tolerance:0.001};
        let (mut r,w)=DirectionalResident::new(source,[0.;2],[0.0001;2],&[d,d],100).unwrap();
        assert_eq!(w.unique_queries,1);
        let old=r.observe(0,[0.;2]).unwrap();
        let e=r.edit_texel(0,0,real(-1.)).unwrap();assert_eq!(e.affected_rows,2);
        assert_eq!(r.generation(),1);
        let new=r.observe(0,[0.;2]).unwrap();
        assert!(old.field.sub(new.field).power()>0.);
        assert_eq!(new.field.re,r.observe(1,[0.;2]).unwrap().field.re);
    }
}


// Adaptive directional product cut. Same source-split/add and receiver-
// split/select semantics as region_transfer's PointwiseCut. A successful
// constructor covers the complete root product; budget failure refuses
// the construction rather than dropping unresolved physical support.
#[derive(Clone,Copy,Debug)]
pub struct DirectionalView{
    pub center:[f64;2],pub half:[f64;2],pub gap:f64,pub wavelength:f64,
    /// Uniform normalized pointwise kernel approximation allowance.
    /// Field error is returned separately after summing physical bounds.
    pub tolerance:f64,
}
#[derive(Clone,Copy)]
enum DirectionalTaskKind{Pending,Row(usize),Source(usize),Receiver(usize,usize)}
#[derive(Clone,Copy)]
struct DirectionalTask{cell:SourceCell,center:[f64;2],half:[f64;2],kind:DirectionalTaskKind}
#[derive(Clone,Copy,Debug,Default)]
pub struct DirectionalFrontierWork{
    pub pair_tests:usize,pub source_splits:usize,pub receiver_splits:usize,
    pub retained_rows:usize,pub acquisition:DirectionalWork,
}
#[derive(Clone,Copy,Debug)]
pub struct DirectionalResult{
    pub observation:RegionalObservation,pub support_visits:usize,
    pub selected_character_work:CharacterWork,
}
pub struct DirectionalFrontier{
    resident:DirectionalResident,tasks:Vec<DirectionalTask>,view:DirectionalView,
    root_center:[f64;2],root_half:[f64;2],
}
impl DirectionalFrontier{
    pub fn new(source:MomentSource,root_center:[f64;2],root_half:[f64;2],view:DirectionalView,
        pair_budget:usize,character_budget:usize)->Result<(Self,DirectionalFrontierWork),&'static str>{
        if pair_budget==0||pair_budget>1_000_000||
            root_center.iter().chain(view.center.iter()).any(|x|!x.is_finite())||
            root_half.iter().any(|x|!x.is_finite()||*x<=0.)||
            view.half.iter().any(|x|!x.is_finite()||*x<0.)||
            ![view.gap,view.wavelength,view.tolerance].iter().all(|x|x.is_finite()&&*x>0.){
            return Err("directional frontier domain")
        }
        let span=3u32.pow(source.depth() as u32);
        let mut tasks=vec![DirectionalTask{cell:SourceCell{x:0,y:0,side:span},
            center:view.center,half:view.half,kind:DirectionalTaskKind::Pending}];
        let mut todo=vec![(0usize,0u8)];let mut demands=Vec::new();
        let mut w=DirectionalFrontierWork::default();
        while let Some((id,depth))=todo.pop(){
            let t=tasks[id];let c=t.cell;w.pair_tests+=1;
            let fraction=c.side as f64/span as f64;
            let half=root_half.map(|x|x*fraction);
            let centre=std::array::from_fn::<_,2,_>(|i|
                root_center[i]+root_half[i]*(2.*[c.x,c.y][i] as f64/span as f64+fraction-1.));
            let offset=std::array::from_fn(|i|t.center[i]-centre[i]);
            match DirectionalWave::new(half,t.half,offset,view.gap,view.wavelength,view.tolerance){
                Ok(_)=>{
                    tasks[id].kind=DirectionalTaskKind::Row(demands.len());
                    demands.push(DirectionalDemand{cell:c,receiver_center:t.center,receiver_half:t.half,
                        gap:view.gap,wavelength:view.wavelength,tolerance:view.tolerance});continue
                },
                Err("directional wave needs refinement"|"directional wave range")=>{},
                Err(e)=>return Err(e),
            }
            let free=pair_budget-tasks.len();
            let axis=usize::from(t.half[1]>t.half[0]);
            let can_receiver=depth<32&&t.half[axis]>0.&&free>=2;
            let can_source=c.side>1&&free>=9;
            let source_size=half[0].max(half[1]);
            let first=tasks.len();
            if can_receiver&&(!can_source||t.half[axis]>=source_size){
                let mut h=t.half;h[axis]*=0.5;
                let mut left=t.center;let mut right=t.center;
                left[axis]-=h[axis];right[axis]+=h[axis];
                if left[axis]==right[axis]{return Err("directional receiver precision")}
                tasks[id].kind=DirectionalTaskKind::Receiver(first,axis);
                for center in [left,right]{tasks.push(DirectionalTask{cell:c,center,half:h,kind:DirectionalTaskKind::Pending});}
                todo.push((first+1,depth+1));todo.push((first,depth+1));w.receiver_splits+=1;
            }else if can_source{
                tasks[id].kind=DirectionalTaskKind::Source(first);let side=c.side/3;
                for y in 0..3{for x in 0..3{
                    tasks.push(DirectionalTask{cell:SourceCell{x:c.x+x*side,y:c.y+y*side,side},..t});
                }}
                for j in (0..9).rev(){todo.push((first+j,depth));}w.source_splits+=1;
            }else{return Err("directional frontier unresolved")}
        }
        w.retained_rows=demands.len();
        let (resident,acquisition)=DirectionalResident::new(source,root_center,root_half,&demands,character_budget)?;
        w.acquisition=acquisition;
        Ok((Self{resident,tasks,view,root_center,root_half},w))
    }
    pub fn generation(&self)->u64{self.resident.generation()}
    pub fn edit_texel(&mut self,x:u32,y:u32,value:Complex)->Result<DirectionalEditWork,&'static str>{
        self.resident.edit_texel(x,y,value)
    }
    /// Input is in root receiver coordinates [-1,1]^2. Receiver
    /// subdivision selects one side (right owns the common boundary);
    /// source subdivision adds all children. Transform normalized
    /// coordinates directly, avoiding subtraction of large world centres.
    pub fn observe(&self,uv:[f64;2])->Result<DirectionalResult,&'static str>{
        if !RegionalWave::valid_uv(uv){return Err("directional frontier endpoint")}
        let mut todo=vec![(0usize,uv)];let mut visits=0;let mut terms=0;
        let mut field=Complex::default();let mut error=0.;
        let mut selected_character_work=CharacterWork::default();
        while let Some((id,uv))=todo.pop(){
            visits+=1;
            match self.tasks[id].kind{
                DirectionalTaskKind::Pending=>return Err("unresolved directional task"),
                DirectionalTaskKind::Row(row)=>{
                    let v=self.resident.observe_with_work(row,uv,self.resident.query_budget,&mut selected_character_work)?;
                    field=field.add(v.field);error+=v.model_error;terms+=v.terms;
                },
                DirectionalTaskKind::Source(first)=>{
                    for j in (0..9).rev(){todo.push((first+j,uv));}
                },
                DirectionalTaskKind::Receiver(first,axis)=>{
                    let mut child=uv;let right=usize::from(uv[axis]>=0.);
                    child[axis]=2.*uv[axis]+if right==1{-1.}else{1.};
                    todo.push((first+right,child));
                },
            }
        }
        if !field.finite()||!error.is_finite(){return Err("directional frontier output")}
        Ok(DirectionalResult{observation:RegionalObservation{field,model_error:error,terms},support_visits:visits,selected_character_work})
    }
    pub fn view(&self)->DirectionalView{self.view}
    pub fn root_placement(&self)->([f64;2],[f64;2]){(self.root_center,self.root_half)}
    pub fn source(&self)->&MomentSource{&self.resident.source}
    /// Move the original grammar into a bounded consumer without retaining
    /// floating directional rows. New callers can pass MomentSource directly.
    pub fn into_source(self)->MomentSource{self.resident.source}
    /// Select the original support cut without evaluating its floating
    /// charts. All source children add, exactly one receiver child is
    /// chosen. A bounded consumer may re-evaluate at the original world
    /// endpoint independently of the proposal's local receiver coordinates.
    pub fn source_cover(&self,uv:[f64;2])->Result<(Vec<SourceCell>,usize),&'static str>{
        if !RegionalWave::valid_uv(uv){return Err("directional frontier endpoint")}
        let mut todo=vec![(0usize,uv)];let mut visits=0;let mut cells=Vec::new();
        while let Some((id,uv))=todo.pop(){
            visits+=1;
            let t=self.tasks[id];
            match t.kind{
                DirectionalTaskKind::Pending=>return Err("unresolved directional task"),
                DirectionalTaskKind::Row(_)=>cells.push(t.cell),
                DirectionalTaskKind::Source(first)=>{
                    for j in (0..9).rev(){todo.push((first+j,uv));}
                },
                DirectionalTaskKind::Receiver(first,axis)=>{
                    let right=usize::from(uv[axis]>=0.);
                    let mut child=uv;
                    child[axis]=2.*uv[axis]+if right==1{-1.}else{1.};
                    todo.push((first+right,child));
                },
            }
        }
        Ok((cells,visits))
    }
}
#[cfg(test)]
mod directional_frontier_tests{
    use super::*;
    #[test]fn complete_source_cover_and_receiver_selection(){
        let source=MomentSource::new(&[WaveSection::Uniform(real(1.))],0,3,0).unwrap();
        let v=DirectionalView{center:[10.,0.],half:[0.01;2],gap:10.,wavelength:0.01,tolerance:0.001};
        let (mut f,w)=DirectionalFrontier::new(source,[0.;2],[0.01;2],v,10000,10000).unwrap();
        assert_eq!(w.pair_tests,1+9*w.source_splits+2*w.receiver_splits);
        assert_eq!(w.retained_rows,1+8*w.source_splits+w.receiver_splits);
        let uv=[0.2,-0.4];
        let out=f.observe(uv).unwrap().observation;
        let mut exact=Complex::default();let k=TAU/v.wavelength;
        for y in 0..27{for x in 0..27{
            let dx=v.center[0]+v.half[0]*uv[0]-0.01*((2.*x as f64+1.)/27.-1.);
            let dy=v.center[1]+v.half[1]*uv[1]-0.01*((2.*y as f64+1.)/27.-1.);
            let r=dx.hypot(dy).hypot(v.gap);
            exact=exact.add(Complex{re:1.,im:-k*r}.mul(Complex::cis(k*r))
                .scale(v.gap/(TAU*r*r*r)*0.0004/729.));
        }}
        assert!(out.field.sub(exact).power().sqrt()<=out.model_error+1e-10);
        let before=f.generation();f.edit_texel(0,0,real(-1.)).unwrap();
        assert_eq!(f.generation(),before+1);
        assert!(f.observe(uv).unwrap().observation.field.sub(out.field).power()>0.);
        let source=MomentSource::new(&[WaveSection::Uniform(real(1.))],0,3,0).unwrap();
        let wide=DirectionalView{half:[1.;2],..v};
        assert!(DirectionalFrontier::new(source,[0.;2],[0.01;2],wide,1,10000).is_err());
    }
}

#[cfg(test)]
mod directional_quadratic_tests{
    use super::*;
    #[test]fn quadratic_root_and_signed_edit_match_dense(){
        let h=0.004;let depth=3;let n=27;let src=MomentSource::new(&[WaveSection::Uniform(real(1.))],0,depth,0).unwrap();
        let v=DirectionalView{center:[10.,0.],half:[h;2],gap:10.,wavelength:0.001,tolerance:0.001};
        let (mut f,w)=DirectionalFrontier::new(src,[0.;2],[h;2],v,1,100).unwrap();
        assert_eq!(w.pair_tests,1);assert_eq!(w.acquisition.moment_coordinates,6);
        for edited in [false,true]{
            if edited{f.edit_texel(1,2,real(-1.)).unwrap();}
            for uv in [[0.,0.],[-1.,1.],[0.21,-0.73]]{
                let mut exact=Complex::default();let k=TAU/v.wavelength;
                for y in 0..n{for x in 0..n{
                    let dx=v.center[0]+h*uv[0]-h*((2.*x as f64+1.)/n as f64-1.);
                    let dy=h*uv[1]-h*((2.*y as f64+1.)/n as f64-1.);
                    let r=dx.hypot(dy).hypot(v.gap);
                    let sign=if edited&&x==1&&y==2{-1.}else{1.};
                    exact=exact.add(Complex{re:1.,im:-k*r}.mul(Complex::cis(k*r)).scale(sign*v.gap/(TAU*r*r*r)*4.*h*h/(n*n) as f64));
                }}
                let o=f.observe(uv).unwrap().observation;
                assert_eq!(o.terms,6);assert!(o.field.sub(exact).power().sqrt()<=o.model_error+1e-10);
            }
        }
    }
}

#[cfg(test)]
mod directional_chirp_tests{
    use super::*;
    #[test]fn visible_root_and_budgeted_endpoint_with_edit(){
        let h=0.001;let n=27;let v=DirectionalView{center:[10.,0.],half:[h;2],gap:10.,
            wavelength:400e-9,tolerance:0.001};
        let make=||MomentSource::new(&[WaveSection::Uniform(real(1.))],0,3,0).unwrap();
        let (mut f,w)=DirectionalFrontier::new(make(),[0.;2],[h;2],v,1,10000).unwrap();
        assert_eq!(w.pair_tests,1);assert_eq!(w.acquisition.deferred_chirp_rows,1);
        let (tight,_)=DirectionalFrontier::new(make(),[0.;2],[h;2],v,1,1).unwrap();
        assert!(tight.observe([0.;2]).is_err());
        for edited in [false,true]{
            if edited{f.edit_texel(1,2,real(-1.)).unwrap();}
            for uv in [[0.,0.],[-1.,1.],[0.21,-0.73]]{
                let mut exact=Complex::default();let k=TAU/v.wavelength;
                for y in 0..n{for x in 0..n{
                    let dx=v.center[0]+h*uv[0]-h*((2.*x as f64+1.)/n as f64-1.);
                    let dy=h*uv[1]-h*((2.*y as f64+1.)/n as f64-1.);
                    let r=dx.hypot(dy).hypot(v.gap);
                    let sign=if edited&&x==1&&y==2{-1.}else{1.};
                    exact=exact.add(Complex{re:1.,im:-k*r}.mul(Complex::cis(k*r)).scale(sign*v.gap/(TAU*r*r*r)*4.*h*h/(n*n) as f64));
                }}
                let o=f.observe(uv).unwrap();
                assert!(o.selected_character_work.summaries>0);
                assert_eq!(o.observation.terms,3);
                assert!(o.observation.field.sub(exact).power().sqrt()<=o.observation.model_error+1e-10);
            }
        }
    }
}
