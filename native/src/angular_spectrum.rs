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
    chart:&'a RegionalWave,values:Vec<Complex>,l1:f64,pub source_terms:usize,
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
        Ok(RegionalMoments{chart:self,values,l1,source_terms})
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
        let model_error=c.error*self.l1*c.scale;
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
