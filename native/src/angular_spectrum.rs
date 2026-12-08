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
