//! Q40 bounded Fresnel interface for power-normalized coherent s/p fields.
//! Classical Snell/Fresnel laws, local oriented polarization bases.
//! Nonmagnetic, lossless isotropic half spaces, one wavelength at a time.
//! No geometry discovery, evanescent transfer, absorption or basis rotation.
//! Prior art: PBRT 4e, Specular Reflection and Transmission;
//! Mitsuba 3, Polarization (including TIR relative phase).
use dashi_native_fourier::selected_bounds::{Interval as I,ComplexBox as C,SCALE};
type R<T>=Result<T,&'static str>;
fn zero()->I{I::exact(0)}
fn one()->I{I::exact(SCALE)}
fn real(re:I)->C{C{re,im:zero()}}
fn clip(v:I,lo:i128,hi:i128)->R<I>{
    let [l,h]=v.endpoints();I::new(l.max(lo),h.min(hi))
}
fn unit(v:I)->R<I>{clip(v,0,SCALE)}
fn signed_unit(v:I)->R<I>{clip(v,-SCALE,SCALE)}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum RefractionRegime{Propagating,TotalInternalReflection}
/// Fields are in caller-supplied oriented local s/p frames with squared
/// magnitude equal to normal power flux in common units. Reflected p
/// axis uses the conventional Fresnel sign. Transmission is nonnegative
/// flux-normalized amplitude, NOT electric-field amplitude or radiance.
#[derive(Clone,Copy,Debug)]
pub struct BoundedInterface{
    regime:RefractionRegime,
    reflection:[C;2],transmission:[I;2],
    reflected_power:[I;2],transmitted_power:[I;2],
    transmitted_cosine:Option<I>,
}
impl BoundedInterface{
    pub fn new(incident_index:I,transmitted_index:I,incident_cosine:I)->R<Self>{
        if incident_index.endpoints()[0]<=0||transmitted_index.endpoints()[0]<=0||
            incident_cosine.endpoints()[0]<=0||incident_cosine.endpoints()[1]>SCALE{
            return Err("bounded interface domain")
        }
        let ni=incident_index;let nt=transmitted_index;let ci=incident_cosine;
        let st2=ni.quotient(nt)?.square()?.mul(unit(one().sub(ci.square()?)?)?)?;
        let [lo,hi]=st2.endpoints();
        let a=[ni.mul(ci)?,nt.mul(ci)?];
        if hi<=SCALE{
            let ct=unit(one().sub(st2)?)?.sqrt()?;
            let b=[nt.mul(ct)?,ni.mul(ct)?];
            let mut reflection=[C::ZERO;2];let mut transmission=[zero();2];
            let mut reflected_power=[zero();2];let mut transmitted_power=[zero();2];
            for j in 0..2{
                let r=signed_unit(a[j].sub(b[j])?.quotient(a[j].add(b[j])?)?)?;
                let rp=unit(r.square()?)?;let tp=unit(one().sub(rp)?)?;
                reflection[j]=real(r);transmission[j]=tp.sqrt()?;
                reflected_power[j]=rp;transmitted_power[j]=tp;
            }
            Ok(Self{regime:RefractionRegime::Propagating,reflection,transmission,
                reflected_power,transmitted_power,transmitted_cosine:Some(ct)})
        }else if lo>SCALE{
            // cos(theta_t)=+i*k for exp(+ikz) with exp(-i omega t).
            // (a-i*b)/(a+i*b) retains the polarization-dependent phase.
            let k=st2.sub(one())?.sqrt()?;
            let b=[nt.mul(k)?,ni.mul(k)?];
            let mut reflection=[C::ZERO;2];
            for j in 0..2{
                let aa=a[j].square()?;let bb=b[j].square()?;let den=aa.add(bb)?;
                reflection[j]=C{re:signed_unit(aa.sub(bb)?.quotient(den)?)?,
                    im:signed_unit(a[j].mul(b[j])?.times_integer(-2)?.quotient(den)?)?};
            }
            Ok(Self{regime:RefractionRegime::TotalInternalReflection,reflection,
                transmission:[zero();2],reflected_power:[one();2],
                transmitted_power:[zero();2],transmitted_cosine:None})
        }else{
            // No branch selected from an unresolved critical-angle box.
            Err("bounded interface critical refinement")
        }
    }
    pub fn regime(&self)->RefractionRegime{self.regime}
    pub fn reflection(&self)->[C;2]{self.reflection}
    pub fn transmission(&self)->[I;2]{self.transmission}
    pub fn reflected_power(&self)->[I;2]{self.reflected_power}
    pub fn transmitted_power(&self)->[I;2]{self.transmitted_power}
    pub fn transmitted_cosine(&self)->Option<I>{self.transmitted_cosine}
    /// Apply each diagonal Jones coefficient to the original bounded
    /// coherent field. Sum histories in a COMMON basis before power.
    pub fn reflect(&self,field:[C;2])->R<[C;2]>{
        Ok([self.reflection[0].mul(field[0])?,self.reflection[1].mul(field[1])?])
    }
    pub fn transmit(&self,field:[C;2])->R<[C;2]>{
        Ok([real(self.transmission[0]).mul(field[0])?,real(self.transmission[1]).mul(field[1])?])
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    fn contains(v:I,x:f64){
        let [l,h]=v.endpoints();let scale=SCALE as f64;
        assert!(l as f64/scale-1e-12<=x&&x<=h as f64/scale+1e-12);
    }
    #[test]fn normal_and_brewster_and_total_internal_phase(){
        let glass=I::ratio(3,2).unwrap();
        let normal=BoundedInterface::new(one(),glass,one()).unwrap();
        contains(normal.reflection()[0].re,-0.2);contains(normal.reflection()[1].re,0.2);
        for j in 0..2{
            contains(normal.reflected_power()[j],0.04);contains(normal.transmitted_power()[j],0.96);
            contains(normal.transmission()[j],0.96f64.sqrt());
        }
        let brewster=I::ratio(4,13).unwrap().sqrt().unwrap();
        let b=BoundedInterface::new(one(),glass,brewster).unwrap();
        contains(b.reflection()[1].re,0.);
        let tir=BoundedInterface::new(glass,one(),I::ratio(1,2).unwrap()).unwrap();
        assert_eq!(tir.regime(),RefractionRegime::TotalInternalReflection);
        assert_eq!(tir.reflected_power(),[one();2]);assert_eq!(tir.transmitted_power(),[zero();2]);
        let k=(27f64/16.-1.).sqrt();
        for (j,(a,b)) in [(0.75,k),(0.5,1.5*k)].into_iter().enumerate(){
            let d=a*a+b*b;
            contains(tir.reflection()[j].re,(a*a-b*b)/d);
            contains(tir.reflection()[j].im,-2.*a*b/d);
        }
        assert_ne!(tir.reflection()[0],tir.reflection()[1]);
        let wide=I::new(SCALE/2,SCALE).unwrap();
        assert!(BoundedInterface::new(glass,one(),wide).is_err());
        let field=[real(one()),real(one())];
        assert_eq!(tir.transmit(field).unwrap(),[C::ZERO;2]);
        assert_eq!(tir.reflect(field).unwrap(),tir.reflection());
    }
}
