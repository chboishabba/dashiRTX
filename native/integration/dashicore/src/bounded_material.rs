//! Q40 bounded Fresnel interface for power-normalized coherent s/p fields.
//! Classical Snell/Fresnel laws, local oriented polarization bases.
//! Nonmagnetic, lossless isotropic half spaces, one wavelength at a time.
//! No geometry discovery, evanescent transfer, absorption or basis rotation.
//! Prior art: PBRT 4e, Specular Reflection and Transmission;
//! Mitsuba 3, Polarization (including TIR relative phase).
use dashi_native_fourier::selected_bounds::{Interval as I,ComplexBox as C,SCALE,phase_turns};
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
/// A coherent operator on two orthonormal, power-normalized field
/// coordinates. Caller supplies physically matching frame identities.
/// No implicit conversion between field, Stokes and radiance.
#[derive(Clone,Copy,Debug)]
pub struct BoundedJones{rows:[[C;2];2]}
impl BoundedJones{
    pub fn new(rows:[[C;2];2])->Self{Self{rows}}
    pub fn identity()->Self{Self::diagonal([real(one());2])}
    pub fn diagonal(d:[C;2])->Self{Self{rows:[[d[0],C::ZERO],[C::ZERO,d[1]]]}}
    /// Positive angle maps coordinates (x,y) to (c*x-s*y,s*x+c*y).
    /// For a passive coordinate-frame rotation by +theta use -theta.
    pub fn rotation(turns:I)->R<Self>{
        let z=phase_turns(turns)?;let c=real(z.re);let s=real(z.im);
        Ok(Self{rows:[[c,real(z.im.neg()?)],[s,c]]})
    }
    pub fn reflection(interface:&BoundedInterface)->Self{Self::diagonal(interface.reflection())}
    pub fn transmission(interface:&BoundedInterface)->Self{
        Self::diagonal(interface.transmission().map(real))
    }
    pub fn rows(&self)->[[C;2];2]{self.rows}
    /// Compose self then next; order is intentionally noncommutative.
    pub fn then(self,next:Self)->R<Self>{
        let mut rows=[[C::ZERO;2];2];
        for i in 0..2{for j in 0..2{
            rows[i][j]=next.rows[i][0].mul(self.rows[0][j])?
                .add(next.rows[i][1].mul(self.rows[1][j])?)?;
        }}
        Ok(Self{rows})
    }
    pub fn apply(self,field:[C;2])->R<[C;2]>{
        let mut out=[C::ZERO;2];
        for i in 0..2{
            out[i]=self.rows[i][0].mul(field[0])?.add(self.rows[i][1].mul(field[1])?)?;
        }
        Ok(out)
    }
    /// Repeated invariant common-frame block; binary powering does not
    /// enumerate interactions. The caller owns physical path validity.
    pub fn power(self,mut n:u64)->R<(Self,usize)>{
        let mut out=Self::identity();let mut base=self;let mut products=0;
        while n>0{
            if n&1!=0{out=out.then(base)?;products+=1;}
            n>>=1;
            if n>0{base=base.then(base)?;products+=1;}
        }
        Ok((out,products))
    }
    /// Compose first wall, second wall, then repeat. Operators include
    /// any required frame transformations; both are in a common basis.
    /// Propagation phase is separate unless already included in blocks.
    pub fn mirror_run(run:&dashi_rtx::optical_chart::MirrorRun,first:Self,second:Self)
        ->R<(Self,usize)>{
        if run.reflection_count()==0{return Ok((Self::identity(),0))}
        let (n,tail)=run.pairs();
        let (mut out,mut work)=if n==0{(Self::identity(),0)}
            else{let (p,w)=first.then(second)?.power(n)?;(p,w+1)};
        if tail{out=out.then(first)?;work+=1;}
        Ok((out,work))
    }
    /// Homogeneous geometric optical path in the original geometry unit.
    /// The exact rational squared length already includes every omitted
    /// reflected leg. No per-leg phase accumulation is performed.
    /// cycles_per_unit must include the physical length unit and index.
    pub fn mirror_run_with_phase(run:&dashi_rtx::optical_chart::MirrorRun,
        first:Self,second:Self,cycles_per_unit:I)->R<(Self,usize)>{
        if cycles_per_unit.endpoints()[0]<=0{return Err("mirror run frequency")}
        let (num,den)=run.length_squared();
        let length=I::ratio(num,den)?.sqrt()?;
        let phase=phase_turns(length.mul(cycles_per_unit)?)?;
        let (j,w)=Self::mirror_run(run,first,second)?;
        Ok((j.then(Self::diagonal([phase;2]))?,w+1))
    }
    /// Direct enclosure of (I-K)^(-1)b by the complex 2x2 adjugate.
    /// A determinant rectangle whose norm-square cannot exclude zero
    /// refuses. Algebraic inverse alone does not imply a convergent
    /// return series: the caller must establish the physical regime.
    pub fn solve_fixed(self,b:[C;2])->R<[C;2]>{
        let a=complex_sub(real(one()),self.rows[0][0])?;
        let d=complex_sub(real(one()),self.rows[1][1])?;
        let m=self.rows[0][1];let n=self.rows[1][0];
        let det=complex_sub(a.mul(d)?,m.mul(n)?)?;
        Ok([complex_div(d.mul(b[0])?.add(m.mul(b[1])?)?,det)?,
            complex_div(n.mul(b[0])?.add(a.mul(b[1])?)?,det)?])
    }
    /// Certify any supplied approximate solution via the actual equation
    /// residual. The candidate need not originate from a particular solver.
    pub fn certify_fixed(self,b:[C;2],candidate:[C;2])->R<([C;2],I)>{
        let q=self.contraction_upper()?;
        if q.endpoints()[1]>=SCALE{return Err("bounded Jones return not contractive")}
        let k=self.apply(candidate)?;
        let rho=[complex_sub(b[0].add(k[0])?,candidate[0])?,
            complex_sub(b[1].add(k[1])?,candidate[1])?];
        let mass=I::exact(complex_l1(rho[0])?.max(complex_l1(rho[1])?));
        let radius=mass.quotient(one().sub(q)?)?.endpoints()[1];
        let widen=|z:C|->R<C>{Ok(C{re:z.re.widen(radius)?,im:z.im.widen(radius)?})};
        Ok(([widen(candidate[0])?,widen(candidate[1])?],I::exact(radius)))
    }
    /// Direct convergent return sum, with no individual bounce evaluation.
    pub fn solve_return(self,b:[C;2])->R<[C;2]>{
        if self.contraction_upper()?.endpoints()[1]>=SCALE{
            return Err("bounded Jones return not contractive")
        }
        self.solve_fixed(b)
    }
    /// Induced max-of-component-L1 complex norm. Conservative (e.g.
    /// some unitary rotations exceed one), not a general passivity test.
    pub fn contraction_upper(self)->R<I>{
        let mut q=0;
        for row in self.rows{
            let n=complex_l1(row[0])?.checked_add(complex_l1(row[1])?)
                .ok_or("bounded Jones norm overflow")?;
            q=q.max(n);
        }
        Ok(I::exact(q))
    }
    /// Fixed common-frame return operator K with strict checked norm q<1.
    /// Enclose sum_{k>=0} K^k b after explicitly acquiring powers 0..steps.
    /// Coherent histories add before power; no independent path energies.
    /// This is not an automatic global scattering discovery algorithm.
    pub fn return_sum(self,source:[C;2],steps:usize)->R<([C;2],I)>{
        if steps>1_000_000{return Err("bounded Jones return budget")}
        let q=self.contraction_upper()?;
        if q.endpoints()[1]>=SCALE{return Err("bounded Jones return not contractive")}
        let mut term=source;let mut sum=source;
        for _ in 0..steps{
            term=self.apply(term)?;
            for j in 0..2{sum[j]=sum[j].add(term[j])?;}
        }
        let mass=I::exact(complex_l1(term[0])?.max(complex_l1(term[1])?));
        let tail=q.mul(mass)?.quotient(one().sub(q)?)?;
        let radius=tail.endpoints()[1];
        for a in &mut sum{
            *a=C{re:a.re.widen(radius)?,im:a.im.widen(radius)?};
        }
        Ok((sum,I::exact(radius)))
    }
}
fn complex_sub(a:C,b:C)->R<C>{Ok(C{re:a.re.sub(b.re)?,im:a.im.sub(b.im)?})}
fn complex_div(a:C,b:C)->R<C>{
    let den=b.re.square()?.add(b.im.square()?)?;
    if den.endpoints()[0]<=0{return Err("bounded Jones singular determinant")}
    let num=a.mul(C{re:b.re,im:b.im.neg()?})?;
    Ok(C{re:num.re.quotient(den)?,im:num.im.quotient(den)?})
}
fn complex_l1(z:C)->R<i128>{
    z.re.abs_upper()?.checked_add(z.im.abs_upper()?).ok_or("bounded Jones norm overflow")
}
/// Restricted two-patch diffuse secondary-source state. Real nonnegative
/// integrated energy in explicit common units, NOT a Jones field or RGB
/// amplitude. Rows are receiving patches, columns outgoing patches.
/// T includes geometric coupling and material response. The column-sum
/// test assumes equal energy units (not arbitrary radiance samples).
/// Strict row norm is an additional conservative convergence gate.
#[derive(Clone,Copy,Debug)]
pub struct PassivePair{rows:[[I;2];2]}
impl PassivePair{
    pub fn new(rows:[[I;2];2])->R<Self>{
        if rows.iter().flatten().any(|v|v.endpoints()[0]<0){
            return Err("negative secondary source coupling")
        }
        for j in 0..2{
            if rows[0][j].add(rows[1][j])?.endpoints()[1]>SCALE{
                return Err("nonpassive secondary source coupling")
            }
        }
        for row in rows{
            if row[0].add(row[1])?.endpoints()[1]>=SCALE{
                return Err("secondary source contraction unresolved")
            }
        }
        Ok(Self{rows})
    }
    fn operator(self)->BoundedJones{BoundedJones::new(self.rows.map(|r|r.map(real)))}
    pub fn solve(self,emission:[I;2])->R<[I;2]>{
        if emission.iter().any(|v|v.endpoints()[0]<0){return Err("negative emission")}
        let out=self.operator().solve_return(emission.map(real))?;
        let mut v=[zero();2];
        for j in 0..2{
            // Positive inverse via convergent nonnegative series.
            v[j]=I::new(out[j].re.endpoints()[0].max(0),out[j].re.endpoints()[1])?;
        }
        Ok(v)
    }
}
/// Retained direct solution for two secondary emitters. Edits use the
/// exact signed residual equation, not a new illumination bake. An old
/// interval is not a point solution: its midpoint is used as a new
/// candidate, and the full new residual includes the old uncertainty.
/// This makes the result safe even after repeated rounded edits.
pub struct PassivePairResident{
    coupling:PassivePair,emission:[I;2],field:[I;2],generation:u64,
}
impl PassivePairResident{
    pub fn new(coupling:PassivePair,emission:[I;2])->R<Self>{
        let field=coupling.solve(emission)?;
        Ok(Self{coupling,emission,field,generation:0})
    }
    pub fn field(&self)->[I;2]{self.field}
    pub fn generation(&self)->u64{self.generation}
    pub fn edit(&mut self,coupling:PassivePair,emission:[I;2])->R<[I;2]>{
        if emission.iter().any(|v|v.endpoints()[0]<0){return Err("negative emission")}
        if coupling.rows==self.coupling.rows&&emission==self.emission{return Ok(self.field)}
        let generation=self.generation.checked_add(1).ok_or("secondary source generation")?;
        let mut x=[C::ZERO;2];
        for j in 0..2{
            let [l,h]=self.field[j].endpoints();
            let mid=l.checked_add(h.checked_sub(l).ok_or("secondary source midpoint")?/2)
                .ok_or("secondary source midpoint")?;
            x[j]=real(I::exact(mid));
        }
        let op=coupling.operator();
        let kx=op.apply(x)?;
        let rho=[complex_sub(real(emission[0]).add(kx[0])?,x[0])?,
            complex_sub(real(emission[1]).add(kx[1])?,x[1])?];
        // Solve only the signed correction (I-T') delta = rho.
        let delta=op.solve_return(rho)?;
        let mut next=[zero();2];
        for j in 0..2{
            let z=x[j].add(delta[j])?.re;
            next[j]=I::new(z.endpoints()[0].max(0),z.endpoints()[1])?;
        }
        self.coupling=coupling;self.emission=emission;self.field=next;self.generation=generation;
        Ok(next)
    }
}

/// Two orthogonal detector components of one coherent mode. Distinct
/// mode IDs prevent an unphysical s/p cross term. Every history of that
/// mode must use the SAME final detector basis, bin and IDs. Caller
/// duplicates the original incoherent ensemble weight for these two IDs.
pub fn polarized_endpoints(bin:usize,mode:usize,field:[C;2])
    ->R<[dashi_rtx::operator_chart::BoundedEndpoint;2]>{
    let first=mode.checked_mul(2).ok_or("polarized mode overflow")?;
    let second=first.checked_add(1).ok_or("polarized mode overflow")?;
    Ok([super::CertifiedDelayPlan::endpoint(bin,first,field[0])?,
        super::CertifiedDelayPlan::endpoint(bin,second,field[1])?])
}

#[cfg(test)]
mod tests{
    use super::*;
    fn contains(v:I,x:f64){
        let [l,h]=v.endpoints();let scale=SCALE as f64;
        assert!(l as f64/scale-1e-12<=x&&x<=h as f64/scale+1e-12);
    }
    #[test]fn retained_secondary_source_delta(){
        let half=I::ratio(1,2).unwrap();
        let t=PassivePair::new([[zero(),half],[half,zero()]]).unwrap();
        let mut resident=PassivePairResident::new(t,[one(),zero()]).unwrap();
        let old=resident.field();contains(old[0],4./3.);contains(old[1],2./3.);
        // Turning off the source does not leave a red glow.
        let out=resident.edit(t,[zero(),zero()]).unwrap();
        contains(out[0],0.);contains(out[1],0.);assert_eq!(resident.generation(),1);
        // Remove one directed transfer (occlusion) and restore emission.
        let blocked=PassivePair::new([[zero(),half],[zero(),zero()]]).unwrap();
        let out=resident.edit(blocked,[one(),zero()]).unwrap();
        contains(out[0],1.);contains(out[1],0.);
        assert_eq!(resident.edit(blocked,[one(),zero()]).unwrap(),out);
        assert_eq!(resident.generation(),2);
        let before=resident.field();
        assert!(resident.edit(blocked,[one().neg().unwrap(),zero()]).is_err());
        assert_eq!(resident.field(),before);assert_eq!(resident.generation(),2);
        assert!(PassivePair::new([[one(),zero()],[zero(),zero()]]).is_err());
    }
    #[test]fn direct_return_and_binary_power(){
        let k=BoundedJones::diagonal([real(I::ratio(1,2).unwrap());2]);
        let field=[real(one()),C::ZERO];
        let out=k.solve_return(field).unwrap();contains(out[0].re,2.);
        let (enclosure,r)=k.certify_fixed(field,[real(I::ratio(15,8).unwrap()),C::ZERO]).unwrap();
        contains(enclosure[0].re,2.);contains(r,0.125);
        assert!(BoundedJones::identity().solve_return(field).is_err());
        assert!(BoundedJones::identity().solve_fixed(field).is_err());
        let (p,w)=BoundedJones::identity().power(1_000_000).unwrap();
        assert_eq!(p.apply(field).unwrap(),field);assert!(w<=40);
        let (p,_)=k.power(3).unwrap();contains(p.apply(field).unwrap()[0].re,0.125);
    }
    #[test]fn rotated_interfaces_and_coherent_return(){
        let r=BoundedJones::rotation(I::ratio(1,4).unwrap()).unwrap();
        let field=[real(one()),C::ZERO];
        let rotated=r.apply(field).unwrap();
        contains(rotated[0].re,0.);contains(rotated[1].re,1.);
        let d=BoundedJones::diagonal([real(I::ratio(1,2).unwrap()),real(I::ratio(1,4).unwrap())]);
        let rd=r.then(d).unwrap().apply(field).unwrap();
        let dr=d.then(r).unwrap().apply(field).unwrap();
        contains(rd[1].re,0.25);contains(dr[1].re,0.5);
        let inv=BoundedJones::rotation(I::ratio(-1,4).unwrap()).unwrap();
        let back=r.then(inv).unwrap().apply(field).unwrap();
        contains(back[0].re,1.);contains(back[1].re,0.);
        let k=BoundedJones::diagonal([real(I::ratio(1,2).unwrap());2]);
        let (sum,tail)=k.return_sum(field,8).unwrap();
        contains(sum[0].re,2.);assert!(tail.endpoints()[1]<=SCALE/256+1);
        assert!(BoundedJones::identity().return_sum(field,8).is_err());
        let mixed=[real(one()),real(one())];
        let ep=polarized_endpoints(0,0,mixed).unwrap();
        use dashi_rtx::operator_chart::{SpectralObserver,EnergyInterval};
        let o=SpectralObserver::compile(vec![vec![1]],1,&[]).unwrap();
        let (v,den)=o.observe_bounds(&[EnergyInterval::exact(0)],&[1,1],&ep,
            super::super::CertifiedDelayPlan::ENERGY_DEN).unwrap();
        assert_eq!(v[0].endpoints(),(2*den,2*den));
        // Two coherent histories of the same mode cancel componentwise.
        let neg=[real(one().neg().unwrap());2];
        let ep2=polarized_endpoints(0,0,neg).unwrap();
        let (v,_)=o.observe_bounds(&[EnergyInterval::exact(0)],&[1,1],
            &[ep[0],ep[1],ep2[0],ep2[1]],super::super::CertifiedDelayPlan::ENERGY_DEN).unwrap();
        assert_eq!(v[0],EnergyInterval::exact(0));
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
