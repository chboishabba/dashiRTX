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

use dashi_rtx::wave_chart::{Layer,Wave};
use std::collections::{BTreeMap,BTreeSet};
/// Passive surface network on the original finite wave_chart Layer
/// topology. Exact constructor uses nonnegative Q40 Wave.re weights
/// with Wave.im=0; bounded constructor takes explicit coefficient boxes.
/// This is a separate physical interpretation from complex coherent
/// amplitude. Integrated energy units and uniform patch closure apply.
#[derive(Default,Debug)]
pub struct PassiveNetworkWork{
    pub components_solved:usize,pub incoming_edges:usize,pub outgoing_edges:usize,
    pub changed_fields:usize,pub edited_edges:usize,pub edited_emissions:usize,
}
pub struct PassiveNetwork{
    graph:Layer,coefficients:Vec<I>,emission:Vec<I>,field:Vec<I>,generation:u64,
    incoming:Vec<Vec<usize>>,outgoing:Vec<Vec<usize>>,
    component:Vec<usize>,members:Vec<Vec<usize>>,
    row_sums:Vec<i128>,column_sums:Vec<i128>,
}
fn passive_weight(v:Wave)->R<i128>{
    if v.im!=0||v.re<0||v.re>SCALE{return Err("passive network coefficient")}
    Ok(v.re)
}
fn checked_sum(a:i128,b:i128)->R<i128>{a.checked_add(b).ok_or("passive network sum")}
fn passive_bound(v:I)->R<i128>{
    let [l,h]=v.endpoints();
    if l<0||h>SCALE{return Err("passive network coefficient box")}
    Ok(h)
}
/// Acquire an integrated-energy coupling for two facing Lambertian
/// uniform patches from the ORIGINAL geometry/visibility interval.
/// Region encloses the source-area kernel integral at every receiver
/// point; its average therefore lies in that same interval. Convert
/// uniform outgoing source power to uniform outgoing receiver power:
/// T_ij = reflectance_i * (area_i/area_j) * mean_receiver(kernel) / pi.
/// Uniform patch closure is an explicit model assumption; this is
/// not a certificate that general spatially varying radiosity is uniform.
pub fn acquire_diffuse_energy(region:&dashi_rtx::region_transfer::Region,
    reflectance:I,tolerance:i128,max_cells:usize)
    ->R<(I,dashi_rtx::region_transfer::Receipt)>{
    passive_bound(reflectance)?;
    let (receiver,source)=region.patch_areas();
    if receiver<=0||source<=0{return Err("diffuse energy patch area")}
    let receipt=region.acquire(tolerance,max_cells)?;
    let kernel=I::new(receipt.bound.lo,receipt.bound.hi)?;
    let pi=I::new(3454217652357,3454217652358)?;
    let coefficient=kernel.mul(I::ratio(receiver,source)?)?.mul(reflectance)?.quotient(pi)?;
    Ok((coefficient,receipt))
}
/// Direct nonnegative interval Schur elimination of X=E+TX.
/// Entry boxes are independent conservative enclosures; all actual
/// matrices must be strictly row contractive. Positive pivots are
/// checked after each elimination, not assumed from rounded arithmetic.
/// The caller owns physical units. Returns one enclosing vector, not
/// a claim that interval arithmetic is associative or exact.
pub fn positive_block_solve(mut t:Vec<Vec<I>>,mut b:Vec<I>)->R<(Vec<I>,usize)>{
    let n=b.len();
    if n==0||n>64||t.len()!=n||t.iter().any(|r|r.len()!=n)||
        b.iter().any(|v|v.endpoints()[0]<0){return Err("positive block domain")}
    for row in &t{
        let mut q=0;
        for &v in row{q=checked_sum(q,passive_bound(v)?)?;}
        if q>=SCALE{return Err("positive block contraction")}
    }
    let mut work=0;
    // Normalize the eliminated row; substitution keeps all remaining
    // coefficients and right-hand sides nonnegative.
    for k in 0..n{
        let pivot=one().sub(t[k][k])?;
        if pivot.endpoints()[0]<=0{return Err("positive block pivot")}
        b[k]=b[k].quotient(pivot)?;
        for j in k+1..n{t[k][j]=t[k][j].quotient(pivot)?;}
        for i in k+1..n{
            let w=t[i][k];if w.endpoints()[1]==0{continue}
            b[i]=b[i].add(w.mul(b[k])?)?;
            for j in k+1..n{
                t[i][j]=t[i][j].add(w.mul(t[k][j])?)?;work+=1;
            }
        }
    }
    for i in (0..n).rev(){
        for j in i+1..n{b[i]=b[i].add(t[i][j].mul(b[j])?)?;work+=1;}
    }
    Ok((b,work))
}
/// Retained interval inverse of a strictly contractive nonnegative
/// comparison matrix. Every entry encloses the corresponding inverse
/// entry for EVERY coefficient selection in the original box.
/// This is an inverse enclosure, not an exact rounded LU factor.
#[derive(Clone,Debug)]
pub struct PositiveFactor{t:Vec<Vec<I>>,inverse:Vec<Vec<I>>}
#[derive(Default,Debug)]
pub struct FactorWork{
    pub products:usize,pub cold_factors:usize,pub bordered_factors:usize,
    pub principal_entries:usize,pub retained_coefficients:usize,
}
fn contraction(t:&[Vec<I>])->R<()>{
    let n=t.len();
    if n==0||n>64||t.iter().any(|r|r.len()!=n){return Err("positive factor domain")}
    for row in t{
        let mut q=0;
        for &v in row{q=checked_sum(q,passive_bound(v)?)?;}
        if q>=SCALE{return Err("positive factor contraction")}
    }
    Ok(())
}
fn inverse_entry(x:I,diagonal:bool)->R<I>{
    let [l,h]=x.endpoints();
    // Neumann positivity and the identity term hold for the actual
    // inverse, including the unchanged principal submatrix.
    I::new(l.max(if diagonal{SCALE}else{0}),h)
}
fn accumulate(sum:I,a:I,b:I,w:&mut FactorWork)->R<I>{
    w.products+=1;sum.add(a.mul(b)?)
}
fn dot_factor(a:&[I],b:impl Iterator<Item=I>,w:&mut FactorWork)->R<I>{
    a.iter().copied().zip(b).try_fold(zero(),|s,(x,y)|accumulate(s,x,y,w))
}
impl PositiveFactor{
    /// Positive elimination with all identity columns as right-hand
    /// sides. Cold construction only; subsequent RHS solves are quadratic.
    pub fn new(t:Vec<Vec<I>>)->R<(Self,FactorWork)>{
        contraction(&t)?;
        let n=t.len();let mut a=t.clone();
        let mut inv=vec![vec![zero();n];n];
        for i in 0..n{inv[i][i]=one();}
        let mut w=FactorWork{cold_factors:1,..Default::default()};
        for k in 0..n{
            let p=one().sub(a[k][k])?;
            if p.endpoints()[0]<=0{return Err("positive factor pivot")}
            for j in k+1..n{a[k][j]=a[k][j].quotient(p)?;}
            for j in 0..n{inv[k][j]=inv[k][j].quotient(p)?;}
            for i in k+1..n{
                let v=a[i][k];if v.endpoints()[1]==0{continue}
                for j in k+1..n{a[i][j]=accumulate(a[i][j],v,a[k][j],&mut w)?;}
                for j in 0..n{inv[i][j]=accumulate(inv[i][j],v,inv[k][j],&mut w)?;}
            }
        }
        for i in (0..n).rev(){for k in i+1..n{
            for j in 0..n{inv[i][j]=accumulate(inv[i][j],a[i][k],inv[k][j],&mut w)?;}
        }}
        for i in 0..n{for j in 0..n{inv[i][j]=inverse_entry(inv[i][j],i==j)?;}}
        Ok((Self{t,inverse:inv},w))
    }
    pub fn solve(&self,b:&[I])->R<(Vec<I>,usize)>{
        if b.len()!=self.t.len()||b.iter().any(|v|v.endpoints()[0]<0){
            return Err("positive factor rhs")
        }
        let mut w=FactorWork::default();
        let field=self.inverse.iter().map(|row|dot_factor(row,b.iter().copied(),&mut w))
            .collect::<R<Vec<_>>>()?;
        Ok((field,w.products))
    }
    /// Replace old coordinate p by two adjacent children p,p+1.
    /// The unchanged coefficient block must match byte-for-byte.
    /// Principal deletion and two-column bordering are O(n^2).
    /// Interval dependency can widen the inverse or obscure a pivot;
    /// in that case refuse, never promote a midpoint to a certificate.
    pub fn split(&self,p:usize,t:Vec<Vec<I>>)->R<(Self,FactorWork)>{
        contraction(&t)?;
        let n=self.t.len();
        if p>=n||t.len()!=n+1{return Err("positive factor split domain")}
        let old:Vec<_>=(0..n).filter(|&i|i!=p).collect();
        let new:Vec<_>=old.iter().map(|&i|if i<p{i}else{i+1}).collect();
        let f=[p,p+1];let m=old.len();
        let mut w=FactorWork{bordered_factors:1,..Default::default()};
        let mut c=vec![vec![zero();m];m];
        // If R=(I-T_old)^-1, the inverse of its unchanged principal
        // operator is C=R_uu-R_up R_pu/R_pp.
        let pivot=self.inverse[p][p];
        for i in 0..m{for j in 0..m{
            if self.t[old[i]][old[j]]!=t[new[i]][new[j]]{
                return Err("positive factor changed principal")
            }
            w.retained_coefficients+=1;w.principal_entries+=1;w.products+=1;
            let correction=self.inverse[old[i]][p].mul(self.inverse[p][old[j]])?.quotient(pivot)?;
            c[i][j]=inverse_entry(self.inverse[old[i]][old[j]].sub(correction)?,i==j)?;
        }}
        // U=C*T_uf; V=T_fu*C; S=I-T_ff-T_fu*U.
        let mut u=vec![[zero();2];m];let mut v=[vec![zero();m],vec![zero();m]];
        for i in 0..m{for a in 0..2{
            u[i][a]=dot_factor(&c[i],new.iter().map(|&j|t[j][f[a]]),&mut w)?;
            for k in 0..m{v[a][i]=accumulate(v[a][i],t[f[a]][new[k]],c[k][i],&mut w)?;}
        }}
        let mut e=[[zero();2];2];
        for a in 0..2{for b in 0..2{
            e[a][b]=t[f[a]][f[b]];
            for k in 0..m{e[a][b]=accumulate(e[a][b],t[f[a]][new[k]],u[k][b],&mut w)?;}
        }}
        let a=one().sub(e[0][0])?;let d=one().sub(e[1][1])?;
        if a.endpoints()[0]<=0||d.endpoints()[0]<=0{return Err("positive border pivot")}
        let det=a.mul(d)?.sub(e[0][1].mul(e[1][0])?)?;w.products+=2;
        if det.endpoints()[0]<=0{return Err("positive border determinant")}
        let z=[[inverse_entry(d.quotient(det)?,true)?,e[0][1].quotient(det)?],
            [e[1][0].quotient(det)?,inverse_entry(a.quotient(det)?,true)?]];
        let mut uz=vec![[zero();2];m];let mut zv=[vec![zero();m],vec![zero();m]];
        for i in 0..m{for a in 0..2{for b in 0..2{
            uz[i][a]=accumulate(uz[i][a],u[i][b],z[b][a],&mut w)?;
            zv[a][i]=accumulate(zv[a][i],z[a][b],v[b][i],&mut w)?;
        }}}
        let mut inverse=vec![vec![zero();n+1];n+1];
        for i in 0..m{for j in 0..m{
            inverse[new[i]][new[j]]=inverse_entry(dot_factor(&uz[i],(0..2).map(|a|v[a][j]),&mut w)?.add(c[i][j])?,i==j)?;
        }}
        for i in 0..m{for a in 0..2{
            inverse[new[i]][f[a]]=uz[i][a];inverse[f[a]][new[i]]=zv[a][i];
        }}
        for a in 0..2{for b in 0..2{inverse[f[a]][f[b]]=z[a][b];}}
        Ok((Self{t,inverse},w))
    }
}
use dashi_rtx::region_transfer::{Rect,Blocker,Region,intersects_footprint};
/// A surface section stores outgoing radiosity density, not total power.
/// Constant emission and diffuse reflectance on each current section;
/// the actual outgoing field may vary at every point within the section.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct SurfaceSection{
    pub plane:usize,pub rect:Rect,pub emission:I,pub reflectance:I,
}
#[derive(Default,Debug)]
pub struct SurfaceSectionWork{
    pub acquired_pairs:usize,pub reused_pairs:usize,pub kernel_cells:usize,
    pub blocker_tests:usize,pub block_products:usize,pub inherited_bounds:usize,
    pub cold_factors:usize,pub bordered_factors:usize,pub retained_coefficients:usize,
    pub border_refusals:usize,pub local_splits:usize,pub local_terms:usize,
    pub majorant_fallbacks:usize,pub residual_rows:usize,pub residual_radius:i128,
    pub hierarchy_nodes:usize,pub hierarchy_splits:usize,pub hierarchy_open:usize,
    pub cut_hits:usize,pub cut_retained_terms:usize,pub cut_checks:usize,
    pub cut_refreshed_terms:usize,pub cut_restarts:usize,pub cut_hint_checks:usize,
    pub cut_geometry_tests:usize,
    pub dependency_rows:usize,
}
type SectionPair=(usize,Rect,Rect);
/// Persistent geometric source tree. Internal bounds are hulls of
/// descendant pointwise fields, NOT sums or averaged radiance.
#[derive(Clone,Copy)]
struct SurfaceNode{
    rect:Rect,bound:I,parent:Option<usize>,children:Option<[usize;2]>,
    leaf_index:Option<usize>,hint:Option<usize>,
}
#[derive(Clone)]
struct SurfaceTree{nodes:Vec<SurfaceNode>,leaves:Vec<usize>,epoch:u128}
fn hull_density(a:I,b:I)->I{
    let [l,h]=a.endpoints();let [m,n]=b.endpoints();
    I::new(l.min(m),h.max(n)).expect("ordered hull")
}
impl SurfaceTree{
    fn new(a:Rect,b:Rect)->Self{
        let leaf=|rect:Rect,i|SurfaceNode{rect,bound:zero(),parent:None,children:None,
            leaf_index:Some(i),hint:rect.split().map(|_|i)};
        Self{nodes:vec![leaf(a,0),leaf(b,1)],leaves:vec![0,1],epoch:0}
    }
    fn pull(&mut self,id:usize){
        if let Some([a,b])=self.nodes[id].children{
            self.nodes[id].bound=hull_density(self.nodes[a].bound,self.nodes[b].bound);
            self.nodes[id].hint=self.nodes[a].hint.or(self.nodes[b].hint);
        }
    }
    fn refresh(&mut self,fields:&[I]){
        self.epoch=self.epoch.saturating_add(1);
        debug_assert_eq!(self.leaves.len(),fields.len());
        for (&id,&field) in self.leaves.iter().zip(fields){self.nodes[id].bound=field;}
        for id in (0..self.nodes.len()).rev(){self.pull(id);}
    }
    fn upward(&mut self,mut id:usize){
        while let Some(p)=self.nodes[id].parent{self.pull(p);id=p;}
    }
    fn set_leaf(&mut self,index:usize,bound:I){
        let id=self.leaves[index];if self.nodes[id].bound==bound{return}
        self.epoch=self.epoch.saturating_add(1);self.nodes[id].bound=bound;self.upward(id);
    }
    fn split(&mut self,index:usize,rects:[Rect;2],bounds:[I;2]){
        self.epoch=self.epoch.saturating_add(1);
        let p=self.leaves[index];let first=self.nodes.len();
        for i in 0..2{let id=first+i;let rect=rects[i];
            self.nodes.push(SurfaceNode{rect,bound:bounds[i],parent:Some(p),children:None,
                leaf_index:Some(index+i),hint:rect.split().map(|_|id)});
        }
        self.nodes[p].children=Some([first,first+1]);self.nodes[p].leaf_index=None;
        self.leaves[index]=first;self.leaves.insert(index+1,first+1);
        for (i,&id) in self.leaves.iter().enumerate().skip(index+2){self.nodes[id].leaf_index=Some(i);}
        self.pull(p);self.upward(p);
    }
    fn leaves_at(&self,plane:usize,point:[i64;2])->Vec<usize>{
        if plane>1{return vec![]}
        let mut todo=vec![plane];let mut out=vec![];
        while let Some(id)=todo.pop(){
            let node=self.nodes[id];
            if !(0..2).all(|k|node.rect.lo[k]<=point[k]&&point[k]<=node.rect.hi[k]){continue}
            if let Some(i)=node.leaf_index{out.push(i)}
            else if let Some([a,b])=node.children{todo.push(b);todo.push(a);}
        }
        out
    }
}
type RowKey=(usize,Rect,[i128;2]);
#[derive(Clone,Copy)]
struct RetainedTerm{value:I,source:I,children:Option<[usize;2]>}
struct RetainedSurfaceCut{
    active:BTreeMap<usize,RetainedTerm>,
    queue:BTreeSet<(i128,usize)>,ranking:BTreeSet<(i128,usize)>,
    total:I,best:I,epoch:u128,generation:u64,geometry_dirty:BTreeSet<usize>,
}
fn surface_width(z:I)->i128{let [l,h]=z.endpoints();h-l}
fn replace_surface_term(total:I,old:I,new:I)->R<I>{
    let [l,h]=total.endpoints();let [m,n]=old.endpoints();
    I::new(l.checked_sub(m).ok_or("source cut lower replacement")?,
        h.checked_sub(n).ok_or("source cut upper replacement")?)?.add(new)
}
impl RetainedSurfaceCut{
    fn insert(&mut self,id:usize,t:RetainedTerm){
        let width=surface_width(t.value);
        self.active.insert(id,t);self.ranking.insert((width,id));
        if t.children.is_some()&&width>0{self.queue.insert((width,id));}
    }
    fn remove(&mut self,id:usize)->RetainedTerm{
        let t=self.active.remove(&id).expect("active source term");
        let key=(surface_width(t.value),id);
        self.ranking.remove(&key);self.queue.remove(&key);t
    }
}
/// Two facing planar diffuse surfaces, no same-plane transfer. Geometry
/// is restricted to the original Region producer. A leaf cover is
/// created by exact rectangle splitting; interiors are disjoint.
/// Geometry-only pair boxes survive material/illumination changes.
/// A new cut may cost a dense <=64-state block solve: this is not a
/// claim of sublinear global refinement or general scene acquisition.
pub struct SurfaceSectionResident{
    sections:Vec<SurfaceSection>,field:Vec<I>,gap:i64,blockers:Vec<Blocker>,
    geometry:BTreeMap<SectionPair,I>,generation:u64,cache_limit:usize,
    tolerance:i128,max_cells:usize,factor:Option<PositiveFactor>,tree:SurfaceTree,
    cuts:BTreeMap<RowKey,RetainedSurfaceCut>,cut_slots:usize,
}
fn meet_density(a:I,b:I)->R<I>{
    let [l,h]=a.endpoints();let [m,n]=b.endpoints();
    I::new(l.max(m),h.min(n))
}
// The two-plane diffuse kernel integrates to one over the whole
// opposite plane: integral_0^infinity 2*z^2*r/(z^2+r^2)^2 dr=1.
// Finite source support and visibility only decrease this mass.
// Consequently ||T||_infty <= max reflectance, independent of cut.
// This analytic model bound is not a kernel-checked continuum theorem.
fn surface_majorant(sections:&[SurfaceSection])->R<(I,Vec<I>)>{
    let mut q=0;let mut e=0;
    for s in sections{
        q=q.max(passive_bound(s.reflectance)?);
        if s.emission.endpoints()[0]<0{return Err("surface majorant emission")}
        e=e.max(s.emission.endpoints()[1]);
    }
    if q>=SCALE{return Err("surface majorant contraction")}
    let mass=I::exact(I::exact(e).quotient(one().sub(I::exact(q))?)?.endpoints()[1]);
    let field=sections.iter().map(|s|{
        let upper=s.emission.add(s.reflectance.mul(mass)?)?.endpoints()[1].min(mass.endpoints()[1]);
        I::new(s.emission.endpoints()[0],upper)
    }).collect::<R<Vec<_>>>()?;
    Ok((I::exact(q),field))
}
/// Bound the new physical field from the old one and a vector of
/// sup-norm bounds on the actual signed edit defect. The old fields
/// enclose the OLD exact solution; no midpoint or zero old residual
/// is assumed. The global resolvent bound is refined once per row.
fn surface_residual_edit(sections:&[SurfaceSection],old:&[I],defect:&[I])
    ->R<(Vec<I>,SurfaceSectionWork)>{
    if old.len()!=sections.len()||defect.len()!=sections.len(){return Err("surface residual extent")}
    let (q,prior)=surface_majorant(sections)?;
    let mut max_defect=0;
    for &v in defect{
        if v.endpoints()[0]<0{return Err("negative surface defect bound")}
        max_defect=max_defect.max(v.endpoints()[1]);
    }
    let radius=I::exact(I::exact(max_defect).quotient(one().sub(q)?)?.endpoints()[1]);
    let mut result=Vec::with_capacity(old.len());
    for i in 0..old.len(){
        let local=defect[i].add(sections[i].reflectance.mul(radius)?)?.endpoints()[1]
            .min(radius.endpoints()[1]);
        result.push(meet_density(old[i].widen(local)?,prior[i])?);
    }
    Ok((result,SurfaceSectionWork{residual_rows:old.len(),
        residual_radius:radius.endpoints()[1],..Default::default()}))
}
impl SurfaceSectionResident{
    pub fn new(a:SurfaceSection,b:SurfaceSection,gap:i64,blockers:Vec<Blocker>,
        tolerance:i128,max_cells:usize,cache_limit:usize)->R<(Self,SurfaceSectionWork)>{
        if a.plane!=0||b.plane!=1||tolerance<0||max_cells==0||max_cells>1_000_000||
            cache_limit>1_000_000{return Err("surface section domain")}
        Region::new(a.rect,b.rect,gap,blockers.clone())?;
        Region::new(b.rect,a.rect,gap,vec![])?;
        let mut s=Self{sections:vec![a,b],field:vec![],gap,blockers,
            geometry:BTreeMap::new(),generation:0,cache_limit,tolerance,max_cells,factor:None,
            tree:SurfaceTree::new(a.rect,b.rect),cuts:BTreeMap::new(),cut_slots:0};
        match s.solve_cut(&s.sections.clone(),None){
            Ok((field,w,factor))=>{s.tree.refresh(&field);s.field=field;s.factor=Some(factor);Ok((s,w))},
            Err(_)=>{
                let (_,field)=surface_majorant(&s.sections)?;
                s.tree.refresh(&field);s.field=field;
                // Count the failed attempt explicitly; its detailed
                // geometry work is not available from the old error API.
                Ok((s,SurfaceSectionWork{majorant_fallbacks:1,..Default::default()}))
            }
        }
    }
    pub fn sections(&self)->&[SurfaceSection]{&self.sections}
    pub fn fields(&self)->&[I]{&self.field}
    pub fn generation(&self)->u64{self.generation}
    pub fn retained_source_cuts(&self)->usize{self.cuts.len()}
    pub fn retained_source_terms(&self)->usize{self.cut_slots}
    pub fn clear_source_cuts(&mut self){self.cuts.clear();self.cut_slots=0;}
    fn kernel(&mut self,plane:usize,receiver:Rect,source:Rect,w:&mut SurfaceSectionWork)->R<I>{
        let key=(plane,receiver,source);
        if let Some(&v)=self.geometry.get(&key){w.reused_pairs+=1;return Ok(v)}
        let blockers=self.blockers.iter().map(|&b|if plane==0{b}
            else{Blocker{z:self.gap-b.z,rect:b.rect}}).collect();
        let region=Region::new(receiver,source,self.gap,blockers)?;
        let receipt=region.acquire(self.tolerance,self.max_cells)?;
        w.acquired_pairs+=1;w.kernel_cells+=receipt.cells_evaluated;
        w.blocker_tests+=receipt.blocker_tests;
        let pi=I::new(3454217652357,3454217652358)?;
        let k=I::new(receipt.bound.lo,receipt.bound.hi)?.quotient(pi)?;
        if self.geometry.len()<self.cache_limit{self.geometry.insert(key,k);}
        Ok(k)
    }
    fn solve_cut(&mut self,sections:&[SurfaceSection],split:Option<usize>)->R<(Vec<I>,SurfaceSectionWork,PositiveFactor)>{
        let n=sections.len();
        let split=split.filter(|_|self.factor.as_ref().is_some_and(|f|f.t.len()+1==n));
        if n>64||sections.iter().any(|s|s.emission.endpoints()[0]<0){
            return Err("surface section capacity or emission")
        }
        let mut w=SurfaceSectionWork::default();let mut t=vec![vec![zero();n];n];
        for (i,r) in sections.iter().enumerate(){
            passive_bound(r.reflectance)?;
            for (j,s) in sections.iter().enumerate(){
                if let (Some(p),Some(factor))=(split,&self.factor){
                    let old=|k:usize|if k<p{Some(k)}else if k>p+1{Some(k-1)}else{None};
                    if let (Some(a),Some(b))=(old(i),old(j)){
                        t[i][j]=factor.t[a][b];w.retained_coefficients+=1;continue
                    }
                }
                if r.plane==s.plane{continue}
                let kernel=self.kernel(r.plane,r.rect,s.rect,&mut w)?;
                // Pointwise density transport: NO receiver/source area
                // ratio. Region already integrates the source measure.
                t[i][j]=kernel.mul(r.reflectance)?;
            }
        }
        // Comparison theorem: L<=true continuum field<=U, where
        // L=(I-T_low)^-1 E_low and U=(I-T_high)^-1 E_high.
        // The interval solve encloses both endpoint systems. Nonnegative
        // kernel and complete partition are essential. Strict upper row
        // contraction also bounds the physical integral operator.
        let (factor,fw)=match (split,&self.factor){
            (Some(p),Some(old))=>match old.split(p,t.clone()){
                Ok(v)=>v,
                Err(_)=>{w.border_refusals+=1;PositiveFactor::new(t)?}
            },
            _=>PositiveFactor::new(t)?,
        };
        let emission:Vec<_>=sections.iter().map(|s|s.emission).collect();
        let (field,products)=factor.solve(&emission)?;
        w.block_products=products+fw.products;w.cold_factors=fw.cold_factors;
        w.bordered_factors=fw.bordered_factors;Ok((field,w,factor))
    }
    /// One complete source subtree contribution. Source hull bounds
    /// all its descendant fields; Region integrates over the entire
    /// rectangle exactly once. No unresolved descendant is dropped.
    fn source_term(&mut self,plane:usize,receiver:Rect,reflectance:I,id:usize,
        work:&mut SurfaceSectionWork)->R<I>{
        let node=self.tree.nodes[id];work.hierarchy_nodes+=1;
        let kernel=self.kernel(plane,receiver,node.rect,work)?;
        let [l,h]=kernel.endpoints();
        let kernel=I::new(l,h.min(SCALE))?; // full-plane mass <=1
        kernel.mul(reflectance)?.mul(node.bound)
    }
    fn retained_term(&mut self,plane:usize,receiver:Rect,reflectance:I,id:usize,
        work:&mut SurfaceSectionWork)->R<RetainedTerm>{
        let node=self.tree.nodes[id];
        Ok(RetainedTerm{value:self.source_term(plane,receiver,reflectance,id,work)?,
            source:node.bound,children:node.children})
    }
    fn root_cut(&mut self,plane:usize,receiver:Rect,reflectance:I,
        work:&mut SurfaceSectionWork)->R<RetainedSurfaceCut>{
        let root=1-plane;let t=self.retained_term(plane,receiver,reflectance,root,work)?;
        let mut cut=RetainedSurfaceCut{active:BTreeMap::new(),queue:BTreeSet::new(),
            ranking:BTreeSet::new(),total:t.value,best:t.value,epoch:self.tree.epoch,
            generation:self.generation,geometry_dirty:BTreeSet::new()};
        cut.insert(root,t);Ok(cut)
    }
    /// Retain an exact endpoint sum over a complete active source cut.
    /// max_nodes is the cumulative tree-node target AND a cap on new
    /// term evaluations this call. Existing tighter cuts can be reused
    /// under smaller budgets. A changed tree checks only active terms;
    /// a changed hull/visibility reacquires only the corresponding term.
    /// If refresh exceeds budget restart at the root, keeping an old
    /// best bound ONLY at the identical physical revision.
    fn hierarchical_row(&mut self,plane:usize,receiver:Rect,reflectance:I,
        max_nodes:usize,tolerance:i128,work:&mut SurfaceSectionWork)->R<(I,Option<usize>)>{
        if plane>1||max_nodes==0||max_nodes>8191||tolerance<0{
            return Err("surface hierarchical row budget")
        }
        let key=(plane,receiver,reflectance.endpoints());
        let initial_work=work.hierarchy_nodes;
        let mut cut=if let Some(mut old)=self.cuts.remove(&key){
            self.cut_slots-=old.active.len();
            work.cut_hits+=1;work.cut_retained_terms+=old.active.len();
            let same=old.generation==self.generation;
            let prior=if same{Some(old.best)}else{None};
            if old.epoch!=self.tree.epoch||self.tree.epoch==u128::MAX||
                !old.geometry_dirty.is_empty()||!same{
                let mut changed=Vec::new();
                let mut dirty=0usize;
                for (&id,&term) in &old.active{
                    work.cut_checks+=1;
                    let node=self.tree.nodes[id];
                    let refresh=node.bound!=term.source||old.geometry_dirty.contains(&id);
                    if refresh{dirty+=1;}
                    if refresh||node.children!=term.children{changed.push((id,refresh));}
                }
                if dirty>max_nodes{
                    work.cut_restarts+=1;
                    old=self.root_cut(plane,receiver,reflectance,work)?;
                }else{
                    for (id,refresh) in changed{
                        let before=old.remove(id);
                        let after=if refresh{
                            work.cut_refreshed_terms+=1;
                            self.retained_term(plane,receiver,reflectance,id,work)?
                        }else{RetainedTerm{children:self.tree.nodes[id].children,..before}};
                        old.total=replace_surface_term(old.total,before.value,after.value)?;
                        old.insert(id,after);
                    }
                    old.geometry_dirty.clear();old.epoch=self.tree.epoch;
                    old.generation=self.generation;old.best=old.total;
                }
                if let Some(prior)=prior{old.best=meet_density(prior,old.total)?;}
            }
            old
        }else{self.root_cut(plane,receiver,reflectance,work)?};
        while surface_width(cut.best)>tolerance&&2*cut.active.len()+1<=max_nodes&&
            work.hierarchy_nodes-initial_work+2<=max_nodes{
            let Some((_,id))=cut.queue.iter().next_back().copied() else{break};
            let [a,b]=self.tree.nodes[id].children.expect("internal source");
            let x=self.retained_term(plane,receiver,reflectance,a,work)?;
            let y=self.retained_term(plane,receiver,reflectance,b,work)?;
            let old=cut.remove(id);work.hierarchy_splits+=1;
            cut.total=replace_surface_term(cut.total,old.value,x.value.add(y.value)?)?;
            cut.best=meet_density(cut.best,cut.total)?;
            cut.insert(a,x);cut.insert(b,y);
        }
        work.hierarchy_open+=cut.queue.len();
        let mut hint=None;
        for &(_,id) in cut.ranking.iter().rev(){
            work.cut_hint_checks+=1;
            if let Some(i)=self.tree.nodes[id].hint.and_then(|k|self.tree.nodes[k].leaf_index){
                hint=Some(i);break
            }
        }
        let best=cut.best;
        // Independently cap active source slots by the supplied cache
        // capacity. No hidden unbounded receiver-plan allocation.
        if cut.active.len()<=self.cache_limit.saturating_sub(self.cut_slots){
            self.cut_slots+=cut.active.len();self.cuts.insert(key,cut);
        }
        Ok((best,hint))
    }
    /// Mark only active pair footprints affected by a successful blocker
    /// revision. Old best totals are invalidated lazily by generation;
    /// unaffected pair terms can still be reused if their hulls match.
    fn dirty_source_cuts(&mut self,old:Option<Blocker>,new:Option<Blocker>,
        work:&mut SurfaceSectionWork){
        let gap=self.gap;
        for (&(plane,receiver,_),cut) in &mut self.cuts{
            for &id in cut.active.keys(){
                let source=self.tree.nodes[id].rect;
                work.cut_geometry_tests+=1;
                if [old,new].into_iter().flatten().any(|mut b|{
                    if plane==1{b.z=gap-b.z;}
                    intersects_footprint(receiver,source,gap,b)
                }){cut.geometry_dirty.insert(id);}
            }
        }
    }
    /// The observer may refine a selected receiver section without
    /// scanning its opposite leaves. Each child uses a bounded complete
    /// hierarchical source cut and retains the parent's physical prior.
    pub fn refine_virtual(&mut self,index:usize,max_nodes:usize,tolerance:i128)->R<SurfaceSectionWork>{
        if self.sections.len()>=4096{return Err("local surface section capacity")}
        let parent=*self.sections.get(index).ok_or("surface section index")?;
        let (a,b)=parent.rect.split().ok_or("surface section terminal")?;
        let mut work=SurfaceSectionWork::default();let mut bounds=[self.field[index];2];
        for (k,rect) in [a,b].into_iter().enumerate(){
            let (value,_)=self.hierarchical_row(parent.plane,rect,parent.reflectance,max_nodes,tolerance,&mut work)?;
            bounds[k]=meet_density(parent.emission.add(value)?,self.field[index])?;
            work.inherited_bounds+=1;
        }
        self.tree.split(index,[a,b],bounds);
        self.sections[index].rect=a;self.sections.insert(index+1,SurfaceSection{rect:b,..parent});
        self.field[index]=bounds[0];self.field.insert(index+1,bounds[1]);
        work.local_splits=1;Ok(work)
    }
    pub fn probe_hierarchical(&mut self,plane:usize,point:[i64;2],max_nodes:usize,tolerance:i128)
        ->R<(I,Option<usize>,SurfaceSectionWork)>{
        let indices=self.tree.leaves_at(plane,point);
        if indices.is_empty(){return Err("surface observation outside cover")}
        let mut work=SurfaceSectionWork::default();let mut result:Option<I>=None;
        let mut hint=None;let mut score=0;
        let rect=Rect{lo:point,hi:point};
        for i in indices{
            let r=self.sections[i];
            let (row,source)=self.hierarchical_row(plane,rect,r.reflectance,max_nodes,tolerance,&mut work)?;
            let value=meet_density(r.emission.add(row)?,self.field[i])?;
            let [l,h]=value.endpoints();
            if hint.is_none()||h-l>score{
                hint=source.or_else(||r.rect.split().map(|_|i));score=h-l;
            }
            result=Some(match result{None=>value,Some(z)=>hull_density(z,value)});
        }
        Ok((result.ok_or("surface observation outside cover")?,hint,work))
    }
    /// A cheap same-scene refinement of just the selected section.
    /// The complete old field remains an enclosure of all source
    /// contributions. The two new receiver rows evaluate the physical
    /// equation against those priors; no global matrix is constructed.
    /// This is valid even without a fine-cut contraction certificate.
    /// The original coarse inverse is retained but is NOT used as the
    /// factor of the new cut. Global refine may cold-rebase later.
    pub fn refine_local(&mut self,index:usize)->R<SurfaceSectionWork>{
        if self.sections.len()>=4096{return Err("local surface section capacity")}
        let parent=*self.sections.get(index).ok_or("surface section index")?;
        let (a,b)=parent.rect.split().ok_or("surface section terminal")?;
        let sections=self.sections.clone();
        let mut w=SurfaceSectionWork::default();
        let mut bounds=[self.field[index];2];
        for (k,rect) in [a,b].into_iter().enumerate(){
            let mut value=parent.emission;
            for (j,s) in sections.iter().enumerate(){
                if s.plane==parent.plane{continue}
                let kernel=self.kernel(parent.plane,rect,s.rect,&mut w)?;
                value=value.add(kernel.mul(parent.reflectance)?.mul(self.field[j])?)?;
                w.local_terms+=1;
            }
            bounds[k]=meet_density(value,self.field[index])?;w.inherited_bounds+=1;
        }
        self.tree.split(index,[a,b],bounds);
        self.sections[index].rect=a;
        self.sections.insert(index+1,SurfaceSection{rect:b,..parent});
        self.field[index]=bounds[0];self.field.insert(index+1,bounds[1]);
        w.local_splits=1;Ok(w)
    }
    /// Re-evaluate one existing leaf against complete current priors.
    /// The meet only tightens a same-scene enclosure. Other leaves are
    /// unchanged. Repeated calls can propagate new constraints in
    /// observer-selected order without materializing a dense operator.
    pub fn tighten_local(&mut self,index:usize)->R<SurfaceSectionWork>{
        let r=*self.sections.get(index).ok_or("surface section index")?;
        let sections=self.sections.clone();let mut w=SurfaceSectionWork::default();
        let mut value=r.emission;
        for (j,s) in sections.iter().enumerate(){
            if r.plane==s.plane{continue}
            value=value.add(self.kernel(r.plane,r.rect,s.rect,&mut w)?
                .mul(r.reflectance)?.mul(self.field[j])?)?;
            w.local_terms+=1;
        }
        self.field[index]=meet_density(value,self.field[index])?;self.tree.set_leaf(index,self.field[index]);w.inherited_bounds=1;
        Ok(w)
    }
    /// Explicit cold rebase when a complete current-cut inverse is
    /// needed. Parent bounds remain valid under this same-scene operation.
    pub fn rebase_factor(&mut self)->R<SurfaceSectionWork>{
        let (mut field,mut w,factor)=self.solve_cut(&self.sections.clone(),None)?;
        for (i,v) in field.iter_mut().enumerate(){
            *v=meet_density(*v,self.field[i])?;w.inherited_bounds+=1;
        }
        self.tree.refresh(&field);self.field=field;self.factor=Some(factor);Ok(w)
    }
    /// Same physical scene, finer representation. Intersect every
    /// resulting enclosure with its old parent (including unchanged
    /// leaves). Failed solve leaves the old cut and field published.
    pub fn refine(&mut self,index:usize)->R<SurfaceSectionWork>{
        let parent=*self.sections.get(index).ok_or("surface section index")?;
        let (a,b)=parent.rect.split().ok_or("surface section terminal")?;
        let mut sections=self.sections.clone();
        sections[index].rect=a;sections.insert(index+1,SurfaceSection{rect:b,..parent});
        let (mut field,mut w,factor)=self.solve_cut(&sections,Some(index))?;
        for (i,v) in field.iter_mut().enumerate(){
            let old=if i<=index{i}else{i-1};
            *v=meet_density(*v,self.field[old])?;w.inherited_bounds+=1;
        }
        self.tree.split(index,[a,b],[field[index],field[index+1]]);self.tree.refresh(&field);
        self.sections=sections;self.field=field;self.factor=Some(factor);Ok(w)
    }
    /// Local change of emission/reflectance with a signed physical
    /// defect certificate, retaining the old field as a prior rather
    /// than constructing a new dense inverse. Other physical parameters
    /// retain their identities. Strict analytic reflectance contraction
    /// is required. A previous factor belongs to the old revision.
    pub fn edit_section_residual(&mut self,index:usize,emission:I,reflectance:I)->R<SurfaceSectionWork>{
        let mut sections=self.sections.clone();
        let old=*sections.get(index).ok_or("surface section index")?;
        if old.emission==emission&&old.reflectance==reflectance{return Ok(SurfaceSectionWork::default())}
        sections[index].emission=emission;sections[index].reflectance=reflectance;
        let generation=self.generation.checked_add(1).ok_or("surface generation")?;
        let mass=I::exact(self.field.iter().map(|v|v.endpoints()[1]).max().unwrap_or(0));
        let de=if emission==old.emission{0}else{emission.sub(old.emission)?.abs_upper()?};
        let dr=if reflectance==old.reflectance{0}else{reflectance.sub(old.reflectance)?.abs_upper()?};
        let mut defect=vec![zero();sections.len()];
        defect[index]=I::exact(de).add(I::exact(dr).mul(mass)?)?;
        let (field,w)=surface_residual_edit(&sections,&self.field,&defect)?;
        self.tree.refresh(&field);self.sections=sections;self.field=field;self.generation=generation;self.factor=None;
        Ok(w)
    }
    /// A material or emission edit changes the physical problem;
    /// old field envelopes are NOT intersected. Geometry is reusable.
    pub fn edit_section(&mut self,index:usize,emission:I,reflectance:I)->R<SurfaceSectionWork>{
        if !self.factor.as_ref().is_some_and(|f|f.t.len()==self.sections.len()){
            return self.edit_section_residual(index,emission,reflectance)
        }
        let mut sections=self.sections.clone();
        let s=sections.get_mut(index).ok_or("surface section index")?;
        if s.emission==emission&&s.reflectance==reflectance{return Ok(SurfaceSectionWork::default())}
        let same_operator=s.reflectance==reflectance;
        s.emission=emission;s.reflectance=reflectance;
        let generation=self.generation.checked_add(1).ok_or("surface generation")?;
        if same_operator{
            if let Some(factor)=self.factor.as_ref().filter(|f|f.t.len()==sections.len()){
                let (field,products)=factor.solve(&sections.iter().map(|s|s.emission).collect::<Vec<_>>())?;
                self.tree.refresh(&field);self.sections=sections;self.field=field;self.generation=generation;
                return Ok(SurfaceSectionWork{block_products:products,..Default::default()})
            }
        }
        let (field,w,factor)=self.solve_cut(&sections,None)?;
        self.tree.refresh(&field);self.sections=sections;self.field=field;self.factor=Some(factor);self.generation=generation;Ok(w)
    }
    /// A blocker change invalidates geometry pairs only where old OR
    /// new projected footprints intersect. Includes zero coefficients.
    /// Stage on an isolated cache to keep the old scene atomic on refusal.
    pub fn edit_blocker(&mut self,slot:usize,new:Option<Blocker>)->R<SurfaceSectionWork>{
        if slot>self.blockers.len()||slot==self.blockers.len()&&new.is_none(){
            return Err("surface blocker index")
        }
        let old=self.blockers.get(slot).copied();if old==new{return Ok(SurfaceSectionWork::default())}
        let mut blockers=self.blockers.clone();
        match (old,new){
            (Some(_),Some(b))=>blockers[slot]=b,
            (Some(_),None)=>{blockers.remove(slot);},
            (None,Some(b))=>blockers.push(b),
            _=>return Err("surface blocker edit"),
        }
        // Validate even if all retained pairs happen to be disjoint.
        let a=self.sections.iter().find(|s|s.plane==0).ok_or("surface plane")?;
        let b=self.sections.iter().find(|s|s.plane==1).ok_or("surface plane")?;
        Region::new(a.rect,b.rect,self.gap,blockers.clone())?;
        let generation=self.generation.checked_add(1).ok_or("surface generation")?;
        let mut geometry=self.geometry.clone();
        geometry.retain(|&(p,r,s),_|![old,new].into_iter().flatten().any(|mut b|{
            if p==1{b.z=self.gap-b.z;}intersects_footprint(r,s,self.gap,b)
        }));
        if !self.factor.as_ref().is_some_and(|f|f.t.len()==self.sections.len()){
            // Complete opposite-plane root hull, so no quadratic scan
            // of source leaves is needed to bound affected receiver rows.
            let mut roots=[None::<Rect>;2];
            for s in &self.sections{
                roots[s.plane]=Some(match roots[s.plane]{
                    None=>s.rect,
                    Some(r)=>Rect{lo:std::array::from_fn(|i|r.lo[i].min(s.rect.lo[i])),
                        hi:std::array::from_fn(|i|r.hi[i].max(s.rect.hi[i]))}
                });
            }
            let mass=I::exact(self.field.iter().map(|v|v.endpoints()[1]).max().unwrap_or(0));
            let mut defect=Vec::with_capacity(self.sections.len());
            for s in &self.sections{
                let opposite=roots[1-s.plane].ok_or("surface opposite root")?;
                let hit=[old,new].into_iter().flatten().any(|mut b|{
                    if s.plane==1{b.z=self.gap-b.z;}
                    intersects_footprint(s.rect,opposite,self.gap,b)
                });
                // |V'-V|<=1. Affected row kernel mass is <=1.
                defect.push(if hit{s.reflectance.mul(mass)?}else{zero()});
            }
            let (field,mut w)=surface_residual_edit(&self.sections,&self.field,&defect)?;
            self.tree.refresh(&field);self.field=field;self.blockers=blockers;self.geometry=geometry;
            self.generation=generation;self.factor=None;self.dirty_source_cuts(old,new,&mut w);return Ok(w)
        }
        let mut trial=Self{sections:self.sections.clone(),field:vec![],gap:self.gap,blockers,
            geometry,generation,cache_limit:self.cache_limit,tolerance:self.tolerance,max_cells:self.max_cells,factor:None,
            tree:self.tree.clone(),cuts:BTreeMap::new(),cut_slots:0};
        let (field,mut w,factor)=trial.solve_cut(&trial.sections.clone(),None)?;trial.tree.refresh(&field);trial.field=field;trial.factor=Some(factor);
        trial.cuts=std::mem::take(&mut self.cuts);trial.cut_slots=self.cut_slots;
        trial.dirty_source_cuts(old,new,&mut w);*self=trial;Ok(w)
    }
    /// Evaluate the fixed-point equation at one hitscan point using
    /// the already solved surface enclosures. No global block solve.
    /// Intersect with the current leaf enclosure: both constrain the
    /// SAME physical field. Scores only order optional later splitting.
    pub fn probe(&mut self,plane:usize,point:[i64;2])->R<(I,Option<usize>,SurfaceSectionWork)>{
        let prior=self.observe(plane,point)?;
        let mut work=SurfaceSectionWork::default();
        let sections=self.sections.clone();let mut result:Option<I>=None;
        let mut choice:Option<(i128,usize)>=None;
        let p=Rect{lo:point,hi:point};
        for (i,r) in sections.iter().enumerate(){
            if r.plane!=plane||!(0..2).all(|k|r.rect.lo[k]<=point[k]&&point[k]<=r.rect.hi[k]){continue}
            let mut value=r.emission;
            let [lo,hi]=self.field[i].endpoints();
            if r.rect.split().is_some()&&choice.map_or(true,|(w,_)|hi-lo>w){choice=Some((hi-lo,i));}
            for (j,s) in sections.iter().enumerate(){
                if s.plane==plane{continue}
                let term=self.kernel(plane,p,s.rect,&mut work)?.mul(r.reflectance)?.mul(self.field[j])?;
                value=value.add(term)?;
                let [lo,hi]=term.endpoints();
                if s.rect.split().is_some()&&choice.map_or(true,|(w,_)|hi-lo>w){choice=Some((hi-lo,j));}
            }
            let value=meet_density(value,self.field[i])?;
            result=Some(match result{None=>value,Some(a)=>{
                let [l,h]=a.endpoints();let [m,n]=value.endpoints();I::new(l.min(m),h.max(n))?
            }});
        }
        Ok((meet_density(prior,result.ok_or("surface probe cover")?)?,choice.map(|(_,i)|i),work))
    }
    /// Pointwise field bound for a hitscan location. At shared closed
    /// boundaries hull the adjacent sections (safe for either material).
    pub fn observe(&self,plane:usize,point:[i64;2])->R<I>{
        let mut result:Option<I>=None;
        for i in self.tree.leaves_at(plane,point){
            let z=self.field[i];
            result=Some(match result{None=>z,Some(a)=>hull_density(a,z)});
        }
        result.ok_or("surface observation outside cover")
    }
}
/// One wavelength's diffuse surface field and caller-calibrated
/// density-to-detector energy factor, in common Q40 units. No implicit
/// conversion of radiosity density to detector power or coherent field.
pub struct SurfaceBand{
    bin:usize,gain:I,surface:SurfaceSectionResident,
}
impl SurfaceBand{
    pub fn new(bin:usize,gain:I,surface:SurfaceSectionResident)->R<Self>{
        if bin>=dashi_rtx::operator_chart::Cie1931Samples::BINS||gain.endpoints()[0]<0{
            return Err("surface band calibration")
        }
        Ok(Self{bin,gain,surface})
    }
    pub fn surface_mut(&mut self)->&mut SurfaceSectionResident{&mut self.surface}
    pub fn bin(&self)->usize{self.bin}
    pub fn observe_density(&self,plane:usize,point:[i64;2])->R<I>{self.surface.observe(plane,point)}
    /// Explicit calibrated gain maps Q40 radiosity density into Q40
    /// detector energy, then exactly regrids to the original Q80
    /// coherent-energy units. No energy-to-amplitude conversion.
    pub fn detector_energy_q80(&self,density:I)->R<dashi_rtx::operator_chart::EnergyInterval>{
        density_energy_q80(density,self.gain)
    }
}
/// Shared calibrated diffuse density-to-energy conversion for both
/// surface solvers. Exact numerator regrid, not a second observer.
pub(crate) fn density_energy_q80(density:I,gain:I)->R<dashi_rtx::operator_chart::EnergyInterval>{
    if density.endpoints()[0]<0||gain.endpoints()[0]<0{return Err("surface detector energy")}
    let [l,h]=density.mul(gain)?.endpoints();
    let scale=SCALE as u128;
    let l=u128::try_from(l).map_err(|_|"surface detector energy")?
        .checked_mul(scale).ok_or("surface detector energy range")?;
    let h=u128::try_from(h).map_err(|_|"surface detector energy")?
        .checked_mul(scale).ok_or("surface detector energy range")?;
    dashi_rtx::operator_chart::EnergyInterval::new(l,h)
}
#[derive(Default,Debug)]
pub struct SurfaceColourWork{
    pub observer_tests:usize,pub probes:usize,pub splits:usize,
    pub acquired_pairs:usize,pub reused_pairs:usize,pub kernel_cells:usize,
    pub blocker_tests:usize,pub block_products:usize,
    pub local_terms:usize,pub cold_factors:usize,pub bordered_factors:usize,
    pub hierarchy_nodes:usize,pub hierarchy_splits:usize,
    pub cut_hits:usize,pub cut_refreshed_terms:usize,pub cut_restarts:usize,
    pub dependency_rows:usize,
}
impl SurfaceColourWork{
    pub(crate) fn record(&mut self,w:SurfaceSectionWork){
        self.acquired_pairs+=w.acquired_pairs;self.reused_pairs+=w.reused_pairs;
        self.kernel_cells+=w.kernel_cells;self.blocker_tests+=w.blocker_tests;
        self.block_products+=w.block_products;self.local_terms+=w.local_terms;
        self.cold_factors+=w.cold_factors;self.bordered_factors+=w.bordered_factors;
        self.hierarchy_nodes+=w.hierarchy_nodes;self.hierarchy_splits+=w.hierarchy_splits;
        self.cut_hits+=w.cut_hits;self.cut_refreshed_terms+=w.cut_refreshed_terms;self.cut_restarts+=w.cut_restarts;
        self.dependency_rows+=w.dependency_rows;
    }
}
/// Query a fixed hitscan point on a common physical chart. All bands
/// supplied by caller form the complete diffuse spectral source;
/// omitted bins are explicitly zero by this input model. Use actual
/// CIE admission first, then local point probes, then selected section
/// splits only if necessary. Each call has explicit probe/split caps.
/// Spectral ranking uses calibrated width, not an optimality claim.
pub fn acquire_surface_colour(bands:&mut [SurfaceBand],
    observer:&dashi_rtx::operator_chart::Cie1931Observer,plane:usize,point:[i64;2],
    max_probes:usize,max_splits:usize)->R<(Option<[u8;3]>,SurfaceColourWork)>{
    use dashi_rtx::operator_chart::{Cie1931Samples,EnergyInterval};
    if bands.len()>4096||max_probes>4096||max_splits>64{return Err("surface colour budget")}
    let mut fields=bands.iter().map(|b|b.surface.observe(plane,point)).collect::<R<Vec<_>>>()?;
    let mut choices=vec![None;bands.len()];let mut probed=vec![false;bands.len()];
    let mut probe_budget=vec![1usize;bands.len()];
    let mut work=SurfaceColourWork::default();
    loop{
        let mut energy=vec![EnergyInterval::exact(0);Cie1931Samples::BINS];
        let mut scores=Vec::with_capacity(bands.len());
        for (b,&z) in bands.iter().zip(&fields){
            let [l,h]=z.mul(b.gain)?.endpoints();
            let l=u128::try_from(l).map_err(|_|"surface colour energy")?;
            let h=u128::try_from(h).map_err(|_|"surface colour energy")?;
            energy[b.bin]=energy[b.bin].add(EnergyInterval::new(l,h)?)?;
            scores.push(h-l);
        }
        work.observer_tests+=1;
        if let Some(code)=observer.admit_d65_srgb(&energy,&[],&[],SCALE as u128)?{
            return Ok((Some(code),work))
        }
        if work.probes<max_probes{
            if let Some(i)=(0..bands.len()).filter(|&i|!probed[i]).max_by_key(|&i|scores[i]){
                let (z,choice,w)=bands[i].surface.probe_hierarchical(plane,point,probe_budget[i],0)?;
                fields[i]=meet_density(fields[i],z)?;choices[i]=choice;
                probed[i]=w.hierarchy_open==0||probe_budget[i]>=8191;
                probe_budget[i]=(2*probe_budget[i]+1).min(8191);
                work.probes+=1;work.record(w);continue
            }
        }
        if work.splits>=max_splits||work.probes>=max_probes{return Ok((None,work))}
        let Some(i)=(0..bands.len()).filter(|&i|choices[i].is_some()).max_by_key(|&i|scores[i])
            else{return Ok((None,work))};
        let w=bands[i].surface.refine_virtual(choices[i].take().expect("selected split"),7,0)?;
        work.splits+=1;work.record(w);
        fields[i]=meet_density(fields[i],bands[i].surface.observe(plane,point)?)?;
        probed[i]=false;probe_budget[i]=1;
    }
}
impl PassiveNetwork{
    /// Discover strongly connected components from the fixed structural
    /// support (including zero-weight slots). Eligible components have
    /// at most two states, so the existing direct solver pays their
    /// internal cycles without bounce enumeration. Larger SCCs refuse;
    /// a general sparse block solver is not silently substituted.
    pub fn new(graph:Layer,emission:Vec<I>)->R<(Self,PassiveNetworkWork)>{
        let coefficients=graph.edges.iter().map(|e|passive_weight(e.weight).map(I::exact))
            .collect::<R<Vec<_>>>()?;
        Self::new_bounded(graph,coefficients,emission)
    }
    /// The original Layer supplies only structural from/to slots here;
    /// explicit coefficient boxes replace its integer weight payload.
    pub fn new_bounded(graph:Layer,coefficients:Vec<I>,emission:Vec<I>)->R<(Self,PassiveNetworkWork)>{
        let n=graph.outputs;
        if n==0||n>4096||emission.len()!=n||graph.edges.len()>1_000_000||
            coefficients.len()!=graph.edges.len()||
            emission.iter().any(|e|e.endpoints()[0]<0){
            return Err("passive network domain")
        }
        let mut incoming=vec![Vec::new();n];let mut outgoing=incoming.clone();
        let mut row_sums=vec![0;n];let mut column_sums=row_sums.clone();
        for (j,e) in graph.edges.iter().enumerate(){
            if e.from>=n||e.to>=n{return Err("passive network edge index")}
            let w=passive_bound(coefficients[j])?;
            row_sums[e.to]=checked_sum(row_sums[e.to],w)?;
            column_sums[e.from]=checked_sum(column_sums[e.from],w)?;
            incoming[e.to].push(j);outgoing[e.from].push(j);
        }
        if row_sums.iter().any(|&q|q>=SCALE)||column_sums.iter().any(|&q|q>SCALE){
            return Err("passive network contraction or energy")
        }
        // Iterative Kosaraju, so deeply connected geometry cannot
        // overflow a recursive host call stack. Structural support is
        // fixed for this owner; topology edits require reconstruction.
        let mut seen=vec![false;n];let mut finish=Vec::with_capacity(n);
        for root in 0..n{
            if seen[root]{continue}
            let mut stack=vec![(root,false)];
            while let Some((v,exit))=stack.pop(){
                if exit{finish.push(v);continue}
                if seen[v]{continue}seen[v]=true;
                stack.push((v,true));
                for &j in &outgoing[v]{let u=graph.edges[j].to;if !seen[u]{stack.push((u,false));}}
            }
        }
        let mut component=vec![usize::MAX;n];let mut members=Vec::new();
        for root in finish.into_iter().rev(){
            if component[root]!=usize::MAX{continue}
            let id=members.len();let mut group=Vec::new();let mut stack=vec![root];
            component[root]=id;
            while let Some(v)=stack.pop(){
                group.push(v);if group.len()>2{return Err("passive network large return component")}
                for &j in &incoming[v]{
                    let u=graph.edges[j].from;
                    if component[u]==usize::MAX{component[u]=id;stack.push(u);}
                }
            }
            group.sort_unstable();members.push(group);
        }
        if graph.edges.iter().any(|e|component[e.from]>component[e.to]){
            return Err("passive network component order")
        }
        let mut x=Self{graph,coefficients,emission,field:vec![zero();n],generation:0,
            incoming,outgoing,component,members,row_sums,column_sums};
        let mut work=PassiveNetworkWork::default();
        let no_edits=BTreeMap::new();let no_weights=BTreeMap::new();let no_fields=BTreeMap::new();
        for id in 0..x.members.len(){
            let values=x.solve_component(id,&no_edits,&no_weights,&no_fields,&mut work)?;
            for (v,z) in values{x.field[v]=z;work.changed_fields+=1;}
        }
        Ok((x,work))
    }
    pub fn field(&self)->&[I]{&self.field}
    pub fn generation(&self)->u64{self.generation}
    pub fn component_count(&self)->usize{self.members.len()}
    fn solve_component(&self,id:usize,emissions:&BTreeMap<usize,I>,
        weights:&BTreeMap<usize,I>,staged:&BTreeMap<usize,I>,
        work:&mut PassiveNetworkWork)->R<Vec<(usize,I)>>{
        let group=&self.members[id];let mut rhs=[zero();2];let mut rows=[[zero();2];2];
        for (i,&v) in group.iter().enumerate(){
            rhs[i]=emissions.get(&v).copied().unwrap_or(self.emission[v]);
            for &j in &self.incoming[v]{
                let e=self.graph.edges[j];work.incoming_edges+=1;
                let w=weights.get(&j).copied().unwrap_or(self.coefficients[j]);
                if self.component[e.from]==id{
                    let k=group.iter().position(|&u|u==e.from).ok_or("passive component member")?;
                    rows[i][k]=rows[i][k].add(w)?;
                }else{
                    let z=staged.get(&e.from).copied().unwrap_or(self.field[e.from]);
                    rhs[i]=rhs[i].add(w.mul(z)?)?;
                }
            }
        }
        let result=PassivePair::new(rows)?.solve(rhs)?;work.components_solved+=1;
        Ok(group.iter().copied().zip(result).collect())
    }
    /// Existing emission and edge-slot changes only. Stage coefficient
    /// validity, local component solves, and successor reopening before
    /// publishing. Unaffected components retain their exact enclosures.
    /// Equal enclosures need not reopen successors (not a claim that
    /// the unknown physical field is exactly unchanged).
    pub fn edit(&mut self,emissions:&[(usize,I)],weights:&[(usize,Wave)])->R<PassiveNetworkWork>{
        let boxes=weights.iter().map(|&(j,z)|Ok((j,I::exact(passive_weight(z)?))))
            .collect::<R<Vec<_>>>()?;
        self.edit_bounded(emissions,&boxes)
    }
    pub fn edit_bounded(&mut self,emissions:&[(usize,I)],weights:&[(usize,I)])->R<PassiveNetworkWork>{
        let mut es=BTreeMap::new();let mut ws=BTreeMap::new();
        for &(v,z) in emissions{
            if v>=self.field.len()||z.endpoints()[0]<0||es.insert(v,z).is_some(){
                return Err("passive network emission edit")
            }
        }
        for &(j,z) in weights{
            passive_bound(z)?;
            if j>=self.graph.edges.len()||ws.insert(j,z).is_some(){
                return Err("passive network weight edit")
            }
        }
        es.retain(|v,z|*z!=self.emission[*v]);
        ws.retain(|j,z|*z!=self.coefficients[*j]);
        let mut work=PassiveNetworkWork{edited_edges:ws.len(),edited_emissions:es.len(),..Default::default()};
        if es.is_empty()&&ws.is_empty(){return Ok(work)}
        let generation=self.generation.checked_add(1).ok_or("passive network generation")?;
        let mut rows=BTreeMap::new();let mut cols=BTreeMap::new();
        let mut dirty:BTreeSet<usize>=es.keys().map(|&v|self.component[v]).collect();
        for (&j,&z) in &ws{
            let e=self.graph.edges[j];let delta=z.endpoints()[1]-self.coefficients[j].endpoints()[1];
            let row=rows.entry(e.to).or_insert(self.row_sums[e.to]);
            *row=checked_sum(*row,delta)?;
            let col=cols.entry(e.from).or_insert(self.column_sums[e.from]);
            *col=checked_sum(*col,delta)?;
            dirty.insert(self.component[e.to]);
        }
        if rows.values().any(|&v|v<0||v>=SCALE)||cols.values().any(|&v|v<0||v>SCALE){
            return Err("passive network contraction or energy")
        }
        let mut staged=BTreeMap::new();
        while let Some(id)=dirty.pop_first(){
            let values=self.solve_component(id,&es,&ws,&staged,&mut work)?;
            for (v,z) in values{
                if z==self.field[v]{continue}
                staged.insert(v,z);work.changed_fields+=1;
                for &j in &self.outgoing[v]{
                    work.outgoing_edges+=1;let to=self.component[self.graph.edges[j].to];
                    if to!=id{dirty.insert(to);}
                }
            }
        }
        for (v,z) in staged{self.field[v]=z;}
        for (v,z) in es{self.emission[v]=z;}
        for (j,z) in ws{self.coefficients[j]=z;}
        for (v,z) in rows{self.row_sums[v]=z;}
        for (v,z) in cols{self.column_sums[v]=z;}
        self.generation=generation;Ok(work)
    }
    /// Hitscan identifies a surface externally; this reads its already
    /// solved outgoing energy coordinate without new bounce traversal.
    /// Observer uses common Q40 energy units, not Q80 amplitudes.
    pub fn surface_energy(&self,surface:usize)->R<dashi_rtx::operator_chart::EnergyInterval>{
        let [l,h]=self.field.get(surface).ok_or("passive surface index")?.endpoints();
        dashi_rtx::operator_chart::EnergyInterval::new(
            u128::try_from(l).map_err(|_|"negative passive energy")?,
            u128::try_from(h).map_err(|_|"negative passive energy")?)
    }
    /// Regrid a diffuse patch's energy into the common Q80 units of
    /// CertifiedDelayPlan/ SpectralReceiver without interpreting it as
    /// a coherent amplitude. Physical observer normalization is external.
    pub fn surface_energy_q80(&self,surface:usize)->R<dashi_rtx::operator_chart::EnergyInterval>{
        let (l,h)=self.surface_energy(surface)?.endpoints();
        let s=SCALE as u128;
        dashi_rtx::operator_chart::EnergyInterval::new(
            l.checked_mul(s).ok_or("passive energy range")?,
            h.checked_mul(s).ok_or("passive energy range")?)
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
    #[test]fn actual_colour_admits_dark_surface_without_probe(){
        use dashi_rtx::operator_chart::{Cie1931Samples,CieSupport};
        let p=Rect{lo:[0,0],hi:[8,8]};
        let a=SurfaceSection{plane:0,rect:p,emission:zero(),reflectance:I::ratio(1,2).unwrap()};
        let b=SurfaceSection{plane:1,..a};
        let (surface,_)=SurfaceSectionResident::new(a,b,16,vec![],0,1,100).unwrap();
        let mut bands=[SurfaceBand::new(140,one(),surface).unwrap()];
        let table=Cie1931Samples::bundled().unwrap();
        let observer=table.compile(CieSupport::PointSamples,&[]).unwrap();
        let (code,w)=acquire_surface_colour(&mut bands,&observer,1,[2,2],0,0).unwrap();
        assert_eq!(code,Some([0;3]));assert_eq!(w.probes,0);assert_eq!(w.splits,0);
    }
    #[test]fn retained_hierarchical_cut_continues_and_reopens(){
        let p=Rect{lo:[0,0],hi:[32,32]};let half=I::ratio(1,2).unwrap();
        let a=SurfaceSection{plane:0,rect:p,emission:one(),reflectance:half};
        let b=SurfaceSection{plane:1,rect:p,emission:zero(),reflectance:half};
        let (mut s,_)=SurfaceSectionResident::new(a,b,64,vec![],0,1,1000).unwrap();
        for _ in 0..4{s.refine_local(0).unwrap();}
        let (coarse,_,w)=s.probe_hierarchical(1,[2,2],1,0).unwrap();
        assert_eq!(w.hierarchy_nodes,1);assert_eq!(w.cut_hits,0);
        let (fine,_,w)=s.probe_hierarchical(1,[2,2],3,0).unwrap();
        assert_eq!(w.cut_hits,1);assert!(w.hierarchy_nodes<=2);
        let (l,h)=(fine.endpoints()[0],fine.endpoints()[1]);
        assert!(coarse.endpoints()[0]<=l&&h<=coarse.endpoints()[1]);
        let (again,_,w)=s.probe_hierarchical(1,[2,2],3,0).unwrap();
        assert_eq!(again,fine);assert_eq!(w.hierarchy_nodes,0);assert_eq!(w.cut_checks,0);
        s.edit_section(0,zero(),half).unwrap();
        let (_,_,w)=s.probe_hierarchical(1,[2,2],3,0).unwrap();
        assert_eq!(w.cut_hits,1);assert!(w.cut_checks>0);assert!(w.hierarchy_nodes<=3);
        s.edit_blocker(0,Some(Blocker{z:32,rect:p})).unwrap();
        let (v,_,w)=s.probe_hierarchical(1,[2,2],1,0).unwrap();
        assert_eq!(v,zero());assert!(w.hierarchy_nodes<=1);
        assert!(s.retained_source_terms()<=1000);
        s.clear_source_cuts();assert_eq!(s.retained_source_cuts(),0);
    }
    #[test]fn hierarchical_surface_probe_uses_complete_coarse_source(){
        let p=Rect{lo:[0,0],hi:[16,16]};let half=I::ratio(1,2).unwrap();
        let a=SurfaceSection{plane:0,rect:p,emission:one(),reflectance:half};
        let b=SurfaceSection{plane:1,rect:p,emission:zero(),reflectance:half};
        let (mut s,_)=SurfaceSectionResident::new(a,b,32,vec![],0,1,1000).unwrap();
        for _ in 0..3{s.refine_virtual(0,1,0).unwrap();}
        let (coarse,_,w)=s.probe_hierarchical(1,[2,2],1,0).unwrap();
        assert_eq!(w.hierarchy_nodes,1);assert_eq!(w.block_products,0);
        let (fine,_,w)=s.probe_hierarchical(1,[2,2],7,0).unwrap();
        assert!(w.hierarchy_nodes<=7);
        let [l,h]=fine.endpoints();let [m,n]=coarse.endpoints();assert!(m<=l&&h<=n);
        assert_eq!(s.tree.leaves.len(),s.fields().len());
        s.edit_section(0,zero(),half).unwrap();
        for (&id,&v) in s.tree.leaves.iter().zip(s.fields()){assert_eq!(s.tree.nodes[id].bound,v);}
        s.edit_blocker(0,Some(Blocker{z:16,rect:p})).unwrap();
        let (v,_,_)=s.probe_hierarchical(1,[2,2],1,0).unwrap();assert_eq!(v,zero());
    }
    #[test]fn analytic_plane_prior_survives_close_surface_and_refinement(){
        let p=Rect{lo:[0,0],hi:[64,64]};let half=I::ratio(1,2).unwrap();
        let a=SurfaceSection{plane:0,rect:p,emission:one(),reflectance:half};
        let b=SurfaceSection{plane:1,rect:p,emission:zero(),reflectance:half};
        let (mut s,w)=SurfaceSectionResident::new(a,b,1,vec![],0,1,100).unwrap();
        assert_eq!(w.majorant_fallbacks,1);assert!(s.factor.is_none());
        assert_eq!(s.fields()[0],I::new(SCALE,2*SCALE).unwrap());
        assert_eq!(s.fields()[1],I::new(0,SCALE).unwrap());
        s.refine_local(0).unwrap();assert_eq!(s.sections().len(),3);
        let w=s.edit_section(0,zero(),half).unwrap();assert_eq!(w.residual_rows,3);
        assert!(s.factor.is_none());
    }
    #[test]fn local_surface_split_retains_coarse_factor_and_sound_fields(){
        let p=Rect{lo:[0,0],hi:[16,16]};let half=I::ratio(1,2).unwrap();
        let a=SurfaceSection{plane:0,rect:p,emission:one(),reflectance:half};
        let b=SurfaceSection{plane:1,rect:p,emission:zero(),reflectance:half};
        let (mut s,_)=SurfaceSectionResident::new(a,b,32,vec![],0,1,1000).unwrap();
        let old=s.fields().to_vec();
        let w=s.refine_local(0).unwrap();
        assert_eq!(w.local_splits,1);assert_eq!(w.local_terms,2);
        assert_eq!(w.block_products,0);assert_eq!(w.cold_factors,0);
        assert_eq!(s.fields()[2],old[1]);assert_eq!(s.factor.as_ref().unwrap().t.len(),2);
        let w=s.tighten_local(2).unwrap();assert_eq!(w.local_terms,2);
        let before=s.fields().to_vec();let w=s.rebase_factor().unwrap();
        assert_eq!(w.cold_factors,1);assert_eq!(s.factor.as_ref().unwrap().t.len(),3);
        for (i,z) in s.fields().iter().enumerate(){
            let [l,h]=z.endpoints();let [m,n]=before[i].endpoints();assert!(m<=l&&h<=n);
        }
        s.refine_local(0).unwrap();
        let w=s.edit_section(0,zero(),half).unwrap();
        assert_eq!(w.cold_factors,0);assert_eq!(w.residual_rows,4);
        assert!(s.factor.is_none());assert_eq!(s.generation(),1);
        let w=s.edit_blocker(0,Some(Blocker{z:16,rect:p})).unwrap();
        assert_eq!(w.residual_rows,4);assert!(s.factor.is_none());
        // A subsequent same-scene local equation probe recovers exact
        // zero on the fully blocked nonemitting plane.
        let (v,_,_)=s.probe(1,[2,2]).unwrap();assert_eq!(v,zero());
    }
    #[test]fn retained_positive_factor_principal_and_border(){
        let q=I::ratio(1,8).unwrap();
        let old=vec![vec![zero(),q],vec![q,zero()]];
        let (factor,w)=PositiveFactor::new(old).unwrap();assert_eq!(w.cold_factors,1);
        let t=vec![vec![zero(),zero(),q],vec![zero(),zero(),q],
            vec![I::ratio(1,16).unwrap(),I::ratio(1,16).unwrap(),zero()]];
        let (f,w)=factor.split(0,t.clone()).unwrap();
        assert_eq!(w.bordered_factors,1);assert_eq!(w.cold_factors,0);
        assert_eq!(w.retained_coefficients,1);
        let (v,_)=f.solve(&[one(),one(),zero()]).unwrap();
        contains(v[0],64./63.);contains(v[1],64./63.);contains(v[2],8./63.);
        let mut changed=t;changed[2][2]=q;assert!(factor.split(0,changed).is_err());
    }
    #[test]fn virtualized_surface_refines_same_physical_field(){
        let p=Rect{lo:[0,0],hi:[8,8]};let half=I::ratio(1,2).unwrap();
        let a=SurfaceSection{plane:0,rect:p,emission:one(),reflectance:half};
        let b=SurfaceSection{plane:1,rect:p,emission:zero(),reflectance:half};
        let (mut s,w)=SurfaceSectionResident::new(a,b,16,vec![],0,1,1000).unwrap();
        assert_eq!(w.acquired_pairs,2);let prior=s.fields().to_vec();
        let (probe,_,work)=s.probe(1,[2,2]).unwrap();
        assert_eq!(work.block_products,0);
        let [l,h]=probe.endpoints();let [m,n]=prior[1].endpoints();assert!(m<=l&&h<=n);
        let (again,_,work)=s.probe(1,[2,2]).unwrap();assert_eq!(again,probe);
        assert_eq!(work.acquired_pairs,0);assert!(work.reused_pairs>0);
        s.refine(0).unwrap();let w=s.refine(2).unwrap();assert_eq!(s.sections().len(),4);
        assert_eq!(s.generation(),0);assert_eq!(w.inherited_bounds,4);
        for (leaf,z) in s.sections().iter().zip(s.fields()){
            let [l,h]=z.endpoints();let [m,n]=prior[leaf.plane].endpoints();
            assert!(m<=l&&h<=n);
        }
        let w=s.edit_section(0,zero(),half).unwrap();
        assert_eq!(w.acquired_pairs,0);assert_eq!(w.cold_factors,0);
        assert_eq!(s.generation(),1);
        s.edit_blocker(0,Some(Blocker{z:8,rect:p})).unwrap();
        assert_eq!(s.observe(1,[2,2]).unwrap(),zero());
        s.edit_blocker(0,None).unwrap();
        assert!(s.observe(1,[2,2]).unwrap().endpoints()[0]>0);
    }
    #[test]fn geometry_derived_passive_coupling_and_blocker_reopening(){
        use dashi_rtx::region_transfer::{Rect,Blocker,Region};
        use dashi_rtx::wave_chart::Edge;
        let p=Rect{lo:[0,0],hi:[2,2]};
        let clear=Region::new(p,p,10,vec![]).unwrap();
        let (t,work)=acquire_diffuse_energy(&clear,I::ratio(1,2).unwrap(),0,100).unwrap();
        assert!(work.cells_evaluated>0);assert!(t.endpoints()[0]>0);
        let blocked=Region::new(p,p,10,vec![Blocker{z:5,rect:p}]).unwrap();
        let (z,_)=acquire_diffuse_energy(&blocked,I::ratio(1,2).unwrap(),0,100).unwrap();
        assert_eq!(z,zero());
        let graph=Layer{outputs:2,edges:vec![Edge{from:0,to:1,weight:Wave::ZERO},
            Edge{from:1,to:0,weight:Wave::ZERO}]};
        let (mut network,_)=PassiveNetwork::new_bounded(graph.clone(),vec![t,t],vec![one(),zero()]).unwrap();
        assert!(network.surface_energy(1).unwrap().endpoints().0>0);
        network.edit_bounded(&[],&[(0,z),(1,z)]).unwrap();
        assert_eq!(network.field(),&[one(),zero()]);
        assert_eq!(network.surface_energy_q80(1).unwrap().endpoints(),(0,0));
        network.edit_bounded(&[],&[(0,t),(1,t)]).unwrap();
        assert_eq!(network.field(),PassiveNetwork::new_bounded(graph,vec![t,t],vec![one(),zero()]).unwrap().0.field());
    }
    #[test]fn sparse_secondary_source_network_reopens_components(){
        use dashi_rtx::wave_chart::Edge;
        let w=|re|Wave{re,im:0};
        let n=128;let mut edges=Vec::new();
        for i in (0..n).step_by(2){
            edges.push(Edge{from:i,to:i+1,weight:w(SCALE/2)});
            edges.push(Edge{from:i+1,to:i,weight:w(SCALE/4)});
        }
        // Zero structural edge can be opened later without rebuilding.
        edges.push(Edge{from:1,to:2,weight:w(0)});
        let mut graph=Layer{outputs:n,edges};
        let mut emission=vec![zero();n];emission[0]=one();
        let (mut resident,work)=PassiveNetwork::new(graph.clone(),emission.clone()).unwrap();
        assert_eq!(work.components_solved,64);assert_eq!(resident.component_count(),64);
        contains(resident.field()[0],8./7.);contains(resident.field()[1],4./7.);
        emission[0]=I::exact(2*SCALE);
        let work=resident.edit(&[(0,emission[0])],&[]).unwrap();
        // A retained structural zero may conservatively reopen its
        // destination; no unrelated components are touched.
        assert!(work.components_solved<=2);
        assert_eq!(resident.field(),PassiveNetwork::new(graph.clone(),emission.clone()).unwrap().0.field());
        let j=graph.edges.len()-1;graph.edges[j].weight=w(SCALE/8);
        let work=resident.edit(&[],&[(j,w(SCALE/8))]).unwrap();
        assert_eq!(work.components_solved,1);
        assert_eq!(resident.field(),PassiveNetwork::new(graph.clone(),emission.clone()).unwrap().0.field());
        assert!(resident.surface_energy(2).unwrap().endpoints().0>0);
        let before=resident.field().to_vec();let generation=resident.generation();
        assert!(resident.edit(&[],&[(j,w(SCALE))]).is_err());
        assert_eq!(resident.field(),before.as_slice());assert_eq!(resident.generation(),generation);
        let bad=Layer{outputs:3,edges:vec![Edge{from:0,to:1,weight:w(0)},
            Edge{from:1,to:2,weight:w(0)},Edge{from:2,to:0,weight:w(0)}]};
        assert!(PassiveNetwork::new(bad,vec![zero();3]).is_err());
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
    #[test]fn compressed_path_phase_without_leg_replay(){
        use dashi_rtx::optical_chart::{Surface,Box3,Material,Ray,acquire_mirror_run};
        let scene=[
            Surface{id:1,axis:1,bounds:Box3{lo:[0,0,-1],hi:[3,0,1]},material:Material::Mirror([255;3])},
            Surface{id:2,axis:1,bounds:Box3{lo:[0,3,-1],hi:[3,3,1]},material:Material::Mirror([255;3])},
            Surface{id:3,axis:0,bounds:Box3{lo:[3,0,-1],hi:[3,3,1]},material:Material::Emitter}];
        let run=acquire_mirror_run(&scene,Ray{origin:[0,1,0],direction:[3,4,0]}).unwrap();
        assert_eq!(run.reflection_count(),1);assert_eq!(run.length_squared(),(225,9));
        let (j,w)=BoundedJones::mirror_run_with_phase(&run,BoundedJones::identity(),
            BoundedJones::identity(),I::ratio(1,4).unwrap()).unwrap();
        let z=j.apply([real(one()),C::ZERO]).unwrap();
        assert_eq!(z[0],C{re:zero(),im:one()});assert_eq!(w,2);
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
