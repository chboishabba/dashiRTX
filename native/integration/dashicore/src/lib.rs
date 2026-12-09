//! Consumer of the original dashiCORE selected complex stage plan.
//! dashiRTX remains the optical model owner. CPU reference only: explicit
//! local sibling checkout, no GPU fallback or hidden remote dependency.
use dashi_native_fourier::{Selected64,SelectedWork};
use dashi_rtx::angular_spectrum::Complex;
use std::f64::consts::TAU;

fn cis(x:f64)->[f64;2]{[x.cos(),x.sin()]}
fn mul(a:[f64;2],b:[f64;2])->[f64;2]{[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
fn finite(x:[f64;2])->bool{x.iter().all(|v|v.is_finite())}

#[derive(Clone,Copy,Debug)]
pub struct DelayAtom{pub length:f64,pub amplitude:Complex}
#[derive(Clone,Copy,Debug)]
pub struct DelayObservation{
    pub wavenumber:f64,pub field:Complex,pub model_error:f64,
}
/// Uniform nonperiodic delay grid over admitted support. FFT indexing is
/// cyclic, but physical delay atoms outside the declared interval refuse.
pub struct OpticalDelayPlan{
    plan:Selected64, origin:f64, step:f64, carrier:f64,
}
#[derive(Clone,Copy,Debug)]
pub struct DelayWork{
    pub atoms:usize,pub grid_bins:usize,pub selected:SelectedWork,
}
impl OpticalDelayPlan{
    pub fn new(depth:u32,origin:f64,step:f64,carrier:f64)->Result<Self,&'static str>{
        if depth>12||![origin,step,carrier].iter().all(|x|x.is_finite())||step<=0.||carrier<=0.{
            return Err("optical delay domain")
        }
        let n=3u32.checked_pow(depth).ok_or("delay extent")?;
        if !(origin+step*(n-1) as f64).is_finite(){return Err("delay extent")}
        let plan=Selected64::new(n,&vec![3;depth as usize],false)?;
        Ok(Self{plan,origin,step,carrier})
    }
    /// Preserve original central carrier. Quantize only the detuning
    /// exponent; field error <= |k-k0| sum |a| |L-Lgrid|.
    /// No path-pair enumeration, no approximation of the central phase.
    pub fn observe(&self,atoms:&[DelayAtom],indices:&[i32],budget:usize)
      ->Result<(Vec<DelayObservation>,DelayWork),&'static str>{
        let n=self.plan.plan().n as usize;
        if atoms.len()>1_000_000||indices.len()>n{return Err("delay query extent")}
        let half=(n as i32-1)/2;
        if indices.iter().any(|&j|j< -half||j>half){return Err("delay frequency extent")}
        let mut grid=vec![[0.;2];n];let mut mass=0.;
        for a in atoms{
            if !a.length.is_finite()||!finite([a.amplitude.re,a.amplitude.im]){return Err("delay atom")}
            let x=(a.length-self.origin)/self.step;
            if !x.is_finite()||x<0.||x>(n-1) as f64{return Err("delay outside support")}
            let j=x.round() as usize;let l=self.origin+j as f64*self.step;
            let value=mul([a.amplitude.re,a.amplitude.im],cis(self.carrier*a.length));
            grid[j][0]+=value[0];grid[j][1]+=value[1];
            mass+=a.amplitude.re.hypot(a.amplitude.im)*(a.length-l).abs();
        }
        if !mass.is_finite(){return Err("delay mass range")}
        // Original core uses negative exponent; reverse requested index
        // for the positive optical phase, without inverse normalization.
        let selected:Vec<u32>=indices.iter().map(|&j|(-j).rem_euclid(n as i32) as u32).collect();
        let (v,work)=self.plan.execute(&grid,&selected,budget)?;
        let mut out=Vec::with_capacity(v.len());
        for (&j,a) in indices.iter().zip(v){
            let d=TAU*j as f64/(n as f64*self.step);
            let k=self.carrier+d;let y=mul(a,cis(d*self.origin));let error=d.abs()*mass;
            if !k.is_finite()||k<=0.||!finite(y)||!error.is_finite(){return Err("delay output range")}
            out.push(DelayObservation{wavenumber:k,field:Complex{re:y[0],im:y[1]},model_error:error});
        }
        Ok((out,DelayWork{atoms:atoms.len(),grid_bins:n,selected:work}))
    }
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn original_stage_delay_observations_and_refusal(){
        let p=OpticalDelayPlan::new(4,1.,0.01,1000.).unwrap();
        let a=[DelayAtom{length:1.024,amplitude:Complex{re:1.,im:-0.3}},
            DelayAtom{length:1.087,amplitude:Complex{re:-2.,im:1.}},
            DelayAtom{length:1.2,amplitude:Complex{re:0.4,im:0.6}}];
        let (o,w)=p.observe(&a,&[-9,0,7],10000).unwrap();
        assert_eq!(w.grid_bins,81);assert_eq!(w.selected.outputs,3);
        for v in o{
            let mut exact=[0.;2];
            for p in &a{
                let x=mul([p.amplitude.re,p.amplitude.im],cis(v.wavenumber*p.length));
                exact[0]+=x[0];exact[1]+=x[1];
            }
            assert!((v.field.re-exact[0]).hypot(v.field.im-exact[1])<=v.model_error+1e-10);
        }
        assert!(p.observe(&a,&[0],1).is_err());
        assert!(p.observe(&a,&[41],10000).is_err());
        assert!(p.observe(&[DelayAtom{length:2.,..a[0]}],&[0],10000).is_err());
    }
}


use dashi_rtx::angular_spectrum::{ChirpQuery,RegionalObservation};
use std::collections::{BTreeMap,BTreeSet};
use std::f64::consts::PI;

/// Dense-aligned branch of the same physical chirp query. Prechirp source
/// and three linear-amplitude coordinates once. Use the original selected
/// dashiCORE plan along both axes. The main RTX grammar remains the sparse
/// branch; this explicit dense prephase must be costed, never hidden.
pub struct AlignedChirpPlane{
    plan:Selected64,base:[f64;2],quadratic:[f64;3],
    moments:[Vec<[f64;2]>;3],l1:f64,side:usize,
}
#[derive(Clone,Copy,Debug,Default)]
pub struct ChirpBatchWork{
    pub queries:usize,pub unique_pairs:usize,pub selected:SelectedWork,
}
impl AlignedChirpPlane{
    pub fn new(depth:u32,base:[f64;2],quadratic:[f64;3],field:&[Complex])
        ->Result<Self,&'static str>{
        if depth>6||base.iter().chain(quadratic.iter()).any(|v|!v.is_finite()){
            return Err("chirp plane domain")
        }
        let side=3usize.pow(depth);
        if field.len()!=side*side{return Err("chirp plane extent")}
        let plan=Selected64::new(side as u32,&vec![3;depth as usize],false)?;
        let mut moments:[Vec<[f64;2]>;3]=std::array::from_fn(|_|Vec::with_capacity(field.len()));
        let mut mass=0.;
        for (j,a) in field.iter().enumerate(){
            if !finite([a.re,a.im]){return Err("chirp source field")}
            let x=(2.*(j%side) as f64+1.)/side as f64-1.;
            let y=(2.*(j/side) as f64+1.)/side as f64-1.;
            let [A,B,C]=quadratic;
            let p=mul([a.re,a.im],cis(base[0]*x+base[1]*y+A*x*x+B*x*y+C*y*y));
            if !finite(p){return Err("chirp source phase")}
            mass+=a.re.hypot(a.im);
            for (v,b) in moments.iter_mut().zip([1.,x,y]){v.push([p[0]*b,p[1]*b]);}
        }
        let l1=mass/field.len() as f64;
        if !l1.is_finite(){return Err("chirp source mass")}
        Ok(Self{plan,base,quadratic,moments,l1,side})
    }
    /// Setup coefficient count, in addition to the original plan/root setup.
    pub fn source_coordinates(&self)->usize{3*self.side*self.side}
    fn selected(&self,data:&[[f64;2]],outputs:&[u32],budget:usize,
        work:&mut SelectedWork)->Result<Vec<[f64;2]>,&'static str>{
        let left=budget.checked_sub(work.states).ok_or("chirp batch budget")?;
        let (v,w)=self.plan.execute(data,outputs,left)?;
        work.validated_inputs+=w.validated_inputs;work.outputs+=w.outputs;
        work.states+=w.states;work.edges+=w.edges;work.cache_hits+=w.cache_hits;
        Ok(v)
    }
    /// Exact on the aligned grid f=base+pi*m. Off-grid requests may use the
    /// nearest bin ONLY if the explicit |df_x|+|df_y| phase defect fits
    /// their physical kernel budget. Source field and query coordinates
    /// must be from the same source placement; no cross-generation reuse.
    pub fn observe(&self,queries:&[ChirpQuery],weight:f64,tolerance:f64,budget:usize)
       ->Result<(Vec<RegionalObservation>,ChirpBatchWork),&'static str>{
        if queries.len()>self.side*self.side||budget==0||budget>16_000_000||
            !tolerance.is_finite()||tolerance<=0.||!weight.is_finite()||weight<=0.{
            return Err("chirp batch domain")
        }
        let n=self.side as i64;
        let mut demands=Vec::new();let mut groups=BTreeMap::<u32,BTreeSet<u32>>::new();
        for q in queries{
            if q.quadratic().map(f64::to_bits)!=self.quadratic.map(f64::to_bits){
                return Err("chirp source identity")
            }
            let f=q.frequency();let delta=[f[0]-self.base[0],f[1]-self.base[1]];
            if delta.iter().any(|v|!v.is_finite()||v.abs()>1e12){return Err("chirp bin range")}
            let m=delta.map(|v|(v/PI).round() as i64);
            let phase_error=(delta[0]-PI*m[0] as f64).abs()+(delta[1]-PI*m[1] as f64).abs();
            if q.kernel_error(phase_error)?>tolerance{return Err("chirp off-grid residual")}
            let k=m.map(|v|(-v).rem_euclid(n) as u32);
            // Source coordinates are centered texels, not FFT array indices.
            let phase=PI*(m[0]+m[1]) as f64*(1./self.side as f64-1.);
            demands.push((k,phase,phase_error));groups.entry(k[0]).or_default().insert(k[1]);
        }
        let xs:Vec<u32>=groups.keys().copied().collect();
        let mut results=BTreeMap::<[u32;2],[Complex;3]>::new();
        let mut work=ChirpBatchWork{queries:queries.len(),unique_pairs:groups.values().map(|ys|ys.len()).sum(),
            selected:SelectedWork::default()};
        if queries.is_empty(){return Ok((Vec::new(),work))}
        for (moment,data) in self.moments.iter().enumerate(){
            let mut columns=vec![vec![[0.;2];self.side];xs.len()];
            for (y,row) in data.chunks_exact(self.side).enumerate(){
                let v=self.selected(row,&xs,budget,&mut work.selected)?;
                for (col,a) in columns.iter_mut().zip(v){col[y]=a;}
            }
            for (&kx,col) in xs.iter().zip(columns){
                let ys:Vec<u32>=groups[&kx].iter().copied().collect();
                let v=self.selected(&col,&ys,budget,&mut work.selected)?;
                for (ky,a) in ys.into_iter().zip(v){
                    results.entry([kx,ky]).or_insert([Complex::default();3])[moment]=
                        Complex{re:a[0]/(self.side*self.side) as f64,im:a[1]/(self.side*self.side) as f64};
                }
            }
        }
        let mut out=Vec::new();
        for (q,(k,phase,phase_error)) in queries.iter().zip(demands){
            let p=cis(phase);let m=results[&k].map(|a|{
                let v=mul([a.re,a.im],p);Complex{re:v[0],im:v[1]}
            });
            out.push(q.complete(m,self.l1,weight,phase_error)?);
        }
        Ok((out,work))
    }
}
#[cfg(test)]
mod chirp_core_tests{
    use super::*;
    use dashi_rtx::angular_spectrum::DirectionalWave;
    #[test]fn original_physical_chirp_and_selected_stage_plan(){
        let h=0.001;let wave=DirectionalWave::new([h;2],[h;2],[10.,0.],10.,400e-9,0.001).unwrap();
        let q=wave.chirp_query([0.;2]).unwrap();
        let field=vec![Complex{re:1.,im:0.};81];
        let p=AlignedChirpPlane::new(2,q.frequency(),q.quadratic(),&field).unwrap();
        let (o,w)=p.observe(&[q,q],4.*h*h,0.001,10000).unwrap();
        assert_eq!(w.unique_pairs,1);assert_eq!(p.source_coordinates(),243);
        let mut exact=[0.;2];let k=TAU/400e-9;
        for y in 0..9{for x in 0..9{
            let dx=10.-h*((2.*x as f64+1.)/9.-1.);
            let dy=-h*((2.*y as f64+1.)/9.-1.);
            let r=dx.hypot(dy).hypot(10.);
            let a=mul([1.,-k*r],cis(k*r));let scale=10./(TAU*r*r*r)*4.*h*h/81.;
            exact[0]+=a[0]*scale;exact[1]+=a[1]*scale;
        }}
        assert!((o[0].field.re-exact[0]).hypot(o[0].field.im-exact[1])<=o[0].model_error+1e-9);
        assert_eq!(o[0].field.re,o[1].field.re);
        assert!(p.observe(&[q],4.*h*h,0.001,1).is_err());
        let off=wave.chirp_query([0.1,0.2]).unwrap();
        assert!(p.observe(&[off],4.*h*h,0.001,10000).is_err());
    }
}


use dashi_native_fourier::selected_bounds::{ComplexBox,Interval,SelectedBounds,BoundWork,unit_turn,SCALE};
use dashi_rtx::operator_chart::{WaveBox,BoundedEndpoint};

/// Exact integer delay ticks and Q40 amplitude enclosure. The tick unit
/// and carrier cycles per tick must be declared by the physical producer.
#[derive(Clone,Copy,Debug)]
pub struct CertifiedDelayAtom{pub ticks:i128,pub amplitude:ComplexBox}
pub struct CertifiedDelayPlan{
    plan:SelectedBounds,origin:i128,step:i128,carrier_num:i128,carrier_den:i128,
}
impl CertifiedDelayPlan{
    pub fn new(depth:u32,origin:i128,step:i128,carrier_num:i128,carrier_den:i128)
        ->Result<Self,&'static str>{
        if depth>12||origin<0||step<=0||carrier_num<=0||carrier_den<=0{
            return Err("certified delay domain")
        }
        let n=3u32.pow(depth);
        let span=step.checked_mul(n as i128).ok_or("delay span overflow")?;
        origin.checked_add(span).ok_or("delay extent overflow")?;
        Ok(Self{plan:SelectedBounds::new(n,&vec![3;depth as usize],false)?,
            origin,step,carrier_num,carrier_den})
    }
    /// Retain exact carrier phase at the unrounded delay, round detuning
    /// delays only, and add the explicit phase-defect radius. All products
    /// either enclose or refuse overflow. No f64 field/error is trusted.
    pub fn observe(&mut self,atoms:&[CertifiedDelayAtom],indices:&[i32],
        budget:usize,root_budget:usize)->Result<(Vec<ComplexBox>,BoundWork),&'static str>{
        let n=self.plan.plan().n as i128;let span=self.step*n;
        let half=(n as i32-1)/2;
        if atoms.len()>1_000_000||indices.len()>n as usize||
            indices.iter().any(|&j|j< -half||j>half){return Err("delay query extent")}
        let mut grid=vec![ComplexBox::ZERO;n as usize];let mut mass=0i128;
        for a in atoms{
            if a.ticks<self.origin||a.ticks-self.origin>span-self.step{return Err("delay outside support")}
            let d=a.ticks-self.origin;let q=d/self.step;let r=d%self.step;
            let j=q+i128::from(r>self.step-r);
            let distance=(d-j*self.step).abs();
            let phase=self.carrier_num.checked_mul(a.ticks).ok_or("carrier phase overflow")?;
            let value=a.amplitude.mul(unit_turn(phase,self.carrier_den)?)?;
            grid[j as usize]=grid[j as usize].add(value)?;
            let abs=|v:Interval|->Result<i128,&'static str>{
                let [l,h]=v.endpoints();
                Ok(l.checked_abs().ok_or("amplitude norm overflow")?.max(h.checked_abs().ok_or("amplitude norm overflow")?))
            };
            let norm=abs(a.amplitude.re)?.checked_add(abs(a.amplitude.im)?).ok_or("amplitude norm overflow")?;
            mass=mass.checked_add(norm.checked_mul(distance).ok_or("delay mass overflow")?).ok_or("delay mass overflow")?;
        }
        let selected:Vec<u32>=indices.iter().map(|&j|(-(j as i128)).rem_euclid(n) as u32).collect();
        let (v,w)=self.plan.execute(&grid,&selected,budget,root_budget)?;
        let mut out=Vec::with_capacity(v.len());
        for (&j,a) in indices.iter().zip(v){
            let j=j as i128;
            // Reject nonpositive physical frequency using exact rational comparison.
            let freq=self.carrier_num.checked_mul(span).and_then(|x|x.checked_add(j.checked_mul(self.carrier_den)?))
                .ok_or("delay frequency overflow")?;
            if freq<=0{return Err("delay frequency")}
            let phase=j.checked_mul(self.origin).ok_or("delay origin phase overflow")?;
            let value=a.mul(unit_turn(phase,span)?)?;
            let eps=Interval::exact(6908435304716).times_integer(j.abs())?
                .div(span)?.mul(Interval::exact(mass))?.endpoints()[1];
            out.push(ComplexBox{re:value.re.widen(eps)?,im:value.im.widen(eps)?});
        }
        Ok((out,w))
    }
    /// Bin and mode are explicit observer identities; caller establishes
    /// spectral sampling, mode weights and common energy normalization.
    /// Squared Q40 amplitudes use denominator SCALE^2.
    pub fn endpoint(bin:usize,mode:usize,field:ComplexBox)->Result<BoundedEndpoint,&'static str>{
        Ok(BoundedEndpoint{bin,mode,field:WaveBox::new(field.re.endpoints(),field.im.endpoints())?})
    }
    pub const ENERGY_DEN:u128=(SCALE as u128)*(SCALE as u128);
}
#[cfg(test)]
mod certified_delay_tests{
    use super::*;
    use dashi_rtx::operator_chart::{EnergyInterval,SpectralObserver,admit_linear_srgb};
    #[test]fn delay_to_exact_observer_and_budget(){
        let mut p=CertifiedDelayPlan::new(2,0,4,1,8).unwrap();
        let a=[CertifiedDelayAtom{ticks:0,amplitude:ComplexBox{re:Interval::exact(SCALE),im:Interval::exact(0)}},
            CertifiedDelayAtom{ticks:4,amplitude:ComplexBox{re:Interval::exact(SCALE),im:Interval::exact(0)}}];
        let (v,_)=p.observe(&a,&[0],100,9).unwrap();
        assert_eq!(v[0],ComplexBox::ZERO);
        let o=SpectralObserver::compile(vec![vec![1];3],1,&[]).unwrap();
        let (r,d)=o.observe_bounds(&[EnergyInterval::exact(0)],&[1],
            &[CertifiedDelayPlan::endpoint(0,0,v[0]).unwrap()],CertifiedDelayPlan::ENERGY_DEN).unwrap();
        assert_eq!(admit_linear_srgb(r.try_into().unwrap(),d).unwrap(),Some([0;3]));
        assert!(p.observe(&a,&[0],1,9).is_err());
    }
}

/// Bounded physical chirp consumer of the original CORE plan.
pub mod bounded_chirp;

pub mod bounded_material;
pub mod bounded_oriented;
