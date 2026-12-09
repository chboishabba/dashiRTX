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
