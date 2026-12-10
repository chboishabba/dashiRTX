//! Exact finite-volume conservation/closure control for the 369 hierarchy.
//! This is a periodic scalar nonnegative Burgers-like quantized flux
//! experiment, not the Navier-Stokes solver or a turbulence model.
//! Flux is u^2/(2*den) rounded down; every shared face is used once.
type R<T>=Result<T,&'static str>;
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Moments {pub count:u64,pub sum:u128,pub square:u128}
impl Moments {
    pub fn leaf(u:u64)->R<Self>{
        if u>1_000_000_000{return Err("flow cell range")}
        Ok(Self{count:1,sum:u128::from(u),square:u128::from(u).pow(2)})
    }
    pub fn merge(self,b:Self)->R<Self>{
        Ok(Self{count:self.count.checked_add(b.count).ok_or("moment count")?,
            sum:self.sum.checked_add(b.sum).ok_or("moment sum")?,
            square:self.square.checked_add(b.square).ok_or("moment square")?})
    }
    /// n*sum(u^2)-sum(u)^2 = n^2 times population variance.
    pub fn variance_numerator(self)->R<u128>{
        u128::from(self.count).checked_mul(self.square).and_then(|x|
            self.sum.checked_mul(self.sum).and_then(|y|x.checked_sub(y)))
            .ok_or("moment variance range or invalid moment")
    }
}
pub fn moments(cells:&[u64])->R<Moments>{
    if cells.is_empty()||cells.len()>1_000_000{return Err("flow extent")}
    cells.iter().try_fold(Moments{count:0,sum:0,square:0},|a,&u|a.merge(Moments::leaf(u)?))
}
#[derive(Clone,Debug)]
pub struct FineStep {pub next:Vec<u64>,pub face:Vec<u64>}
/// Outgoing face i -> i+1. Cap ensures nonnegative update; checked
/// integer accumulation and explicit output range refusal.
pub fn periodic_step(cells:&[u64],den:u64)->R<FineStep>{
    moments(cells)?;
    if den==0||cells.iter().any(|&u|u>den){return Err("flow CFL range")}
    let face:Vec<u64>=cells.iter().map(|&u|
        (u128::from(u).pow(2)/(2*u128::from(den))) as u64).collect();
    let n=cells.len();
    let next=(0..n).map(|i|{
        let v=cells[i].checked_sub(face[i]).and_then(|x|x.checked_add(face[(i+n-1)%n]))
            .ok_or("flow step range")?;
        if v>1_000_000_000{return Err("flow output range")}
        Ok(v)
    }).collect::<R<Vec<_>>>()?;
    Ok(FineStep{next,face})
}
/// Update resident block masses with already acquired interface fluxes.
/// Boundary flux j is the outgoing flux of block j. No interior scan.
/// This is not a method for discovering the boundary flux for free.
pub fn boundary_step(mass:&[u128],outgoing:&[u64])->R<Vec<u128>>{
    if mass.is_empty()||mass.len()!=outgoing.len(){return Err("coarse boundary extent")}
    let n=mass.len();
    (0..n).map(|j|mass[j].checked_add(u128::from(outgoing[(j+n-1)%n]))
        .and_then(|x|x.checked_sub(u128::from(outgoing[j])))
        .ok_or("coarse boundary range")).collect()
}
/// Exact integrated coarse mass update, using the SAME fine boundary
/// fluxes. Internal faces cancel; never substitute a mean-only flux.
pub fn coarse_mass(cells:&[u64],face:&[u64],block:usize)->R<Vec<u128>>{
    moments(cells)?;
    let n=cells.len();
    if block==0||n%block!=0||face.len()!=n{return Err("coarse flow partition")}
    (0..n/block).map(|j|{
        let a=j*block;let b=a+block;
        let m=moments(&cells[a..b])?.sum;
        m.checked_add(u128::from(face[(a+n-1)%n])).and_then(|x|
            x.checked_sub(u128::from(face[b-1]))).ok_or("coarse mass range")
    }).collect()
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test] fn mean_does_not_close_flux(){
        let a=moments(&[1,1,1]).unwrap();let b=moments(&[0,1,2]).unwrap();
        assert_eq!(a.sum,b.sum);assert_ne!(a.square,b.square);
        assert_eq!(a.variance_numerator().unwrap(),0);
        assert_eq!(b.variance_numerator().unwrap(),6);
    }
    #[test] fn conservative_three_child_and_nine_child_seams(){
        let cells=[1,2,9,8,3,5,6,7,4,8,2,1,4,9,3,5,2,6];
        let step=periodic_step(&cells,10).unwrap();
        assert_eq!(moments(&cells).unwrap().sum,moments(&step.next).unwrap().sum);
        for block in [3,9]{
            let a=coarse_mass(&cells,&step.face,block).unwrap();
            let b:Vec<_>=step.next.chunks(block).map(|c|moments(c).unwrap().sum).collect();
            assert_eq!(a,b);
        }
        let c=periodic_step(&[4,4,4,4,4,4],8).unwrap();
        let d=periodic_step(&[0,4,8,4,4,4],8).unwrap();
        assert_eq!(coarse_mass(&[4,4,4,4,4,4],&c.face,3).unwrap(),vec![12,12]);
        assert_eq!(coarse_mass(&[0,4,8,4,4,4],&d.face,3).unwrap(),vec![9,15]);
        assert_eq!(boundary_step(&[12,12],&[4,1]).unwrap(),vec![9,15]);
        let p=[8,4,0,4,4,4];
        let e=periodic_step(&p,8).unwrap();
        assert_eq!(moments(&p[..3]).unwrap(),moments(&[0,4,8]).unwrap());
        assert_eq!(coarse_mass(&p,&e.face,3).unwrap(),vec![13,11]);
    }
}


/// Integrated shared-face register across an integer number of fine
/// time steps. Classical finite volume / Berger-Colella reflux;
/// adaptive trajectory/grid context: Wang, Feng, Li, Zhu (Cirrus,
/// TOG 2025, DOI 10.1145/3731190); Braun, Bender, Thuerey (PF-FLIP,
/// TOG 2025, DOI 10.1145/3730854); Balty, Duponcheel, Chatelain
/// (adaptive VPM, CMAME 2026, DOI 10.1016/j.cma.2025.118638).
/// This scalar periodic experiment is NOT their fluid solvers.
#[derive(Clone,Debug)]
pub struct TimeRegister {
    block:usize, steps:u64, outgoing:Vec<u64>,
}
impl TimeRegister {
    pub fn new(cells:usize,block:usize)->R<Self>{
        if cells==0||cells>1_000_000||block==0||cells%block!=0{
            return Err("flow time partition")
        }
        Ok(Self{block,steps:0,outgoing:vec![0;cells/block]})
    }
    /// Record exactly the shared boundary flux from each fine step.
    /// Preflight all additions before publication.
    pub fn record(&mut self,face:&[u64])->R<()>{
        if face.len()!=self.outgoing.len()*self.block{return Err("flow time extent")}
        let steps=self.steps.checked_add(1).ok_or("flow step count")?;
        let mut next=Vec::with_capacity(self.outgoing.len());
        for (j,&v) in self.outgoing.iter().enumerate(){
            next.push(v.checked_add(face[(j+1)*self.block-1]).ok_or("flow time flux overflow")?);
        }
        self.outgoing=next;self.steps=steps;Ok(())
    }
    pub fn steps(&self)->u64{self.steps}
    pub fn outgoing(&self)->&[u64]{&self.outgoing}
    pub fn synchronize(&self,old_mass:&[u128])->R<Vec<u128>>{
        boundary_step(old_mass,&self.outgoing)
    }
}
/// Exact finite reference producer for the temporal register.
/// Counts every fine-cell update and register boundary visit.
/// This is not a sparse adaptive solver.
pub fn subcycle(cells:&[u64],den:u64,block:usize,steps:u64)
    ->R<(Vec<u64>,TimeRegister,u64,u64)>{
    if steps>1_000_000||steps.checked_mul(cells.len() as u64).ok_or("flow work range")?>10_000_000{
        return Err("flow subcycle budget")
    }
    moments(cells)?;
    let mut reg=TimeRegister::new(cells.len(),block)?;
    let mut u=cells.to_vec();
    for _ in 0..steps{
        let step=periodic_step(&u,den)?;
        reg.record(&step.face)?;u=step.next;
    }
    Ok((u,reg,steps*cells.len() as u64,steps*(cells.len()/block) as u64))
}
/// Reflux a provisional coarse state by replacing its OLD integrated
/// boundary flux with the NEW shared fine flux. Both fluxes must
/// refer to the same time horizon, orientation and mass units.
/// No claim that a caller-supplied coarse state is physically valid.
pub fn reflux(provisional:&[u128],old:&[u64],new:&[u64])->R<Vec<u128>>{
    let n=provisional.len();
    if n==0||old.len()!=n||new.len()!=n{return Err("flow reflux extent")}
    (0..n).map(|j|{
        let i=(j+n-1)%n;
        let plus=u128::from(new[i])+u128::from(old[j]);
        let minus=u128::from(old[i])+u128::from(new[j]);
        (if plus>=minus{provisional[j].checked_add(plus-minus)}
        else{provisional[j].checked_sub(minus-plus)}).ok_or("flow reflux range")
    }).collect()
}
#[cfg(test)]
mod time_tests{
    use super::*;
    #[test]fn time_flux_and_reflux_match_fine(){
        let u=[1,2,9,8,3,5,6,7,4,8,2,1,4,9,3,5,2,6];
        for b in [3,9]{
            let old:Vec<_>=u.chunks(b).map(|x|moments(x).unwrap().sum).collect();
            let (fine,reg,work,boundaries)=subcycle(&u,10,b,9).unwrap();
            let target:Vec<_>=fine.chunks(b).map(|x|moments(x).unwrap().sum).collect();
            assert_eq!(reg.synchronize(&old).unwrap(),target);
            let proposal=vec![1;old.len()];
            let coarse=boundary_step(&old,&proposal).unwrap();
            assert_eq!(reflux(&coarse,&proposal,reg.outgoing()).unwrap(),target);
            assert_eq!(work,162);assert_eq!(boundaries,9*(18/b) as u64);
        }
    }
}


/// Common-denominator mass and momentum transfer, applicable to a
/// supplied particle-to-grid stencil. PF-FLIP (Braun, Bender, Thuerey
/// 2025) motivates consistent transport; Cirrus (Wang et al. 2025)
/// motivates shared particle/grid state; adaptive VPM (Balty et al.
/// 2026) motivates refinement/coarsening. This is a classical
/// conservative deposition primitive, not a reproduction of their
/// interpolation, flow-map, pressure or vortex evolution solvers.
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct Conserved {
    pub mass:u128,
    pub momentum:[i128;3],
}
impl Conserved {
    pub fn add(self,b:Self)->R<Self>{
        let mut p=[0;3];
        for k in 0..3{p[k]=self.momentum[k].checked_add(b.momentum[k]).ok_or("momentum sum")?;}
        Ok(Self{mass:self.mass.checked_add(b.mass).ok_or("mass sum")?,momentum:p})
    }
    fn weighted(self,w:u64)->R<Self>{
        let mut p=[0;3];
        for k in 0..3{p[k]=self.momentum[k].checked_mul(i128::from(w)).ok_or("momentum weight")?;}
        Ok(Self{mass:self.mass.checked_mul(u128::from(w)).ok_or("mass weight")?,momentum:p})
    }
}
/// Each stencil is a partition of the same declared denominator.
/// Output is in units of input/den; do NOT round each child separately.
/// Duplicate destinations are summed, not silently discarded. Bounds
/// are explicit and all publication is transactional on success.
pub fn deposit(particles:&[(Conserved,Vec<(usize,u64)>)],cells:usize,den:u64)
    ->R<(Vec<Conserved>,usize)>{
    if cells==0||cells>1_000_000||den==0||particles.len()>1_000_000{
        return Err("particle grid extent")
    }
    let mut out=vec![Conserved::default();cells];let mut visits=0usize;
    for (q,weights) in particles{
        if weights.is_empty()||weights.len()>cells{return Err("particle stencil extent")}
        let total=weights.iter().try_fold(0u64,|a,&(_,w)|a.checked_add(w).ok_or("stencil weight sum"))?;
        if total!=den{return Err("particle stencil not partition")}
        visits=visits.checked_add(weights.len()).ok_or("particle grid work")?;
        if visits>10_000_000{return Err("particle grid budget")}
        for &(j,w) in weights{
            if j>=cells{return Err("particle grid index")}
            out[j]=out[j].add(q.weighted(w)?)?;
        }
    }
    Ok((out,visits))
}
#[cfg(test)]
mod deposition_tests{
    use super::*;
    #[test]fn same_partition_transports_mass_and_signed_momentum(){
        let a=Conserved{mass:9,momentum:[-4,6,2]};
        let b=Conserved{mass:5,momentum:[3,-1,8]};
        let (v,work)=deposit(&[(a,vec![(0,1),(1,2),(2,6)]),
            (b,vec![(1,4),(2,5)])],3,9).unwrap();
        let sum=v.into_iter().try_fold(Conserved::default(),|x,y|x.add(y)).unwrap();
        assert_eq!(sum,a.add(b).unwrap().weighted(9).unwrap());
        assert_eq!(work,5);
        assert!(deposit(&[(a,vec![(0,8)])],3,9).is_err());
    }
}


/// Periodic linear shallow-water characteristics at c*dt/dx=1.
/// eta=r+l, discharge/c=r-l. c=sqrt(g*H), with common depth units.
/// Exact transport of piecewise-constant characteristic averages; the
/// nodal optical reconstruction is a separately declared interpolation.
/// Classical linearized shallow water, not Cirrus or nonlinear NS.
#[derive(Clone,Debug)]
pub struct LinearSurface{right:Vec<i64>,left:Vec<i64>,offset:usize,depth:i64}
impl LinearSurface{
    pub fn new(right:Vec<i64>,left:Vec<i64>,depth:i64)->R<Self>{
        if right.len()!=left.len()||!(3..=1_000_000).contains(&right.len())||
            !(1..=1_000_000).contains(&depth){return Err("surface extent")}
        let a=right.iter().map(|x|x.unsigned_abs()).max().unwrap_or(0);
        let b=left.iter().map(|x|x.unsigned_abs()).max().unwrap_or(0);
        if u128::from(a)+u128::from(b)>u128::from(depth as u64)/10{
            return Err("linear surface small amplitude")
        }
        Ok(Self{right,left,offset:0,depth})
    }
    pub fn depth(&self)->i64{self.depth}
    pub fn len(&self)->usize{self.right.len()}
    fn at(&self,j:usize,offset:usize)->(i64,i64){
        let n=self.len();
        (self.right[(j+n-offset)%n],self.left[(j+offset)%n])
    }
    pub fn height(&self,j:usize)->Option<i64>{
        if j>=self.len(){return None}
        let (r,l)=self.at(j,self.offset);Some(r+l)
    }
    pub fn heights(&self)->Vec<i64>{(0..self.len()).map(|j|self.height(j).unwrap()).collect()}
    /// Sum height, discharge/c and twice normalized quadratic energy.
    /// All are conserved by the two permutations, not merely checked
    /// at the current camera view.
    pub fn invariants(&self)->[i128;3]{
        let mut v=[0;3];
        for (&r,&l) in self.right.iter().zip(&self.left){
            let (r,l)=(i128::from(r),i128::from(l));
            v[0]+=r+l;v[1]+=r-l;v[2]+=2*(r*r+l*l);
        }
        v
    }
    /// Discover all changed reconstructed heights before publication.
    /// This scans n samples; no sparse physical-discovery claim.
    pub fn preview(&self,steps:usize)->Vec<(usize,i64)>{
        let next=(self.offset+steps%self.len())%self.len();
        (0..self.len()).filter_map(|j|{
            let (r,l)=self.at(j,next);
            (self.height(j)!=Some(r+l)).then_some((j,r+l))
        }).collect()
    }
    pub(crate) fn advance(&mut self,steps:usize){
        self.offset=(self.offset+steps%self.len())%self.len();
    }
}
#[cfg(test)]
mod linear_surface_tests{
    use super::*;
    #[test]fn exact_counterpropagating_characteristics(){
        let mut w=LinearSurface::new(vec![1,0,0,0],vec![0,0,-1,0],100).unwrap();
        let initial=w.invariants();
        assert_eq!(w.heights(),vec![1,0,-1,0]);
        assert_eq!(w.preview(1),vec![(0,0),(2,0)]);
        w.advance(1);assert_eq!(w.heights(),vec![0,0,0,0]);
        assert_eq!(w.invariants(),initial);
        w.advance(3);assert_eq!(w.heights(),vec![1,0,-1,0]);
        assert_eq!(w.invariants(),initial);
    }
}


/// Classical finite-depth linear gravity-capillary modes. SI inputs,
/// no current, viscosity or nonlinear interaction. Selected-mode
/// synthesis is a reference path, not a new FFT. Floating frequencies
/// and samples are diagnostic proposals; the rounded nodal geometry
/// is the exact input of the independent integer optics owner.
#[derive(Clone,Copy,Debug)]
pub struct SurfaceMode{pub k:[i32;2],pub amplitude:f64,pub phase:f64}
#[derive(Clone,Debug)]
pub struct DispersiveSurface{
    n:usize,dx:i64,depth:i64,unit:f64,modes:Vec<(SurfaceMode,f64)>,
}
impl DispersiveSurface{
    pub fn new(n:usize,dx:i64,depth:i64,unit:f64,g:f64,sigma_over_rho:f64,modes:Vec<SurfaceMode>)->R<Self>{
        if !(3..=256).contains(&n)||!(1..=1_000_000).contains(&dx)||
            !(1..=1_000_000).contains(&depth)||!unit.is_finite()||unit<=0.0||
            !g.is_finite()||g<=0.0||!sigma_over_rho.is_finite()||sigma_over_rho<0.0||
            modes.len()>128{return Err("dispersive surface range")}
        let length=n as f64*dx as f64*unit;
        let h=depth as f64*unit;
        let mut out=Vec::new();let mut amplitude=0.0;let mut steepness=0.0;
        for m in modes{
            if m.k==[0,0]||m.k.iter().any(|v|v.unsigned_abs() as usize>(n-1)/2)||
                !m.amplitude.is_finite()||!m.phase.is_finite()||m.phase.abs()>1e6{return Err("dispersive mode")}
            let k=std::f64::consts::TAU*(m.k[0] as f64).hypot(m.k[1] as f64)/length;
            let omega=((g*k+sigma_over_rho*k*k*k)*(k*h).tanh()).sqrt();
            if !omega.is_finite()||omega<=0.0{return Err("dispersion range")}
            amplitude+=m.amplitude.abs();steepness+=k*m.amplitude.abs();
            out.push((m,omega));
        }
        // Model regime proposal, not a certified nonlinear-error estimate.
        if amplitude>h/10.0||amplitude/unit>(dx/4) as f64||steepness>0.15{
            return Err("dispersive small amplitude or slope")}
        Ok(Self{n,dx,depth,unit,modes:out})
    }
    pub fn extent(&self)->(usize,i64,i64){(self.n,self.dx,self.depth)}
    pub fn frequencies(&self)->Vec<f64>{self.modes.iter().map(|p|p.1).collect()}
    /// A time-addressable analytic-mode proposal avoids accumulated
    /// time stepping drift. Returns the actual evaluated term count.
    /// Dense n² grid, selected modes O(n² M); no FFT claim.
    pub fn sample(&self,time:f64)->R<(Vec<i64>,usize)>{
        if !time.is_finite()||time.abs()>1e6{return Err("surface time")}
        let mut v=Vec::with_capacity(self.n*self.n);
        for y in 0..self.n{for x in 0..self.n{
            let mut z=0.0;
            for &(m,w) in &self.modes{
                let phase=std::f64::consts::TAU*(m.k[0] as f64*x as f64+
                    m.k[1] as f64*y as f64)/self.n as f64-w*time+m.phase;
                z+=m.amplitude*phase.cos();
            }
            let z=(z/self.unit).round();
            if !z.is_finite()||z.abs()>(self.dx/4) as f64||
                z.abs()>(self.depth/10) as f64{return Err("surface sampled range")}
            v.push(z as i64);
        }}
        Ok((v,self.n*self.n*self.modes.len()))
    }
}
#[cfg(test)]
mod dispersion_tests{
    use super::*;
    #[test]fn selected_mode_period(){
        let s=DispersiveSurface::new(18,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.00022,phase:0.0}]).unwrap();
        let (a,w)=s.sample(0.0).unwrap();
        assert_eq!(w,324);
        assert_eq!(a,s.sample(std::f64::consts::TAU/s.frequencies()[0]).unwrap().0);
        assert_eq!(a[0],220);
    }
}
