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
