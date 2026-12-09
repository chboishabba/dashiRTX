//! Bounded counterpart of angular_spectrum::DirectionalWave's retained
//! quadratic chart, using the original CORE selected Fourier stage plan.
//! Lengths use one declared unit, frequency is cycles per length unit.
//! All inputs are Q40 enclosures; no promotion of floating chart output.
use dashi_native_fourier::selected_bounds::{Interval as I,ComplexBox as C,SelectedBounds,BoundWork,phase_turns,unit_turn,SCALE};
use dashi_rtx::operator_chart::BoundedEndpoint;
use super::CertifiedDelayPlan;
use std::collections::{BTreeMap,BTreeSet};
type R<T>=Result<T,&'static str>;
fn one()->I{I::exact(SCALE)}
fn zero()->I{I::exact(0)}
fn real(re:I)->C{C{re,im:zero()}}
fn norm(a:C)->R<I>{Ok(I::exact(a.re.abs_upper()?.checked_add(a.im.abs_upper()?).ok_or("complex norm overflow")?))}
fn upper(a:I)->I{I::exact(a.endpoints()[1])}
fn dot(a:[I;2],b:[I;2])->R<I>{a[0].mul(b[0])?.add(a[1].mul(b[1])?)}
fn quadratic(q:[I;3],x:I,y:I)->R<I>{
    q[0].mul(x.square()?)?.add(q[1].mul(x.mul(y)?)?)?.add(q[2].mul(y.square()?)?)
}
fn widen(a:C,e:I)->R<C>{let n=e.endpoints()[1];Ok(C{re:a.re.widen(n)?,im:a.im.widen(n)?})}

pub struct BoundedDirectional{
    source:[I;2],receiver:[I;2],u:[I;2],cycles:I,inv_q:I,
    scale:I,source_quadratic:[I;3],source_linear:[I;2],error:I,
}
#[derive(Clone,Copy)]
pub struct BoundedChirpQuery{
    frequency:[I;2],quadratic:[I;3],coefficients:[C;3],
    carrier:C,scale:I,error:I,
}
impl BoundedDirectional{
    /// Same exact-real RS kernel and Taylor bound as DirectionalWave.
    /// Refuse if the whole interval cannot establish a < 1/2 or the
    /// sufficient normalized kernel tolerance. Input widths are nonnegative.
    pub fn new(source:[I;2],receiver:[I;2],offset:[I;2],gap:I,
        cycles_per_length:I,tolerance:I)->R<Self>{
        if gap.endpoints()[0]<=0||cycles_per_length.endpoints()[0]<=0||
            tolerance.endpoints()[0]<=0||source.iter().chain(&receiver).any(|v|v.endpoints()[0]<0){
            return Err("bounded directional domain")
        }
        let r=offset[0].square()?.add(offset[1].square()?)?.add(gap.square()?)?.sqrt()?;
        let u=[offset[0].quotient(r)?,offset[1].quotient(r)?];
        let source=[source[0].quotient(r)?,source[1].quotient(r)?];
        let receiver=[receiver[0].quotient(r)?,receiver[1].quotient(r)?];
        let a=source[0].add(receiver[0])?.square()?.add(source[1].add(receiver[1])?.square()?)?.sqrt()?;
        if a.endpoints()[1]>=SCALE/2{return Err("bounded directional geometry")}
        let b=one().sub(a)?;let b2=b.square()?;let b4=b2.square()?;let b5=b4.mul(b)?;
        let cycles=r.mul(cycles_per_length)?;
        let q=cycles.mul(I::new(6908435304714,6908435304716)?)?;
        let inv_q=one().quotient(q)?;
        let a2=a.square()?;
        let amp=a2.times_integer(3)?.quotient(b4)?.add(a2.quotient(b)?)?
            .add(a2.times_integer(6)?.quotient(b5)?.add(a2.times_integer(3)?.div(2)?.quotient(b)?)?.mul(inv_q)?)?;
        let coeff=one().add(inv_q)?.add(I::exact(2*SCALE).add(inv_q.times_integer(3)?)?.mul(a)?)?;
        let phase=q.mul(a2.mul(a)?)?.quotient(b)?.div(2)?;
        let phase=I::exact(phase.endpoints()[1].min(2*SCALE));
        let error=upper(amp.add(coeff.mul(phase)?)?);
        if error.endpoints()[1]>tolerance.endpoints()[0]{return Err("bounded directional refinement")}
        let scale=gap.mul(cycles_per_length)?.quotient(r.square()?)?;
        let [sx,sy]=source;let [ux,uy]=u;
        let source_quadratic=[cycles.mul(sx.square()?)?.mul(one().sub(ux.square()?)?)?.div(2)?,
            cycles.mul(sx.mul(sy)?)?.mul(ux.mul(uy)?)?.neg()?,
            cycles.mul(sy.square()?)?.mul(one().sub(uy.square()?)?)?.div(2)?];
        let source_linear=[cycles.mul(sx.mul(ux)?)?.neg()?,cycles.mul(sy.mul(uy)?)?.neg()?];
        Ok(Self{source,receiver,u,cycles,inv_q,scale,source_quadratic,source_linear,error})
    }
    pub fn error(&self)->I{self.error}
    pub fn query(&self,uv:[I;2])->R<BoundedChirpQuery>{
        if uv.iter().any(|x|x.endpoints()[0]< -SCALE||x.endpoints()[1]>SCALE){return Err("bounded receiver")}
        let r=[self.receiver[0].mul(uv[0])?,self.receiver[1].mul(uv[1])?];
        let l=dot(self.u,r)?;
        let v=[r[0].sub(self.u[0].mul(l)?)?,r[1].sub(self.u[1].mul(l)?)?];
        let frequency=[self.source_linear[0].sub(self.cycles.mul(self.source[0].mul(v[0])?)?)?,
            self.source_linear[1].sub(self.cycles.mul(self.source[1].mul(v[1])?)?)?];
        let a=C{re:self.inv_q,im:I::exact(-SCALE)};
        let b=C{re:self.inv_q.times_integer(-3)?,im:I::exact(2*SCALE)};
        let coefficients=[a.add(b.mul(real(l))?)?,b.mul(real(self.u[0].mul(self.source[0])?.neg()?))?,
            b.mul(real(self.u[1].mul(self.source[1])?.neg()?))?];
        let phase=self.cycles.add(self.cycles.mul(l)?)?
            .add(self.cycles.mul(r[0].square()?.add(r[1].square()?)?.sub(l.square()?)?)?.div(2)?)?;
        Ok(BoundedChirpQuery{frequency,quadratic:self.source_quadratic,coefficients,
            carrier:phase_turns(phase)?,scale:self.scale,error:self.error})
    }
}
impl BoundedChirpQuery{
    pub fn frequency(&self)->[I;2]{self.frequency}
    pub fn quadratic(&self)->[I;3]{self.quadratic}
    /// Model residual is multiplied by the source L1 upper bound; the
    /// interval arithmetic already includes moment and phase uncertainty.
    fn complete(&self,m:[C;3],mass:I,weight:I,phase_defect:I)->R<C>{
        if weight.endpoints()[0]<=0{return Err("bounded source measure")}
        let mut value=C::ZERO;let mut amp=zero();
        for (a,b) in self.coefficients.into_iter().zip(m){value=value.add(a.mul(b)?)?;amp=amp.add(norm(a)?)?;}
        let e=self.error.add(amp.mul(phase_defect)?)?.mul(mass)?.mul(weight)?.mul(self.scale)?;
        widen(value.mul(self.carrier)?.mul(real(weight.mul(self.scale)?))?,upper(e))
    }
    pub fn endpoint(bin:usize,mode:usize,field:C)->R<BoundedEndpoint>{
        CertifiedDelayPlan::endpoint(bin,mode,field)
    }
}
pub struct BoundedChirpPlane{
    plan:SelectedBounds,side:usize,base:[I;2],quadratic:[I;3],
    moments:[Vec<C>;3],mass:I,
}
#[derive(Default,Debug)]
pub struct BoundedChirpWork{
    pub queries:usize,pub aligned:usize,pub direct:usize,pub direct_terms:usize,
    pub stages:BoundWork,
}
fn coordinate(i:usize,n:usize)->R<I>{I::ratio(2*i as i128+1-n as i128,n as i128)}
impl BoundedChirpPlane{
    /// Prephase three source moment arrays once. Same centered texel
    /// coordinates as AlignedChirpPlane. Source measure is a uniform mean.
    pub fn new(depth:u32,base:[I;2],q:[I;3],field:&[C])->R<Self>{
        if depth>6{return Err("bounded plane depth")}
        let side=3usize.pow(depth);
        if field.len()!=side*side{return Err("bounded plane extent")}
        let mut moments:[Vec<C>;3]=std::array::from_fn(|_|Vec::with_capacity(field.len()));
        let mut mass=zero();
        for (j,&a) in field.iter().enumerate(){
            let x=coordinate(j%side,side)?;let y=coordinate(j/side,side)?;
            let phase=dot(base,[x,y])?.add(quadratic(q,x,y)?)?;
            let p=a.mul(phase_turns(phase)?)?;
            mass=mass.add(norm(a)?)?;
            for (v,b) in moments.iter_mut().zip([one(),x,y]){v.push(p.mul(real(b))?);}
        }
        Ok(Self{plan:SelectedBounds::new(side as u32,&vec![3;depth as usize],false)?,
            side,base,quadratic:q,moments,mass:upper(mass.div(field.len() as i128)?)})
    }
    pub fn source_coordinates(&self)->usize{3*self.side*self.side}
    fn selected(plan:&mut SelectedBounds,data:&[C],ks:&[u32],budget:usize,root_budget:usize,
        w:&mut BoundWork)->R<Vec<C>>{
        let (v,b)=plan.execute(data,ks,budget.checked_sub(w.selected.states).ok_or("chirp state budget")?,
            root_budget.checked_sub(w.new_roots).ok_or("chirp root budget")?)?;
        w.selected.validated_inputs+=b.selected.validated_inputs;w.selected.outputs+=b.selected.outputs;
        w.selected.states+=b.selected.states;w.selected.edges+=b.selected.edges;w.selected.cache_hits+=b.selected.cache_hits;
        w.new_roots+=b.new_roots;w.root_hits+=b.root_hits;Ok(v)
    }
    /// Batch aligned selected characters. For a non-aligned endpoint,
    /// use a bounded direct phase fold only if its explicit term budget
    /// permits it. No uncharged fallback. phase_budget is in turns.
    pub fn observe(&mut self,queries:&[BoundedChirpQuery],weight:I,phase_budget:I,
        state_budget:usize,root_budget:usize,direct_budget:usize)->R<(Vec<C>,BoundedChirpWork)>{
        if queries.len()>self.side*self.side||phase_budget.endpoints()[0]<0||
            state_budget>16_000_000||direct_budget>16_000_000{return Err("bounded chirp batch domain")}
        let n=self.side as i128;let mut w=BoundedChirpWork{queries:queries.len(),..Default::default()};
        let mut groups=BTreeMap::<u32,BTreeSet<u32>>::new();let mut requests=Vec::new();
        for q in queries{
            if q.quadratic!=self.quadratic{return Err("bounded chirp identity")}
            let delta=[q.frequency[0].sub(self.base[0])?,q.frequency[1].sub(self.base[1])?];
            let nearest=|x:I|->R<i128>{
                let [l,h]=x.times_integer(2)?.endpoints();
                let c=l.checked_add(h.checked_sub(l).ok_or("chirp frequency width")?/2).ok_or("chirp frequency range")?;
                let a=c.div_euclid(SCALE);let b=c.rem_euclid(SCALE);
                a.checked_add(i128::from(b>SCALE-b)).ok_or("chirp frequency range")
            };
            let m=[nearest(delta[0])?,nearest(delta[1])?];
            let residual=[delta[0].sub(I::ratio(m[0],2)?)?,delta[1].sub(I::ratio(m[1],2)?)?];
            let defect=I::exact(residual[0].abs_upper()?.checked_add(residual[1].abs_upper()?).ok_or("chirp phase range")?);
            if defect.endpoints()[1]<=phase_budget.endpoints()[0]{
                let k=m.map(|v|(-v.rem_euclid(n)).rem_euclid(n) as u32);
                let phase=m[0].checked_add(m[1]).and_then(|x|x.checked_mul(1-n)).ok_or("chirp centered phase")?;
                let rotation=unit_turn(phase,2*n)?;
                let rad=upper(defect.mul(I::exact(6908435304716))?);
                groups.entry(k[0]).or_default().insert(k[1]);requests.push((delta,Some((k,rotation,rad))));
                w.aligned+=1;
            }else{
                requests.push((delta,None));w.direct+=1;
            }
        }
        let need=w.direct.checked_mul(self.source_coordinates()).ok_or("chirp direct work")?;
        if need>direct_budget{return Err("chirp direct budget")}
        w.direct_terms=need;
        let xs:Vec<_>=groups.keys().copied().collect();
        let mut results=BTreeMap::<[u32;2],[C;3]>::new();
        if !xs.is_empty(){
            for (moment,data) in self.moments.iter().enumerate(){
                let mut cols=vec![vec![C::ZERO;self.side];xs.len()];
                for (y,row) in data.chunks_exact(self.side).enumerate(){
                    let v=Self::selected(&mut self.plan,row,&xs,state_budget,root_budget,&mut w.stages)?;
                    for (c,a) in cols.iter_mut().zip(v){c[y]=a;}
                }
                for (&kx,col) in xs.iter().zip(cols){
                    let ys:Vec<_>=groups[&kx].iter().copied().collect();
                    let v=Self::selected(&mut self.plan,&col,&ys,state_budget,root_budget,&mut w.stages)?;
                    for (ky,a) in ys.into_iter().zip(v){
                        results.entry([kx,ky]).or_insert([C::ZERO;3])[moment]=a.div(n*n)?;
                    }
                }
            }
        }
        let mut out=Vec::new();
        for (q,(delta,aligned)) in queries.iter().zip(requests){
            let mut m=[C::ZERO;3];
            let defect=if let Some((k,rotation,rad))=aligned{
                for (a,b) in m.iter_mut().zip(results[&k]){*a=b.mul(rotation)?;}rad
            }else{
                for j in 0..self.side*self.side{
                    let uv=[coordinate(j%self.side,self.side)?,coordinate(j/self.side,self.side)?];
                    let p=phase_turns(dot(delta,uv)?)?;
                    for (i,a) in m.iter_mut().enumerate(){*a=a.add(self.moments[i][j].mul(p)?)?;}
                }
                for a in &mut m{*a=a.div(n*n)?;}zero()
            };
            out.push(q.complete(m,self.mass,weight,defect)?);
        }
        Ok((out,w))
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn physical_chart_and_both_selected_routes(){
        let h=I::ratio(1,1000).unwrap();let ten=I::exact(10*SCALE);
        let d=BoundedDirectional::new([h;2],[h;2],[ten,zero()],ten,I::exact(2_500_000*SCALE),
            I::ratio(1,1000).unwrap()).unwrap();
        let q=d.query([zero();2]).unwrap();
        let other=d.query([I::ratio(1,10).unwrap(),I::ratio(1,5).unwrap()]).unwrap();
        let field=vec![real(one());81];
        let mut p=BoundedChirpPlane::new(2,q.frequency(),q.quadratic(),&field).unwrap();
        let weight=h.square().unwrap().times_integer(4).unwrap();
        let (_,w)=p.observe(&[q,other],weight,I::ratio(1,1000).unwrap(),10000,9,243).unwrap();
        assert_eq!(w.aligned,1);assert_eq!(w.direct,1);assert_eq!(w.direct_terms,243);
        assert!(p.observe(&[other],weight,zero(),10000,9,0).is_err());
    }
}
