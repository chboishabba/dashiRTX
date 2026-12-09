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


// The existing MomentSource owns placement, immutable node identity and
// copy-on-write edits. The bounded carrier retains only derived summaries.
use dashi_rtx::angular_spectrum::{MomentSource,WaveSection,DirectionalFrontier,DirectionalEditWork,Complex};

/// Enclose the exact real represented by a finite binary64 value, not
/// an unknown physical value that was previously rounded to binary64.
fn dyadic(v:f64)->R<I>{
    if !v.is_finite(){return Err("bounded dyadic domain")}
    let bits=v.to_bits();let e=((bits>>52)&2047) as i32;
    let mant=((bits&((1u64<<52)-1))|if e==0{0}else{1u64<<52}) as i128;
    if mant==0{return Ok(zero())}
    let shift=if e==0{-1034}else{e-1023-52+40};
    let a=if shift>=0{
        if shift>=127{return Err("bounded dyadic range")}
        I::exact(mant.checked_mul(1i128<<shift).ok_or("bounded dyadic range")?)
    }else if shift<=-127{I::new(0,1)?}else{
        let d=1i128<<(-shift);I::new(mant/d,mant/d+i128::from(mant%d!=0))?
    };
    if bits>>63!=0{a.neg()}else{Ok(a)}
}
/// Reciprocal of the exact positive binary64 wavelength, rounded only
/// at the final frequency. Rounding a submicrometre wavelength first
/// would magnify a single Q40 length unit into many carrier turns.
fn reciprocal_dyadic(v:f64)->R<I>{
    if !v.is_finite()||v<=0.{return Err("bounded wavelength")}
    let bits=v.to_bits();let e=((bits>>52)&2047) as i32;
    if e==0{return Err("bounded wavelength range")}
    let mant=((bits&((1u64<<52)-1))|(1u64<<52)) as i128;
    let shift=1023+52+40-e;
    if shift>=127{return Err("bounded frequency range")}
    if shift<0{return I::new(0,1)}
    let n=1i128<<shift;
    I::new(n/mant,n/mant+i128::from(n%mant!=0))
}
fn dyadic_pair(a:[f64;2])->R<[I;2]>{Ok([dyadic(a[0])?,dyadic(a[1])?])}

#[derive(Clone,Copy)]
struct SparseSummary{moments:[C;3],mass:I}
type SparseKey=(usize,u8,[[i128;2];2],[[i128;2];3]);
#[derive(Default,Debug)]
pub struct SparseChirpWork{
    pub support_visits:usize,pub cells:usize,pub address_visits:usize,
    pub summaries:usize,pub edges:usize,pub cache_hits:usize,
    pub curvature_reductions:usize,pub stored_summaries:usize,
}
struct SparseMemo{
    entries:BTreeMap<SparseKey,SparseSummary>,limit:usize,allowance:I,
}
impl SparseMemo{
    fn fold(&mut self,source:&MomentSource,id:usize,h:u8,frequency:[I;2],q:[I;3],
        budget:usize,w:&mut SparseChirpWork)->R<SparseSummary>{
        let f=if h==0{[zero();2]}else{frequency};
        let q=if h==0{[zero();3]}else{q};
        let key=(id,h,f.map(I::endpoints),q.map(I::endpoints));
        if let Some(&v)=self.entries.get(&key){w.cache_hits+=1;return Ok(v)}
        if w.summaries>=budget{return Err("bounded sparse summary budget")}
        w.summaries+=1;
        let node=source.grammar_node(id)?;
        let mut out=SparseSummary{moments:[C::ZERO;3],mass:zero()};
        if h==0{
            let WaveSection::Uniform(v)=node else{return Err("bounded sparse leaf")};
            let a=C{re:dyadic(v.re)?,im:dyadic(v.im)?};
            out.moments[0]=a;out.mass=norm(a)?;
        }else{
            let mut curvature=0i128;
            for a in q{curvature=curvature.checked_add(a.abs_upper()?).ok_or("bounded curvature")?;}
            if curvature>0&&curvature<=self.allowance.endpoints()[0]{
                // Uniform local phase defect. The pure-character fold has
                // one common frequency per depth, so repeated grammar nodes
                // share their moments. Include the omitted curvature error
                // here, before translation to the enclosing physical chart.
                out=self.fold(source,id,h,f,[zero();3],budget,w)?;
                let e=upper(I::exact(curvature).mul(I::exact(6908435304716))?.mul(out.mass)?);
                for a in &mut out.moments{*a=widen(*a,e)?;}
                w.curvature_reductions+=1;
            }else{
                let children=match node{WaveSection::Uniform(_)=>[id;9],WaveSection::Branch(cs)=>cs};
                for (j,child) in children.into_iter().enumerate(){
                    w.edges+=1;
                    let x=I::ratio(2*((j%3) as i128-1),3)?;
                    let y=I::ratio(2*((j/3) as i128-1),3)?;
                    let p=phase_turns(dot(f,[x,y])?.add(quadratic(q,x,y)?)?)?;
                    let next=[f[0].add(q[0].mul(x)?.times_integer(2)?)?.add(q[1].mul(y)?)?.div(3)?,
                        f[1].add(q[1].mul(x)?)?.add(q[2].mul(y)?.times_integer(2)?)?.div(3)?];
                    let qq=[q[0].div(9)?,q[1].div(9)?,q[2].div(9)?];
                    let a=self.fold(source,child,h-1,next,qq,budget,w)?;
                    let m=a.moments;
                    let local=[m[0],m[0].mul(real(x))?.add(m[1].div(3)?)?,
                        m[0].mul(real(y))?.add(m[2].div(3)?)?];
                    for (b,c) in out.moments.iter_mut().zip(local){*b=b.add(p.mul(c)?.div(9)?)?;}
                    out.mass=out.mass.add(a.mass.div(9)?)?;
                }
                out.mass=upper(out.mass);
            }
        }
        // Capacity is a retention policy, not an implicit acquisition
        // allowance. Unretained entries can be recomputed and are charged.
        if self.entries.len()<self.limit{self.entries.insert(key,out);}
        Ok(out)
    }
}
/// Bounded consumer of the original directional support cut. The floating
/// frontier proposes the disjoint cover only; no floating moments or chart
/// error are accepted as certificates. Fixed geometry and exact binary64
/// source interpretation. The owner cannot be replaced behind the cache.
pub struct BoundedSparseFrontier{
    frontier:DirectionalFrontier,memo:SparseMemo,
    center:[I;2],half:[I;2],view_center:[I;2],view_half:[I;2],
    gap:I,frequency:I,tolerance:I,
}
impl BoundedSparseFrontier{
    pub fn new(frontier:DirectionalFrontier,allowance:I,cache_limit:usize)->R<Self>{
        if allowance.endpoints()[0]<0||cache_limit>1_000_000{return Err("bounded sparse cache domain")}
        let (center,half)=frontier.root_placement();let v=frontier.view();
        Ok(Self{center:dyadic_pair(center)?,half:dyadic_pair(half)?,
            view_center:dyadic_pair(v.center)?,view_half:dyadic_pair(v.half)?,
            gap:dyadic(v.gap)?,frequency:reciprocal_dyadic(v.wavelength)?,
            tolerance:dyadic(v.tolerance)?,frontier,
            memo:SparseMemo{entries:BTreeMap::new(),limit:cache_limit,allowance}})
    }
    pub fn generation(&self)->u64{self.frontier.generation()}
    /// Old immutable grammar-node summaries survive a placed edit.
    /// The changed ancestor IDs are new, so no stale root can be selected.
    pub fn edit_texel(&mut self,x:u32,y:u32,value:Complex)->R<DirectionalEditWork>{
        dyadic(value.re)?;dyadic(value.im)?;
        self.frontier.edit_texel(x,y,value)
    }
    pub fn clear_cache(&mut self){self.memo.entries.clear();}
    pub fn observe(&mut self,uv:[f64;2],budget:usize)->R<(C,SparseChirpWork)>{
        if budget==0||budget>16_000_000{return Err("bounded sparse budget")}
        let (cells,visits)=self.frontier.source_cover(uv)?;
        let uv=dyadic_pair(uv)?;
        let point=[self.view_center[0].add(self.view_half[0].mul(uv[0])?)?,
            self.view_center[1].add(self.view_half[1].mul(uv[1])?)?];
        let src=self.frontier.source();let span=3i128.pow(src.depth() as u32);
        let mut w=SparseChirpWork{support_visits:visits,cells:cells.len(),..Default::default()};
        let mut total=C::ZERO;
        for c in cells{
            let fraction=I::ratio(c.side as i128,span)?;
            let half=[self.half[0].mul(fraction)?,self.half[1].mul(fraction)?];
            let coord=|x:u32|I::ratio(2*x as i128+c.side as i128-span,span);
            let offset=[point[0].sub(self.center[0].add(self.half[0].mul(coord(c.x)?)?)?)?,
                point[1].sub(self.center[1].add(self.half[1].mul(coord(c.y)?)?)?)?];
            // Recompute the physical chart at the actual root endpoint,
            // irrespective of which proposal receiver child was selected.
            // If this bounded chart refuses, never silently use the f64 row.
            let chart=BoundedDirectional::new(half,[zero();2],offset,self.gap,self.frequency,self.tolerance)?;
            let q=chart.query([zero();2])?;
            let (id,h,visits)=src.grammar_cell(c)?;w.address_visits+=visits;
            let m=self.memo.fold(src,id,h,q.frequency,q.quadratic,budget,&mut w)?;
            let weight=half[0].mul(half[1])?.times_integer(4)?;
            total=total.add(q.complete(m.moments,m.mass,weight,zero())?)?;
        }
        w.stored_summaries=self.memo.entries.len();Ok((total,w))
    }
}
#[cfg(test)]
mod sparse_tests{
    use super::*;
    use dashi_rtx::angular_spectrum::{DirectionalView,WaveSection};
    #[test]fn exact_dyadic_and_immutable_source_reuse(){
        assert_eq!(dyadic(0.5).unwrap().endpoints(),[SCALE/2;2]);
        assert_eq!(reciprocal_dyadic(0.5).unwrap().endpoints(),[2*SCALE;2]);
        let [l,h]=reciprocal_dyadic(400e-9).unwrap().endpoints();assert!(h-l<=1);
        assert_eq!(dyadic(-f64::from_bits(1)).unwrap().endpoints(),[-1,0]);
        let source=MomentSource::new(&[WaveSection::Uniform(Complex{re:1.,im:0.})],0,4,0).unwrap();
        let h=0.0001;
        let view=DirectionalView{center:[10.,0.],half:[h;2],gap:10.,wavelength:0.001,tolerance:0.001};
        let (f,_)=DirectionalFrontier::new(source,[0.;2],[h;2],view,1000,1000).unwrap();
        let mut b=BoundedSparseFrontier::new(f,I::ratio(1,1000).unwrap(),10000).unwrap();
        let (a,w)=b.observe([0.;2],10000).unwrap();
        assert!(w.summaries<81*81);
        let (again,w)=b.observe([0.;2],1).unwrap();
        assert_eq!(a,again);assert_eq!(w.summaries,0);
        b.edit_texel(0,0,Complex{re:-1.,im:0.}).unwrap();
        let (changed,w)=b.observe([0.;2],10000).unwrap();
        assert_eq!(b.generation(),1);assert!(w.cache_hits>0);
        b.clear_cache();
        assert_eq!(b.observe([0.;2],10000).unwrap().0,changed);
    }
}
