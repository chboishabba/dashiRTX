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
use dashi_rtx::angular_spectrum::{MomentSource,WaveSection,DirectionalFrontier,DirectionalView,DirectionalEditWork,Complex};
use dashi_rtx::optical_chart::SourceCell;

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
    pub source_splits:usize,pub point_leaves:usize,
    pub plan_hits:usize,pub retained_rows:usize,pub refreshed_rows:usize,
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
// All rows describe the same fixed physical endpoint and geometry.
// The sum is an interval Minkowski sum, not a claim of reassociation
// for rounded multiplication. Replacing a term replaces each exact
// integer sum endpoint, never interval-subtracts the old uncertainty.
type PlacedKey=(u32,u32,u32);
#[derive(Clone,Copy)]
struct EndpointRow{query:BoundedChirpQuery,weight:I,field:C}
#[derive(Clone,Copy,Debug,PartialEq,Eq,PartialOrd,Ord)]
enum ReceiverDemandKey{
    Point([u64;2]),
    Region([[i128;2];2]),
}
struct EndpointPlan{
    rows:BTreeMap<PlacedKey,EndpointRow>,
    dirty:BTreeSet<PlacedKey>,total:C,
}
fn replace_sum(total:C,old:C,new:C)->R<C>{
    let replace=|a:I,b:I,c:I|->R<I>{
        let [al,ah]=a.endpoints();let [bl,bh]=b.endpoints();let [cl,ch]=c.endpoints();
        let endpoint=|x:i128,y:i128,z:i128|x.checked_sub(y)
            .and_then(|v|v.checked_add(z)).ok_or("bounded endpoint sum replacement");
        I::new(endpoint(al,bl,cl)?,endpoint(ah,bh,ch)?)
    };
    Ok(C{re:replace(total.re,old.re,new.re)?,im:replace(total.im,old.im,new.im)?})
}
/// Endpoint-driven bounded producer/consumer of the original immutable
/// source grammar. Source restriction adds all nine disjoint children.
/// No floating directional chart, row, or support cut is needed.
/// The physical target is the finite center-sampled RS quadrature, not
/// continuous aperture integration. A Q40 receiver box encloses the field
/// pointwise over that entire box, not an integrated receiver average.
pub struct BoundedSparseFrontier{
    source:MomentSource,memo:SparseMemo,retained:BTreeMap<ReceiverDemandKey,EndpointPlan>,
    incidence:BTreeMap<PlacedKey,BTreeSet<ReceiverDemandKey>>,retained_rows:usize,
    center:[I;2],half:[I;2],view_center:[I;2],view_half:[I;2],
    gap:I,frequency:I,tolerance:I,
}
impl BoundedSparseFrontier{
    /// Compatibility path for an already constructed floating frontier.
    /// Discard its rows; bounded acquisition does not consume its cut.
    pub fn new(frontier:DirectionalFrontier,allowance:I,cache_limit:usize)->R<Self>{
        let (center,half)=frontier.root_placement();let v=frontier.view();
        Self::from_source(frontier.into_source(),center,half,v,allowance,cache_limit)
    }
    /// Direct constructor: uses the existing MomentSource, without
    /// DirectionalFrontier::new or DirectionalResident::new.
    pub fn from_source(source:MomentSource,center:[f64;2],half:[f64;2],
        v:DirectionalView,allowance:I,cache_limit:usize)->R<Self>{
        if allowance.endpoints()[0]<0||cache_limit>1_000_000{return Err("bounded sparse cache domain")}
        let center=dyadic_pair(center)?;let half=dyadic_pair(half)?;
        let view_center=dyadic_pair(v.center)?;let view_half=dyadic_pair(v.half)?;
        let gap=dyadic(v.gap)?;let frequency=reciprocal_dyadic(v.wavelength)?;
        let tolerance=dyadic(v.tolerance)?;
        if half.iter().any(|x|x.endpoints()[0]<=0)||
            view_half.iter().any(|x|x.endpoints()[0]<0)||
            gap.endpoints()[0]<=0||frequency.endpoints()[0]<=0||tolerance.endpoints()[0]<=0{
            return Err("bounded sparse geometry domain")
        }
        Ok(Self{center,half,view_center,view_half,gap,frequency,tolerance,source,
            retained:BTreeMap::new(),incidence:BTreeMap::new(),retained_rows:0,
            memo:SparseMemo{entries:BTreeMap::new(),limit:cache_limit,allowance}})
    }
    pub fn generation(&self)->u64{self.source.generation()}
    /// Old immutable grammar-node summaries survive a placed edit.
    /// The changed ancestor IDs are new, so no stale root can be selected.
    pub fn edit_texel(&mut self,x:u32,y:u32,value:Complex)->R<DirectionalEditWork>{
        dyadic(value.re)?;dyadic(value.im)?;
        let span=3u32.pow(self.source.depth() as u32);
        if x>=span||y>=span{return Err("bounded sparse edit domain")}
        let mut visits=0;let mut affected=Vec::new();
        // Each placed edit intersects exactly one terminal source row per
        // retained demand. The inverse incidence avoids scanning demands
        // or their complete cuts; all intersecting keys are staged first.
        let mut side=1;
        for _ in 0..=self.source.depth(){
            let key=(x/side*side,y/side*side,side);visits+=1;
            if let Some(demands)=self.incidence.get(&key){
                affected.extend(demands.iter().map(|&d|(d,key)));
            }
            side*=3;
        }
        let edit=self.source.edit_texel(x,y,value)?;
        let count=if edit.new_sections>0{
            for (d,k) in &affected{
                self.retained.get_mut(d).expect("retained incidence").dirty.insert(*k);
            }
            affected.len()
        }else{0};
        Ok(DirectionalEditWork{source_nodes:edit.new_sections,
            corrected_moments:edit.corrected_moments,ancestor_lookups:visits,
            affected_rows:count})
    }
    pub fn clear_cache(&mut self){
        self.memo.entries.clear();self.retained.clear();self.incidence.clear();self.retained_rows=0;
    }
    pub fn retained_demands(&self)->usize{self.retained.len()}
    pub fn retained_support_rows(&self)->usize{self.retained_rows}
    /// Evict a whole receiver-box plan, preserving reusable immutable
    /// moment summaries and all other demand plans.
    pub fn release_region(&mut self,uv:[I;2])->bool{
        self.release_demand(ReceiverDemandKey::Region(uv.map(I::endpoints)))
    }
    fn release_demand(&mut self,key:ReceiverDemandKey)->bool{
        let Some(plan)=self.retained.remove(&key)else{return false};
        self.retained_rows-=plan.rows.len();
        for placed in plan.rows.keys(){
            let remove=if let Some(demands)=self.incidence.get_mut(placed){
                demands.remove(&key);demands.is_empty()
            }else{false};
            if remove{self.incidence.remove(placed);}
        }
        true
    }
    /// Coarse field prior for EVERY receiver point in this parallel-plane
    /// owner. For r>=gap, |RS| <= 1/(2*pi*gap²)+frequency/gap.
    /// The original zero-phase grammar fold supplies the source mean
    /// complex L1 mass, not the possibly cancelled complex mean.
    /// No directional chart or receiver partition is constructed.
    /// A common unit-modulus phase alignment preserves this bound.
    pub fn coarse_field_bound(&mut self,budget:usize)->R<(C,SparseChirpWork)>{
        if budget>16_000_000{return Err("bounded coarse field budget")}
        let mut w=SparseChirpWork::default();
        let span=3u32.pow(self.source.depth() as u32);
        let (id,h,visits)=self.source.grammar_cell(SourceCell{x:0,y:0,side:span})?;
        w.address_visits+=visits;
        let m=self.memo.fold(&self.source,id,h,[zero();2],[zero();3],budget,&mut w)?;
        w.stored_summaries=self.memo.entries.len();
        if m.mass.endpoints()[1]==0{return Ok((C::ZERO,w))}
        let tau=I::new(6908435304714,6908435304716)?;
        let majorant=one().quotient(tau.mul(self.gap.square()?)?)?
            .add(self.frequency.quotient(self.gap)?)?;
        let area=self.half[0].mul(self.half[1])?.times_integer(4)?;
        let radius=majorant.mul(area)?.mul(m.mass)?.endpoints()[1];
        let bound=I::new(radius.checked_neg().ok_or("bounded coarse field radius")?,radius)?;
        Ok((C{re:bound,im:bound},w))
    }
    /// Compatibility observation with a separate fixed support-work cap.
    pub fn observe(&mut self,uv:[f64;2],budget:usize)->R<(C,SparseChirpWork)>{
        self.observe_with_budgets(uv,1_000_000,budget)
    }
    /// Charge chart attempts (including rejected parents) independently of
    /// new moment summaries. A refusal never returns a partial field.
    pub fn observe_with_budgets(&mut self,uv:[f64;2],support_budget:usize,
        budget:usize)->R<(C,SparseChirpWork)>{
        if uv.iter().any(|x|!x.is_finite()||!(-1. ..=1.).contains(x)){
            return Err("bounded sparse endpoint")
        }
        // Canonical signed zero; all other binary64 inputs retain their
        // original identity. Geometry is fixed for this owner.
        let key=ReceiverDemandKey::Point(uv.map(|x|if x==0.{0}else{x.to_bits()}));
        self.observe_box_impl(dyadic_pair(uv)?,key,support_budget,budget)
    }
    /// Uniform pointwise enclosure over a closed normalized Q40 box.
    /// Every chart uses the full world offset interval, so all receiver
    /// points in the box are enclosed by the same returned rectangle.
    /// This may be wider than a dedicated receiver Taylor chart.
    /// Retained demands share a bounded total support-row capacity and
    /// the same inverse-incidence dirty-row reopening.
    pub fn observe_region(&mut self,uv:[I;2],support_budget:usize,budget:usize)
        ->R<(C,SparseChirpWork)>{
        let key=ReceiverDemandKey::Region(uv.map(I::endpoints));
        self.observe_box_impl(uv,key,support_budget,budget)
    }
    fn observe_box_impl(&mut self,uv:[I;2],key:ReceiverDemandKey,
        support_budget:usize,budget:usize)->R<(C,SparseChirpWork)>{
        if budget>16_000_000||support_budget==0||support_budget>1_000_000{
            return Err("bounded sparse budget")
        }
        if uv.iter().any(|x|x.endpoints()[0]< -SCALE||x.endpoints()[1]>SCALE){
            return Err("bounded sparse receiver box")
        }
        if let Some(plan)=self.retained.get_mut(&key){
                let mut w=SparseChirpWork{plan_hits:1,retained_rows:plan.rows.len(),..Default::default()};
                let mut total=plan.total;let mut staged=Vec::with_capacity(plan.dirty.len());
                if plan.dirty.len()>support_budget{return Err("bounded sparse replay budget")}
                for &k in &plan.dirty{
                    let row=plan.rows.get(&k).ok_or("bounded missing retained row")?;
                    let c=SourceCell{x:k.0,y:k.1,side:k.2};
                    let (id,h,visits)=self.source.grammar_cell(c)?;w.address_visits+=visits;
                    let m=self.memo.fold(&self.source,id,h,row.query.frequency,row.query.quadratic,budget,&mut w)?;
                    let field=row.query.complete(m.moments,m.mass,row.weight,zero())?;
                    total=replace_sum(total,row.field,field)?;
                    staged.push((k,field));w.refreshed_rows+=1;w.cells+=1;
                }
                // A failed replay leaves the old plan and dirty set intact.
                // No stale total is published. Immutable memo entries may survive.
                for (k,field) in staged{
                    plan.rows.get_mut(&k).expect("retained row").field=field;
                }
                plan.dirty.clear();plan.total=total;
                w.stored_summaries=self.memo.entries.len();return Ok((total,w))
        }
        let point=[self.view_center[0].add(self.view_half[0].mul(uv[0])?)?,
            self.view_center[1].add(self.view_half[1].mul(uv[1])?)?];
        let src=&self.source;let side=3u32.pow(src.depth() as u32);let span=side as i128;
        let mut w=SparseChirpWork::default();
        let mut todo=vec![SourceCell{x:0,y:0,side}];
        let mut total=C::ZERO;
        let free_rows=self.memo.limit-self.retained_rows;
        let mut rows=if free_rows>0{Some(BTreeMap::new())}else{None};
        while let Some(c)=todo.pop(){
            if w.support_visits>=support_budget{return Err("bounded sparse support budget")}
            w.support_visits+=1;
            let fraction=I::ratio(c.side as i128,span)?;
            let half=[self.half[0].mul(fraction)?,self.half[1].mul(fraction)?];
            let coord=|x:u32|I::ratio(2*x as i128+c.side as i128-span,span);
            let offset=[point[0].sub(self.center[0].add(self.half[0].mul(coord(c.x)?)?)?)?,
                point[1].sub(self.center[1].add(self.half[1].mul(coord(c.y)?)?)?)?];
            // A terminal source sample is at its cell center. Zero chart
            // extent is exact for that discrete sample; retain its area
            // separately as the original quadrature weight.
            let chart_half=if c.side==1{[zero();2]}else{half};
            let chart=match BoundedDirectional::new(chart_half,[zero();2],offset,
                self.gap,self.frequency,self.tolerance){
                Ok(chart)=>chart,
                Err("bounded directional geometry"|"bounded directional refinement") if c.side>1=>{
                    // Every scheduled child requires at least one chart
                    // attempt. Refuse before growing beyond the cap.
                    if w.support_visits+todo.len()+9>support_budget{
                        return Err("bounded sparse support budget")
                    }
                    let s=c.side/3;
                    for y in (0..3).rev(){for x in (0..3).rev(){
                        todo.push(SourceCell{x:c.x+x*s,y:c.y+y*s,side:s});
                    }}
                    w.source_splits+=1;continue
                },
                Err(e)=>return Err(e),
            };
            let q=chart.query([zero();2])?;
            let (id,h,visits)=src.grammar_cell(c)?;w.address_visits+=visits;
            let m=self.memo.fold(src,id,h,q.frequency,q.quadratic,budget,&mut w)?;
            let weight=half[0].mul(half[1])?.times_integer(4)?;
            let field=q.complete(m.moments,m.mass,weight,zero())?;
            total=total.add(field)?;
            if let Some(r)=&mut rows{
                if r.len()<free_rows{r.insert((c.x,c.y,c.side),EndpointRow{query:q,weight,field});}
                else{rows=None;}
            }
            w.cells+=1;if c.side==1{w.point_leaves+=1;}
        }
        debug_assert_eq!(w.cells,1+8*w.source_splits);
        debug_assert_eq!(w.support_visits,1+9*w.source_splits);
        if let Some(rows)=rows{
            w.retained_rows=rows.len();
            self.retained_rows+=rows.len();
            for placed in rows.keys(){self.incidence.entry(*placed).or_default().insert(key);}
            self.retained.insert(key,EndpointPlan{rows,dirty:BTreeSet::new(),total});
        }
        w.stored_summaries=self.memo.entries.len();Ok((total,w))
    }
}
/// Complete receiver partition receipt. A field box encloses every
/// point of its domain. An admitted value is meaningful only under the
/// caller's fixed, sound pointwise observation classifier.
#[derive(Clone,Copy,Debug)]
pub struct BoundedReceiverPatch<T>{
    pub domain:[I;2],pub field:Option<C>,pub admitted:Option<T>,
    pub refusal:Option<&'static str>,
}
#[derive(Default,Debug)]
pub struct ReceiverCutWork{
    pub attempts:usize,pub receiver_splits:usize,pub coarsened:usize,
    pub failed_acquisitions:usize,pub cached_demands:usize,
    /// Full per-attempt reservations, including failed attempts; these
    /// bound charged chart/replay and new-summary work without treating
    /// an error as a free attempt. Successful work is reported separately.
    pub support_reserved:usize,pub summaries_reserved:usize,
    pub support_visits:usize,pub refreshed_rows:usize,pub summaries:usize,
}
#[derive(Debug)]
pub struct BoundedReceiverCut<T>{
    pub patches:Vec<BoundedReceiverPatch<T>>,pub complete:bool,
    pub source_generation:u64,pub work:ReceiverCutWork,
}
fn split_receiver(domain:[I;2])->R<Option<[[I;2];2]>>{
    let widths=domain.map(|x|{let [l,h]=x.endpoints();h-l});
    let axis=usize::from(widths[1]>widths[0]);
    if widths[axis]<=1{return Ok(None)}
    let [l,h]=domain[axis].endpoints();let m=l+(h-l)/2;
    let mut left=domain;let mut right=domain;
    left[axis]=I::new(l,m)?;right[axis]=I::new(m,h)?;
    Ok(Some([left,right]))
}
fn hull_field(a:C,b:C)->R<C>{
    let hull=|a:I,b:I|->R<I>{
        let [l,h]=a.endpoints();let [k,j]=b.endpoints();
        I::new(l.min(k),h.max(j))
    };
    Ok(C{re:hull(a.re,b.re)?,im:hull(a.im,b.im)?})
}
impl BoundedSparseFrontier{
    /// Coarse-first receiver acquisition. Source restriction is additive;
    /// receiver restriction is an alternative observation domain, never
    /// an additive field. Return a COMPLETE cover including explicit
    /// unresolved leaves. The callback must be a sound, fixed pointwise
    /// classifier, not an average or a stateful revision-dependent code.
    /// Equal admitted child codes permit publication of the parent code
    /// even if the parent's original field box was too broad.
    /// Physical field plans survive across calls; classifier results do
    /// not, so display/calibration changes cannot reuse a stale code.
    pub fn acquire_receiver_cut<T:Copy+Eq>(
        &mut self,domain:[I;2],max_regions:usize,support_per_region:usize,
        summaries_per_region:usize,
        mut admit:impl FnMut([I;2],C)->R<Option<T>>,
    )->R<BoundedReceiverCut<T>>{
        if max_regions==0||max_regions>1_000_000||support_per_region==0||
            support_per_region>1_000_000||summaries_per_region>16_000_000||
            domain.iter().any(|x|x.endpoints()[0]< -SCALE||x.endpoints()[1]>SCALE){
            return Err("bounded receiver cut domain")
        }
        // Validate reservation arithmetic even if the actual cut stops early.
        max_regions.checked_mul(support_per_region).ok_or("receiver support budget")?;
        max_regions.checked_mul(summaries_per_region).ok_or("receiver summary budget")?;
        let empty=|domain|BoundedReceiverPatch{domain,field:None,admitted:None,refusal:None};
        let mut nodes=vec![(empty(domain),None::<[usize;2]>)];
        let mut pending=vec![0usize];let mut w=ReceiverCutWork::default();
        while let Some(id)=pending.pop(){
            let region=nodes[id].0.domain;w.attempts+=1;
            w.support_reserved+=support_per_region;w.summaries_reserved+=summaries_per_region;
            match self.observe_region(region,support_per_region,summaries_per_region){
                Ok((field,work))=>{
                    w.cached_demands+=work.plan_hits;w.support_visits+=work.support_visits;
                    w.refreshed_rows+=work.refreshed_rows;w.summaries+=work.summaries;
                    nodes[id].0.field=Some(field);nodes[id].0.admitted=admit(region,field)?;
                    if nodes[id].0.admitted.is_some(){continue}
                    nodes[id].0.refusal=Some("receiver observation unresolved");
                },
                Err(e)=>{w.failed_acquisitions+=1;nodes[id].0.refusal=Some(e);}
            }
            if nodes.len()+2<=max_regions{
                if let Some([left,right])=split_receiver(region)?{
                    let first=nodes.len();nodes[id].1=Some([first,first+1]);
                    nodes.push((empty(left),None));nodes.push((empty(right),None));
                    pending.push(first+1);pending.push(first);w.receiver_splits+=1;
                }
            }
        }
        // Bottom-up coarsening of the *observation*, not an assertion
        // that rounded interval arithmetic produces equal field boxes.
        for id in (0..nodes.len()).rev(){
            if let Some([l,r])=nodes[id].1{
                let a=nodes[l].0;let b=nodes[r].0;
                if let (Some(x),Some(y),Some(af),Some(bf))=(a.admitted,b.admitted,a.field,b.field){
                    if x==y{
                        nodes[id].0.field=Some(hull_field(af,bf)?);
                        nodes[id].0.admitted=Some(x);nodes[id].0.refusal=None;
                        nodes[id].1=None;w.coarsened+=1;
                    }
                }
            }
        }
        let mut patches=Vec::new();let mut publish=vec![0usize];
        while let Some(id)=publish.pop(){
            if let Some([l,r])=nodes[id].1{publish.push(r);publish.push(l)}
            else{patches.push(nodes[id].0)}
        }
        let complete=patches.iter().all(|p|p.admitted.is_some());
        Ok(BoundedReceiverCut{patches,complete,source_generation:self.generation(),work:w})
    }
}
/// Align one coherent contribution to a supplied common phase
/// reference. This is forward rendering, not phase retrieval.
pub fn align_field(field:C,turns:I)->R<C>{field.mul(phase_turns(turns)?)}
/// Overlapping enclosures of the SAME pointwise field can intersect.
/// Additive source contributions must instead be summed coherently.
pub fn intersect_same_field(a:C,b:C)->R<C>{
    let meet=|x:I,y:I|->R<I>{
        let [l,h]=x.endpoints();let [m,n]=y.endpoints();
        if l.max(m)>h.min(n){return Err("contradictory common field enclosures")}
        I::new(l.max(m),h.min(n))
    };
    Ok(C{re:meet(a.re,b.re)?,im:meet(a.im,b.im)?})
}
use dashi_rtx::operator_chart::{Cie1931Observer,Cie1931Samples,EnergyInterval};
/// One additive physical field contribution, with its original bounded
/// source owner. All contributors use the same normalized receiver chart,
/// calibrated spectral bins and mode units. Phase turns map its field
/// into the common detector frame. Orthogonal/incoherent modes use
/// distinct mode IDs, not arbitrary phases.
pub struct SpectralFieldSource{
    bin:usize,mode:usize,phase:C,frontier:BoundedSparseFrontier,coarse:Option<(u64,C)>,
}
impl SpectralFieldSource{
    pub fn new(bin:usize,mode:usize,phase_turn_offset:I,frontier:BoundedSparseFrontier)->R<Self>{
        if bin>=Cie1931Samples::BINS{return Err("spectral field bin")}
        Ok(Self{bin,mode,phase:phase_turns(phase_turn_offset)?,frontier,coarse:None})
    }
}
#[derive(Clone,Copy,Debug)]
pub struct SpectralReceiverPatch{
    pub domain:[I;2],pub code:Option<[u8;3]>,pub unresolved:Option<&'static str>,
}
#[derive(Default,Debug)]
pub struct SpectralReceiverWork{
    pub regions:usize,pub receiver_splits:usize,pub coarsened:usize,
    pub field_attempts:usize,pub field_failures:usize,pub parent_enclosures:usize,
    pub observer_tests:usize,pub field_plan_hits:usize,pub support_visits:usize,
    pub retained_field_hits:usize,pub admission_cache_hits:usize,
    pub coarse_attempts:usize,pub coarse_hits:usize,pub coarse_failures:usize,
    pub coarse_summaries:usize,pub coarse_reserved:usize,
    pub refreshed_rows:usize,pub summaries:usize,pub support_reserved:usize,
    pub summaries_reserved:usize,
}
#[derive(Debug)]
pub struct SpectralReceiverReceipt{
    pub patches:Vec<SpectralReceiverPatch>,pub complete:bool,
    pub source_generations:Vec<u64>,pub diffuse_generation:u64,pub work:SpectralReceiverWork,
}
/// Concrete multispectral producer/consumer of the original bounded
/// receiver frontier and original CIE observer. Calibration, exposure,
/// common spatial/phase frames and spectral quadrature are explicit
/// caller premises. The diffuse term uses the same Q80 energy units
/// as the squared coherent amplitudes. No free dense reference image.
pub struct SpectralReceiver{
    sources:Vec<SpectralFieldSource>,observer:Cie1931Observer,
    diffuse:Vec<EnergyInterval>,mode_weights:Vec<u128>,diffuse_generation:u64,
    revision:u64,retained:BTreeMap<[[i128;2];2],RetainedSpectralRegion>,cache_slots:usize,
}
/// Independent bounded acquisition reservations for one mixed point.
/// The same physical receiver/phase chart and complete spectral
/// contribution ownership are explicit caller premises.
#[derive(Clone,Copy,Debug)]
pub struct MixedPointBudget{
    pub coarse_per_source:usize,pub coherent_fields:usize,
    pub support_per_field:usize,pub summaries_per_field:usize,
    pub diffuse_probes:usize,pub diffuse_splits:usize,pub nodes_per_probe:usize,
}
#[derive(Default,Debug)]
pub struct MixedPointWork{
    pub observer_tests:usize,pub coherent:SpectralReceiverWork,
    pub diffuse:super::bounded_material::SurfaceColourWork,
}
#[derive(Debug)]
pub struct MixedPointReceipt{
    pub code:Option<[u8;3]>,pub work:MixedPointWork,
    pub coherent_generations:Vec<u64>,pub diffuse_generations:Vec<u64>,
}

/// The common mixed observer owns admission, while each diffuse owner
/// owns physical acquisition. Point coordinates are interpreted only
/// by its adapter (legacy integer plane vs exact normalized Q40).
trait MixedDiffuseSource{
    fn bin(&self)->usize;
    fn density(&self,surface:usize,point:[i64;2])->R<I>;
    fn energy(&self,density:I)->R<EnergyInterval>;
    fn generation(&mut self)->u64;
    fn probe(&mut self,surface:usize,point:[i64;2],nodes:usize)
        ->R<(I,Option<usize>,super::bounded_material::SurfaceSectionWork,bool)>;
    fn split(&mut self,node:usize,nodes:usize)->R<super::bounded_material::SurfaceSectionWork>;
}
impl MixedDiffuseSource for super::bounded_material::SurfaceBand{
    fn bin(&self)->usize{Self::bin(self)}
    fn density(&self,surface:usize,point:[i64;2])->R<I>{self.observe_density(surface,point)}
    fn energy(&self,density:I)->R<EnergyInterval>{self.detector_energy_q80(density)}
    fn generation(&mut self)->u64{self.surface_mut().generation()}
    fn probe(&mut self,surface:usize,point:[i64;2],nodes:usize)
        ->R<(I,Option<usize>,super::bounded_material::SurfaceSectionWork,bool)>{
        let (z,h,w)=self.surface_mut().probe_hierarchical(surface,point,nodes,0)?;
        let more=w.hierarchy_open>0;Ok((z,h,w,more))
    }
    fn split(&mut self,node:usize,nodes:usize)->R<super::bounded_material::SurfaceSectionWork>{
        self.surface_mut().refine_virtual(node,nodes.min(7),0)
    }
}
impl MixedDiffuseSource for super::bounded_oriented::OrientedSurfaceBand{
    fn bin(&self)->usize{Self::bin(self)}
    fn density(&self,surface:usize,point:[i64;2])->R<I>{
        self.observe_density(surface,point.map(|x|I::exact(x as i128)))
    }
    fn energy(&self,density:I)->R<EnergyInterval>{self.detector_energy_q80(density)}
    fn generation(&mut self)->u64{super::bounded_oriented::OrientedSurfaceBand::generation(self)}
    fn probe(&mut self,surface:usize,point:[i64;2],nodes:usize)
        ->R<(I,Option<usize>,super::bounded_material::SurfaceSectionWork,bool)>{
        let (z,h,w,more)=self.scene_mut().probe_point(surface,point.map(|x|I::exact(x as i128)),nodes,0)?;
        // These count retained term work, not native pair-integral
        // evaluations. Root masses can already be resident.
        Ok((z,h,super::bounded_material::SurfaceSectionWork{
            hierarchy_nodes:w.acquired,hierarchy_splits:w.opened,
            cut_refreshed_terms:w.refreshed,blocker_tests:w.blocker_tests,
            dependency_rows:w.dependency_rows,
            ..Default::default()
        },more))
    }
    fn split(&mut self,node:usize,_nodes:usize)->R<super::bounded_material::SurfaceSectionWork>{
        self.scene_mut().refine(node)?;
        Ok(super::bounded_material::SurfaceSectionWork{local_splits:1,
            inherited_bounds:2,..Default::default()})
    }
}

struct RetainedSpectralRegion{
    fields:Vec<Option<(u64,C)>>,code:Option<(u64,[u8;3])>,
}
impl SpectralReceiver{
    pub fn new(sources:Vec<SpectralFieldSource>,observer:Cie1931Observer,
        diffuse:Vec<EnergyInterval>,mode_weights:Vec<u128>)->R<Self>{
        Self::with_cache_limit(sources,observer,diffuse,mode_weights,1_000_000)
    }
    /// Limit counts retained receiver/source slots, independently of
    /// each original frontier's physical support and moment cache.
    pub fn with_cache_limit(sources:Vec<SpectralFieldSource>,observer:Cie1931Observer,
        diffuse:Vec<EnergyInterval>,mode_weights:Vec<u128>,cache_slots:usize)->R<Self>{
        if cache_slots>1_000_000||sources.len()>4096||diffuse.len()!=Cie1931Samples::BINS||
            mode_weights.len()>1_000_000||sources.iter().any(|s|s.mode>=mode_weights.len()){
            return Err("spectral receiver domain")
        }
        if let Some(first)=sources.first(){
            if sources.iter().any(|s|s.frontier.view_center!=first.frontier.view_center||
                s.frontier.view_half!=first.frontier.view_half){
                return Err("spectral receiver incompatible spatial charts")
            }
        }
        Ok(Self{sources,observer,diffuse,mode_weights,diffuse_generation:0,
            revision:0,retained:BTreeMap::new(),cache_slots})
    }
    pub fn edit_source_texel(&mut self,source:usize,x:u32,y:u32,value:Complex)->R<DirectionalEditWork>{
        let revision=self.revision.checked_add(1).ok_or("spectral receiver revision")?;
        let edit=self.sources.get_mut(source).ok_or("spectral source index")?.frontier.edit_texel(x,y,value)?;
        if edit.source_nodes>0{self.revision=revision}
        Ok(edit)
    }
    pub fn clear_admission_cache(&mut self){self.retained.clear();}
    pub fn retained_regions(&self)->usize{self.retained.len()}
    fn retain_region(&mut self,key:[[i128;2];2],fields:&[Option<C>],
        generations:&[u64],code:Option<[u8;3]>){
        if !self.retained.contains_key(&key)&&
            self.retained.len()>=self.cache_slots/self.sources.len().max(1){return}
        let fields=fields.iter().zip(generations).map(|(f,&g)|f.map(|z|(g,z))).collect();
        self.retained.insert(key,RetainedSpectralRegion{fields,code:code.map(|c|(self.revision,c))});
    }
    pub fn replace_diffuse(&mut self,diffuse:Vec<EnergyInterval>)->R<()>{
        if diffuse.len()!=Cie1931Samples::BINS{return Err("spectral diffuse extent")}
        if diffuse==self.diffuse{return Ok(())}
        let generation=self.diffuse_generation.checked_add(1).ok_or("spectral diffuse generation")?;
        let revision=self.revision.checked_add(1).ok_or("spectral receiver revision")?;
        self.diffuse=diffuse;self.diffuse_generation=generation;self.revision=revision;Ok(())
    }
    /// One physical observation of persistent diffuse surface sections,
    /// acquired coherent source fields, and optional fixed coherent
    /// endpoint receipts (e.g. compressed specular/Jones path outputs).
    /// Base diffuse energy in this owner is additional background, NOT
    /// a duplicate of the supplied bands. All gains and mode weights
    /// use common calibrated detector units; same mode IDs interfere.
    /// The caller binds the hitscan position to the normalized coherent
    /// receiver chart. No implicit spatial/frame/spectral registration.
    /// Mixed codes are NEVER stored as this owner's standard diffuse
    /// admissions. Only its generation-checked coherent bounds persist.
    pub fn acquire_mixed_point(&mut self,
        bands:&mut [super::bounded_material::SurfaceBand],plane:usize,point:[i64;2],
        uv:[I;2],fixed:&[BoundedEndpoint],budget:MixedPointBudget)->R<MixedPointReceipt>{
        self.acquire_mixed_point_impl(bands,plane,point,uv,fixed,budget)
    }
    /// Same mixed admission, now consuming a complete oriented scene.
    /// The physical patch point is exact normalized [0,1]^2; uv is
    /// still the explicitly registered coherent receiver coordinate.
    pub fn acquire_oriented_mixed_point(&mut self,
        bands:&mut [super::bounded_oriented::OrientedSurfaceBand],surface:usize,point:[I;2],
        uv:[I;2],fixed:&[BoundedEndpoint],budget:MixedPointBudget)->R<MixedPointReceipt>{
        if point.iter().any(|x|{let [l,h]=x.endpoints();l!=h||l<0||h>SCALE}){
            return Err("oriented mixed point domain")
        }
        let point=point.map(|x|x.endpoints()[0] as i64);
        self.acquire_mixed_point_impl(bands,surface,point,uv,fixed,budget)
    }
    fn acquire_mixed_point_impl<B:MixedDiffuseSource>(&mut self,
        bands:&mut [B],plane:usize,point:[i64;2],
        uv:[I;2],fixed:&[BoundedEndpoint],budget:MixedPointBudget)->R<MixedPointReceipt>{
        if bands.len()>4096||fixed.len().checked_add(self.sources.len()).filter(|&n|n<=1_000_000).is_none()||
            fixed.iter().any(|f|f.bin>=Cie1931Samples::BINS||f.mode>=self.mode_weights.len())||
            budget.coarse_per_source>16_000_000||budget.coherent_fields>4096||
            budget.support_per_field==0||budget.support_per_field>1_000_000||
            budget.summaries_per_field>16_000_000||budget.diffuse_probes>4096||
            budget.diffuse_splits>64||budget.nodes_per_probe==0||budget.nodes_per_probe>8191||
            uv.iter().any(|v|{let [l,h]=v.endpoints();l!=h||l< -SCALE||h>SCALE}){
            return Err("mixed point domain or budget")
        }
        self.sources.len().checked_mul(budget.coarse_per_source).ok_or("mixed coarse budget")?;
        budget.coherent_fields.checked_mul(budget.support_per_field).ok_or("mixed support budget")?;
        budget.coherent_fields.checked_mul(budget.summaries_per_field).ok_or("mixed summary budget")?;
        let key=uv.map(I::endpoints);
        let generations:Vec<u64>=self.sources.iter().map(|s|s.frontier.generation()).collect();
        let mut work=MixedPointWork::default();
        let mut fields=vec![None::<C>;self.sources.len()];
        let mut diffuse=bands.iter().map(|b|b.density(plane,point)).collect::<R<Vec<_>>>()?;
        let standard_code=self.retained.get(&key).and_then(|r|r.code)
            .filter(|(revision,_)|*revision==self.revision).map(|(_,code)|code);
        if let Some(old)=self.retained.get(&key){
            for (i,f) in old.fields.iter().enumerate(){
                if let Some((g,z))=*f{if g==generations[i]{
                    fields[i]=Some(z);work.coherent.retained_field_hits+=1;
                }}
            }
        }
        for (i,s) in self.sources.iter_mut().enumerate(){
            if fields[i].is_some(){continue}
            if let Some((g,z))=s.coarse{if g==generations[i]{
                fields[i]=Some(z);work.coherent.coarse_hits+=1;continue
            }}
            work.coherent.coarse_attempts+=1;work.coherent.coarse_reserved+=budget.coarse_per_source;
            match s.frontier.coarse_field_bound(budget.coarse_per_source){
                Ok((z,w))=>{
                    work.coherent.coarse_summaries+=w.summaries;
                    fields[i]=Some(z);s.coarse=Some((generations[i],z));
                },
                Err(_)=>work.coherent.coarse_failures+=1,
            }
        }
        let mut tried=vec![false;self.sources.len()];
        let mut probed=vec![false;bands.len()];
        let mut hints=vec![None;bands.len()];
        let mut node_budgets=vec![1usize;bands.len()];
        let mut prefer_coherent=true;
        let code=loop{
            let mut energy=self.diffuse.clone();
            let mut diffuse_scores=Vec::with_capacity(bands.len());
            for (band,&z) in bands.iter().zip(&diffuse){
                let e=band.energy(z)?;
                let (l,h)=e.endpoints();diffuse_scores.push(h-l);
                energy[band.bin()]=energy[band.bin()].add(e)?;
            }
            let missing=fields.iter().any(Option::is_none);
            if !missing{
                let mut endpoints=fixed.to_vec();
                for (s,f) in self.sources.iter().zip(&fields){
                    endpoints.push(CertifiedDelayPlan::endpoint(s.bin,s.mode,f.expect("complete mixed field"))?);
                }
                work.observer_tests+=1;
                if let Some(code)=self.observer.admit_d65_srgb(&energy,&self.mode_weights,&endpoints,
                    CertifiedDelayPlan::ENERGY_DEN)?{break Some(code)}
            }
            let coherent_choice=if work.coherent.field_attempts<budget.coherent_fields{
                (0..fields.len()).filter(|&i|!tried[i]&&(!missing||fields[i].is_none())).max_by_key(|&i|{
                    match fields[i]{
                        None=>(true,u128::MAX),
                        Some(z)=>{
                            let [l,h]=z.re.endpoints();let [m,n]=z.im.endpoints();
                            (false,h.abs_diff(l).saturating_add(n.abs_diff(m))
                                .saturating_mul(self.mode_weights[self.sources[i].mode]))
                        }
                    }
                })
            }else{None};
            // Missing coherent contributions must be acquired before any
            // admission is possible. Otherwise alternate independent
            // refinement owners; score only within each physical kind.
            let probe=if work.diffuse.probes<budget.diffuse_probes{
                (0..bands.len()).filter(|&i|!probed[i]).max_by_key(|&i|diffuse_scores[i])
            }else{None};
            let split=if work.diffuse.splits<budget.diffuse_splits{
                (0..bands.len()).filter(|&i|hints[i].is_some()).max_by_key(|&i|diffuse_scores[i])
            }else{None};
            if missing&&coherent_choice.is_none(){break None}
            if let Some(i)=coherent_choice.filter(|_|missing||prefer_coherent||probe.is_none()&&split.is_none()){
                tried[i]=true;prefer_coherent=false;
                work.coherent.field_attempts+=1;work.coherent.support_reserved+=budget.support_per_field;
                work.coherent.summaries_reserved+=budget.summaries_per_field;
                let s=&mut self.sources[i];
                match s.frontier.observe_region(uv,budget.support_per_field,budget.summaries_per_field){
                    Ok((z,w))=>{
                        work.coherent.field_plan_hits+=w.plan_hits;work.coherent.support_visits+=w.support_visits;
                        work.coherent.refreshed_rows+=w.refreshed_rows;work.coherent.summaries+=w.summaries;
                        let aligned=z.mul(s.phase)?;
                        fields[i]=Some(match fields[i]{Some(old)=>intersect_same_field(old,aligned)?,None=>aligned});
                    },
                    Err(_)=>work.coherent.field_failures+=1,
                }
                continue
            }
            if let Some(i)=probe{
                let nodes=node_budgets[i].min(budget.nodes_per_probe);
                let (z,hint,w,more)=bands[i].probe(plane,point,nodes)?;
                let [l,h]=diffuse[i].endpoints();let [m,n]=z.endpoints();
                diffuse[i]=I::new(l.max(m),h.min(n))?;hints[i]=hint;
                probed[i]=!more||nodes>=budget.nodes_per_probe;
                node_budgets[i]=(2*nodes+1).min(budget.nodes_per_probe);
                work.diffuse.probes+=1;work.diffuse.record(w);prefer_coherent=true;continue
            }
            if let Some(i)=split{
                let j=hints[i].take().expect("mixed surface split");
                let w=bands[i].split(j,budget.nodes_per_probe)?;
                let z=bands[i].density(plane,point)?;
                let [l,h]=diffuse[i].endpoints();let [m,n]=z.endpoints();
                diffuse[i]=I::new(l.max(m),h.min(n))?;
                probed[i]=false;node_budgets[i]=1;
                work.diffuse.splits+=1;work.diffuse.record(w);prefer_coherent=true;continue
            }
            break None
        };
        self.retain_region(key,&fields,&generations,standard_code);
        Ok(MixedPointReceipt{code,work,coherent_generations:generations,
            diffuse_generations:bands.iter_mut().map(|b|b.generation()).collect()})
    }
    fn admit_fields(&self,fields:&[Option<C>])->R<Option<[u8;3]>>{
        // Missing contributions are never interpreted as zero.
        if fields.iter().any(Option::is_none){return Ok(None)}
        let endpoints=self.sources.iter().zip(fields).map(|(s,f)|
            CertifiedDelayPlan::endpoint(s.bin,s.mode,f.expect("complete field")))
            .collect::<R<Vec<_>>>()?;
        self.observer.admit_d65_srgb(&self.diffuse,&self.mode_weights,&endpoints,
            CertifiedDelayPlan::ENERGY_DEN)
    }
    /// Coarse-first selective field refinement. A valid parent box is a
    /// sound prior for every child in the SAME immutable query revision.
    /// Try the actual observer before reacquiring fields; refine missing
    /// fields first, then an inexpensive uncertainty proxy. After each
    /// refresh test the terminal code and stop if sufficient. All unused
    /// fields retain their enclosing parent priors. No stale priors cross
    /// an edit: per-source generation checks retain only unchanged
    /// fields, while complete colour stamps require the whole scene revision.
    pub fn acquire(&mut self,domain:[I;2],max_regions:usize,fields_per_region:usize,
        support_per_field:usize,summaries_per_field:usize)->R<SpectralReceiverReceipt>{
        self.acquire_impl(domain,max_regions,fields_per_region,support_per_field,summaries_per_field,None)
    }
    /// Start with source-wide physical envelopes, acquired from immutable
    /// grammar mass rather than the full directional fields. Missing
    /// priors remain unresolved. A strict terminal colour test may stop
    /// with no directional acquisition at all.
    pub fn acquire_with_coarse_priors(&mut self,domain:[I;2],max_regions:usize,fields_per_region:usize,
        support_per_field:usize,summaries_per_field:usize,coarse_per_source:usize)->R<SpectralReceiverReceipt>{
        self.acquire_impl(domain,max_regions,fields_per_region,support_per_field,summaries_per_field,
            Some(coarse_per_source))
    }
    fn acquire_impl(&mut self,domain:[I;2],max_regions:usize,fields_per_region:usize,
        support_per_field:usize,summaries_per_field:usize,coarse_per_source:Option<usize>)
        ->R<SpectralReceiverReceipt>{
        if coarse_per_source.is_some_and(|n|n>16_000_000)||
            max_regions==0||max_regions>1_000_000||fields_per_region>4096||
            support_per_field==0||support_per_field>1_000_000||
            summaries_per_field>16_000_000||
            max_regions.checked_mul(self.sources.len().max(1)).filter(|&n|n<=1_000_000).is_none()||
            domain.iter().any(|x|x.endpoints()[0]< -SCALE||x.endpoints()[1]>SCALE){
            return Err("spectral receiver budget or domain")
        }
        let cap=max_regions.checked_mul(fields_per_region.min(self.sources.len()))
            .ok_or("spectral field budget")?;
        cap.checked_mul(support_per_field).ok_or("spectral support budget")?;
        cap.checked_mul(summaries_per_field).ok_or("spectral summary budget")?;
        let empty=|domain|SpectralReceiverPatch{domain,code:None,unresolved:None};
        let mut nodes=vec![(empty(domain),None::<[usize;2]>)];
        let mut w=SpectralReceiverWork::default();
        let generations:Vec<u64>=self.sources.iter().map(|s|s.frontier.generation()).collect();
        let mut initial=vec![None::<C>;self.sources.len()];
        if let Some(budget)=coarse_per_source{
            self.sources.len().checked_mul(budget).ok_or("spectral coarse budget")?;
            let root=self.retained.get(&domain.map(I::endpoints));
            let admitted=root.and_then(|r|r.code).is_some_and(|(g,_)|g==self.revision);
            if !admitted{
                for (i,s) in self.sources.iter_mut().enumerate(){
                    let generation=generations[i];
                    // Current retained exact-domain enclosures are already
                    // valid, so do not reacquire their coarse source prior.
                    if root.and_then(|r|r.fields[i]).is_some_and(|(g,_)|g==generation){continue}
                    if let Some((g,z))=s.coarse{
                        if g==generation{initial[i]=Some(z);w.coarse_hits+=1;continue}
                    }
                    w.coarse_attempts+=1;w.coarse_reserved+=budget;
                    match s.frontier.coarse_field_bound(budget){
                        Ok((field,work))=>{
                            w.coarse_summaries+=work.summaries;
                            initial[i]=Some(field);s.coarse=Some((generation,field));
                        },
                        Err(_)=>w.coarse_failures+=1,
                    }
                }
            }
        }
        let mut pending=vec![(0usize,initial)];
        while let Some((id,mut fields))=pending.pop(){
            let region=nodes[id].0.domain;w.regions+=1;
            let key=region.map(I::endpoints);
            w.parent_enclosures+=fields.iter().filter(|v|v.is_some()).count();
            if let Some(retained)=self.retained.get(&key){
                if let Some((revision,code))=retained.code{
                    if revision==self.revision{
                        nodes[id].0.code=Some(code);w.admission_cache_hits+=1;continue
                    }
                }
                for (i,f) in retained.fields.iter().enumerate(){
                    if let Some((g,z))=*f{
                        if g==generations[i]{
                            fields[i]=Some(match fields[i]{
                                Some(old)=>intersect_same_field(old,z)?,
                                None=>z,
                            });
                            w.retained_field_hits+=1;
                        }
                    }
                }
            }
            w.observer_tests+=1;
            let mut code=self.admit_fields(&fields)?;
            if code.is_none(){
                let mut order:Vec<usize>=(0..fields.len()).collect();
                // This is only an ordering heuristic. All admission uses
                // the actual complete CIE field enclosure.
                let score=|i:usize|match fields[i]{
                    None=>(true,u128::MAX),
                    Some(z)=>{
                        let [l,h]=z.re.endpoints();let [m,n]=z.im.endpoints();
                        let width=h.abs_diff(l).saturating_add(n.abs_diff(m));
                        let weight=self.mode_weights[self.sources[i].mode];
                        (false,width.saturating_mul(weight))
                    }
                };
                order.sort_by_key(|&i|std::cmp::Reverse(score(i)));
                for i in order.into_iter().take(fields_per_region){
                    w.field_attempts+=1;w.support_reserved+=support_per_field;
                    w.summaries_reserved+=summaries_per_field;
                    let s=&mut self.sources[i];
                    match s.frontier.observe_region(region,support_per_field,summaries_per_field){
                        Ok((field,work))=>{
                            w.field_plan_hits+=work.plan_hits;w.support_visits+=work.support_visits;
                            w.refreshed_rows+=work.refreshed_rows;w.summaries+=work.summaries;
                            let aligned=field.mul(s.phase)?;
                            fields[i]=Some(match fields[i]{
                                Some(old)=>intersect_same_field(old,aligned)?,
                                None=>aligned,
                            });
                        },
                        Err(_)=>{w.field_failures+=1;continue},
                    }
                    w.observer_tests+=1;code=self.admit_fields(&fields)?;
                    if code.is_some(){break}
                }
            }
            nodes[id].0.code=code;
            self.retain_region(key,&fields,&generations,code);
            if code.is_some(){continue}
            nodes[id].0.unresolved=Some("spectral observation unresolved");
            if nodes.len()+2<=max_regions{
                if let Some([left,right])=split_receiver(region)?{
                    let first=nodes.len();nodes[id].1=Some([first,first+1]);
                    nodes.push((empty(left),None));nodes.push((empty(right),None));
                    pending.push((first+1,fields.clone()));pending.push((first,fields));
                    w.receiver_splits+=1;
                }
            }
        }
        for id in (0..nodes.len()).rev(){
            if let Some([l,r])=nodes[id].1{
                if let (Some(x),Some(y))=(nodes[l].0.code,nodes[r].0.code){
                    if x==y{nodes[id].0.code=Some(x);nodes[id].0.unresolved=None;
                        nodes[id].1=None;w.coarsened+=1;
                        let key=nodes[id].0.domain.map(I::endpoints);
                        if let Some(parent)=self.retained.get_mut(&key){
                            parent.code=Some((self.revision,x));
                        }
                    }
                }
            }
        }
        let mut patches=Vec::new();let mut todo=vec![0usize];
        while let Some(id)=todo.pop(){
            if let Some([l,r])=nodes[id].1{todo.push(r);todo.push(l)}
            else{patches.push(nodes[id].0)}
        }
        let complete=patches.iter().all(|p|p.code.is_some());
        Ok(SpectralReceiverReceipt{patches,complete,
            source_generations:generations,
            diffuse_generation:self.diffuse_generation,work:w})
    }
}
#[cfg(test)]
mod sparse_tests{
    use super::*;
    use dashi_rtx::angular_spectrum::{DirectionalView,WaveSection};
    #[test]fn mixed_surface_and_coherent_observation_uses_original_energy_owner(){
        use dashi_rtx::operator_chart::{CieSupport,EnergyInterval};
        use dashi_rtx::region_transfer::Rect;
        use super::super::bounded_material::{SurfaceSection,SurfaceSectionResident,SurfaceBand};
        let p=Rect{lo:[0,0],hi:[8,8]};
        let a=SurfaceSection{plane:0,rect:p,emission:zero(),reflectance:zero()};
        let b=SurfaceSection{plane:1,..a};
        let (s,_)=SurfaceSectionResident::new(a,b,16,vec![],0,1,100).unwrap();
        let mut bands=[SurfaceBand::new(140,one(),s).unwrap()];
        let table=Cie1931Samples::bundled().unwrap();
        let observer=table.compile(CieSupport::PointSamples,&[]).unwrap();
        let mut receiver=SpectralReceiver::new(vec![],observer,
            vec![EnergyInterval::exact(0);Cie1931Samples::BINS],vec![1]).unwrap();
        let budget=MixedPointBudget{coarse_per_source:0,coherent_fields:0,support_per_field:1,
            summaries_per_field:0,diffuse_probes:0,diffuse_splits:0,nodes_per_probe:1};
        let positive=CertifiedDelayPlan::endpoint(140,0,real(one())).unwrap();
        let negative=CertifiedDelayPlan::endpoint(140,0,real(one().neg().unwrap())).unwrap();
        let result=receiver.acquire_mixed_point(&mut bands,1,[2,2],[zero();2],
            &[positive,negative],budget).unwrap();
        assert_eq!(result.code,Some([0;3]));assert_eq!(result.work.observer_tests,1);
        assert_eq!(result.work.diffuse.probes,0);
        let old=receiver.acquire([zero();2],1,0,1,0).unwrap();
        assert_eq!(old.patches[0].code,Some([0;3]));
        let result=receiver.acquire_mixed_point(&mut bands,1,[2,2],[zero();2],
            &[positive],budget).unwrap();
        assert_ne!(result.code,Some([0;3]));
        // No mixed terminal code contaminates the standard observation.
        assert_eq!(receiver.acquire([zero();2],1,0,1,0).unwrap().patches[0].code,Some([0;3]));
    }
    #[test]fn oriented_mixed_admission_reuses_original_energy_owner(){
        use dashi_rtx::operator_chart::{CieSupport,EnergyInterval};
        use super::super::bounded_oriented::{OrientedPatch,OrientedSurface,OrientedSceneResident,OrientedSurfaceBand};
        let a=OrientedPatch::new([0,0,0],[4,0,0],[0,4,0]).unwrap();
        let b=OrientedPatch::new([10,0,2],[0,0,4],[0,4,0]).unwrap();
        let c=OrientedPatch::new([0,4,10],[4,0,0],[0,-4,0]).unwrap();
        let surfaces=[a,b,c].into_iter().map(|patch|OrientedSurface{
            patch,emission:zero(),reflectance:I::ratio(1,4).unwrap()}).collect();
        let mut scene=OrientedSceneResident::new(surfaces,vec![],3,64,128).unwrap();
        let (rows,work)=scene.advance(3,2,0).unwrap();
        assert_eq!(rows,3);assert_eq!(work.acquired,6);
        let (_,work)=scene.advance(3,0,0).unwrap();assert_eq!(work.acquired,0);
        let mut bands=[OrientedSurfaceBand::new(140,one(),scene).unwrap()];
        let observer=Cie1931Samples::bundled().unwrap().compile(CieSupport::PointSamples,&[]).unwrap();
        let mut receiver=SpectralReceiver::new(vec![],observer,
            vec![EnergyInterval::exact(0);Cie1931Samples::BINS],vec![1]).unwrap();
        let budget=MixedPointBudget{coarse_per_source:0,coherent_fields:0,support_per_field:1,
            summaries_per_field:0,diffuse_probes:0,diffuse_splits:0,nodes_per_probe:1};
        let positive=CertifiedDelayPlan::endpoint(140,0,real(one())).unwrap();
        let negative=CertifiedDelayPlan::endpoint(140,0,real(one().neg().unwrap())).unwrap();
        let point=[I::ratio(1,2).unwrap();2];
        let result=receiver.acquire_oriented_mixed_point(&mut bands,0,point,[zero();2],
            &[positive,negative],budget).unwrap();
        assert_eq!(result.code,Some([0;3]));assert_eq!(result.work.observer_tests,1);
        assert_eq!(result.work.diffuse.probes,0);
        assert_ne!(receiver.acquire_oriented_mixed_point(&mut bands,0,point,[zero();2],
            &[positive],budget).unwrap().code,Some([0;3]));
        assert_eq!(receiver.acquire([zero();2],1,0,1,0).unwrap().patches[0].code,Some([0;3]));
    }
    #[test]fn concrete_spectral_receiver_and_phase_sections(){
        use dashi_rtx::operator_chart::CieSupport;
        let make=||{
            let source=MomentSource::new_grammar(&[WaveSection::Uniform(Complex{re:0.,im:0.})],0,0).unwrap();
            let v=DirectionalView{center:[0.,0.],half:[0.01;2],gap:1.,wavelength:0.2,tolerance:0.001};
            BoundedSparseFrontier::from_source(source,[0.;2],[0.01;2],v,zero(),100).unwrap()
        };
        let table=Cie1931Samples::bundled().unwrap();
        let observer=table.compile(CieSupport::PointSamples,&[]).unwrap();
        let mut scene=SpectralReceiver::new(vec![
            SpectralFieldSource::new(140,0,zero(),make()).unwrap(),
            SpectralFieldSource::new(141,0,zero(),make()).unwrap()],
            observer,vec![EnergyInterval::exact(0);Cie1931Samples::BINS],vec![1]).unwrap();
        let root=[I::new(-SCALE/4,SCALE/4).unwrap(),zero()];
        let partial=scene.acquire(root,1,1,100,100).unwrap();
        assert!(!partial.complete);assert!(partial.patches[0].code.is_none());
        let full=scene.acquire(root,1,1,100,100).unwrap();
        assert!(full.complete);assert_eq!(full.patches[0].code,Some([0;3]));
        assert_eq!(full.work.retained_field_hits,1);assert_eq!(full.work.field_attempts,1);
        let repeat=scene.acquire(root,1,0,1,0).unwrap();
        assert!(repeat.complete);assert_eq!(repeat.work.admission_cache_hits,1);
        assert_eq!(repeat.work.observer_tests,0);assert_eq!(repeat.work.field_attempts,0);
        assert_eq!(repeat.work.support_visits,0);assert_eq!(repeat.work.summaries,0);
        scene.edit_source_texel(0,0,0,Complex{re:0.001,im:0.}).unwrap();
        let changed=scene.acquire(root,1,1,100,100).unwrap();
        assert!(changed.complete);assert_eq!(changed.work.retained_field_hits,1);
        assert_eq!(changed.work.field_attempts,1);assert_eq!(changed.work.admission_cache_hits,0);
        let mut diffuse=vec![EnergyInterval::exact(0);Cie1931Samples::BINS];
        diffuse[140]=EnergyInterval::exact(1);
        scene.replace_diffuse(diffuse).unwrap();
        let changed=scene.acquire(root,1,0,1,0).unwrap();
        assert!(changed.complete);assert_eq!(changed.work.retained_field_hits,2);
        assert_eq!(changed.work.field_attempts,0);assert_eq!(changed.work.admission_cache_hits,0);
        // A dark scene can be admitted from source-wide mass alone,
        // without directional charts or a previous colour receipt.
        scene.edit_source_texel(0,0,0,Complex{re:0.,im:0.}).unwrap();
        scene.clear_admission_cache();
        let prior=scene.acquire_with_coarse_priors(root,1,0,1,0,100).unwrap();
        assert!(prior.complete);assert_eq!(prior.patches[0].code,Some([0;3]));
        assert_eq!(prior.work.coarse_attempts,2);assert_eq!(prior.work.field_attempts,0);
        assert_eq!(prior.work.support_visits,0);
        let v=real(one());let flipped=align_field(v,I::ratio(1,2).unwrap()).unwrap();
        assert!(flipped.re.endpoints()[0]<=-SCALE&&flipped.re.endpoints()[1]>=-SCALE);
        let wide=C{re:I::new(-SCALE,SCALE).unwrap(),im:zero()};
        assert_eq!(intersect_same_field(wide,v).unwrap(),v);
        assert!(intersect_same_field(v,flipped).is_err());
    }
    #[test]fn adaptive_receiver_cover_and_observation_coarsening(){
        let source=MomentSource::new_grammar(&[WaveSection::Uniform(Complex{re:1.,im:0.})],0,1).unwrap();
        let view=DirectionalView{center:[0.1,-0.2],half:[0.01;2],gap:1.,wavelength:0.2,tolerance:0.0001};
        let mut b=BoundedSparseFrontier::from_source(source,[0.;2],[0.01;2],view,zero(),1000).unwrap();
        let root=[I::new(-SCALE/4,SCALE/4).unwrap(),zero()];
        // Deliberately conservative constant observation: the value
        // is 7 everywhere, but this policy only admits small domains.
        let classify=|uv:[I;2],_:C|->R<Option<u8>>{
            let [l,h]=uv[0].endpoints();Ok(if h-l<=SCALE/4{Some(7)}else{None})
        };
        let a=b.acquire_receiver_cut(root,1,1000,1000,classify).unwrap();
        assert!(!a.complete);assert_eq!(a.patches.len(),1);assert!(a.patches[0].refusal.is_some());
        let a=b.acquire_receiver_cut(root,3,1000,1000,classify).unwrap();
        assert!(a.complete);assert_eq!(a.patches.len(),1);assert_eq!(a.patches[0].admitted,Some(7));
        assert_eq!(a.patches[0].domain,root);
        assert_eq!(a.work.receiver_splits,1);assert_eq!(a.work.coarsened,1);
        let a=b.acquire_receiver_cut(root,3,1,0,classify).unwrap();
        assert!(a.complete);assert_eq!(a.work.cached_demands,3);
        assert_eq!(a.work.support_visits,0);assert_eq!(a.work.summaries,0);
        // Re-evaluate a different observer rather than reuse its old code.
        let a=b.acquire_receiver_cut(root,3,1,0,|_,_|Ok(Some(9u8))).unwrap();
        assert_eq!(a.patches[0].admitted,Some(9));
        let edit=b.edit_texel(0,0,Complex{re:2.,im:0.}).unwrap();assert_eq!(edit.affected_rows,3);
        let a=b.acquire_receiver_cut(root,3,1,1000,classify).unwrap();
        assert!(a.complete);assert_eq!(a.work.refreshed_rows,3);
    }
    #[test]fn multiple_receiver_plans_share_inverse_incidence(){
        let source=MomentSource::new_grammar(&[WaveSection::Uniform(Complex{re:1.,im:0.})],0,2).unwrap();
        let view=DirectionalView{center:[0.1,-0.2],half:[0.01;2],gap:1.,wavelength:0.2,tolerance:0.0001};
        let mut b=BoundedSparseFrontier::from_source(source,[0.;2],[0.01;2],view,zero(),1000).unwrap();
        let left=[I::new(-SCALE/4,0).unwrap(),zero()];
        let right=[I::new(0,SCALE/4).unwrap(),zero()];
        b.observe_region(left,1000,1000).unwrap();
        b.observe_region(right,1000,1000).unwrap();
        assert_eq!(b.retained_demands(),2);
        assert_eq!(b.observe_region(left,1,0).unwrap().1.plan_hits,1);
        assert_eq!(b.observe_region(right,1,0).unwrap().1.plan_hits,1);
        let e=b.edit_texel(0,0,Complex{re:2.,im:0.}).unwrap();
        assert_eq!(e.affected_rows,2);assert_eq!(e.ancestor_lookups,3);
        let (l,w)=b.observe_region(left,1,1000).unwrap();assert_eq!(w.refreshed_rows,1);
        let (r,w)=b.observe_region(right,1,1000).unwrap();assert_eq!(w.refreshed_rows,1);
        assert!(b.release_region(left));assert!(!b.release_region(left));
        assert_eq!(b.retained_demands(),1);
        b.clear_cache();assert_eq!(b.retained_support_rows(),0);
        assert_eq!(b.observe_region(left,1000,1000).unwrap().0,l);
        assert_eq!(b.observe_region(right,1000,1000).unwrap().0,r);
    }
    #[test]fn uniform_receiver_box_and_revision_local_replay(){
        let source=MomentSource::new_grammar(&[WaveSection::Uniform(Complex{re:1.,im:0.})],0,1).unwrap();
        let view=DirectionalView{center:[0.1,-0.2],half:[0.01;2],gap:1.,wavelength:0.2,tolerance:0.0001};
        let mut b=BoundedSparseFrontier::from_source(source,[0.;2],[0.01;2],view,zero(),1000).unwrap();
        let domain=[I::new(-SCALE/4,SCALE/4).unwrap(),I::new(-SCALE/8,SCALE/8).unwrap()];
        let (region,_)=b.observe_region(domain,1000,1000).unwrap();
        let (again,w)=b.observe_region(domain,1,0).unwrap();
        assert_eq!(region,again);assert_eq!(w.plan_hits,1);assert_eq!(w.support_visits,0);
        let edit=b.edit_texel(0,0,Complex{re:2.,im:0.}).unwrap();assert_eq!(edit.affected_rows,1);
        let (changed,w)=b.observe_region(domain,1,1000).unwrap();assert_eq!(w.refreshed_rows,1);
        b.clear_cache();assert_eq!(b.observe_region(domain,1000,1000).unwrap().0,changed);
        // Independent finite RS reference at the corners and centre.
        for u in [-0.25,0.,0.25]{for v in [-0.125,0.,0.125]{
            let mut re=0.;let mut im=0.;let k=std::f64::consts::TAU/view.wavelength;
            for y in 0..3{for x in 0..3{
                let dx=view.center[0]+view.half[0]*u-0.01*((2.*x as f64+1.)/3.-1.);
                let dy=view.center[1]+view.half[1]*v-0.01*((2.*y as f64+1.)/3.-1.);
                let r=dx.hypot(dy).hypot(view.gap);let phase=k*r;
                let value=if x==0&&y==0{2.}else{1.};
                let a=value*view.gap/(std::f64::consts::TAU*r*r*r)*0.0004/9.;
                re+=a*(phase.cos()+phase*phase.sin());im+=a*(phase.sin()-phase*phase.cos());
            }}
            for (q,z) in [(changed.re,re),(changed.im,im)]{
                let [l,h]=q.endpoints();assert!(l as f64/SCALE as f64-1e-10<=z);
                assert!(z<=h as f64/SCALE as f64+1e-10);
            }
        }}
        assert!(b.observe_region([I::new(0,SCALE+1).unwrap(),zero()],1000,1000).is_err());
    }
    #[test]fn bounded_producer_without_float_cut(){
        let source=MomentSource::new_grammar(&[WaveSection::Uniform(Complex{re:1.,im:0.})],0,3).unwrap();
        assert_eq!(source.work().summaries,0);
        let view=DirectionalView{center:[0.1,-0.2],half:[0.1;2],gap:1.,wavelength:0.02,tolerance:0.0001};
        let mut b=BoundedSparseFrontier::from_source(source,[0.;2],[0.2;2],view,zero(),10000).unwrap();
        let uv=[0.25,-0.5];
        assert!(b.observe_with_budgets(uv,1,10000).is_err());
        assert!(b.observe_with_budgets([1.01,0.],10000,10000).is_err());
        let (field,w)=b.observe_with_budgets(uv,10000,10000).unwrap();
        assert!(w.source_splits>0);assert_eq!(w.cells,1+8*w.source_splits);
        assert_eq!(w.support_visits,1+9*w.source_splits);
        let mut re=0.;let mut im=0.;let k=std::f64::consts::TAU/view.wavelength;
        for y in 0..27{for x in 0..27{
            let dx=view.center[0]+view.half[0]*uv[0]-0.2*((2.*x as f64+1.)/27.-1.);
            let dy=view.center[1]+view.half[1]*uv[1]-0.2*((2.*y as f64+1.)/27.-1.);
            let r=dx.hypot(dy).hypot(view.gap);let phase=k*r;
            let a=view.gap/(std::f64::consts::TAU*r*r*r)*0.16/729.;
            re+=a*(phase.cos()+phase*phase.sin());im+=a*(phase.sin()-phase*phase.cos());
        }}
        for (v,reference) in [(field.re,re),(field.im,im)]{
            let [l,h]=v.endpoints();assert!(l as f64/SCALE as f64-1e-10<=reference);
            assert!(reference<=h as f64/SCALE as f64+1e-10);
        }
        let (again,w)=b.observe_with_budgets(uv,10000,0).unwrap();
        assert_eq!(again,field);assert_eq!(w.summaries,0);
        assert_eq!(w.plan_hits,1);assert_eq!(w.support_visits,0);assert_eq!(w.cells,0);
        let edit=b.edit_texel(0,0,Complex{re:2.,im:0.}).unwrap();
        assert_eq!(edit.source_nodes,4);assert_eq!(edit.corrected_moments,0);
        assert_eq!(edit.affected_rows,1);
        assert!(b.observe_with_budgets(uv,1,0).is_err());
        let (changed,w)=b.observe_with_budgets(uv,1,10000).unwrap();
        assert_eq!(w.plan_hits,1);assert_eq!(w.refreshed_rows,1);
        assert_eq!(w.support_visits,0);assert_eq!(b.generation(),1);
        b.clear_cache();assert_eq!(b.observe_with_budgets(uv,10000,10000).unwrap().0,changed);
    }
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
        assert_eq!(a,again);assert_eq!(w.summaries,0);assert_eq!(w.support_visits,0);
        b.edit_texel(0,0,Complex{re:-1.,im:0.}).unwrap();
        let (changed,w)=b.observe([0.;2],10000).unwrap();
        assert_eq!(b.generation(),1);assert!(w.cache_hits>0);
        b.clear_cache();
        assert_eq!(b.observe([0.;2],10000).unwrap().0,changed);
    }
}
