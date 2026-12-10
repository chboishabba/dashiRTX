//! Exact finite coherent propagation on an acquired layered state graph.
//! Carrier matches ShiftDiscreteWaveStep (integer real/imaginary coordinates).
//! Classical linear superposition; no claim of calibrated Maxwell propagation.
//! A state must include all future-relevant position, direction, frequency,
//! polarization and coherence distinctions. Do not merge merely by pixel.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Wave { pub re: i128, pub im: i128 }
impl Wave {
    pub const ZERO: Self = Self { re: 0, im: 0 };
    pub const ONE: Self = Self { re: 1, im: 0 };
    pub fn add(self, b: Self) -> Option<Self> {
        Some(Self { re: self.re.checked_add(b.re)?, im: self.im.checked_add(b.im)? })
    }
    pub fn mul(self, b: Self) -> Option<Self> {
        Some(Self {
            re: self.re.checked_mul(b.re)?.checked_sub(self.im.checked_mul(b.im)?)?,
            im: self.re.checked_mul(b.im)?.checked_add(self.im.checked_mul(b.re)?)?,
        })
    }
    pub fn power(self) -> Option<i128> {
        self.re.checked_mul(self.re)?.checked_add(self.im.checked_mul(self.im)?)
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edge { pub from: usize, pub to: usize, pub weight: Wave }
#[derive(Clone, Debug)]
pub struct Layer { pub outputs: usize, pub edges: Vec<Edge> }
#[derive(Clone, Debug)]
pub struct Chart { input_width: usize, layers: Vec<Layer> }
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Evaluation { pub states: Vec<Vec<Wave>>, pub edge_visits: usize }
const LIMIT: usize = 1_000_000;
impl Chart {
    pub fn new(input_width: usize, layers: Vec<Layer>) -> Result<Self, &'static str> {
        if input_width == 0 || input_width > LIMIT || layers.len() > 1024 {
            return Err("invalid input width or depth");
        }
        let mut count = input_width;
        let mut width = input_width;
        for layer in &layers {
            if layer.outputs == 0 || layer.edges.iter().any(|e| e.from >= width || e.to >= layer.outputs) {
                return Err("invalid layer");
            }
            count = count.checked_add(layer.outputs).and_then(|n| n.checked_add(layer.edges.len())).ok_or("size overflow")?;
            if count > LIMIT { return Err("chart budget"); }
            width = layer.outputs;
        }
        Ok(Self { input_width, layers })
    }
    fn step(layer: &Layer, input: &[Wave]) -> Result<Vec<Wave>, &'static str> {
        let mut out = vec![Wave::ZERO; layer.outputs];
        for e in &layer.edges {
            let contribution = e.weight.mul(input[e.from]).ok_or("wave product overflow")?;
            out[e.to] = out[e.to].add(contribution).ok_or("wave sum overflow")?;
        }
        Ok(out)
    }
    /// One coherent source mode. Multiple mutually incoherent source modes
    /// are evaluated separately, then their weighted detector powers summed.
    pub fn evaluate(&self, input: &[Wave]) -> Result<Evaluation, &'static str> {
        if input.len() != self.input_width { return Err("input width"); }
        let mut states = vec![input.to_vec()];
        let mut edge_visits = 0;
        for layer in &self.layers {
            let out = Self::step(layer, states.last().unwrap())?;
            states.push(out);
            edge_visits += layer.edges.len();
        }
        Ok(Evaluation { states, edge_visits })
    }
    /// Source-owned update: compute replacement suffix from a verified prefix.
    /// The old evaluation is not accepted from an external caller.
    pub fn resident(self, input: &[Wave]) -> Result<Resident, &'static str> {
        let evaluation = self.evaluate(input)?;
        Ok(Resident { chart: self, evaluation })
    }
}
pub struct Resident { chart: Chart, evaluation: Evaluation }
impl Resident {
    pub fn evaluation(&self) -> &Evaluation { &self.evaluation }
    pub fn replace_layer(&mut self, index: usize, layer: Layer) -> Result<usize, &'static str> {
        if index >= self.chart.layers.len() { return Err("layer index"); }
        let mut layers = self.chart.layers.clone();
        layers[index] = layer;
        let candidate = Chart::new(self.chart.input_width, layers)?;
        let mut suffix = Vec::new();
        let mut input = self.evaluation.states[index].clone();
        let mut visits = 0;
        for l in &candidate.layers[index..] {
            input = Chart::step(l, &input)?;
            suffix.push(input.clone());
            visits += l.edges.len();
        }
        // Atomic on arithmetic/validation refusal.
        self.evaluation.states.truncate(index + 1);
        self.evaluation.states.extend(suffix);
        self.evaluation.edge_visits = visits;
        self.chart = candidate;
        Ok(visits)
    }
}
/// Nonnegative exact integer weights of mutually incoherent source modes.
/// Common scaling/normalization is external, not silently rounded.
pub fn incoherent_power(modes: &[(i128, Wave)]) -> Option<i128> {
    modes.iter().try_fold(0_i128, |sum, (w, a)| {
        if *w < 0 { return None; }
        sum.checked_add(w.checked_mul(a.power()?)?)
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    fn w(re:i128,im:i128)->Wave { Wave{re,im} }
    fn edge(from:usize,to:usize,weight:Wave)->Edge { Edge{from,to,weight} }
    fn split()->Layer { Layer{outputs:2,edges:vec![edge(0,0,w(1,0)),edge(0,1,w(1,0))]} }
    fn combine(sign:i128)->Layer { Layer{outputs:1,edges:vec![edge(0,0,w(1,0)),edge(1,0,w(sign,0))]} }
    #[test] fn cancellation_and_reopening() {
        let chart=Chart::new(1,vec![split(),combine(-1)]).unwrap();
        let mut r=chart.resident(&[Wave::ONE]).unwrap();
        assert_eq!(r.evaluation().states[2],vec![Wave::ZERO]);
        assert_eq!(r.replace_layer(1,combine(1)),Ok(2));
        assert_eq!(r.evaluation().states[2][0].power(),Some(4));
        assert_eq!(incoherent_power(&[(1,Wave::ONE),(1,w(-1,0))]),Some(2));
        assert_eq!(r.replace_layer(1,Layer{outputs:1,edges:vec![edge(2,0,Wave::ONE)]}),Err("invalid layer"));
        assert_eq!(r.evaluation().states[2][0].power(),Some(4));
    }
    #[test] fn exponentially_many_words_linear_edges() {
        let layer=Layer{outputs:1,edges:vec![edge(0,0,Wave::ONE),edge(0,0,Wave::ONE)]};
        let chart=Chart::new(1,vec![layer;40]).unwrap();
        let result=chart.evaluate(&[Wave::ONE]).unwrap();
        assert_eq!(result.states[40][0],w(1_i128<<40,0));
        assert_eq!(result.edge_visits,80);
    }
    #[test] fn complex_order_and_overflow() {
        assert_eq!(w(0,1).mul(w(0,1)),Some(w(-1,0)));
        assert_eq!(w(i128::MAX,0).mul(w(2,0)),None);
        assert_eq!(incoherent_power(&[(-1,Wave::ONE)]),None);
    }
}


/// Fixed-topology sparse signed reopening. Zero-weight slots remain indexed;
/// arbitrary topology changes still use Resident::replace_layer/rebuild.
use std::collections::{BTreeMap,BTreeSet};
#[derive(Clone,Copy,Debug)]
pub struct WeightEdit {pub layer:usize,pub edge:usize,pub weight:Wave}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct SparseWork {pub edges:usize,pub changed_states:usize,pub layers:usize}
pub struct SparseResident {
    chart:Chart, states:Vec<Vec<Wave>>, outgoing:Vec<Vec<Vec<usize>>>
}
impl Wave {
    fn sub(self,b:Self)->Option<Self>{
        Some(Self{re:self.re.checked_sub(b.re)?,im:self.im.checked_sub(b.im)?})
    }
}
impl Chart {
    pub fn sparse_resident(self,input:&[Wave])->Result<SparseResident,&'static str>{
        let states=self.evaluate(input)?.states;
        let outgoing=self.layers.iter().enumerate().map(|(i,l)|{
            let mut rows=vec![Vec::new();states[i].len()];
            for (j,e) in l.edges.iter().enumerate(){rows[e.from].push(j);}
            rows
        }).collect();
        Ok(SparseResident{chart:self,states,outgoing})
    }
}
impl SparseResident {
    pub fn states(&self)->&[Vec<Wave>]{&self.states}
    /// Reopen exactly the union of changed weight slots and outgoing edges
    /// of changed predecessor states. Stage changes before publishing.
    pub fn edit(&mut self,inputs:&[(usize,Wave)],weights:&[WeightEdit])->Result<SparseWork,&'static str>{
        let mut source=BTreeMap::new();
        for &(i,v) in inputs{
            if i>=self.states[0].len()||source.insert(i,v).is_some(){return Err("invalid input edit")}
        }
        source.retain(|i,v|*v!=self.states[0][*i]);
        let mut edits:BTreeMap<usize,BTreeMap<usize,Wave>>=BTreeMap::new();
        for e in weights{
            if self.chart.layers.get(e.layer).and_then(|l|l.edges.get(e.edge)).is_none()||
                edits.entry(e.layer).or_default().insert(e.edge,e.weight).is_some(){return Err("invalid weight edit")}
        }
        for (&i,row) in &mut edits{row.retain(|j,v|*v!=self.chart.layers[i].edges[*j].weight);}
        edits.retain(|_,row|!row.is_empty());
        let mut staged=vec![source];let mut work=SparseWork::default();
        work.changed_states=staged[0].len();
        for (i,l) in self.chart.layers.iter().enumerate(){
            let prev=&staged[i];let edit=edits.get(&i);
            let mut touched=BTreeSet::new();
            for &j in prev.keys(){touched.extend(self.outgoing[i][j].iter().copied());}
            if let Some(row)=edit{touched.extend(row.keys().copied());}
            let mut delta:BTreeMap<usize,Wave>=BTreeMap::new();
            work.layers+=usize::from(!touched.is_empty());
            for j in touched {
                let e=l.edges[j];let old=self.states[i][e.from];
                let new=prev.get(&e.from).copied().unwrap_or(old);
                let weight=edit.and_then(|row|row.get(&j)).copied().unwrap_or(e.weight);
                let a=e.weight.mul(old).ok_or("old product overflow")?;
                let b=weight.mul(new).ok_or("new product overflow")?;
                let d=b.sub(a).ok_or("defect overflow")?;
                let v=delta.entry(e.to).or_insert(Wave::ZERO);
                *v=v.add(d).ok_or("defect sum overflow")?;work.edges+=1;
            }
            let mut next=BTreeMap::new();
            for (j,d) in delta{
                if d!=Wave::ZERO{
                    let v=self.states[i+1][j].add(d).ok_or("output overflow")?;
                    next.insert(j,v);
                }
            }
            work.changed_states+=next.len();staged.push(next);
        }
        for (i,row) in staged.into_iter().enumerate(){for (j,v) in row{self.states[i][j]=v;}}
        for (i,row) in edits{for (j,v) in row{self.chart.layers[i].edges[j].weight=v;}}
        Ok(work)
    }
}
#[cfg(test)]
mod sparse_tests{
    use super::*;
    fn w(n:i128)->Wave{Wave{re:n,im:0}}
    #[test] fn signed_reopening_matches_full_and_retains_cancellation(){
        let n=128;
        let l=Layer{outputs:n,edges:(0..n).map(|i|Edge{from:i,to:i,weight:Wave::ONE}).collect()};
        let mut layers=vec![l;8];layers[2].edges.push(Edge{from:0,to:0,weight:w(-1)});
        let mut input=vec![Wave::ONE;n];
        let mut resident=Chart::new(n,layers.clone()).unwrap().sparse_resident(&input).unwrap();
        assert_eq!(resident.states()[8][0],Wave::ZERO);
        let edit=WeightEdit{layer:2,edge:n,weight:Wave::ONE};
        let work=resident.edit(&[],&[edit]).unwrap();
        layers[2].edges[n].weight=Wave::ONE;
        assert_eq!(work.edges,6);
        assert_eq!(resident.states(),Chart::new(n,layers.clone()).unwrap().evaluate(&input).unwrap().states.as_slice());
        input[7]=w(3);
        let work=resident.edit(&[(7,w(3))],&[]).unwrap();
        assert_eq!(work.edges,8);
        assert_eq!(resident.states(),Chart::new(n,layers).unwrap().evaluate(&input).unwrap().states.as_slice());
        let before=resident.states().to_vec();
        assert!(resident.edit(&[(0,w(i128::MAX))],&[]).is_err());
        assert_eq!(resident.states(),before.as_slice());
    }
}


// Observer-endpoint pullback, on an already acquired finite linear chart.
// The borrowed chart is immutable for the lifetime of the index. A geometry
// edit must rebuild/reopen the row; a present zero is not a permanent cut.
pub struct PullIndex<'a> {
    chart: &'a Chart,
    incoming: Vec<Vec<Vec<usize>>>,
}
#[derive(Debug,PartialEq,Eq)]
pub struct PulledRow {
    // Bilinear row coefficients, NOT Hermitian coordinates. For a Hermitian
    // adjoint representation conjugate these coefficients.
    pub coefficients: BTreeMap<usize,Wave>,
    // Structural reachability includes zero slots and cancelled paths.
    pub structural_sources: BTreeSet<usize>,
    pub structural_edges: Vec<(usize,usize)>,
    pub edge_visits:usize,
}
impl Chart {
    pub fn pull_index(&self)->PullIndex<'_>{
        let incoming=self.layers.iter().map(|l|{
            let mut rows=vec![Vec::new();l.outputs];
            for (j,e) in l.edges.iter().enumerate(){rows[e.to].push(j);}
            rows
        }).collect();
        PullIndex{chart:self,incoming}
    }
}
impl PullIndex<'_> {
    /// Pull one amplitude observer through complete indexed predecessors.
    /// No source amplitude or forward dense evaluation is required.
    pub fn endpoint(&self,endpoint:usize)->Result<PulledRow,&'static str>{
        let width=self.chart.layers.last().map_or(self.chart.input_width,|l|l.outputs);
        if endpoint>=width{return Err("endpoint index")}
        let mut row=BTreeMap::from([(endpoint,Wave::ONE)]);
        let mut support=BTreeSet::from([endpoint]);
        let mut edges=Vec::new();
        for (i,l) in self.chart.layers.iter().enumerate().rev(){
            let mut prev=BTreeMap::new();let mut previous_support=BTreeSet::new();
            for v in support {
                let c=row.get(&v).copied().unwrap_or(Wave::ZERO);
                for &j in &self.incoming[i][v]{
                    let e=l.edges[j];
                    edges.push((i,j));previous_support.insert(e.from);
                    if c!=Wave::ZERO&&e.weight!=Wave::ZERO{
                        let d=c.mul(e.weight).ok_or("pull product overflow")?;
                        let a=prev.entry(e.from).or_insert(Wave::ZERO);
                        *a=a.add(d).ok_or("pull sum overflow")?;
                    }
                }
            }
            prev.retain(|_,v|*v!=Wave::ZERO);
            row=prev;support=previous_support;
        }
        Ok(PulledRow{coefficients:row,structural_sources:support,edge_visits:edges.len(),structural_edges:edges})
    }
}
impl PulledRow {
    /// Acquire only nonzero signed coefficients' source values. Fixed chart
    /// and exact algebra only; source access cost is outside this receipt.
    pub fn observe(&self,mut acquire:impl FnMut(usize)->Result<Wave,&'static str>)->Result<Wave,&'static str>{
        let mut sum=Wave::ZERO;
        for (&j,&c) in &self.coefficients{
            let d=c.mul(acquire(j)?).ok_or("observe product overflow")?;
            sum=sum.add(d).ok_or("observe sum overflow")?;
        }
        Ok(sum)
    }
    /// Bound |delta detector amplitude|_1 by sum |c_j|_1 * eps_j.
    /// eps is a caller-provided certified source residual L1 bound.
    pub fn source_error_bound(&self,mut eps:impl FnMut(usize)->Result<i128,&'static str>)->Result<i128,&'static str>{
        let mut bound=0_i128;
        for (&j,&c) in &self.coefficients{
            let e=eps(j)?;
            if e<0{return Err("negative residual bound")}
            let n=c.re.checked_abs().and_then(|a|a.checked_add(c.im.checked_abs()?)).ok_or("norm overflow")?;
            bound=bound.checked_add(n.checked_mul(e).ok_or("bound product overflow")?).ok_or("bound sum overflow")?;
        }
        Ok(bound)
    }
}
#[cfg(test)]
mod pull_tests{
    use super::*;
    fn w(re:i128,im:i128)->Wave{Wave{re,im}}
    #[test] fn pull_cancels_but_retains_structural_dependency(){
        let c=Chart::new(3,vec![
            Layer{outputs:3,edges:vec![
                Edge{from:0,to:0,weight:Wave::ONE},Edge{from:0,to:1,weight:Wave::ONE},
                Edge{from:1,to:2,weight:w(0,2)},Edge{from:2,to:2,weight:Wave::ZERO}]},
            Layer{outputs:2,edges:vec![
                Edge{from:0,to:0,weight:Wave::ONE},Edge{from:1,to:0,weight:w(-1,0)},
                Edge{from:2,to:0,weight:Wave::ONE},Edge{from:2,to:1,weight:Wave::ONE}]}
        ]).unwrap();
        let input=[w(9,4),w(2,3),w(100,0)];
        let index=c.pull_index();let row=index.endpoint(0).unwrap();
        assert_eq!(row.structural_sources,BTreeSet::from([0,1,2]));
        assert_eq!(row.coefficients,BTreeMap::from([(1,w(0,2))]));
        assert_eq!(row.edge_visits,7);
        let mut calls=0;
        let value=row.observe(|j|{calls+=1;Ok(input[j])}).unwrap();
        assert_eq!(calls,1);
        assert_eq!(value,c.evaluate(&input).unwrap().states[2][0]);
        assert_eq!(row.source_error_bound(|_|Ok(3)),Ok(6));
    }
}


// Steinberg and Pharr, Wave Tracing (CGF 2026, 10.1111/cgf.70322):
// region transport retains spatial, directional and correlation
// information. The following is a classical exact one-axis moment
// shear, not their elliptical-cone or Wigner scattering solver.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct BeamMoments { xx:i128, xk:i128, kk:i128 }
impl BeamMoments {
    pub fn new(xx:i128,xk:i128,kk:i128)->Option<Self>{
        let s=Self{xx,xk,kk};
        if xx<0||kk<0||s.determinant()?<0{None}else{Some(s)}
    }
    pub fn entries(self)->[i128;3]{[self.xx,self.xk,self.kk]}
    pub fn determinant(self)->Option<i128>{
        self.xx.checked_mul(self.kk)?.checked_sub(self.xk.checked_mul(self.xk)?)
    }
    /// In one transverse paraxial coordinate x'=x+t*k, k'=k,
    /// with a common integer moment unit and integral t. No Gaussian
    /// tail truncation, wave uncertainty or physical-unit claim.
    pub fn drift(self,t:i128)->Option<Self>{
        let cross=self.xk.checked_add(t.checked_mul(self.kk)?)?;
        let xx=self.xx.checked_add(t.checked_mul(self.xk)?)?
            .checked_add(t.checked_mul(cross)?)?;
        Self::new(xx,cross,self.kk)
    }
}
impl Wave {
    /// Signed detector power innovation, not power of the innovation.
    /// Caller supplies amplitudes in the SAME coherent mode and units.
    pub fn power_delta(self,delta:Self)->Option<i128>{
        let inner=self.re.checked_mul(delta.re)?
            .checked_add(self.im.checked_mul(delta.im)?)?;
        inner.checked_mul(2)?.checked_add(delta.power()?)
    }
}
#[cfg(test)]
mod beam_moment_tests {
    use super::*;
    #[test]fn moment_shear_preserves_area_and_composes(){
        let b=BeamMoments::new(5,-2,3).unwrap();
        for a in -8..9{for c in -8..9{
            let d=b.drift(a).unwrap();
            assert_eq!(d.determinant(),b.determinant());
            assert_eq!(d.drift(c),b.drift(a+c));
            assert_eq!(d.drift(-a),Some(b));
        }}
        assert!(BeamMoments::new(1,2,1).is_none());
    }
    #[test]fn signed_coherent_revision(){
        let a=Wave{re:3,im:4};let d=Wave{re:-3,im:-4};
        assert_eq!(a.power_delta(d),Some(-25));
        assert_eq!(a.power().unwrap()+a.power_delta(d).unwrap(),a.add(d).unwrap().power().unwrap());
    }
}
