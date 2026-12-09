//! Finite algebra shared by PRT/PTT and ordered radiance fields.
//! See PRIOR_ART.md for attribution. These are exact integer carriers for
//! already acquired coefficients/ordered layers, NOT NeRF training,
//! Gaussian projection, BRDF integration or geometric support discovery.
use std::collections::BTreeMap;

/// A source coefficient times a product of scalar material coordinates.
/// Geometry/visibility must already have been acquired. A material factor
/// multiset can be sorted ONLY for scalar commutative products, not matrices
/// or a path's physical ordering. Output is the exact numerator in caller
/// supplied common units; no implicit per-path rounding.
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct Term{pub source:usize,pub factors:Vec<usize>,pub coefficient:u128}
pub struct TransferRow{terms:Vec<Term>,source_count:usize,material_count:usize}
impl TransferRow{
    pub fn compile(terms:&[Term],sources:usize,materials:usize)->Result<Self,&'static str>{
        let mut groups=BTreeMap::<(usize,Vec<usize>),u128>::new();
        for t in terms{
            if t.source>=sources||t.factors.iter().any(|&i|i>=materials){return Err("coordinate out of range");}
            let mut factors=t.factors.clone();factors.sort_unstable();
            let v=groups.entry((t.source,factors)).or_default();
            *v=v.checked_add(t.coefficient).ok_or("coefficient overflow")?;
        }
        let terms=groups.into_iter().filter(|(_,c)|*c!=0).map(|((source,factors),coefficient)|Term{source,factors,coefficient}).collect();
        Ok(Self{terms,source_count:sources,material_count:materials})
    }
    pub fn terms(&self)->&[Term]{&self.terms}
    pub fn apply(&self,source:&[u128],material:&[u128])->Result<u128,&'static str>{
        if source.len()!=self.source_count||material.len()!=self.material_count{return Err("coordinate extent");}
        let mut out=0u128;
        for t in &self.terms{
            let mut v=t.coefficient.checked_mul(source[t.source]).ok_or("product overflow")?;
            for &j in &t.factors{v=v.checked_mul(material[j]).ok_or("product overflow")?;}
            out=out.checked_add(v).ok_or("row overflow")?;
        }
        Ok(out)
    }
}
/// Exact front-to-back compositing of an already ordered finite sequence
/// of byte-alpha layers (Porter-Duff over; discretized NeRF/3DGS readout).
/// All channels represent premultiplied colour / den; t/den transmittance.
/// Up to 15 leaves, guaranteeing u128 range for 255*255^15.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Block{c:[u128;3],t:u128,den:u128,len:u8}
impl Block{
    pub fn identity()->Self{Self{c:[0;3],t:1,den:1,len:0}}
    pub fn layer(alpha:u8,rgb:[u8;3])->Self{Self{c:rgb.map(|c|alpha as u128*c as u128),t:255-alpha as u128,den:255,len:1}}
    /// Ordered A before B; NEVER reorder distinct depth layers.
    pub fn then(self,b:Self)->Result<Self,&'static str>{
        let len=self.len+b.len;if len>15{return Err("exact block depth exceeds 15");}
        Ok(Self{c:std::array::from_fn(|i|self.c[i]*b.den+self.t*b.c[i]),
            t:self.t*b.t,den:self.den*b.den,len})
    }
    pub fn numerator(&self)->[u128;3]{self.c}
    pub fn denominator(&self)->u128{self.den}
    pub fn transmittance_numerator(&self)->u128{self.t}
    pub fn shade(&self,background:[u8;3])->[u8;3]{
        std::array::from_fn(|i|((self.c[i]+self.t*background[i] as u128)/self.den) as u8)
    }
    /// Any remaining radiance in [0,255] changes the exact output by at
    /// most ceil(255*t/den) per channel (also bounds rounded-down output).
    pub fn omitted_tail_bound(&self)->u8{
        (255*self.t).div_ceil(self.den) as u8
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn scalar_transfer_quotient_retains_material_changes(){
        let terms=[Term{source:0,factors:vec![0,1],coefficient:3},Term{source:0,factors:vec![1,0],coefficient:5},
            Term{source:1,factors:vec![],coefficient:2}];
        let t=TransferRow::compile(&terms,2,2).unwrap();assert_eq!(t.terms().len(),2);
        for a in 0..20{for b in 0..20{
            assert_eq!(t.apply(&[7,11],&[a,b]).unwrap(),3*7*a*b+5*7*b*a+2*11);
        }}
        assert!(t.apply(&[u128::MAX,11],&[2,3]).is_err());
    }
    #[test]fn ordered_block_associativity_and_tail(){
        for a in [0,1,127,254,255]{for b in [0,1,127,254,255]{for c in [0,1,127,254,255]{
            let x=Block::layer(a,[1,250,90]);let y=Block::layer(b,[255,30,99]);let z=Block::layer(c,[100,111,222]);
            let left=x.then(y).unwrap().then(z).unwrap();let right=x.then(y.then(z).unwrap()).unwrap();
            assert_eq!(left,right);assert_eq!(left.then(Block::identity()).unwrap(),left);
            for bg in [[0;3],[255;3],[33,55,77]]{
                let lo=x.shade([0;3]);let full=left.shade(bg);
                assert!((0..3).all(|i|lo[i].abs_diff(full[i])<=x.omitted_tail_bound()));
            }
        }}}
        let x=Block::layer(200,[255,0,0]);let y=Block::layer(200,[0,255,0]);
        assert_ne!(x.then(y).unwrap().shade([0;3]),y.then(x).unwrap().shade([0;3]));
    }
}


/// Finite energy-bin material response: diagonal elastic response, a sum
/// of separable wavelength-conversion terms, and sparse signed corrections.
/// A learned decoder may propose these coefficients, but cannot bypass
/// entry positivity and column energy admission. No coherent amplitudes
/// or photon counts here; bin values are integrated incident energies.
/// Output is an exact numerator with common denominator; no rounding.
#[derive(Clone,Debug)]
pub struct SpectralFactor {pub emission:Vec<u128>,pub excitation:Vec<u128>}
#[derive(Clone,Copy,Debug)]
pub struct SpectralCorrection {pub output:usize,pub input:usize,pub delta:i128}
pub struct SpectralMaterial {
    diagonal:Vec<u128>, factors:Vec<SpectralFactor>,
    corrections:Vec<SpectralCorrection>, denominator:u128,
}
fn spectral_add(a:u128,b:u128)->Result<u128,&'static str>{
    a.checked_add(b).ok_or("spectral sum overflow")
}
fn spectral_mul(a:u128,b:u128)->Result<u128,&'static str>{
    a.checked_mul(b).ok_or("spectral product overflow")
}
impl SpectralMaterial {
    pub fn compile(diagonal:Vec<u128>,factors:Vec<SpectralFactor>,
        corrections:Vec<SpectralCorrection>,denominator:u128)->Result<Self,&'static str>{
        let n=diagonal.len();
        if n==0||n>4096||denominator==0||factors.len()>64||corrections.len()>1_000_000{
            return Err("spectral material domain")
        }
        let mut columns=diagonal.clone();
        for f in &factors{
            if f.emission.len()!=n||f.excitation.len()!=n{return Err("spectral factor extent")}
            let total=f.emission.iter().try_fold(0u128,|a,&b|spectral_add(a,b))?;
            for (c,&v) in columns.iter_mut().zip(&f.excitation){
                *c=spectral_add(*c,spectral_mul(total,v)?)?;
            }
        }
        let mut seen=std::collections::BTreeSet::new();
        let mut plus=vec![0u128;n];let mut minus=plus.clone();
        for c in &corrections{
            let (i,j)=(c.output,c.input);
            if i>=n||j>=n||!seen.insert((i,j)){return Err("spectral correction index")}
            if c.delta<0{
                let mut entry=if i==j{diagonal[j]}else{0};
                for f in &factors{
                    entry=spectral_add(entry,spectral_mul(f.emission[i],f.excitation[j])?)?;
                }
                let magnitude=c.delta.unsigned_abs();
                if magnitude>entry{return Err("negative spectral entry")}
                minus[j]=spectral_add(minus[j],magnitude)?;
            }else{plus[j]=spectral_add(plus[j],c.delta as u128)?;}
        }
        for j in 0..n{
            let c=columns[j].checked_sub(minus[j]).ok_or("spectral column underflow")?;
            if spectral_add(c,plus[j])?>denominator{return Err("nonpassive spectral material")}
        }
        Ok(Self{diagonal,factors,corrections,denominator})
    }
    pub fn denominator(&self)->u128{self.denominator}
    /// O(n*r+s) logical arithmetic terms, excluding checked integer width.
    /// Compilation also checks each negative correction against all factors.
    pub fn apply(&self,source:&[u128])->Result<Vec<u128>,&'static str>{
        let n=self.diagonal.len();
        if source.len()!=n{return Err("spectral source extent")}
        let mut out=self.diagonal.iter().zip(source).map(|(&a,&b)|spectral_mul(a,b))
            .collect::<Result<Vec<_>,_>>()?;
        for f in &self.factors{
            let mut value=0u128;
            for (&a,&b) in f.excitation.iter().zip(source){
                value=spectral_add(value,spectral_mul(a,b)?)?;
            }
            for (v,&a) in out.iter_mut().zip(&f.emission){
                *v=spectral_add(*v,spectral_mul(a,value)?)?;
            }
        }
        // Negative entries were individually bounded by the nonnegative
        // baseline; all their contributions can be subtracted before adding
        // the positive corrections, without an order-dependent underflow.
        for c in self.corrections.iter().filter(|c|c.delta<0){
            let d=spectral_mul(c.delta.unsigned_abs(),source[c.input])?;
            out[c.output]=out[c.output].checked_sub(d).ok_or("spectral output underflow")?;
        }
        for c in self.corrections.iter().filter(|c|c.delta>=0){
            out[c.output]=spectral_add(out[c.output],spectral_mul(c.delta as u128,source[c.input])?)?;
        }
        Ok(out)
    }
}
#[cfg(test)]
mod spectral_material_tests{
    use super::*;
    #[test]fn low_rank_signed_material_matches_dense(){
        let f=SpectralFactor{emission:vec![0,2,3],excitation:vec![5,0,0]};
        let c=vec![SpectralCorrection{output:1,input:0,delta:-3},
            SpectralCorrection{output:2,input:1,delta:5}];
        let m=SpectralMaterial::compile(vec![20,10,10],vec![f],c,100).unwrap();
        assert_eq!(m.apply(&[2,3,5]).unwrap(),vec![40,44,95]);
        assert_eq!(m.denominator(),100);
        assert!(m.apply(&[u128::MAX,0,0]).is_err());
    }
    #[test]fn physical_admission_refuses_bad_decoder(){
        assert!(SpectralMaterial::compile(vec![0,0],vec![],
            vec![SpectralCorrection{output:0,input:1,delta:-1}],10).is_err());
        assert!(SpectralMaterial::compile(vec![0,0],vec![
            SpectralFactor{emission:vec![5,5],excitation:vec![2,2]}],vec![],10).is_err());
        let c=SpectralCorrection{output:0,input:1,delta:1};
        assert!(SpectralMaterial::compile(vec![0,0],vec![],vec![c,c],10).is_err());
    }
}


impl SpectralMaterial {
    /// Transpose of the same admitted energy-bin map, in its original
    /// numerator units. Detector sensitivity is nonnegative. Never
    /// apply display transfer, clipping or quantization inside this map.
    pub fn pull_detector(&self,detector:&[u128])->Result<Vec<u128>,&'static str>{
        let n=self.diagonal.len();
        if detector.len()!=n{return Err("spectral detector extent")}
        let mut out=self.diagonal.iter().zip(detector).map(|(&a,&b)|spectral_mul(a,b))
            .collect::<Result<Vec<_>,_>>()?;
        for f in &self.factors{
            let mut value=0u128;
            for (&a,&b) in f.emission.iter().zip(detector){
                value=spectral_add(value,spectral_mul(a,b)?)?;
            }
            for (v,&a) in out.iter_mut().zip(&f.excitation){
                *v=spectral_add(*v,spectral_mul(a,value)?)?;
            }
        }
        for c in self.corrections.iter().filter(|c|c.delta<0){
            let d=spectral_mul(c.delta.unsigned_abs(),detector[c.output])?;
            out[c.input]=out[c.input].checked_sub(d).ok_or("spectral detector underflow")?;
        }
        for c in self.corrections.iter().filter(|c|c.delta>=0){
            out[c.input]=spectral_add(out[c.input],spectral_mul(c.delta as u128,detector[c.output])?)?;
        }
        Ok(out)
    }
}

/// A frozen finite family of nonnegative, linear detector responses.
/// Pull through material operators in REVERSE physical order. The caller
/// supplies the bin measure, calibration, material chain and detector.
/// This is not a claim that RGB alone suffices for future relighting.
pub struct SpectralObserver {
    rows:Vec<Vec<u128>>, denominator:u128, bins:usize
}
impl SpectralObserver {
    pub fn compile(detectors:Vec<Vec<u128>>,denominator:u128,chain:&[&SpectralMaterial])
      ->Result<Self,&'static str>{
        let stages:Vec<_>=chain.iter().map(|m|SpectralStage::Material(*m)).collect();
        Self::compile_stages(detectors,denominator,&stages)
    }
    pub fn compile_stages(detectors:Vec<Vec<u128>>,denominator:u128,chain:&[SpectralStage<'_>])
      ->Result<Self,&'static str>{
        let n=detectors.first().ok_or("empty detector family")?.len();
        if n==0||n>4096||detectors.len()>4096||denominator==0||
            detectors.iter().any(|r|r.len()!=n){return Err("spectral observer domain")}
        let mut rows=detectors;let mut den=denominator;
        for stage in chain.iter().rev(){
            den=spectral_mul(den,stage.denominator())?;
            rows=rows.iter().map(|r|stage.pull(r)).collect::<Result<Vec<_>,_>>()?;
        }
        Ok(Self{rows,denominator:den,bins:n})
    }
    pub fn denominator(&self)->u128{self.denominator}
    pub fn rows(&self)->&[Vec<u128>]{&self.rows}
    /// Exact output numerators. No intermediate spectrum is materialized.
    pub fn observe(&self,source:&[u128])->Result<Vec<u128>,&'static str>{
        if source.len()!=self.bins{return Err("spectral source extent")}
        self.rows.iter().map(|r|r.iter().zip(source).try_fold(0u128,|s,(&a,&b)|
            spectral_add(s,spectral_mul(a,b)?))).collect()
    }
    /// Endpoint-only uniform floor quantizer after clipping to [0,1].
    /// For a different display transfer pull back its actual thresholds.
    /// Returns None if the same-channel interval crosses a code boundary.
    pub fn admitted_codes(&self,lo:&[u128],hi:&[u128],levels:u32)
        ->Result<Option<Vec<u32>>,&'static str>{
        if levels<2||lo.len()!=self.rows.len()||hi.len()!=lo.len(){
            return Err("observer code domain")
        }
        let q=|x:u128|->Result<u32,&'static str>{
            let y=x.min(self.denominator);
            Ok((spectral_mul(y,(levels-1) as u128)?/self.denominator) as u32)
        };
        let mut out=Vec::new();
        for (&l,&h) in lo.iter().zip(hi){
            if l>h{return Err("observer interval order")}
            let a=q(l)?;if a!=q(h)?{return Ok(None)}out.push(a);
        }
        Ok(Some(out))
    }
}
#[cfg(test)]
mod spectral_observer_tests{
    use super::*;
    #[test]fn exact_reverse_chain_and_code_admission(){
        let a=SpectralMaterial::compile(vec![2,3,4],vec![
            SpectralFactor{emission:vec![1,2,0],excitation:vec![1,0,2]}],
            vec![SpectralCorrection{output:1,input:0,delta:-1}],10).unwrap();
        let b=SpectralMaterial::compile(vec![3,4,5],vec![
            SpectralFactor{emission:vec![0,1,2],excitation:vec![2,1,0]}],vec![],10).unwrap();
        let x=[7,11,13];let y=b.apply(&a.apply(&x).unwrap()).unwrap();
        let w=vec![vec![3,1,2],vec![0,2,1]];
        let o=SpectralObserver::compile(w.clone(),10,&[&a,&b]).unwrap();
        assert_eq!(o.denominator(),1000);
        let expected:Vec<u128>=w.iter().map(|r|r.iter().zip(&y).map(|(&a,&b)|a*b).sum()).collect();
        assert_eq!(o.observe(&x).unwrap(),expected);
        assert_eq!(o.admitted_codes(&[100,200],&[101,201],256).unwrap(),Some(vec![25,51]));
        assert_eq!(o.admitted_codes(&[100,200],&[104,201],256).unwrap(),None);
        assert!(o.admitted_codes(&[101,200],&[100,201],256).is_err());
        assert!(SpectralObserver::compile(vec![vec![1,2]],1,&[&a]).is_err());
    }
}


/// One already acquired coherent field contribution. Mode identifies a
/// mutually incoherent source mode; bin identifies a spectral energy bin.
/// Phase coherence within the same (mode,bin) must remain until detection.
#[derive(Clone,Copy,Debug)]
pub struct CoherentEndpoint {
    pub bin:usize,pub mode:usize,pub amplitude:crate::wave_chart::Wave,
}
impl SpectralObserver {
    /// Compose coherent and diffuse inputs in common declared energy units.
    /// Coherent amplitudes add inside a mode/bin, their squared magnitudes
    /// are weighted and added across independent modes. The detector rows
    /// have already been pulled back through any subsequent incoherent
    /// material chain. No pair-of-path enumeration or full spectrum output.
    /// Mode orthogonality, visibility, unit scaling and bin integration are
    /// supplied by the physical producer; no inferred coherence.
    pub fn observe_mixed(&self,diffuse:&[u128],mode_weights:&[u128],
        contributions:&[CoherentEndpoint])->Result<Vec<u128>,&'static str>{
        if contributions.len()>1_000_000||mode_weights.len()>1_000_000{
            return Err("coherent contribution budget")
        }
        let mut out=self.observe(diffuse)?;
        let mut groups=BTreeMap::<(usize,usize),crate::wave_chart::Wave>::new();
        for c in contributions{
            if c.bin>=self.bins||c.mode>=mode_weights.len(){return Err("coherent endpoint domain")}
            let a=groups.entry((c.bin,c.mode)).or_insert(crate::wave_chart::Wave::ZERO);
            *a=a.add(c.amplitude).ok_or("coherent amplitude overflow")?;
        }
        for ((bin,mode),a) in groups{
            let p=a.power().ok_or("coherent power overflow")?;
            let energy=spectral_mul(p as u128,mode_weights[mode])?;
            for (value,row) in out.iter_mut().zip(&self.rows){
                *value=spectral_add(*value,spectral_mul(row[bin],energy)?)?;
            }
        }
        Ok(out)
    }
}

/// Physically meaningful latent coordinates: convex weights over already
/// admitted complete response operators, not arbitrary averages of neural
/// codes. Caller declares when this mixture describes a physical region.
pub struct MaterialMixture<'a>{
    terms:Vec<(&'a SpectralMaterial,u128)>,weight_den:u128,bins:usize,denominator:u128
}
impl<'a> MaterialMixture<'a>{
    pub fn compile(terms:Vec<(&'a SpectralMaterial,u128)>,weight_den:u128)->Result<Self,&'static str>{
        let first=terms.first().ok_or("empty material mixture")?.0;
        if terms.len()>64||weight_den==0||terms.iter().any(|(m,_)|
            m.denominator!=first.denominator||m.diagonal.len()!=first.diagonal.len()){
            return Err("material mixture domain")
        }
        let total=terms.iter().try_fold(0u128,|a,(_,w)|spectral_add(a,*w))?;
        if total!=weight_den{return Err("material mixture weights")}
        Ok(Self{bins:first.diagonal.len(),denominator:spectral_mul(first.denominator,weight_den)?,terms,weight_den})
    }
    pub fn denominator(&self)->u128{self.denominator}
    pub fn weight_denominator(&self)->u128{self.weight_den}
    pub fn pull_detector(&self,detector:&[u128])->Result<Vec<u128>,&'static str>{
        if detector.len()!=self.bins{return Err("mixture detector extent")}
        let mut result=vec![0;self.bins];
        for (m,w) in &self.terms{
            if *w==0{continue}
            for (v,b) in result.iter_mut().zip(m.pull_detector(detector)?){
                *v=spectral_add(*v,spectral_mul(*w,b)?)?;
            }
        }
        Ok(result)
    }
    pub fn apply(&self,source:&[u128])->Result<Vec<u128>,&'static str>{
        if source.len()!=self.bins{return Err("mixture source extent")}
        let mut result=vec![0;self.bins];
        for (m,w) in &self.terms{
            if *w==0{continue}
            for (v,b) in result.iter_mut().zip(m.apply(source)?){
                *v=spectral_add(*v,spectral_mul(*w,b)?)?;
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod mixed_observation_tests{
    use super::*;
    use crate::wave_chart::Wave;
    #[test]fn coherent_modes_and_diffuse_in_same_detector(){
        let o=SpectralObserver::compile(vec![vec![1,2],vec![3,4]],1,&[]).unwrap();
        let make=|bin,mode,re|CoherentEndpoint{bin,mode,amplitude:Wave{re,im:0}};
        let c=[make(0,0,2),make(0,0,-2),make(0,1,2),make(1,0,3),make(1,0,1)];
        // bin0=1+2*4=9; bin1=2+16=18. No cross term across modes.
        assert_eq!(o.observe_mixed(&[1,2],&[1,2],&c).unwrap(),vec![45,99]);
        assert!(o.observe_mixed(&[1,2],&[1],&c).is_err());
    }
    #[test]fn physical_mixture_is_passive_and_commutes_with_observer(){
        let a=SpectralMaterial::compile(vec![2,9],vec![],vec![],10).unwrap();
        let b=SpectralMaterial::compile(vec![8,3],vec![],vec![],10).unwrap();
        let mix=MaterialMixture::compile(vec![(&a,1),(&b,3)],4).unwrap();
        let x=[4,6];let w=[2,5];let y=mix.apply(&x).unwrap();let p=mix.pull_detector(&w).unwrap();
        assert_eq!(mix.denominator(),40);assert_eq!(y,vec![104,108]);
        assert_eq!(p.iter().zip(x).map(|(a,b)|*a*b).sum::<u128>(),y.iter().zip(w).map(|(a,b)|*a*b).sum());
        assert!(MaterialMixture::compile(vec![(&a,1),(&b,3)],3).is_err());
    }
}


/// Both exact material and decoded convex response reuse the same chain.
pub enum SpectralStage<'a>{
    Material(&'a SpectralMaterial),
    Mixture(&'a MaterialMixture<'a>),
}
impl SpectralStage<'_>{
    fn denominator(&self)->u128{match self{
        Self::Material(m)=>m.denominator(),Self::Mixture(m)=>m.denominator()
    }}
    fn pull(&self,w:&[u128])->Result<Vec<u128>,&'static str>{match self{
        Self::Material(m)=>m.pull_detector(w),Self::Mixture(m)=>m.pull_detector(w)
    }}
}

impl SpectralMaterial {
    /// Original response entry, not an estimate from rendered RGB.
    pub fn entry(&self,i:usize,j:usize)->Result<u128,&'static str>{
        let n=self.diagonal.len();if i>=n||j>=n{return Err("material entry index")}
        let mut v=if i==j{self.diagonal[j]}else{0};
        for f in &self.factors{v=spectral_add(v,spectral_mul(f.emission[i],f.excitation[j])?)?;}
        if let Some(c)=self.corrections.iter().find(|c|c.output==i&&c.input==j){
            if c.delta<0{v=v.checked_sub(c.delta.unsigned_abs()).ok_or("material entry underflow")?;}
            else{v=spectral_add(v,c.delta as u128)?;}
        }
        Ok(v)
    }
}

/// Measured or procedural reference numerator in the anchors' common
/// material denominator. Training sample selection is external.
#[derive(Clone,Copy)]
pub struct MaterialFitSample {pub output:usize,pub input:usize,pub value:u128}
#[derive(Clone,Copy,Debug)]
pub struct MaterialFit {
    pub second_weight:u128,pub weight_denominator:u128,
    /// Sum of squared residual numerators at the training samples, with
    /// per-sample denominator anchors.denominator*weight_denominator.
    /// This is not a uniform held-out error certificate.
    pub training_squared_error:u128,pub samples:usize,
}
/// Solve a one-dimensional constrained least-squares decoder exactly on
/// the declared finite weight grid. Equal response anchors select weight
/// zero. Ties choose the lower weight. No arbitrary latent averaging.
/// O(samples*(rank+sparse correction scan)) acquisition; charge this before
/// amortizing a decoded material over scene instances.
pub fn fit_material_pair(a:&SpectralMaterial,b:&SpectralMaterial,
    samples:&[MaterialFitSample],weight_den:u128)->Result<MaterialFit,&'static str>{
    if samples.is_empty()||samples.len()>1_000_000||weight_den==0||
        a.denominator!=b.denominator||a.diagonal.len()!=b.diagonal.len(){
        return Err("material fit domain")
    }
    let wd=i128::try_from(weight_den).map_err(|_|"fit weight range")?;
    spectral_mul(a.denominator,weight_den)?;
    let signed=|x:u128|i128::try_from(x).map_err(|_|"fit numerator range");
    let mul=|x:i128,y:i128|x.checked_mul(y).ok_or("fit product overflow");
    let add=|x:i128,y:i128|x.checked_add(y).ok_or("fit sum overflow");
    let sub=|x:i128,y:i128|x.checked_sub(y).ok_or("fit difference overflow");
    let mut dot=0i128;let mut norm=0i128;let mut rows=Vec::with_capacity(samples.len());
    for s in samples{
        if s.value>a.denominator{return Err("fit target energy range")}
        let av=signed(a.entry(s.output,s.input)?)?;
        let bv=signed(b.entry(s.output,s.input)?)?;
        let d=sub(bv,av)?;let y=sub(signed(s.value)?,av)?;
        dot=add(dot,mul(d,y)?)?;norm=add(norm,mul(d,d)?)?;
        rows.push((d,y));
    }
    let t=if norm==0||dot<=0{0}else if dot>=norm{wd}else{
        let scaled=mul(dot,wd)?;let q=scaled/norm;let r=scaled%norm;
        q+i128::from(r>norm-r)
    };
    let mut loss=0u128;
    for (d,y) in rows{
        let e=sub(mul(t,d)?,mul(wd,y)?)?.unsigned_abs();
        loss=spectral_add(loss,spectral_mul(e,e)?)?;
    }
    Ok(MaterialFit{second_weight:t as u128,weight_denominator:weight_den,
        training_squared_error:loss,samples:samples.len()})
}
impl MaterialFit {
    pub fn decode<'a>(&self,a:&'a SpectralMaterial,b:&'a SpectralMaterial)
        ->Result<MaterialMixture<'a>,&'static str>{
        let first=self.weight_denominator.checked_sub(self.second_weight).ok_or("fit weight range")?;
        MaterialMixture::compile(vec![(a,first),(b,self.second_weight)],self.weight_denominator)
    }
}
#[cfg(test)]
mod fitted_material_tests{
    use super::*;
    #[test]fn trained_weight_replays_unseen_entry_and_detector(){
        let a=SpectralMaterial::compile(vec![20,40,60],vec![],vec![],100).unwrap();
        let b=SpectralMaterial::compile(vec![60,80,20],vec![],vec![],100).unwrap();
        let fit=fit_material_pair(&a,&b,&[MaterialFitSample{output:0,input:0,value:30}],100).unwrap();
        assert_eq!(fit.second_weight,25);assert_eq!(fit.training_squared_error,0);
        let mix=fit.decode(&a,&b).unwrap();
        assert_eq!(mix.apply(&[1,1,1]).unwrap(),vec![3000,5000,5000]);
        let o=SpectralObserver::compile_stages(vec![vec![1,2,3]],1,&[SpectralStage::Mixture(&mix)]).unwrap();
        assert_eq!(o.observe(&[1,1,1]).unwrap(),vec![28000]);assert_eq!(o.denominator(),10000);
        let tie=fit_material_pair(&a,&b,&[MaterialFitSample{output:0,input:0,value:25}],4).unwrap();
        assert_eq!(tie.second_weight,0);
    }
}


/// Exact-real analytical energy enclosure evaluated in f64. This is NOT
/// an outward-rounded machine enclosure or direct exact-code admission.
#[derive(Clone,Copy,Debug)]
pub struct AnalyticalEnergy {pub low:f64,pub high:f64}
impl AnalyticalEnergy {
    fn valid(&self)->bool{self.low.is_finite()&&self.high.is_finite()&&
        self.low>=0.&&self.low<=self.high}
    pub fn from_amplitude(field:crate::angular_spectrum::Complex,error:f64)->Result<Self,&'static str>{
        if !field.re.is_finite()||!field.im.is_finite()||!error.is_finite()||error<0.{
            return Err("analytical amplitude domain")
        }
        let a=field.re.hypot(field.im);
        let value=Self{low:(a-error).max(0.).powi(2),high:(a+error).powi(2)};
        if !value.valid(){return Err("analytical power range")}Ok(value)
    }
}
#[derive(Clone,Copy,Debug)]
pub struct RegionalCoherentEndpoint{
    pub bin:usize,pub mode:usize,
    pub observation:crate::angular_spectrum::RegionalObservation,
}
impl SpectralObserver{
    /// Actual regional/chirp observer composition. Inputs share the
    /// caller-declared energy normalization and orthogonal mode weights.
    /// Error bounds sum before power, then detector weights are nonnegative.
    /// Source quadrature, phase evaluation, material model error and f64
    /// roundoff must be bounded separately before exact publication.
    pub fn observe_regional(&self,diffuse:&[AnalyticalEnergy],mode_weights:&[f64],
        contributions:&[RegionalCoherentEndpoint])->Result<Vec<AnalyticalEnergy>,&'static str>{
        if diffuse.len()!=self.bins||diffuse.iter().any(|v|!v.valid())||
            mode_weights.len()>1_000_000||contributions.len()>1_000_000||
            mode_weights.iter().any(|v|!v.is_finite()||*v<0.){
            return Err("regional spectral domain")
        }
        let mut energy=diffuse.to_vec();
        let mut groups=BTreeMap::<(usize,usize),([f64;2],f64)>::new();
        for c in contributions{
            let v=c.observation;
            if c.bin>=self.bins||c.mode>=mode_weights.len()||!v.field.re.is_finite()||
                !v.field.im.is_finite()||!v.model_error.is_finite()||v.model_error<0.{
                return Err("regional coherent endpoint")
            }
            let (a,e)=groups.entry((c.bin,c.mode)).or_insert(([0.;2],0.));
            a[0]+=v.field.re;a[1]+=v.field.im;*e+=v.model_error;
        }
        for ((bin,mode),(a,e)) in groups{
            let p=AnalyticalEnergy::from_amplitude(crate::angular_spectrum::Complex{re:a[0],im:a[1]},e)?;
            energy[bin].low+=mode_weights[mode]*p.low;
            energy[bin].high+=mode_weights[mode]*p.high;
        }
        if energy.iter().any(|v|!v.valid()){return Err("regional energy range")}
        let den=self.denominator as f64;
        self.rows.iter().map(|row|{
            let mut out=AnalyticalEnergy{low:0.,high:0.};
            for (&w,e) in row.iter().zip(&energy){
                let w=w as f64/den;out.low+=w*e.low;out.high+=w*e.high;
            }
            if !out.valid(){return Err("regional observer range")}Ok(out)
        }).collect()
    }
}
#[cfg(test)]
mod regional_observer_tests{
    use super::*;
    use crate::angular_spectrum::{Complex,RegionalObservation};
    #[test]fn coherent_cancellation_envelope_then_diffuse(){
        let o=SpectralObserver::compile(vec![vec![1,2]],1,&[]).unwrap();
        let v=|re|RegionalCoherentEndpoint{bin:0,mode:0,
            observation:RegionalObservation{field:Complex{re,im:0.},model_error:0.1,terms:3}};
        let r=o.observe_regional(&[AnalyticalEnergy{low:1.,high:1.},AnalyticalEnergy{low:2.,high:2.}],
            &[1.],&[v(1.),v(-1.)]).unwrap();
        assert_eq!(r[0].low,5.);assert!((r[0].high-5.04).abs()<1e-12);
        assert!(o.observe_regional(&[],&[1.],&[v(1.)]).is_err());
    }
}
