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
    /// Compile paired lower/upper detector rows, including complete
    /// finite learned-response residuals in reverse physical order.
    /// The returned observers share a common exact denominator.
    /// Exact-only compilation refuses a Certified stage.
    pub fn compile_enclosed_stages(mut rows:Vec<Vec<EnergyInterval>>,denominator:u128,
        chain:&[SpectralStage<'_>])->Result<(Self,Self),&'static str>{
        let n=rows.first().ok_or("empty detector family")?.len();
        if n==0||n>4096||rows.len()>4096||denominator==0||
            rows.iter().any(|r|r.len()!=n){return Err("spectral observer domain")}
        let mut den=denominator;
        for stage in chain.iter().rev(){
            den=spectral_mul(den,stage.denominator())?;
            rows=rows.iter().map(|r|stage.pull_enclosed(r)).collect::<Result<Vec<_>,_>>()?;
        }
        let lower=rows.iter().map(|r|r.iter().map(|v|v.low).collect()).collect();
        let upper=rows.iter().map(|r|r.iter().map(|v|v.high).collect()).collect();
        Ok((Self{rows:lower,denominator:den,bins:n},Self{rows:upper,denominator:den,bins:n}))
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
        if lo.iter().zip(hi).any(|(&l,&h)|l>h){return Err("observer interval order")}
        let mut out=Vec::new();
        for (&l,&h) in lo.iter().zip(hi){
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
    Certified(&'a CertifiedMaterialMixture<'a>),
}
impl SpectralStage<'_>{
    fn denominator(&self)->u128{match self{
        Self::Material(m)=>m.denominator(),Self::Mixture(m)=>m.denominator(),
        Self::Certified(m)=>m.denominator()
    }}
    fn pull(&self,w:&[u128])->Result<Vec<u128>,&'static str>{match self{
        Self::Material(m)=>m.pull_detector(w),Self::Mixture(m)=>m.pull_detector(w),
        Self::Certified(_)=>Err("certified material requires bounded observer")
    }}
    // Positivity of every admitted reference operator gives monotonicity
    // in the detector coordinates. Certified response uncertainty is
    // included at EVERY stage, not just the terminal material.
    fn pull_enclosed(&self,w:&[EnergyInterval])->Result<Vec<EnergyInterval>,&'static str>{
        let lo:Vec<_>=w.iter().map(|v|v.low).collect();
        let hi:Vec<_>=w.iter().map(|v|v.high).collect();
        match self{
            Self::Certified(m)=>{
                let lower=m.pull_detector_bounds(&lo)?;
                let upper=m.pull_detector_bounds(&hi)?;
                lower.into_iter().zip(upper).map(|(l,h)|EnergyInterval::new(l.low,h.high)).collect()
            },
            _=>{
                let lower=self.pull(&lo)?;let upper=self.pull(&hi)?;
                lower.into_iter().zip(upper).map(|(l,h)|EnergyInterval::new(l,h)).collect()
            }
        }
    }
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


/// Exact nonnegative interval in explicitly declared common numerator units.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct EnergyInterval {low:u128,high:u128}
impl EnergyInterval{
    pub fn new(low:u128,high:u128)->Result<Self,&'static str>{
        if low>high{return Err("energy interval order")}Ok(Self{low,high})
    }
    pub fn exact(x:u128)->Self{Self{low:x,high:x}}
    pub fn endpoints(self)->(u128,u128){(self.low,self.high)}
    /// Checked addition of nonnegative energy in the SAME numerator units.
    pub fn add(self,b:Self)->Result<Self,&'static str>{
        Self::new(spectral_add(self.low,b.low)?,spectral_add(self.high,b.high)?)
    }
    fn scale(self,w:u128)->Result<Self,&'static str>{
        Self::new(spectral_mul(self.low,w)?,spectral_mul(self.high,w)?)
    }
}
/// Complete finite-reference residual certificate for the existing convex
/// decoded spectral operator. The caller supplies a calibrated enclosure
/// of EVERY response entry in the anchors' common numerator units,
/// row-major (output,input). No assertion about unsampled wavelengths,
/// angles, physical calibration, or generalization beyond that carrier.
pub struct CertifiedMaterialMixture<'a>{
    mixture:MaterialMixture<'a>,column_l1:Vec<u128>,checked_entries:usize,
}
impl<'a> CertifiedMaterialMixture<'a>{
    /// Full finite reference acquisition, charged explicitly before reuse.
    /// All matrices in the supplied box are nonnegative and passive:
    /// the upper column sum must fit the original material denominator.
    pub fn certify(mixture:MaterialMixture<'a>,reference:&[EnergyInterval],
        entry_budget:usize)->Result<Self,&'static str>{
        let n=mixture.bins;
        let count=n.checked_mul(n).ok_or("material certificate extent")?;
        if count>entry_budget||count>1_000_000||reference.len()!=count{
            return Err("material certificate coverage or budget")
        }
        let base=mixture.terms[0].0.denominator();
        let mut column_l1=vec![0u128;n];let mut column_high=vec![0u128;n];
        for i in 0..n{for j in 0..n{
            let bound=reference[i*n+j];
            column_high[j]=spectral_add(column_high[j],bound.high)?;
            if column_high[j]>base{return Err("material reference not uniformly passive")}
            let mut nominal=0u128;
            for (m,w) in &mixture.terms{
                if *w!=0{nominal=spectral_add(nominal,spectral_mul(*w,m.entry(i,j)?)?)?;}
            }
            let lo=spectral_mul(bound.low,mixture.weight_den)?;
            let hi=spectral_mul(bound.high,mixture.weight_den)?;
            let error=nominal.abs_diff(lo).max(nominal.abs_diff(hi));
            column_l1[j]=spectral_add(column_l1[j],error)?;
        }}
        Ok(Self{mixture,column_l1,checked_entries:count})
    }
    pub fn denominator(&self)->u128{self.mixture.denominator()}
    pub fn checked_entries(&self)->usize{self.checked_entries}
    pub fn column_residual_numerators(&self)->&[u128]{&self.column_l1}
    /// Pull any nonnegative detector through the SAME certified mixture.
    /// |w^T(A-M)_j| <= max_i(w_i) * sum_i |A_ij-M_ij|.
    /// Positivity and passivity give independent endpoint caps.
    pub fn pull_detector_bounds(&self,detector:&[u128])->Result<Vec<EnergyInterval>,&'static str>{
        let nominal=self.mixture.pull_detector(detector)?;
        let max_weight=*detector.iter().max().ok_or("material detector extent")?;
        let cap=spectral_mul(max_weight,self.denominator())?;
        nominal.into_iter().zip(&self.column_l1).map(|(v,&e)|{
            let radius=spectral_mul(max_weight,e)?;
            EnergyInterval::new(v.saturating_sub(radius),v.saturating_add(radius).min(cap))
        }).collect()
    }
    /// Source and detector denominators are explicit. A caller can pass
    /// the resulting enclosure directly to the existing terminal admission.
    pub fn observe_detector_bounds(&self,detector:&[u128],detector_den:u128,
        source:&[EnergyInterval],source_den:u128)->Result<(EnergyInterval,u128),&'static str>{
        if detector_den==0||source_den==0||source.len()!=self.mixture.bins{
            return Err("material bounded observation domain")
        }
        let rows=self.pull_detector_bounds(detector)?;
        let mut out=EnergyInterval::exact(0);
        for (row,x) in rows.into_iter().zip(source){
            out=out.add(EnergyInterval::new(spectral_mul(row.low,x.low)?,
                spectral_mul(row.high,x.high)?)?)?;
        }
        let den=spectral_mul(spectral_mul(self.denominator(),detector_den)?,source_den)?;
        Ok((out,den))
    }
    /// Full spectral output enclosure, retaining the original low-rank
    /// material apply. A common L1 residual cap encloses every output;
    /// detector-specific pulling is generally tighter. Output numerators
    /// have denominator self.denominator() * source_den.
    pub fn apply_bounds(&self,source:&[EnergyInterval],source_den:u128)
        ->Result<(Vec<EnergyInterval>,u128),&'static str>{
        if source_den==0||source.len()!=self.mixture.bins{return Err("material bounded source domain")}
        let lo:Vec<_>=source.iter().map(|x|x.low).collect();
        let hi:Vec<_>=source.iter().map(|x|x.high).collect();
        let lower=self.mixture.apply(&lo)?;let upper=self.mixture.apply(&hi)?;
        let mut radius=0u128;let mut mass=0u128;
        for (&e,&x) in self.column_l1.iter().zip(&hi){
            radius=spectral_add(radius,spectral_mul(e,x)?)?;
            mass=spectral_add(mass,x)?;
        }
        let cap=spectral_mul(mass,self.denominator())?;
        let bounds=lower.into_iter().zip(upper).map(|(l,h)|
            EnergyInterval::new(l.saturating_sub(radius),h.saturating_add(radius).min(cap)))
            .collect::<Result<Vec<_>,_>>()?;
        Ok((bounds,spectral_mul(self.denominator(),source_den)?))
    }
}
#[cfg(test)]
mod material_certificate_tests{
    use super::*;
    #[test]fn bounded_reverse_chain_retains_each_material_residual(){
        let a=SpectralMaterial::compile(vec![2,4],vec![],vec![],10).unwrap();
        let b=SpectralMaterial::compile(vec![6,8],vec![],vec![],10).unwrap();
        let mix=||MaterialMixture::compile(vec![(&a,1),(&b,1)],2).unwrap();
        let r1=[3,1,1,7].map(EnergyInterval::exact);
        let r2=[5,1,0,4].map(EnergyInterval::exact);
        let c1=CertifiedMaterialMixture::certify(mix(),&r1,4).unwrap();
        let c2=CertifiedMaterialMixture::certify(mix(),&r2,4).unwrap();
        let exact=SpectralMaterial::compile(vec![8,5],vec![],vec![],10).unwrap();
        let chain=[SpectralStage::Certified(&c1),SpectralStage::Material(&exact),
            SpectralStage::Certified(&c2)];
        assert!(SpectralObserver::compile_stages(vec![vec![1,2]],1,&chain).is_err());
        let rows=vec![vec![EnergyInterval::new(1,2).unwrap(),EnergyInterval::exact(2)]];
        let (lo,hi)=SpectralObserver::compile_enclosed_stages(rows,1,&chain).unwrap();
        assert_eq!(lo.denominator(),4000);assert_eq!(hi.denominator(),4000);
        let x=[3,5];let y=[3*x[0]+x[1],x[0]+7*x[1]];
        let z=[8*y[0],5*y[1]];
        let t=[5*z[0]+z[1],4*z[1]];
        // Reference matrices have denominator 10; decoded mixtures
        // contribute one extra factor of 2 per stage to the receipt.
        for w in [1,2]{
            let actual=4*(w*t[0]+2*t[1]);
            assert!(lo.observe(&x).unwrap()[0]<=actual);
            assert!(actual<=hi.observe(&x).unwrap()[0]);
        }
    }
    #[test]fn finite_reference_residual_binds_unseen_entries(){
        let a=SpectralMaterial::compile(vec![20,40],vec![],vec![],100).unwrap();
        let b=SpectralMaterial::compile(vec![60,80],vec![],vec![],100).unwrap();
        let fit=fit_material_pair(&a,&b,&[MaterialFitSample{output:0,input:0,value:30}],100).unwrap();
        assert_eq!(fit.training_squared_error,0);
        let reference=[30,2,5,55].map(EnergyInterval::exact);
        assert!(CertifiedMaterialMixture::certify(fit.decode(&a,&b).unwrap(),&reference,3).is_err());
        assert!(CertifiedMaterialMixture::certify(fit.decode(&a,&b).unwrap(),&reference[..3],4).is_err());
        let bad=[100,2,5,55].map(EnergyInterval::exact);
        assert!(CertifiedMaterialMixture::certify(fit.decode(&a,&b).unwrap(),&bad,4).is_err());
        let cert=CertifiedMaterialMixture::certify(fit.decode(&a,&b).unwrap(),&reference,4).unwrap();
        assert_eq!(cert.checked_entries(),4);
        assert_eq!(cert.column_residual_numerators(),&[500,700]);
        let src=[EnergyInterval::new(3,4).unwrap(),EnergyInterval::new(5,6).unwrap()];
        let rows=cert.pull_detector_bounds(&[1,2]).unwrap();
        for (row,exact) in rows.into_iter().zip([4000,11200]){
            assert!(row.low<=exact&&exact<=row.high);
        }
        let (obs,den)=cert.observe_detector_bounds(&[1,2],1,&src,1).unwrap();
        assert_eq!(den,10000);
        for x in 3..=4{for y in 5..=6{
            let actual=(40*x+112*y)*100;
            assert!(obs.low<=actual&&actual<=obs.high);
        }}
        let (outputs,den)=cert.apply_bounds(&src,1).unwrap();assert_eq!(den,10000);
        for x in 3..=4{for y in 5..=6{
            for (bound,actual) in outputs.iter().zip([(30*x+2*y)*100,(5*x+55*y)*100]){
                assert!(bound.low<=actual&&actual<=bound.high);
            }
        }}
    }
}

/// Integer complex rectangle; coordinates share one declared amplitude unit.
/// Sum rectangles before squaring within each coherent mode.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct WaveBox{re:[i128;2],im:[i128;2]}
impl WaveBox{
    pub fn new(re:[i128;2],im:[i128;2])->Result<Self,&'static str>{
        if re[0]>re[1]||im[0]>im[1]{return Err("wave interval order")}Ok(Self{re,im})
    }
    pub fn exact(w:crate::wave_chart::Wave)->Self{Self{re:[w.re;2],im:[w.im;2]}}
    pub fn around(w:crate::wave_chart::Wave,radius:i128)->Result<Self,&'static str>{
        if radius<0{return Err("wave error radius")}
        let enclose=|x:i128|->Result<[i128;2],&'static str>{
            Ok([x.checked_sub(radius).ok_or("wave lower overflow")?,
                x.checked_add(radius).ok_or("wave upper overflow")?])
        };
        Self::new(enclose(w.re)?,enclose(w.im)?)
    }
    fn add(self,b:Self)->Result<Self,&'static str>{
        let a=|x:i128,y:i128|x.checked_add(y).ok_or("wave interval overflow");
        Self::new([a(self.re[0],b.re[0])?,a(self.re[1],b.re[1])?],
                  [a(self.im[0],b.im[0])?,a(self.im[1],b.im[1])?])
    }
    pub fn power(self)->Result<EnergyInterval,&'static str>{
        let sq=|v:[i128;2]|->Result<EnergyInterval,&'static str>{
            let a=v[0].unsigned_abs();let b=v[1].unsigned_abs();
            let l=if v[0]<=0&&v[1]>=0{0}else{a.min(b)};let h=a.max(b);
            EnergyInterval::new(spectral_mul(l,l)?,spectral_mul(h,h)?)
        };
        sq(self.re)?.add(sq(self.im)?)
    }
}
#[derive(Clone,Copy,Debug)]
pub struct BoundedEndpoint{pub bin:usize,pub mode:usize,pub field:WaveBox}
impl SpectralObserver{
    /// Exact finite output enclosure. The input energy numerators and
    /// squared wave coordinates (after integer mode weighting) must share
    /// energy_den. No floating-point producer is implicitly certified.
    pub fn observe_bounds(&self,diffuse:&[EnergyInterval],mode_weights:&[u128],
        fields:&[BoundedEndpoint],energy_den:u128)
        ->Result<(Vec<EnergyInterval>,u128),&'static str>{
        if energy_den==0{return Err("bounded energy denominator")}
        let energy=collect_energy_bounds(self.bins,diffuse,mode_weights,fields)?;
        let den=spectral_mul(self.denominator,energy_den)?;
        let rows=self.rows.iter().map(|r|r.iter().zip(&energy).try_fold(EnergyInterval::exact(0),
            |a,(&w,&b)|a.add(b.scale(w)?))).collect::<Result<Vec<_>,_>>()?;
        Ok((rows,den))
    }
}

/// Nearest-code, ties upward, clipped sRGB transfer. Each constant is
/// ceil(2^40 * exact transition preimage). Generated using integer powers,
/// not libm. Only the display transfer and explicitly declared linear RGB
/// or D65 XYZ are covered; no HDR, adaptation or perceptual gamut mapping.
pub const DISPLAY_SCALE:u128=1u128<<40;
const SRGB8_CUTS:[u64;255]=[
    166865724,500597172,834328620,1168060068,1501791515,1835522963,
    2169254411,2502985859,2836717306,3170448754,3505573918,3858471460,
    4231267017,4624268863,5037778375,5472090427,5927493750,6404271265,
    6902700384,7423053285,7965597170,8530594498,9118303206,9728976909,
    10362865087,11020213263,11701263165,12406252876,13135416980,13888986696,
    14667190001,15470251751,16298393791,17151835062,18030791696,18935477117,
    19866102123,20822874973,21806001468,22815685027,23852126755,24915525518,
    26006078003,27123978785,28269420382,29442593316,30643686164,31872885612,
    33130376504,34416341891,35730963075,37074419652,38446889558,39848549106,
    41279573024,42740134497,44230405198,45750555325,47300753636,48881167476,
    50491962814,52133304267,53805355135,55508277425,57242231876,59007377991,
    60803874056,62631877170,64491543264,66383027126,68306482422,70262061718,
    72249916501,74270197201,76323053205,78408632881,80527083595,82678551728,
    84863182694,87081120957,89332510048,91617492577,93936210256,96288803906,
    98675413478,101096178063,103551235906,106040724425,108564780218,111123539077,
    113717136003,116345705217,119009380171,121708293561,124442577336,127212362714,
    130017780185,132858959530,135736029826,138649119457,141598356125,144583866857,
    147605778019,150664215320,153759303825,156891167961,160059931528,163265717704,
    166508649056,169788847550,173106434552,176461530843,179854256622,183284731515,
    186753074583,190259404325,193803838693,197386495090,201007490381,204666940902,
    208364962459,212101670342,215877179328,219691603684,223545057180,227437653087,
    231369504188,235340722783,239351420692,243401709263,247491699376,251621501447,
    255791225436,260000980850,264250876750,268541021752,272871524036,277242491347,
    281654031003,286106249896,290599254501,295133150876,299708044667,304324041115,
    308981245059,313679760936,318419692792,323201144280,328024218669,332889018841,
    337795647304,342744206186,347734797245,352767521871,357842481091,362959775566,
    368119505605,373321771158,378566671827,383854306864,389184775179,394558175337,
    399974605567,405434163764,410936947488,416483053972,422072580121,427705622518,
    433382277425,439102640786,444866808231,450674875078,456526936334,462423086701,
    468363420575,474348032053,480377014930,486450462707,492568468589,498731125492,
    504938526040,511190762573,517487927144,523830111525,530217407210,536649905413,
    543127697074,549650872860,556219523165,562833738118,569493607579,576199221143,
    582950668144,589748037655,596591418490,603480899208,610416568112,617398513254,
    624426822435,631501583205,638622882871,645790808491,653005446885,660266884626,
    667575208051,674930503258,682332856109,689782352232,697279077022,704823115644,
    712414553032,720053473892,727739962707,735474103733,743255981003,751085678330,
    758963279307,766888867307,774862525489,782884336795,790954383954,799072749483,
    807239515685,815454764659,823718578292,832031038266,840392226056,848802222937,
    857261109976,865768968045,874325877811,882931919745,891587174120,900291721015,
    909045640311,917849011698,926701914674,935604428544,944556632425,953558605245,
    962610425745,971712172480,980863923819,990065757947,999317752869,1008619986406,
    1017972536199,1027375479710,1036828894222,1046332856843,1055887444503,1065492733958,
    1075148801790,1084855724407,1094613578046,
];
fn grid_code(x:u128)->u8{SRGB8_CUTS.partition_point(|&v|v as u128<=x) as u8}
/// Exact floor/ceiling of clipped rational value on the Q40 display grid.
/// Fallback long division avoids overflowing numerator*2^40.
fn display_grid(num:u128,den:u128)->Result<(u128,u128),&'static str>{
    if den==0{return Err("display denominator")}
    if num>=den{return Ok((DISPLAY_SCALE,DISPLAY_SCALE))}
    let (q,r)=if let Some(v)=num.checked_mul(DISPLAY_SCALE){(v/den,v%den)}else{
        let mut r=num;let mut q=0u128;
        for _ in 0..40{
            q*=2;
            if r>=den-r{r-=den-r;q+=1;}else{r+=r;}
        }
        (q,r)
    };
    Ok((q,q+u128::from(r!=0)))
}
pub fn admit_srgb_channel(x:EnergyInterval,den:u128)->Result<Option<u8>,&'static str>{
    let lo=grid_code(display_grid(x.low,den)?.0);
    let hi=grid_code(display_grid(x.high,den)?.1);
    Ok(if lo==hi{Some(lo)}else{None})
}
pub fn admit_linear_srgb(x:[EnergyInterval;3],den:u128)->Result<Option<[u8;3]>,&'static str>{
    let mut out=[0;3];let mut complete=true;
    for (i,v) in x.into_iter().enumerate(){
        match admit_srgb_channel(v,den)?{Some(code)=>out[i]=code,None=>complete=false}
    }
    Ok(if complete{Some(out)}else{None})
}
/// D65 XYZ -> clipped linear sRGB, exact rational matrix from W3C CSS
/// Color 4 sample conversion (IEC 61966-2-1 primaries). Negative weights
/// reverse the endpoint selection. Clipping is the chosen policy, not
/// perceptual CSS gamut mapping. XYZ must already have D65 normalization.
pub fn admit_xyz_srgb(x:[EnergyInterval;3],den:u128)->Result<Option<[u8;3]>,&'static str>{
    if den==0{return Err("XYZ denominator")}
    let matrix=[([25662i64,-12173,-3948],7918u128),
                ([-851781,1648619,36519],878810),([705,-2585,13395],12673)];
    let mut out=[0;3];let mut complete=true;
    for (i,(row,d)) in matrix.into_iter().enumerate(){
        let(mut lp,mut ln,mut hp,mut hn)=(0u128,0u128,0u128,0u128);
        for (&w,v) in row.iter().zip(x){
            let c=w.unsigned_abs() as u128;
            if w>=0{lp=spectral_add(lp,spectral_mul(c,v.low)?)?;
                hp=spectral_add(hp,spectral_mul(c,v.high)?)?;}
            else{ln=spectral_add(ln,spectral_mul(c,v.high)?)?;
                hn=spectral_add(hn,spectral_mul(c,v.low)?)?;}
        }
        let v=EnergyInterval::new(lp.saturating_sub(ln),hp.saturating_sub(hn))?;
        match admit_srgb_channel(v,spectral_mul(den,d)?)?{
            Some(code)=>out[i]=code,None=>complete=false
        }
    }
    Ok(if complete{Some(out)}else{None})
}
#[cfg(test)]
mod exact_display_tests{
    use super::*;
    use crate::wave_chart::Wave;
    #[test]fn all_grid_transitions_and_overflow_safe_division(){
        for (i,&v) in SRGB8_CUTS.iter().enumerate(){
            let v=v as u128;
            assert_eq!(admit_srgb_channel(EnergyInterval::exact(v-1),DISPLAY_SCALE).unwrap(),Some(i as u8));
            assert_eq!(admit_srgb_channel(EnergyInterval::exact(v),DISPLAY_SCALE).unwrap(),Some((i+1) as u8));
            assert_eq!(admit_srgb_channel(EnergyInterval::new(v-1,v).unwrap(),DISPLAY_SCALE).unwrap(),None);
        }
        assert_eq!(display_grid(u128::MAX/2,u128::MAX).unwrap(),(DISPLAY_SCALE/2-1,DISPLAY_SCALE/2));
        assert_eq!(admit_linear_srgb([EnergyInterval::exact(0),EnergyInterval::exact(1),
            EnergyInterval::exact(2)],1).unwrap(),Some([0,255,255]));
        assert_eq!(admit_xyz_srgb([EnergyInterval::exact(0);3],1).unwrap(),Some([0;3]));
    }
    #[test]fn signed_boxes_and_passive_observer(){
        let o=SpectralObserver::compile(vec![vec![1,2]],1,&[]).unwrap();
        let a=WaveBox::around(Wave{re:4,im:0},1).unwrap();
        let b=WaveBox::exact(Wave{re:-4,im:0});
        let f=[BoundedEndpoint{bin:0,mode:0,field:a},BoundedEndpoint{bin:0,mode:0,field:b}];
        let (v,d)=o.observe_bounds(&[EnergyInterval::exact(1),EnergyInterval::exact(2)],&[1],&f,100).unwrap();
        assert_eq!(d,100);assert_eq!(v[0].endpoints(),(5,7));
        assert!(WaveBox::exact(Wave{re:i128::MIN,im:0}).power().is_err());
    }
}


/// Existing pulled amplitude row plus the source's certified integer
/// estimate and L1 residual for each source coordinate. Rows are built
/// from Chart::pull_index().endpoint(), retaining structural incidence.
#[derive(Clone,Copy)]
pub struct PulledSpectralEndpoint<'a>{
    pub bin:usize,pub mode:usize,pub row:&'a crate::wave_chart::PulledRow,
    pub source:&'a [crate::wave_chart::Wave],pub source_error:&'a [i128],
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct PulledSpectralWork{pub rows:usize,pub coefficient_visits:usize}
impl SpectralObserver{
    /// Actual existing wave producer -> exact amplitude box -> energy
    /// enclosure -> pulled spectral detector. Geometry/weight errors must
    /// be accounted for in the input residual or a separately certified
    /// row; the original integer chart's weights themselves are exact.
    pub fn observe_pulled(&self,diffuse:&[EnergyInterval],mode_weights:&[u128],
        demands:&[PulledSpectralEndpoint<'_>],energy_den:u128)
        ->Result<(Vec<EnergyInterval>,u128,PulledSpectralWork),&'static str>{
        if demands.len()>1_000_000{return Err("pulled endpoint budget")}
        let mut fields=Vec::with_capacity(demands.len());let mut work=PulledSpectralWork::default();
        for d in demands{
            if d.bin>=self.bins||d.mode>=mode_weights.len()||d.source.len()!=d.source_error.len(){
                return Err("pulled endpoint domain")
            }
            let value=d.row.observe(|i|d.source.get(i).copied().ok_or("pulled source index"))?;
            let radius=d.row.source_error_bound(|i|d.source_error.get(i).copied().ok_or("pulled error index"))?;
            fields.push(BoundedEndpoint{bin:d.bin,mode:d.mode,field:WaveBox::around(value,radius)?});
            work.rows+=1;
            work.coefficient_visits=work.coefficient_visits.checked_add(
                d.row.coefficients.len().checked_mul(2).ok_or("pulled work overflow")?)
                .ok_or("pulled work overflow")?;
        }
        let (out,den)=self.observe_bounds(diffuse,mode_weights,&fields,energy_den)?;
        Ok((out,den,work))
    }
}
#[cfg(test)]
mod pulled_spectral_tests{
    use super::*;
    use crate::wave_chart::{Chart,Layer,Edge,Wave};
    #[test]fn actual_wave_producer_to_terminal_code(){
        let chart=Chart::new(2,vec![Layer{outputs:2,edges:vec![
            Edge{from:0,to:0,weight:Wave::ONE},Edge{from:1,to:0,weight:Wave::ONE},
            Edge{from:0,to:1,weight:Wave::ONE},Edge{from:1,to:1,weight:Wave{re:-1,im:0}}]}]).unwrap();
        let index=chart.pull_index();
        let a=index.endpoint(0).unwrap();let b=index.endpoint(1).unwrap();
        let input=[Wave{re:4,im:0},Wave{re:-4,im:0}];let error=[0,0];
        let o=SpectralObserver::compile(vec![vec![1,0],vec![0,1],vec![0,1]],1,&[]).unwrap();
        let demands=[PulledSpectralEndpoint{bin:0,mode:0,row:&a,source:&input,source_error:&error},
            PulledSpectralEndpoint{bin:1,mode:0,row:&b,source:&input,source_error:&error}];
        let (v,d,w)=o.observe_pulled(&[EnergyInterval::exact(0);2],&[1],&demands,64).unwrap();
        assert_eq!(w.coefficient_visits,8);
        assert_eq!(admit_linear_srgb(v.try_into().unwrap(),d).unwrap(),Some([0,255,255]));
        let actual=chart.evaluate(&input).unwrap();
        assert_eq!(actual.states.last().unwrap()[1].power(),Some(64));
        let error=[1,0];
        let d2=[PulledSpectralEndpoint{source_error:&error,..demands[0]},
            PulledSpectralEndpoint{source_error:&error,..demands[1]}];
        let (v,d,_)=o.observe_pulled(&[EnergyInterval::exact(0);2],&[1],&d2,64).unwrap();
        assert_eq!(admit_linear_srgb(v.try_into().unwrap(),d).unwrap(),None);
    }
}


// One common coherent-energy owner for exact detector and sampled CIE
// consumers. The physical producer supplies common units and mode identity.
fn collect_energy_bounds(bins:usize,diffuse:&[EnergyInterval],mode_weights:&[u128],
    fields:&[BoundedEndpoint])->Result<Vec<EnergyInterval>,&'static str>{
    if diffuse.len()!=bins||mode_weights.len()>1_000_000||fields.len()>1_000_000{
        return Err("bounded observer domain")
    }
    let mut energy=diffuse.to_vec();
    let mut sums=BTreeMap::<(usize,usize),WaveBox>::new();
    for f in fields{
        if f.bin>=bins||f.mode>=mode_weights.len(){return Err("bounded endpoint index")}
        let a=sums.entry((f.bin,f.mode)).or_insert(WaveBox::exact(crate::wave_chart::Wave::ZERO));
        *a=a.add(f.field)?;
    }
    for ((bin,mode),a) in sums{
        energy[bin]=energy[bin].add(a.power()?.scale(mode_weights[mode])?)?;
    }
    Ok(energy)
}
impl EnergyInterval{
    /// Unclipped rational regrid. In contrast to display_grid, XYZ and
    /// physical energy may exceed one. Integer part is preserved.
    /// Avoids denominator blowup when Q80 coherent energy is multiplied
    /// by colour matching rows and the signed XYZ matrix.
    pub fn regrid_q40(self,den:u128)->Result<Self,&'static str>{
        if den==0{return Err("energy denominator")}
        let split=|v:u128|->Result<(u128,u128),&'static str>{
            let whole=spectral_mul(v/den,DISPLAY_SCALE)?;
            let (a,b)=display_grid(v%den,den)?;
            Ok((spectral_add(whole,a)?,spectral_add(whole,b)?))
        };
        Self::new(split(self.low)?.0,split(self.high)?.1)
    }
}

/// Exact decimal parser for published, nonnegative colour matching
/// coefficients (including scientific notation). Refuses unsupported
/// precision rather than parsing through f64. No claim of source identity
/// from structure alone; use the adjacent pinned SHA-256 verifier.
fn decimal_coefficient(s:&str)->Result<EnergyInterval,&'static str>{
    let mut parts=s.trim().split(|c|c=='e'||c=='E');
    let m=parts.next().ok_or("CIE decimal")?;
    let exp=match parts.next(){None=>0,Some(e)=>e.parse::<i32>().map_err(|_|"CIE exponent")?};
    if parts.next().is_some()||!(-38..=38).contains(&exp){return Err("CIE exponent")}
    let mut number=0u128;let mut fraction=0i32;let mut dot=false;let mut digits=0;
    for ch in m.bytes(){
        if ch==b'.'&&!dot{dot=true;continue}
        if !ch.is_ascii_digit(){return Err("CIE decimal")}
        digits+=1;
        number=spectral_add(spectral_mul(number,10)?,(ch-b'0') as u128)?;
        if dot{fraction+=1;}
        if digits>38{return Err("CIE precision")}
    }
    if digits==0{return Err("CIE decimal")}
    let p=exp-fraction;
    if !(-38..=38).contains(&p){return Err("CIE precision")}
    let d=10u128.checked_pow(p.unsigned_abs()).ok_or("CIE decimal scale")?;
    let (n,den)=if p>=0{(spectral_mul(number,d)?,1)}else{(number,d)};
    EnergyInterval::exact(n).regrid_q40(den)
}

/// CIE 1931 2-degree 360..830 nm, integer wavelength sample grid.
/// Source: CIE 018:2019 Table 6, DOI 10.25039/CIE.DS.xvudnb9b.
/// Shape validation is NOT checksum validation.
pub struct Cie1931Samples{rows:[Vec<EnergyInterval>;3]}
#[derive(Clone,Copy,Debug)]
pub enum CieSupport{
    /// Each input bin is energy at the exact tabulated wavelength.
    PointSamples,
    /// Integrated energy over centered 1 nm cells. For the published
    /// piecewise-linear interpolation, the matching function lies in
    /// the hull of adjacent samples (zero outside the table).
    HalfNmCells,
}
impl Cie1931Samples{
    pub const BINS:usize=471;
    /// Byte-pinned CIE 2019 table, separately licensed CC BY-SA 4.0.
    /// See native/data/README.md; verify checksum in the release preflight.
    pub fn bundled()->Result<Self,&'static str>{
        Self::parse_csv(include_str!("../data/CIE_xyz_1931_2deg.csv"))
    }
    pub fn parse_csv(csv:&str)->Result<Self,&'static str>{
        if csv.len()>128_000{return Err("CIE table extent")}
        let mut rows:[Vec<EnergyInterval>;3]=std::array::from_fn(|_|Vec::with_capacity(Self::BINS));
        for (i,line) in csv.lines().enumerate(){
            if i>=Self::BINS{return Err("CIE wavelength extent")}
            let mut cells=line.split(',');
            let nm=cells.next().ok_or("CIE wavelength")?.trim().parse::<usize>().map_err(|_|"CIE wavelength")?;
            if nm!=360+i{return Err("CIE wavelength grid")}
            for row in &mut rows{
                row.push(decimal_coefficient(cells.next().ok_or("CIE row extent")?)?);
            }
            if cells.next().is_some(){return Err("CIE row extent")}
        }
        if rows[0].len()!=Self::BINS{return Err("CIE incomplete table")}
        Ok(Self{rows})
    }
    pub fn compile(&self,support:CieSupport,chain:&[SpectralStage<'_>])
      ->Result<Cie1931Observer,&'static str>{
        let mut rows=vec![Vec::new();3];
        for (j,row) in self.rows.iter().enumerate(){
            for i in 0..Self::BINS{
                let mut v=row[i];
                if matches!(support,CieSupport::HalfNmCells){
                    for k in [i.checked_sub(1),i.checked_add(1).filter(|&x|x<Self::BINS)]{
                        let w=k.map_or(EnergyInterval::exact(0),|k|row[k]);
                        v=EnergyInterval::new(v.low.min(w.low),v.high.max(w.high))?;
                    }
                }
                rows[j].push(v);
            }
        }
        let (lower,upper)=SpectralObserver::compile_enclosed_stages(rows,DISPLAY_SCALE,chain)?;
        Ok(Cie1931Observer{lower,upper})
    }
}
pub struct Cie1931Observer{lower:SpectralObserver,upper:SpectralObserver}
impl Cie1931Observer{
    /// XYZ in Q40, for caller-normalized energy. No implicit white
    /// adaptation, luminous efficacy, source quadrature or exposure.
    /// Positive material response transports both detector row bounds.
    pub fn observe_xyz(&self,diffuse:&[EnergyInterval],mode_weights:&[u128],
        fields:&[BoundedEndpoint],energy_den:u128)->Result<[EnergyInterval;3],&'static str>{
        let energy=collect_energy_bounds(Cie1931Samples::BINS,diffuse,mode_weights,fields)?;
        let bins=energy.into_iter().map(|v|v.regrid_q40(energy_den)).collect::<Result<Vec<_>,_>>()?;
        let lo:Vec<_>=bins.iter().map(|v|v.low).collect();
        let hi:Vec<_>=bins.iter().map(|v|v.high).collect();
        let lower=self.lower.observe(&lo)?;let upper=self.upper.observe(&hi)?;
        let den=spectral_mul(self.lower.denominator(),DISPLAY_SCALE)?;
        let mut out=[EnergyInterval::exact(0);3];
        for i in 0..3{out[i]=EnergyInterval::new(lower[i],upper[i])?.regrid_q40(den)?;}
        Ok(out)
    }
    /// Use only when the supplied radiometry defines D65-normalized XYZ
    /// appropriate for the declared display transform.
    pub fn admit_d65_srgb(&self,diffuse:&[EnergyInterval],mode_weights:&[u128],
        fields:&[BoundedEndpoint],energy_den:u128)->Result<Option<[u8;3]>,&'static str>{
        admit_xyz_srgb(self.observe_xyz(diffuse,mode_weights,fields,energy_den)?,DISPLAY_SCALE)
    }
}
#[cfg(test)]
mod cie_sample_tests{
    use super::*;
    #[test]fn exact_decimal_and_unclipped_regrid(){
        assert_eq!(decimal_coefficient("1.25e-1").unwrap().endpoints(),(DISPLAY_SCALE/8,DISPLAY_SCALE/8));
        assert_eq!(EnergyInterval::new(3,5).unwrap().regrid_q40(2).unwrap().endpoints(),
            (3*DISPLAY_SCALE/2,5*DISPLAY_SCALE/2));
        assert!(decimal_coefficient("-1").is_err());
        assert!(Cie1931Samples::parse_csv("360,0,0,0").is_err());
    }
    #[test]fn synthetic_table_point_and_cell_observation(){
        // Synthetic shape fixture only; never called official CIE data.
        let csv=(360..=830).map(|n|format!("{n},{},0,0",if n==500{"1"}else{"0"}))
            .collect::<Vec<_>>().join("\n");
        let table=Cie1931Samples::parse_csv(&csv).unwrap();
        let mut source=vec![EnergyInterval::exact(0);471];
        source[140]=EnergyInterval::exact(1u128<<80);
        let point=table.compile(CieSupport::PointSamples,&[]).unwrap();
        let cell=table.compile(CieSupport::HalfNmCells,&[]).unwrap();
        assert_eq!(point.observe_xyz(&source,&[],&[],1u128<<80).unwrap()[0].endpoints(),(DISPLAY_SCALE,DISPLAY_SCALE));
        assert_eq!(cell.observe_xyz(&source,&[],&[],1u128<<80).unwrap()[0].endpoints(),(0,DISPLAY_SCALE));
        assert!(point.observe_xyz(&source,&[],&[],0).is_err());
    }
}


#[cfg(test)]
mod bundled_cie_tests{
    use super::*;
    #[test]fn official_table_and_normalized_point(){
        let table=Cie1931Samples::bundled().unwrap();
        // CIE metadata sample row at 479 nm, exact decimal strings.
        for (j,s) in ["0.104297900000","0.1334528000000","0.856619300000"].iter().enumerate(){
            assert_eq!(table.rows[j][119],decimal_coefficient(s).unwrap());
        }
        let o=table.compile(CieSupport::PointSamples,&[]).unwrap();
        let mut energy=vec![EnergyInterval::exact(0);471];
        energy[119]=EnergyInterval::exact(1u128<<80);
        let xyz=o.observe_xyz(&energy,&[],&[],1u128<<80).unwrap();
        for j in 0..3{assert_eq!(xyz[j],table.rows[j][119]);}
        let c=table.compile(CieSupport::HalfNmCells,&[]).unwrap()
            .observe_xyz(&energy,&[],&[],1u128<<80).unwrap();
        for j in 0..3{
            assert!(c[j].low<=xyz[j].low&&xyz[j].high<=c[j].high);
        }
    }
}
