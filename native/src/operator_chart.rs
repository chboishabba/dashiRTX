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
