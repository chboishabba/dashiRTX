//! Causal block predictor charts with balanced ternary residual planes.
//! Exact wire bytes; zero distortion. Support masks and gated compact signs
//! are the codec, not a flat 27-symbol stream. No ANS, GPU or speed claim.
use crate::transport::LitSample;
const BLOCK:usize=64;
const MAX_BYTES:usize=4096*4096*3;
const MAGIC:&[u8;4]=b"DRT1";
#[derive(Clone,Copy)]
pub struct Reference<'a>{pub generation:u64,pub bytes:&'a[u8]}
#[derive(Clone,Debug,Default,PartialEq,Eq)]
pub struct Meter{
    pub raw_blocks:u64,pub copy_blocks:u64,pub sparse_blocks:u64,pub ternary_blocks:u64,
    pub reference_trials:u64,pub trit_trials:u64,pub active_trits:[u64;6],
    pub input_bytes:u64,pub packet_bytes:u64,
}
fn validate_refs(n:usize,refs:&[Reference<'_>],generation:u64)->Result<(),&'static str>{
    if n>MAX_BYTES||refs.len()>4{return Err("chart capacity");}
    for (i,r) in refs.iter().enumerate(){
        if r.bytes.len()!=n||r.generation>=generation||
           refs[..i].iter().any(|s|s.generation==r.generation){return Err("invalid causal reference");}
    }Ok(())
}
fn digits(mut x:i16)->[i8;6]{
    std::array::from_fn(|_|{let rem=x.rem_euclid(3);let t=if rem==2{-1}else{rem};x=(x-t)/3;t as i8})
}
fn put_mask(out:&mut Vec<u8>,m:u64,n:usize){out.extend_from_slice(&m.to_le_bytes()[..n.div_ceil(8)]);}
fn raw(x:&[u8])->Vec<u8>{let mut out=vec![0];out.extend_from_slice(x);out}
fn sparse(x:&[u8],p:&[u8],r:u8)->Vec<u8>{
    let mut out=vec![2,r];let mut mask=0u64;
    for (i,(&a,&b)) in x.iter().zip(p).enumerate(){if a!=b{mask|=1u64<<i;}}
    put_mask(&mut out,mask,x.len());
    for(i,&a)in x.iter().enumerate(){if mask&(1u64<<i)!=0{out.push(a);}}
    out
}
fn ternary(x:&[u8],p:&[u8],r:u8,m:&mut Meter)->(Vec<u8>,[u64;6]){
    let mut support=[0u64;6];let mut negative=[0u64;6];let mut counts=[0u64;6];
    for(i,(&a,&b))in x.iter().zip(p).enumerate(){
        let ds=digits(a as i16-b as i16);m.trit_trials+=6;
        for k in 0..6{if ds[k]!=0{support[k]|=1u64<<i;counts[k]+=1;
            if ds[k]<0{negative[k]|=1u64<<i;}}}
    }
    let plane=(0..6).fold(0u8,|s,k|if support[k]!=0{s|(1<<k)}else{s});
    let mut out=vec![3,r,plane];
    for k in 0..6{if support[k]==0{continue;}
        put_mask(&mut out,support[k],x.len());
        let mut active=support[k];let mut signs=0u64;let mut j=0usize;
        while active!=0{let i=active.trailing_zeros();active&=active-1;
            if negative[k]&(1u64<<i)!=0{signs|=1u64<<j;}j+=1;}
        put_mask(&mut out,signs,j);
    }
    (out,counts)
}
fn header(n:usize,generation:u64,refs:&[Reference<'_>])->Vec<u8>{
    let mut b=MAGIC.to_vec();b.extend_from_slice(&(n as u32).to_le_bytes());
    b.extend_from_slice(&generation.to_le_bytes());b.push(refs.len() as u8);
    for r in refs{b.extend_from_slice(&r.generation.to_le_bytes());}b
}
/// Generation labels name exact immutable references held by a trusted
/// producer/consumer. They are not cryptographic authentication of bytes.
/// Every block chooses the shortest ACTUAL packet representation, including
/// tag/reference/masks/signs. Raw whole-packet fallback includes header cost.
/// This is a finite rate-only MDL cut at distortion zero; trials are charged.
pub fn encode(x:&[u8],generation:u64,refs:&[Reference<'_>])->Result<(Vec<u8>,Meter),&'static str>{
    validate_refs(x.len(),refs,generation)?;
    let mut m=Meter{input_bytes:x.len() as u64,..Meter::default()};
    let mut out=header(x.len(),generation,refs);
    for (bi,block) in x.chunks(BLOCK).enumerate(){
        let offset=bi*BLOCK;let mut best=raw(block);let mut best_counts=[0;6];
        for (ri,r) in refs.iter().enumerate(){
            m.reference_trials+=1;let p=&r.bytes[offset..offset+block.len()];
            if p==block{
                if best.len()>2{best=vec![1,ri as u8];best_counts=[0;6];}
                // No other reference can beat a two-byte copy.
                break;
            }
            let s=sparse(block,p,ri as u8);
            if s.len()<best.len(){best=s;best_counts=[0;6];}
            let (t,counts)=ternary(block,p,ri as u8,&mut m);
            if t.len()<best.len(){best=t;best_counts=counts;}
        }
        match best[0]{0=>m.raw_blocks+=1,1=>m.copy_blocks+=1,2=>m.sparse_blocks+=1,
            3=>{m.ternary_blocks+=1;for k in 0..6{m.active_trits[k]+=best_counts[k];}},_=>unreachable!()}
        out.extend_from_slice(&best);
    }
    let raw_size=17+x.len()+x.len().div_ceil(BLOCK);
    if out.len()>=raw_size{
        out=header(x.len(),generation,&[]);
        for block in x.chunks(BLOCK){out.extend_from_slice(&raw(block));}
        m.raw_blocks=x.len().div_ceil(BLOCK) as u64;m.copy_blocks=0;m.sparse_blocks=0;
        m.ternary_blocks=0;m.active_trits=[0;6];
    }
    m.packet_bytes=out.len() as u64;Ok((out,m))
}
/// Only admitted lit samples can enter a lossless presentation chart.
/// Unknown is not silently replaced with black or a predicted value.
pub fn encode_lit(x:&[LitSample],generation:u64,refs:&[Reference<'_>])->Result<(Vec<u8>,Meter),&'static str>{
    if x.len()>MAX_BYTES/3{return Err("pixel capacity");}
    let mut bytes=Vec::with_capacity(x.len()*3);
    for s in x{match s{LitSample::Known(rgb)=>bytes.extend_from_slice(rgb),LitSample::Unknown=>return Err("unresolved lit observer")}}
    encode(&bytes,generation,refs)
}
struct Reader<'a>{bytes:&'a[u8],pos:usize}
impl<'a> Reader<'a>{
    fn take(&mut self,n:usize)->Result<&'a[u8],&'static str>{
        let end=self.pos.checked_add(n).ok_or("packet overflow")?;
        let v=self.bytes.get(self.pos..end).ok_or("truncated packet")?;self.pos=end;Ok(v)
    }
    fn byte(&mut self)->Result<u8,&'static str>{Ok(self.take(1)?[0])}
    fn u64(&mut self)->Result<u64,&'static str>{Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))}
    fn mask(&mut self,n:usize)->Result<u64,&'static str>{
        let mut b=[0;8];let len=n.div_ceil(8);b[..len].copy_from_slice(self.take(len)?);
        let m=u64::from_le_bytes(b);if n<64&&m>>n!=0{return Err("nonzero mask padding");}Ok(m)
    }
}
/// Decode under exact causal reference identities; validate packet extent,
/// reference labels, reserved tags, tail padding, range and trailing bytes.
pub fn decode(packet:&[u8],refs:&[Reference<'_>])->Result<(u64,Vec<u8>),&'static str>{
    let mut r=Reader{bytes:packet,pos:0};
    if r.take(4)?!=MAGIC{return Err("invalid chart magic");}
    let n=u32::from_le_bytes(r.take(4)?.try_into().unwrap()) as usize;
    let generation=r.u64()?;let nr=r.byte()? as usize;
    validate_refs(n,refs,generation)?;
    if nr>4{return Err("reference capacity");}
    let mut named=Vec::new();
    for _ in 0..nr{
        let id=r.u64()?;
        if named.iter().any(|p:&&Reference<'_>|p.generation==id){return Err("duplicate reference");}
        named.push(refs.iter().find(|p|p.generation==id).ok_or("missing reference")?);
    }
    let mut out=Vec::new();out.try_reserve_exact(n).map_err(|_|"output allocation")?;
    while out.len()<n{
        let offset=out.len();let len=(n-offset).min(BLOCK);let tag=r.byte()?;
        if tag==0{out.extend_from_slice(r.take(len)?);continue;}
        if !(1..=3).contains(&tag){return Err("reserved chart");}
        let ri=r.byte()? as usize;let p=named.get(ri).ok_or("bad reference index")?;
        let p=&p.bytes[offset..offset+len];
        if tag==1{out.extend_from_slice(p);continue;}
        if tag==2{
            let mask=r.mask(len)?;if mask==0{return Err("empty sparse chart");}
            for(i,&b)in p.iter().enumerate(){out.push(if mask&(1u64<<i)!=0{r.byte()?}else{b});}
            continue;
        }
        let plane=r.byte()?;if plane==0||plane&0xc0!=0{return Err("invalid trit planes");}
        let mut residual=[0i16;BLOCK];let mut power=1i16;
        for k in 0..6{
            if plane&(1<<k)!=0{
                let mut active=r.mask(len)?;if active==0{return Err("empty active plane");}
                let signs=r.mask(active.count_ones() as usize)?;let mut j=0usize;
                while active!=0{let i=active.trailing_zeros() as usize;active&=active-1;
                    residual[i]+=if signs&(1u64<<j)!=0{-power}else{power};j+=1;}
            }power*=3;
        }
        for(i,&b)in p.iter().enumerate(){
            out.push(u8::try_from(b as i16+residual[i]).map_err(|_|"residual outside byte range")?);
        }
    }
    if r.pos!=packet.len(){return Err("trailing packet bytes");}Ok((generation,out))
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn all_signed_byte_residuals(){
        for x in -255..=255{let d=digits(x);assert_eq!(d.iter().enumerate().map(|(i,&v)|v as i16*3i16.pow(i as u32)).sum::<i16>(),x);}
    }
    #[test]fn exact_chart_family_and_rate_refusal(){
        let a=vec![100u8;256];let mut b=a.clone();
        for i in 64..128{b[i]+=1;}
        b[130]=250;b[160]=2;
        for (i,v) in b[192..].iter_mut().enumerate(){*v=(i*97%256) as u8;}
        let refs=[Reference{generation:1,bytes:&a}];
        let(packet,m)=encode(&b,2,&refs).unwrap();
        assert_eq!(m.copy_blocks,1);assert_eq!(m.ternary_blocks,1);assert_eq!(m.sparse_blocks,1);
        assert_eq!(m.active_trits[0],64);
        assert_eq!(decode(&packet,&refs).unwrap(),(2,b.clone()));
        assert!(decode(&packet,&[]).is_err());let mut trailing=packet.clone();trailing.push(0);
        assert!(decode(&trailing,&refs).is_err());
        for n in 0..packet.len(){assert!(decode(&packet[..n],&refs).is_err());}
        let (raw,_)=encode(&b,2,&[]).unwrap();assert!(packet.len()<raw.len());
        assert_eq!(decode(&raw,&refs).unwrap(),(2,b));
    }
    #[test]fn multiple_references_and_odd_tail(){
        let a=vec![10u8;129];let b=vec![20u8;129];let mut x=a.clone();x[64..].copy_from_slice(&b[64..]);
        let refs=[Reference{generation:2,bytes:&a},Reference{generation:1,bytes:&b}];
        let (p,_)=encode(&x,3,&refs).unwrap();assert_eq!(decode(&p,&[refs[1],refs[0]]).unwrap(),(3,x));
        assert!(encode(&a,2,&refs).is_err());
        assert!(encode_lit(&[LitSample::Unknown],3,&[]).is_err());
    }
}
