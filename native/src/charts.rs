//! Causal block predictor charts with balanced ternary residual planes.
//! Exact wire bytes; zero distortion. Support masks and gated compact signs
//! are the codec, not a flat 27-symbol stream. No ANS, GPU or speed claim.
use crate::transport::{LitSample,LitView};
use std::collections::BTreeMap;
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
    encode(&lit_bytes(x)?,generation,refs)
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
        out.extend_from_slice(&read_residual(&mut r,tag,p)?);
    }
    if r.pos!=packet.len(){return Err("trailing packet bytes");}Ok((generation,out))
}
/// Shared sparse and ternary block parser, relative to the trusted
/// reference slice. Decoder rejects out-of-range and noncanonical padding.
fn read_residual(r:&mut Reader<'_>,tag:u8,p:&[u8])->Result<Vec<u8>,&'static str>{
    let len=p.len();let mut out=Vec::with_capacity(len);
    if tag==2{
        let mask=r.mask(len)?;if mask==0{return Err("empty sparse chart");}
        for(i,&b)in p.iter().enumerate(){out.push(if mask&(1u64<<i)!=0{r.byte()?}else{b});}
        return Ok(out);
    }
    if tag!=3{return Err("reserved residual chart");}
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
    }Ok(out)
}
#[derive(Clone,Debug,Default,PartialEq,Eq)]
pub struct SparseMeter{
    pub changed_pixels:u64,pub reference_bytes:u64,pub touched_blocks:u64,
    pub decoded_write_bytes:u64,pub charts:Meter,
}
/// Latest no-shift LitView delta -> block patch stream. Reference must be
/// the exact previous *admitted* view on this trusted producer/consumer
/// channel. No dense scan of the current view: untouched blocks remain in
/// receiver storage. Shift uses the separate image-chart path for now.
/// Packet framing and each touched block address are charged. If a full
/// raw chart would be shorter, refuse and allow an explicit dense fallback.
pub fn encode_sparse_view(view:&LitView,reference:Reference<'_>)->Result<(Vec<u8>,SparseMeter),&'static str>{
    let d=view.last_delta().ok_or("no published view delta")?;
    if d.shift.is_some(){return Err("shift requires image chart");}
    if d.previous_revision!=reference.generation||d.revision<=d.previous_revision{return Err("wrong predecessor");}
    if view.unknown_count()!=0{return Err("unresolved lit observer");}
    let (width,height)=view.extent();let n=width*height*3;
    if n>MAX_BYTES||reference.bytes.len()!=n{return Err("reference extent mismatch");}
    let mut blocks=BTreeMap::<usize,Vec<u8>>::new();
    let mut m=SparseMeter{changed_pixels:d.changed_pixels.len() as u64,..SparseMeter::default()};
    m.charts.input_bytes=n as u64;
    for &i in d.changed_pixels{
        let LitSample::Known(rgb)=view.samples()[i]else{return Err("unresolved lit observer");};
        for (c,value) in rgb.into_iter().enumerate(){
            let pos=3*i+c;let bi=pos/BLOCK;let start=bi*BLOCK;
            let block=blocks.entry(bi).or_insert_with(||{
                let p=&reference.bytes[start..(start+BLOCK).min(n)];
                m.reference_bytes+=p.len() as u64;p.to_vec()
            });
            block[pos-start]=value;
        }
    }
    let mut out=b"DRS1".to_vec();out.extend_from_slice(&(n as u32).to_le_bytes());
    out.extend_from_slice(&d.previous_revision.to_le_bytes());out.extend_from_slice(&d.revision.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    let mut count=0u32;
    for (bi,block) in blocks{
        let start=bi*BLOCK;let p=&reference.bytes[start..start+block.len()];
        if p==block.as_slice(){continue;}
        m.charts.reference_trials+=1;
        let mut best=raw(&block);let mut best_counts=[0;6];
        let s=sparse(&block,p,0);if s.len()<best.len(){best=s;}
        let(t,counts)=ternary(&block,p,0,&mut m.charts);
        if t.len()<best.len(){best=t;best_counts=counts;}
        match best[0]{0=>m.charts.raw_blocks+=1,2=>m.charts.sparse_blocks+=1,
            3=>{m.charts.ternary_blocks+=1;for k in 0..6{m.charts.active_trits[k]+=best_counts[k];}},_=>unreachable!()}
        out.extend_from_slice(&(bi as u32).to_le_bytes());out.extend_from_slice(&best);
        count+=1;m.decoded_write_bytes+=block.len() as u64;
    }
    out[24..28].copy_from_slice(&count.to_le_bytes());
    if out.len()>17+n+n.div_ceil(BLOCK){return Err("sparse packet exceeds raw chart; full encode required");}
    m.touched_blocks=count as u64;m.charts.packet_bytes=out.len() as u64;Ok((out,m))
}
/// Parse and validate all block patches before applying any of them.
/// The caller retains the previously admitted bytes and revision; no
/// full copy or dense decoder scan. Allocation panic recovery not promised.
pub fn decode_sparse_in_place(packet:&[u8],generation:&mut u64,bytes:&mut[u8])->Result<u64,&'static str>{
    let mut r=Reader{bytes:packet,pos:0};
    if r.take(4)?!=b"DRS1"{return Err("invalid sparse chart magic");}
    let n=u32::from_le_bytes(r.take(4)?.try_into().unwrap()) as usize;
    let parent=r.u64()?;let next=r.u64()?;
    if n>MAX_BYTES||n!=bytes.len()||parent!=*generation||next<=parent{return Err("wrong sparse predecessor or extent");}
    let count=u32::from_le_bytes(r.take(4)?.try_into().unwrap()) as usize;
    if count>n.div_ceil(BLOCK){return Err("invalid block count");}
    let mut patches=Vec::new();let mut previous=None;
    for _ in 0..count{
        let bi=u32::from_le_bytes(r.take(4)?.try_into().unwrap()) as usize;
        if bi>=n.div_ceil(BLOCK)||previous.is_some_and(|p|p>=bi){return Err("duplicate or unordered block");}
        previous=Some(bi);let start=bi*BLOCK;let len=(n-start).min(BLOCK);let tag=r.byte()?;
        let block=if tag==0{r.take(len)?.to_vec()}else{
            if tag!=2&&tag!=3{return Err("invalid sparse block tag");}
            if r.byte()?!=0{return Err("invalid sparse reference");}
            read_residual(&mut r,tag,&bytes[start..start+len])?
        };
        patches.push((start,block));
    }
    if r.pos!=packet.len(){return Err("trailing sparse bytes");}
    let mut written=0;
    for (start,block) in patches{bytes[start..start+block.len()].copy_from_slice(&block);written+=block.len() as u64;}
    *generation=next;Ok(written)
}

/// Image chart with optional causal integer translation predictor.
/// The shift is a hypothesis supplied by primary geometry or the caller;
/// exact residual replay remains authoritative even when it is wrong.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct ImageShape{pub width:u16,pub height:u16}
impl ImageShape{
    fn len(self)->Result<usize,&'static str>{
        if self.width==0||self.height==0||self.width>4096||self.height>4096{return Err("invalid image extent");}
        Ok(self.width as usize*self.height as usize*3)
    }
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Shift{pub dx:i16,pub dy:i16,pub fill:[u8;3]}
#[derive(Clone,Debug,Default)]
pub struct ImageMeter{
    pub warped:bool,pub predictor_bytes:u64,pub reference_trials:u64,pub trit_trials:u64,
    pub packet_bytes:u64,pub selected:Meter,
}
fn shifted(p:&[u8],shape:ImageShape,s:Shift)->Vec<u8>{
    let w=shape.width as i32;let h=shape.height as i32;
    let mut out=Vec::with_capacity(p.len());
    for y in 0..h{for x in 0..w{
        let sx=x-s.dx as i32;let sy=y-s.dy as i32;
        if sx>=0&&sy>=0&&sx<w&&sy<h{
            let i=((sy*w+sx)*3) as usize;out.extend_from_slice(&p[i..i+3]);
        }else{out.extend_from_slice(&s.fill);}
    }}out
}
/// Header side information is paid: shape, chart mode, shift and fill.
/// Compare both complete packet lengths; no oracle or free warp. This
/// implementation materializes one full predictor and scans the input;
/// predictor bytes and all chart trials are reported, not hidden.
pub fn encode_image(x:&[u8],shape:ImageShape,generation:u64,reference:Option<Reference<'_>>,
    shift:Option<Shift>)->Result<(Vec<u8>,ImageMeter),&'static str>{
    if x.len()!=shape.len()?{return Err("image length mismatch");}
    let refs:Vec<_>=reference.into_iter().collect();
    let (mut chosen,mut selected)=encode(x,generation,&refs)?;
    let mut m=ImageMeter{reference_trials:selected.reference_trials,trit_trials:selected.trit_trials,..ImageMeter::default()};
    let mut selected_shift=None;
    if let (Some(p),Some(s))=(reference,shift){
        if s.dx!=0||s.dy!=0{
            let pred=shifted(p.bytes,shape,s);m.predictor_bytes=pred.len() as u64;
            let (candidate,cost)=encode(x,generation,&[Reference{generation:p.generation,bytes:&pred}])?;
            m.reference_trials+=cost.reference_trials;m.trit_trials+=cost.trit_trials;
            if candidate.len()+7<chosen.len(){chosen=candidate;selected=cost;selected_shift=Some(s);}
        }
    }
    let mut out=b"DRW1".to_vec();
    out.extend_from_slice(&shape.width.to_le_bytes());out.extend_from_slice(&shape.height.to_le_bytes());
    if let Some(s)=selected_shift{
        out.push(1);out.extend_from_slice(&s.dx.to_le_bytes());out.extend_from_slice(&s.dy.to_le_bytes());
        out.extend_from_slice(&s.fill);m.warped=true;
    }else{out.push(0);}
    out.extend_from_slice(&chosen);m.packet_bytes=out.len() as u64;m.selected=selected;Ok((out,m))
}
pub fn decode_image(packet:&[u8],reference:Option<Reference<'_>>)->Result<(ImageShape,u64,Vec<u8>),&'static str>{
    let mut r=Reader{bytes:packet,pos:0};
    if r.take(4)?!=b"DRW1"{return Err("invalid image chart magic");}
    let shape=ImageShape{width:u16::from_le_bytes(r.take(2)?.try_into().unwrap()),
        height:u16::from_le_bytes(r.take(2)?.try_into().unwrap())};
    let n=shape.len()?;
    if reference.is_some_and(|p|p.bytes.len()!=n){return Err("reference shape mismatch");}
    let (generation,bytes)=match r.byte()?{
        0=>decode(&packet[r.pos..],&reference.into_iter().collect::<Vec<_>>())?,
        1=>{
            let dx=i16::from_le_bytes(r.take(2)?.try_into().unwrap());
            let dy=i16::from_le_bytes(r.take(2)?.try_into().unwrap());
            let fill=r.take(3)?.try_into().unwrap();
            let p=reference.ok_or("missing warp reference")?;
            let pred=shifted(p.bytes,shape,Shift{dx,dy,fill});
            decode(&packet[r.pos..],&[Reference{generation:p.generation,bytes:&pred}])?
        }
        _=>return Err("reserved image chart"),
    };
    if bytes.len()!=n{return Err("decoded image extent mismatch");}
    Ok((shape,generation,bytes))
}
pub fn lit_bytes(samples:&[LitSample])->Result<Vec<u8>,&'static str>{
    if samples.len()>MAX_BYTES/3{return Err("pixel capacity");}
    let mut out=Vec::with_capacity(samples.len()*3);
    for s in samples{match s{LitSample::Known(rgb)=>out.extend_from_slice(rgb),LitSample::Unknown=>return Err("unresolved lit observer")}}
    Ok(out)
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
    #[test]fn sparse_lit_updates_are_transactional_and_replay_without_dense_scan(){
        use crate::{Camera,Frame,Primitive,Scene,Triangle};
        use crate::transport::{Kernel,Site,LitView};
        let c=Camera{origin:[0;3],focal:48,cx:32,cy:24,width:65,height:49};
        let p=Primitive::Triangle(Triangle{id:1,vertices:[[-3,-3,60],[3,-3,60],[0,3,60]],rgb:[0;3]});
        let(f,_)=Frame::new(c,Scene::mixed([p]).unwrap()).unwrap();
        let(mut k,_)=Kernel::new(&f,vec![Site{id:1,point:[0,0,60],emission:[1000;3]}],&[],0).unwrap();
        let mut v=LitView::checkpoint(&f,&k,[0;3]).unwrap();
        let mut bytes=lit_bytes(v.samples()).unwrap();let mut generation=v.revision();
        k.set_emissions(&[(1,[30000;3])]).unwrap();let w=v.apply(&f,&k).unwrap();
        assert!(w.writes>0);assert!(w.inspected_pixels<(c.width*c.height) as u64);
        let(packet,m)=encode_sparse_view(&v,Reference{generation,bytes:&bytes}).unwrap();
        assert!(m.reference_bytes<bytes.len() as u64);assert!(packet.len()<bytes.len());
        let old=bytes.clone();let old_generation=generation;
        let mut bad=packet.clone();bad.push(0);
        assert!(decode_sparse_in_place(&bad,&mut generation,&mut bytes).is_err());
        assert_eq!(bytes,old);assert_eq!(generation,old_generation);
        let written=decode_sparse_in_place(&packet,&mut generation,&mut bytes).unwrap();
        assert_eq!(written,m.decoded_write_bytes);assert_eq!(generation,v.revision());
        assert_eq!(bytes,lit_bytes(v.samples()).unwrap());
        assert!(decode_sparse_in_place(&packet,&mut generation,&mut bytes).is_err());
    }
    #[test]fn causal_warp_pays_side_info_and_wrong_warp_is_harmless(){
        let shape=ImageShape{width:37,height:23};
        let a=(0..shape.len().unwrap()).map(|i|((i*73+i/9*19)%256) as u8).collect::<Vec<_>>();
        let ref0=Reference{generation:1,bytes:&a};
        let shift=Shift{dx:-3,dy:2,fill:[7,11,13]};
        let b=shifted(&a,shape,shift);
        let (packet,m)=encode_image(&b,shape,2,Some(ref0),Some(shift)).unwrap();
        assert!(m.warped);assert_eq!(decode_image(&packet,Some(ref0)).unwrap(),(shape,2,b.clone()));
        let (plain,_)=encode_image(&b,shape,2,Some(ref0),None).unwrap();assert!(packet.len()<plain.len());
        let (wrong,_)=encode_image(&b,shape,2,Some(ref0),Some(Shift{dx:9,dy:-4,fill:[0;3]})).unwrap();
        assert_eq!(decode_image(&wrong,Some(ref0)).unwrap(),(shape,2,b));
        assert!(decode_image(&packet,None).is_err());
    }
    #[test]fn multiple_references_and_odd_tail(){
        let a=vec![10u8;129];let b=vec![20u8;129];let mut x=a.clone();x[64..].copy_from_slice(&b[64..]);
        let refs=[Reference{generation:2,bytes:&a},Reference{generation:1,bytes:&b}];
        let (p,_)=encode(&x,3,&refs).unwrap();assert_eq!(decode(&p,&[refs[1],refs[0]]).unwrap(),(3,x));
        assert!(encode(&a,2,&refs).is_err());
        assert!(encode_lit(&[LitSample::Unknown],3,&[]).is_err());
    }
}
