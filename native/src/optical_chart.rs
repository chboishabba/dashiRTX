//! Image-source chart for a FIXED ordered mirror word. Established planar
//! unfolding, not a new reflection law. Finite rectangular apertures,
//! axis-aligned planes, opaque two-sided surfaces, point rays, nearest-ID
//! ties. Integer/rational predicates. A rejected chart is NOT a scene miss.
//! Neither a complete mirror-word discovery algorithm nor glossy transport.
use std::collections::BTreeMap;
use std::cmp::Ordering;
const LIMIT:i64=1_000_000;
const MAX_BOUNCES:usize=8;
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Box3{pub lo:[i64;3],pub hi:[i64;3]}
impl Box3{
    fn valid(self)->bool{(0..3).all(|i|self.lo[i]>=-LIMIT&&self.hi[i]<=LIMIT&&self.lo[i]<=self.hi[i])}
    fn contains(self,p:[i64;3])->bool{(0..3).all(|i|self.lo[i]<=p[i]&&p[i]<=self.hi[i])}
    fn overlap(self,b:Self)->bool{(0..3).all(|i|self.lo[i]<=b.hi[i]&&b.lo[i]<=self.hi[i])}
    fn hull(self,b:Self)->Self{Self{lo:std::array::from_fn(|i|self.lo[i].min(b.lo[i])),hi:std::array::from_fn(|i|self.hi[i].max(b.hi[i]))}}
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum Material{Opaque,Mirror([u8;3]),Emitter}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Surface{pub id:u32,pub axis:usize,pub bounds:Box3,pub material:Material}
impl Surface{
    fn valid(self)->bool{self.axis<3&&self.bounds.valid()&&(0..3).all(|i|if i==self.axis{self.bounds.lo[i]==self.bounds.hi[i]}else{self.bounds.lo[i]<self.bounds.hi[i]})}
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Ray{pub origin:[i64;3],pub direction:[i64;3]}
impl Ray{
    fn valid(self)->bool{self.origin.iter().chain(self.direction.iter()).all(|x|(-LIMIT..=LIMIT).contains(x))&&self.direction!=[0;3]}
}
#[derive(Clone,Copy,Debug)]
struct T{n:i128,d:i128}
impl T{
    fn zero()->Self{Self{n:0,d:1}}
    fn new(n:i128,d:i128)->Self{if d<0{Self{n:-n,d:-d}}else{Self{n,d}}}
    fn cmp(self,b:Self)->Ordering{(self.n*b.d).cmp(&(b.n*self.d))}
}
fn intersect(ray:Ray,s:Surface)->Option<T>{
    let a=s.axis;let d=ray.direction[a] as i128;
    if d==0{return None;}
    let t=T::new(s.bounds.lo[a] as i128-ray.origin[a] as i128,d);
    if t.n<=0{return None;}
    for i in 0..3{
        let x=ray.origin[i] as i128*t.d+ray.direction[i] as i128*t.n;
        if x<s.bounds.lo[i] as i128*t.d||x>s.bounds.hi[i] as i128*t.d{return None;}
    }Some(t)
}
/// Physical -> unfolded. Orthogonal signed diagonal plus translation.
#[derive(Clone,Copy,Debug)]
struct Transform{sign:[i64;3],offset:[i64;3]}
impl Transform{
    fn identity()->Self{Self{sign:[1;3],offset:[0;3]}}
    // Append physical reflection R: old map F becomes F ∘ R.
    fn append(&mut self,s:Surface){
        let a=s.axis;self.offset[a]+=self.sign[a]*2*s.bounds.lo[a];self.sign[a]=-self.sign[a];
    }
    fn surface(self,mut s:Surface)->Surface{
        for i in 0..3{
            let x=self.sign[i]*s.bounds.lo[i]+self.offset[i];
            let y=self.sign[i]*s.bounds.hi[i]+self.offset[i];
            s.bounds.lo[i]=x.min(y);s.bounds.hi[i]=x.max(y);
        }s
    }
    fn inverse_ray(self,r:Ray)->Ray{Ray{
        origin:std::array::from_fn(|i|self.sign[i]*(r.origin[i]-self.offset[i])),
        direction:std::array::from_fn(|i|self.sign[i]*r.direction[i])}}
}
#[derive(Clone,Debug,Default,PartialEq,Eq)]
pub struct Work{pub build_tests:u64,pub aperture_tests:u64,pub blocker_tests:u64,pub changed_candidates:u64}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct Hit{pub emitter:u32,pub texel:[usize;2],pub numerator:[u128;3],pub denominator:u128}
impl Hit{
    /// 8x8 animated emitter texture, independent of geometry compilation.
    pub fn shade(&self,texture:&[[u8;3];64])->[u8;3]{
        let c=texture[self.texel[1]*8+self.texel[0]];
        std::array::from_fn(|i|(c[i] as u128*self.numerator[i]/self.denominator) as u8)
    }
}
fn emitter_hit(ray:Ray,s:Surface,t:T,num:[u128;3],den:u128)->Hit{
    let axes:Vec<_>=(0..3).filter(|&i|i!=s.axis).collect();
    let texel=std::array::from_fn(|j|{
        let i=axes[j];let x=(ray.origin[i]-s.bounds.lo[i]) as i128*t.d+ray.direction[i] as i128*t.n;
        let width=(s.bounds.hi[i]-s.bounds.lo[i]) as i128*t.d;
        ((8*x/width) as usize).min(7)
    });
    Hit{emitter:s.id,texel,numerator:num,denominator:den}
}
#[derive(Clone)]
struct Leg{map:Transform,target:Surface,candidates:BTreeMap<u32,Surface>}
pub struct Chart{
    domain:Box3,tube:Box3,scene:BTreeMap<u32,Surface>,legs:Vec<Leg>,
    emitter:Surface,final_map:Transform,num:[u128;3],den:u128,
}
fn scene_map(surfaces:&[Surface])->Result<BTreeMap<u32,Surface>,&'static str>{
    if surfaces.len()>4096{return Err("scene capacity");}
    let mut m=BTreeMap::new();
    for &s in surfaces{if !s.valid()||m.insert(s.id,s).is_some(){return Err("invalid or duplicate surface");}}
    Ok(m)
}
/// Inclusive integer screen-direction tile, pinhole at a fixed origin.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Tile{pub origin:[i64;3],pub x0:i64,pub x1:i64,pub y0:i64,pub y1:i64,pub focal:i64}
impl Tile{
    fn valid(self)->bool{self.x0<=self.x1&&self.y0<=self.y1&&self.focal>0&&
        [self.x0,self.x1,self.y0,self.y1,self.focal].iter().all(|x|(-LIMIT..=LIMIT).contains(x))}
    fn corners(self)->[[i64;3];4]{[[self.x0,self.y0,self.focal],[self.x1,self.y0,self.focal],
        [self.x0,self.y1,self.focal],[self.x1,self.y1,self.focal]]}
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
enum Truth{No,Mixed,Yes}
impl Truth{
    fn and(self,b:Self)->Self{match(self,b){(Self::No,_)|(_,Self::No)=>Self::No,
        (Self::Yes,Self::Yes)=>Self::Yes,_=>Self::Mixed}}
    fn not(self)->Self{match self{Self::No=>Self::Yes,Self::Yes=>Self::No,Self::Mixed=>Self::Mixed}}
}
#[derive(Clone,Copy)]
struct PlaneEvent{n:i128,den:[i128;3],aperture:Truth}
fn lin(tile:Tile,coef:[i128;3],strict:bool,w:&mut TileWork)->Truth{
    w.affine_tests+=1;
    let values=tile.corners().map(|d|(0..3).map(|i|coef[i]*d[i] as i128).sum::<i128>());
    let yes=|x:i128|if strict{x>0}else{x>=0};
    if values.iter().all(|&v|yes(v)){Truth::Yes}
    else if values.iter().all(|&v|!yes(v)){Truth::No}else{Truth::Mixed}
}
fn plane_event(tile:Tile,s:Surface,w:&mut TileWork)->PlaneEvent{
    let delta=(s.bounds.lo[s.axis]-tile.origin[s.axis]) as i128;let n=delta.abs();
    let mut den=[0;3];den[s.axis]=delta.signum();
    if delta==0{return PlaneEvent{n,den,aperture:Truth::No};}
    let mut aperture=lin(tile,den,true,w);
    for i in 0..3{
        if aperture==Truth::No{break;}
        let mut low=den.map(|v|v*(tile.origin[i]-s.bounds.lo[i]) as i128);low[i]+=n;
        let mut high=den.map(|v|v*(s.bounds.hi[i]-tile.origin[i]) as i128);high[i]-=n;
        aperture=aperture.and(lin(tile,low,false,w)).and(lin(tile,high,false,w));
    }
    PlaneEvent{n,den,aperture}
}
/// Is a strictly earlier than b (or <= when ties are allowed)?
/// Only meaningful when both apertures hold, hence both denominators >0.
fn before(tile:Tile,a:PlaneEvent,b:PlaneEvent,strict:bool,w:&mut TileWork)->Truth{
    lin(tile,std::array::from_fn(|i|b.n*a.den[i]-a.n*b.den[i]),strict,w)
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct TileWork{pub affine_tests:u64,pub candidate_rectangles:u64,pub terminal_corner_tests:u64}
/// Rejected = every ray rejects THIS word. Mixed needs subdivision or
/// terminal acquisition. Visible admits every ray for this word, with an
/// optional common exact emitter texel. No global coverage claim.
#[derive(Clone,Debug,PartialEq,Eq)]
pub enum TileAdmission{Rejected,Mixed,Visible{constant:Option<Hit>}}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct ChartPatch{pub tile:Tile,pub hit:Option<Hit>}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct AcquisitionWork{
    pub tile:TileWork,pub tiles:u64,pub terminal_queries:u64,
    pub terminal_aperture_tests:u64,pub terminal_blocker_tests:u64,
}
impl Chart{
    /// The entire finite tile is admitted by affine halfplanes, NOT by
    /// testing the composite predicate on four sampled pixels. Each
    /// inequality is affine in direction; extrema occur at corners.
    pub fn classify_tile(&self,tile:Tile)->Result<(TileAdmission,TileWork),&'static str>{
        if !tile.valid()||!self.domain.contains(tile.origin){return Err("invalid tile domain");}
        let mut w=TileWork::default();let mut prev=None;let mut valid=Truth::Yes;
        let end=plane_event(tile,self.legs.last().unwrap().target,&mut w);
        valid=valid.and(end.aperture);
        if valid==Truth::No{return Ok((TileAdmission::Rejected,w));}
        for (i,leg) in self.legs.iter().enumerate(){
            let e=if i+1==self.legs.len(){end}else{plane_event(tile,leg.target,&mut w)};
            valid=valid.and(e.aperture);
            if let Some(p)=prev{valid=valid.and(before(tile,p,e,true,&mut w));}
            if i+1<self.legs.len(){valid=valid.and(before(tile,e,end,true,&mut w));}
            if valid==Truth::No{return Ok((TileAdmission::Rejected,w));}
            for &s in leg.candidates.values(){
                w.candidate_rectangles+=1;let b=plane_event(tile,s,&mut w);
                let mut blocks=b.aperture;
                if blocks==Truth::No{continue;}
                if let Some(p)=prev{blocks=blocks.and(before(tile,p,b,true,&mut w));}
                blocks=blocks.and(before(tile,b,e,s.id>=leg.target.id,&mut w));
                valid=valid.and(blocks.not());
                if valid==Truth::No{return Ok((TileAdmission::Rejected,w));}
            }
            prev=Some(e);
        }
        if valid!=Truth::Yes{return Ok((TileAdmission::Mixed,w));}
        // Positive affine denominator over a convex tile. A linear-
        // fractional texture coordinate is a convex combination of its
        // corner values with denominator-weighted barycentric weights.
        // A common half-open texel at all corners therefore covers all rays.
        let constant=self.constant_texel(tile,&mut w);
        Ok((TileAdmission::Visible{constant},w))
    }
    fn constant_texel(&self,tile:Tile,w:&mut TileWork)->Option<Hit>{
        let mut constant=None;
        for d in tile.corners(){
            w.terminal_corner_tests+=1;
            let r=Ray{origin:tile.origin,direction:d};
            let t=intersect(r,self.legs.last().unwrap().target).expect("admitted terminal");
            let h=emitter_hit(self.final_map.inverse_ray(r),self.emitter,t,self.num,self.den);
            if let Some(ref p)=constant{if p!=&h{return None;}}
            else{constant=Some(h);}
        }
        constant
    }
    /// Acquire an exact partition of the selected word's observer domain.
    /// Once visibility holds for a tile, descendants need only texture
    /// coordinates, never repeat aperture or blocker checks.
    pub fn acquire_tile(&self,tile:Tile)->Result<(Vec<ChartPatch>,AcquisitionWork),&'static str>{
        if !tile.valid()||!self.domain.contains(tile.origin){return Err("invalid tile domain");}
        if tile.x1-tile.x0>=4096||tile.y1-tile.y0>=4096{return Err("tile extent");}
        let mut out=Vec::new();let mut w=AcquisitionWork::default();
        self.acquire(tile,false,&mut out,&mut w)?;Ok((out,w))
    }
    fn acquire(&self,tile:Tile,known:bool,out:&mut Vec<ChartPatch>,w:&mut AcquisitionWork)->Result<(),&'static str>{
        let a=if known{
            TileAdmission::Visible{constant:self.constant_texel(tile,&mut w.tile)}
        }else{
            let(a,c)=self.classify_tile(tile)?;
            w.tile.affine_tests+=c.affine_tests;w.tile.candidate_rectangles+=c.candidate_rectangles;
            w.tile.terminal_corner_tests+=c.terminal_corner_tests;a
        };
        w.tiles+=1;
        let visible=match a{
            TileAdmission::Rejected=>{out.push(ChartPatch{tile,hit:None});return Ok(());}
            TileAdmission::Visible{constant:Some(h)}=>{out.push(ChartPatch{tile,hit:Some(h)});return Ok(());}
            TileAdmission::Visible{constant:None}=>true,
            TileAdmission::Mixed=>false,
        };
        if tile.x0==tile.x1&&tile.y0==tile.y1{
            w.terminal_queries+=1;
            let (hit,q)=self.query(Ray{origin:tile.origin,direction:[tile.x0,tile.y0,tile.focal]})?;
            w.terminal_aperture_tests+=q.aperture_tests;w.terminal_blocker_tests+=q.blocker_tests;
            out.push(ChartPatch{tile,hit});return Ok(());
        }
        // Split the longer axis, retaining a disjoint inclusive partition.
        if tile.x1-tile.x0>=tile.y1-tile.y0{
            let mid=tile.x0+(tile.x1-tile.x0)/2;
            self.acquire(Tile{x1:mid,..tile},visible,out,w)?;
            self.acquire(Tile{x0:mid+1,..tile},visible,out,w)?;
        }else{
            let mid=tile.y0+(tile.y1-tile.y0)/2;
            self.acquire(Tile{y1:mid,..tile},visible,out,w)?;
            self.acquire(Tile{y0:mid+1,..tile},visible,out,w)?;
        }Ok(())
    }
    /// Camera domain is a closed AABB. Any admitted unfolded ray to the
    /// virtual emitter lies in the convex hull of domain and virtual emitter,
    /// hence in its bounding box. Every omitted rectangle misses that tube.
    /// Keep leg-specific prefix maps: final transform alone loses apertures.
    pub fn compile(surfaces:&[Surface],word:&[u32],emitter:u32,domain:Box3)->Result<(Self,Work),&'static str>{
        if !domain.valid()||word.len()>MAX_BOUNCES{return Err("invalid chart domain or depth");}
        let scene=scene_map(surfaces)?;
        let e=*scene.get(&emitter).ok_or("unknown emitter")?;
        if e.material!=Material::Emitter{return Err("not emitter");}
        let mut map=Transform::identity();let mut legs=Vec::new();let mut num=[1u128;3];let mut den=1u128;
        for id in word{
            let s=*scene.get(id).ok_or("unknown mirror")?;
            let Material::Mirror(g)=s.material else{return Err("not mirror");};
            legs.push(Leg{map,target:map.surface(s),candidates:BTreeMap::new()});
            map.append(s);for i in 0..3{num[i]*=g[i] as u128;}den*=255;
        }
        let virtual_e=map.surface(e);let tube=domain.hull(virtual_e.bounds);
        legs.push(Leg{map,target:virtual_e,candidates:BTreeMap::new()});
        let mut w=Work::default();
        for leg in &mut legs{for &s in scene.values(){
            if s.id==leg.target.id{continue;}w.build_tests+=1;
            let u=leg.map.surface(s);if tube.overlap(u.bounds){leg.candidates.insert(s.id,u);}
        }}
        Ok((Self{domain,tube,scene,legs,emitter:e,final_map:map,num,den},w))
    }
    pub fn candidate_count(&self)->usize{self.legs.iter().map(|l|l.candidates.len()).sum()}
    /// Retain chart geometry and update only an opaque blocker. Insertion
    /// includes previously unknown blockers, deletion removes old support.
    /// Geometry of mirrors/emitter belongs to the chart identity; rebuild
    /// rather than pretending its transforms are unchanged.
    pub fn edit_blocker(&mut self,id:u32,new:Option<Surface>)->Result<Work,&'static str>{
        if self.scene.get(&id).is_some_and(|s|s.material!=Material::Opaque){return Err("not a mutable blocker");}
        if let Some(s)=new{
            if s.id!=id||s.material!=Material::Opaque||!s.valid(){return Err("invalid blocker");}
            if !self.scene.contains_key(&id)&&self.scene.len()==4096{return Err("scene capacity");}
        }else if !self.scene.contains_key(&id){return Err("unknown blocker");}
        let mut w=Work::default();
        for leg in &mut self.legs{
            let old=leg.candidates.remove(&id);
            let next=new.map(|s|leg.map.surface(s)).filter(|s|{w.build_tests+=1;self.tube.overlap(s.bounds)});
            if old!=next{w.changed_candidates+=1;}
            if let Some(s)=next{leg.candidates.insert(id,s);}
        }
        if let Some(s)=new{self.scene.insert(id,s);}else{self.scene.remove(&id);}
        Ok(w)
    }
    /// None is a rejection of THIS word, never a global visibility answer.
    pub fn query(&self,ray:Ray)->Result<(Option<Hit>,Work),&'static str>{
        if !ray.valid()||!self.domain.contains(ray.origin){return Err("outside chart domain");}
        let mut w=Work::default();let mut prev=T::zero();
        let last=self.legs.last().unwrap();
        // Establish finite terminal aperture before using tube omissions.
        w.aperture_tests+=1;
        let Some(end)=intersect(ray,last.target)else{return Ok((None,w));};
        for (i,leg) in self.legs.iter().enumerate(){
            let t=if i+1==self.legs.len(){end}else{
                w.aperture_tests+=1;
                let Some(t)=intersect(ray,leg.target)else{return Ok((None,w));};
                t
            };
            if !t.cmp(prev).is_gt()||t.cmp(end).is_gt()||(i+1<self.legs.len()&&t.cmp(end).is_eq()){return Ok((None,w));}
            for &s in leg.candidates.values(){
                w.blocker_tests+=1;
                if let Some(u)=intersect(ray,s){
                    if u.cmp(prev).is_gt()&&(u.cmp(t).is_lt()||(u.cmp(t).is_eq()&&s.id<leg.target.id)){
                        return Ok((None,w));
                    }
                }
            }
            prev=t;
        }
        Ok((Some(emitter_hit(self.final_map.inverse_ray(ray),self.emitter,end,self.num,self.den)),w))
    }
    /// Dense sequential optical reference on the same finite scene.
    /// Physically reflect the entire parameterized ray at each hit. No
    /// compiled transforms, no tube omission, independently acquired word.
    pub fn reference(&self,ray:Ray,max_bounces:usize)->Result<(Option<(Vec<u32>,Hit)>,Work),&'static str>{
        if !ray.valid()||max_bounces>MAX_BOUNCES{return Err("reference domain");}
        let(mut ray,mut prev)=(ray,T::zero());let mut word=Vec::new();
        let mut num=[1u128;3];let mut den=1u128;let mut w=Work::default();
        loop{
            let mut best:Option<(T,Surface)>=None;
            for &s in self.scene.values(){
                w.blocker_tests+=1;
                if let Some(t)=intersect(ray,s){if t.cmp(prev).is_gt()&&best.map_or(true,|(u,b)|t.cmp(u).is_lt()||(t.cmp(u).is_eq()&&s.id<b.id)){best=Some((t,s));}}
            }
            let Some((t,s))=best else{return Ok((None,w));};
            match s.material{
                Material::Opaque=>return Ok((None,w)),
                Material::Emitter=>return Ok((Some((word,emitter_hit(ray,s,t,num,den))),w)),
                Material::Mirror(g)=>{
                    if word.len()==max_bounces{return Ok((None,w));}
                    word.push(s.id);let a=s.axis;
                    ray.origin[a]=2*s.bounds.lo[a]-ray.origin[a];ray.direction[a]=-ray.direction[a];
                    for i in 0..3{num[i]*=g[i] as u128;}den*=255;prev=t;
                }
            }
        }
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    fn s(id:u32,axis:usize,lo:[i64;3],hi:[i64;3],material:Material)->Surface{Surface{id,axis,bounds:Box3{lo,hi},material}}
    #[test]fn affine_tile_admission_is_not_corner_sampling(){
        let scene=[
            s(1,1,[-10,4,0],[10,4,20],Material::Mirror([255;3])),
            s(2,0,[4,-10,0],[4,10,20],Material::Mirror([255;3])),
            s(3,2,[1,-1,10],[3,1,10],Material::Emitter)];
        let domain=Box3{lo:[-1,-1,-1],hi:[1,1,1]};let(c,_)=Chart::compile(&scene,&[1,2],3,domain).unwrap();
        let mut admitted=0;
        for x in -12..=12{for y in -12..=12{for size in 0..=4{
            let t=Tile{origin:[0;3],x0:x,x1:x+size,y0:y,y1:y+size,focal:10};
            let(a,_)=c.classify_tile(t).unwrap();
            for dx in t.x0..=t.x1{for dy in t.y0..=t.y1{
                let h=c.query(Ray{origin:t.origin,direction:[dx,dy,t.focal]}).unwrap().0;
                match &a{TileAdmission::Rejected=>assert!(h.is_none()),
                    TileAdmission::Mixed=>{},TileAdmission::Visible{constant}=>{
                        admitted+=1;assert!(h.is_some());if let Some(v)=constant{assert_eq!(h.as_ref(),Some(v));}
                    }}
            }}
        }}}
        assert!(admitted>0);
    }
    #[test]fn acquired_partition_replays_word_exactly(){
        let scene=[
            s(1,1,[-10,4,0],[10,4,20],Material::Mirror([255;3])),
            s(2,0,[4,-10,0],[4,10,20],Material::Mirror([255;3])),
            s(3,2,[1,-1,10],[3,1,10],Material::Emitter)];
        let(c,_)=Chart::compile(&scene,&[1,2],3,Box3{lo:[0;3],hi:[0;3]}).unwrap();
        let t=Tile{origin:[0;3],x0:-120,x1:120,y0:-120,y1:120,focal:100};
        let(p,w)=c.acquire_tile(t).unwrap();
        let mut seen=std::collections::BTreeSet::new();
        for a in p{for x in a.tile.x0..=a.tile.x1{for y in a.tile.y0..=a.tile.y1{
            assert!(seen.insert((x,y)));
            assert_eq!(a.hit,c.query(Ray{origin:t.origin,direction:[x,y,t.focal]}).unwrap().0);
        }}}
        assert_eq!(seen.len(),241*241);assert!(w.tiles<seen.len() as u64);
    }
    #[test]fn actual_double_reflection_and_dynamic_blocker(){
        let mut scene=vec![
            s(1,1,[-10,4,0],[10,4,20],Material::Mirror([255,200,255])),
            s(2,0,[4,-10,0],[4,10,20],Material::Mirror([200,255,255])),
            s(3,2,[1,-1,10],[3,1,10],Material::Emitter)];
        for id in 10..110{scene.push(s(id,2,[100,100,20],[110,110,20],Material::Opaque));}
        let domain=Box3{lo:[-1,-1,-1],hi:[1,1,1]};
        let(mut c,w)=Chart::compile(&scene,&[1,2],3,domain).unwrap();
        assert!(c.candidate_count()<w.build_tests as usize);
        let ray=Ray{origin:[0;3],direction:[6,8,10]};
        let(hit,w)=c.query(ray).unwrap();let hit=hit.unwrap();
        let(reference,rw)=c.reference(ray,2).unwrap();assert_eq!(reference,Some((vec![1,2],hit.clone())));
        assert!(w.blocker_tests<rw.blocker_tests);
        let mut texture=[[0;3];64];texture[hit.texel[1]*8+hit.texel[0]]=[255,128,64];
        assert_eq!(hit.shade(&texture),[200,100,64]);
        texture[hit.texel[1]*8+hit.texel[0]]=[0,0,255];assert_eq!(hit.shade(&texture),[0,0,255]);
        // Insert an opaque rectangle at z=5, before or at first mirror.
        let block=s(0,2,[2,3,5],[4,5,5],Material::Opaque);
        c.edit_blocker(0,Some(block)).unwrap();assert!(c.query(ray).unwrap().0.is_none());
        assert!(c.reference(ray,2).unwrap().0.is_none());
        c.edit_blocker(0,None).unwrap();assert_eq!(c.query(ray).unwrap().0,Some(hit));
        for x in -1..=1{for y in -1..=1{for dx in -12..=12{for dy in -12..=12{
            let r=Ray{origin:[x,y,0],direction:[dx,dy,10]};
            let h=c.query(r).unwrap().0;
            let oracle=c.reference(r,2).unwrap().0.and_then(|(w,h)|if w==[1,2]&&h.emitter==3{Some(h)}else{None});
            assert_eq!(h,oracle);
        }}}}
    }
}
