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


// Directly addressed source summaries for the existing optical chart.
// Uniform sensor-direction box filter, fully admitted fixed mirror word,
// terminal plane perpendicular to the camera z-axis, texel-aligned footprint.
// Not the existing point-ray observer; not general lens/BRDF integration.
#[derive(Clone,Copy,Debug,PartialEq,Eq,PartialOrd,Ord)]
pub struct SourceCell {pub x:u32,pub y:u32,pub side:u32}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct SourceBox {
    emitter:u32,lo:[u32;2],hi:[u32;2],
    depth:u8,num:[u128;3],den:u128,
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Filtered {
    pub numerator:[u128;3],pub denominator:u128,
    pub summaries:usize,pub node_tests:usize,
}
impl Chart {
    /// Directions are continuous footprint boundaries in this method,
    /// not inclusive pixel-centre indices. Caller supplies the actual
    /// observer box (e.g. scaled integer edges and focal length).
    /// Refuse mixed visibility, oblique terminal planes, and fractional
    /// texel boundaries rather than silently changing the requested filter.
    pub fn pull_source_box(&self,tile:Tile,depth:u8)->Result<(SourceBox,TileWork),&'static str>{
        if depth>12||tile.x0>=tile.x1||tile.y0>=tile.y1||self.emitter.axis!=2{
            return Err("unsupported source footprint")
        }
        let (admission,w)=self.classify_tile(tile)?;
        if !matches!(admission,TileAdmission::Visible{..}){return Err("unadmitted word")}
        let side=3u32.pow(depth as u32);
        let mut lo=[side;2];let mut hi=[0;2];
        for d in tile.corners(){
            let ray=Ray{origin:tile.origin,direction:d};
            let t=intersect(ray,self.legs.last().unwrap().target).ok_or("terminal hit")?;
            let p=self.final_map.inverse_ray(ray);
            for i in 0..2{
                let n=((p.origin[i]-self.emitter.bounds.lo[i]) as i128*t.d
                    +p.direction[i] as i128*t.n)*side as i128;
                let den=(self.emitter.bounds.hi[i]-self.emitter.bounds.lo[i]) as i128*t.d;
                if n<0||n>den*side as i128||n%den!=0{return Err("unaligned source footprint")}
                let v=(n/den) as u32;lo[i]=lo[i].min(v);hi[i]=hi[i].max(v);
            }
        }
        if (0..2).any(|i|lo[i]>=hi[i]){return Err("empty footprint")}
        Ok((SourceBox{emitter:self.emitter.id,lo,hi,depth,num:self.num,den:self.den},w))
    }
}
impl SourceBox {
    pub fn emitter(&self)->u32{self.emitter}
    pub fn bounds(&self)->([u32;2],[u32;2]){(self.lo,self.hi)}
    /// Read a source-owned exact RGB sum for a radix-3 cell by its address.
    /// The source must bind sums to the same emitter/version/texture and
    /// define each parent sum as the sum of its nine disjoint children.
    /// This consumer checks numerical range, not source provenance.
    /// It never asks for descendants of a fully contained cell.
    /// Budget exhaustion refuses, never substitutes a partial mean.
    pub fn filter(&self,budget:usize,mut read:impl FnMut(u32,SourceCell)->Result<[u128;3],&'static str>)
        ->Result<Filtered,&'static str>{
        if budget==0{return Err("source budget")}
        let side=3u32.pow(self.depth as u32);
        if (0..2).any(|i|self.lo[i]>=self.hi[i]||self.hi[i]>side){return Err("source box")}
        let mut stack=vec![SourceCell{x:0,y:0,side}];
        let mut sum=[0u128;3];let mut reads=0;let mut tests=0;
        while let Some(c)=stack.pop(){
            if tests==budget{return Err("source budget")}
            tests+=1;
            let a=[c.x,c.y];let b=[c.x+c.side,c.y+c.side];
            if (0..2).any(|i|b[i]<=self.lo[i]||a[i]>=self.hi[i]){continue}
            if (0..2).all(|i|a[i]>=self.lo[i]&&b[i]<=self.hi[i]){
                let v=read(self.emitter,c)?;
                let cap=255*c.side as u128*c.side as u128;
                if v.iter().any(|&x|x>cap){return Err("source sum range")}
                for i in 0..3{sum[i]=sum[i].checked_add(v[i]).ok_or("source sum overflow")?;}
                reads+=1;continue
            }
            if c.side==1{return Err("unaligned leaf")}
            let s=c.side/3;
            for j in 0..3{for i in 0..3{stack.push(SourceCell{x:c.x+i*s,y:c.y+j*s,side:s});}}
        }
        let area=(self.hi[0]-self.lo[0]) as u128*(self.hi[1]-self.lo[1]) as u128;
        let mut numerator=[0;3];
        for i in 0..3{numerator[i]=sum[i].checked_mul(self.num[i]).ok_or("filter range")?;}
        Ok(Filtered{numerator,denominator:area.checked_mul(self.den).ok_or("filter range")?,summaries:reads,node_tests:tests})
    }
}
#[cfg(test)]
mod footprint_tests {
    use super::*;
    #[test] fn admitted_mirror_word_pulls_coarse_source_without_leaf_reads(){
        let mirror=Surface{id:1,axis:2,bounds:Box3{lo:[0,0,3],hi:[3,3,3]},material:Material::Mirror([255;3])};
        let emitter=Surface{id:2,axis:2,bounds:Box3{lo:[0,0,-3],hi:[9,9,-3]},material:Material::Emitter};
        let (c,_)=Chart::compile(&[mirror,emitter],&[1],2,Box3{lo:[0;3],hi:[0;3]}).unwrap();
        let tile=Tile{origin:[0;3],x0:0,x1:9,y0:0,y1:9,focal:9};
        let (b,_)=c.pull_source_box(tile,8).unwrap();
        assert_eq!(b.lo,[0,0]);assert_eq!(b.hi,[6561,6561]);
        let v=b.filter(1,|id,cell|{
            assert_eq!(id,2);assert_eq!(cell,SourceCell{x:0,y:0,side:6561});
            let a=cell.side as u128*cell.side as u128;Ok([a*10,a*20,a*30])
        }).unwrap();
        assert_eq!(v.summaries,1);assert_eq!(v.node_tests,1);
        assert_eq!(v.numerator.map(|x|x/v.denominator),[10,20,30]);
        let (sub,_)=c.pull_source_box(Tile{x1:3,y1:3,..tile},8).unwrap();
        let v=sub.filter(10,|_,cell|{assert_eq!(cell.side,2187);let a=cell.side as u128*cell.side as u128;Ok([a;3])}).unwrap();
        assert_eq!(v.summaries,1);assert_eq!(v.numerator.map(|x|x/v.denominator),[1;3]);
    }
}


// Source-owned radix sections: the same backward-only grammar pattern as
// virtual_geometry, specialized to rank-2 exact RGB area sums. A uniform
// section can stand for any number of finer texels; a branch is a 3x3 cover.
// No dense texture or rendered reference required for procedural DAG input.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum TextureNode { Uniform([u8;3]), Branch([usize;9]) }
#[derive(Clone,Copy)]
struct TextureSection {node:TextureNode,height:u8,sum:[u128;3]}
const TEXTURE_CAP:usize=1_000_000;
pub struct SourceTexture {
    emitter:u32,depth:u8,root:usize,sections:Vec<TextureSection>,generation:u64,
}
impl SourceTexture {
    fn section(nodes:&[TextureSection],node:TextureNode)->Result<TextureSection,&'static str>{
        match node{
            TextureNode::Uniform(rgb)=>Ok(TextureSection{node,height:0,sum:rgb.map(|x|x as u128)}),
            TextureNode::Branch(cs)=>{
                if cs.iter().any(|&i|i>=nodes.len()){return Err("forward texture edge")}
                let h=1+cs.iter().map(|&i|nodes[i].height).max().unwrap();
                if h>12{return Err("texture height")}
                let mut sum=[0;3];
                for i in cs{
                    let s=nodes[i];let scale=9u128.pow((h-1-s.height) as u32);
                    for k in 0..3{sum[k]+=s.sum[k]*scale;}
                }
                Ok(TextureSection{node,height:h,sum})
            }
        }
    }
    pub fn new(emitter:u32,depth:u8,nodes:&[TextureNode],root:usize)->Result<Self,&'static str>{
        if depth>12||nodes.is_empty()||nodes.len()>TEXTURE_CAP||root>=nodes.len(){return Err("texture domain")}
        let mut sections=Vec::with_capacity(nodes.len());
        for &node in nodes{sections.push(Self::section(&sections,node)?);}
        if sections[root].height>depth{return Err("texture placement depth")}
        Ok(Self{emitter,depth,root,sections,generation:0})
    }
    pub fn generation(&self)->u64{self.generation}
    pub fn node_count(&self)->usize{self.sections.len()}
    pub fn depth(&self)->u8{self.depth}
    /// Exact cell sum, with actual address traversal count. A shared node
    /// stores its normalized section once, independently of its placement.
    pub fn sum(&self,c:SourceCell)->Result<([u128;3],usize),&'static str>{
        let span=3u32.pow(self.depth as u32);
        if c.side==0||c.side>span||c.x% c.side!=0||c.y%c.side!=0||
            c.x>span-c.side||c.y>span-c.side{return Err("texture cell")}
        let h=(0..=self.depth).find(|&h|3u32.pow(h as u32)==c.side).ok_or("texture radix")?;
        let mut id=self.root;let mut side=span;let mut x=c.x;let mut y=c.y;let mut visits=0;
        loop{
            visits+=1;let s=self.sections[id];
            if side==c.side{
                return Ok((s.sum.map(|v|v*9u128.pow((h-s.height) as u32)),visits))
            }
            match s.node{
                TextureNode::Uniform(rgb)=>return Ok((rgb.map(|v|v as u128*c.side as u128*c.side as u128),visits)),
                TextureNode::Branch(cs)=>{side/=3;id=cs[((y/side)*3+x/side) as usize];x%=side;y%=side;}
            }
        }
    }
    fn append(&mut self,node:TextureNode)->usize{
        // Private producer: caller preflights capacity, admitted depth;
        // all branch children refer to earlier, valid sections.
        let s=Self::section(&self.sections,node).expect("valid edited section");
        let i=self.sections.len();self.sections.push(s);i
    }
    fn replace(&mut self,id:usize,side:u32,x:u32,y:u32,new_id:usize)->usize{
        if side==1{return new_id}
        let mut cs=match self.sections[id].node{
            TextureNode::Uniform(_)=>[id;9],TextureNode::Branch(cs)=>cs
        };
        let s=side/3;let j=((y/s)*3+x/s) as usize;
        cs[j]=self.replace(cs[j],s,x%s,y%s,new_id);
        if cs.iter().all(|&v|v==cs[0])&&matches!(self.sections[cs[0]].node,TextureNode::Uniform(_)){cs[0]}
        else{self.append(TextureNode::Branch(cs))}
    }
    /// Edit one placed leaf, not every instance of its shared grammar node.
    /// Copy only the selected prefix, retaining the remaining DAG.
    pub fn edit_texel(&mut self,x:u32,y:u32,rgb:[u8;3])->Result<usize,&'static str>{
        let (old,_)=self.sum(SourceCell{x,y,side:1})?;
        if old==rgb.map(|v|v as u128){return Ok(0)}
        self.edit_known_changed(x,y,rgb)
    }
    fn edit_known_changed(&mut self,x:u32,y:u32,rgb:[u8;3])->Result<usize,&'static str>{
        if self.sections.len()+self.depth as usize+1>TEXTURE_CAP{return Err("texture capacity")}
        let generation=self.generation.checked_add(1).ok_or("texture generation")?;
        let before=self.sections.len();
        let leaf=self.append(TextureNode::Uniform(rgb));
        self.root=self.replace(self.root,3u32.pow(self.depth as u32),x,y,leaf);
        self.generation=generation;Ok(self.sections.len()-before)
    }
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct SourceBatchWork {
    pub geometry:TileWork,pub cover_tests:usize,pub references:usize,
    pub unique_cells:usize,pub source_node_visits:usize,
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct SourceEditWork {
    pub new_nodes:usize,pub incidence_lookups:usize,pub old_source_visits:usize,
    pub affected_endpoints:usize,
}
/// A resident fixed-chart batch. Borrowing the chart prevents blocker
/// mutation/rebuild while the original visibility witnesses are in use.
/// The source is owned here, so no untracked texture edit is possible.
pub struct SourceResident<'a> {
    _chart:&'a Chart,texture:SourceTexture,rows:Vec<Filtered>,gains:Vec<[u128;3]>,
    incidence:BTreeMap<SourceCell,Vec<usize>>,
}
impl<'a> SourceResident<'a>{
    pub fn new(chart:&'a Chart,texture:SourceTexture,tiles:&[Tile],budget:usize)
        ->Result<(Self,SourceBatchWork),&'static str>{
        if chart.emitter.id!=texture.emitter{return Err("wrong source emitter")}
        let mut cache=BTreeMap::<SourceCell,[u128;3]>::new();
        let mut incidence=BTreeMap::<SourceCell,Vec<usize>>::new();
        let mut rows=Vec::new();let mut gains=Vec::new();let mut w=SourceBatchWork::default();
        for (i,&tile) in tiles.iter().enumerate(){
            let (b,g)=chart.pull_source_box(tile,texture.depth)?;
            w.geometry.affine_tests+=g.affine_tests;
            w.geometry.candidate_rectangles+=g.candidate_rectangles;
            w.geometry.terminal_corner_tests+=g.terminal_corner_tests;
            let remaining=budget.checked_sub(w.cover_tests).ok_or("batch budget")?;
            let row=b.filter(remaining,|_,cell|{
                incidence.entry(cell).or_default().push(i);
                if let Some(v)=cache.get(&cell){return Ok(*v)}
                let (v,n)=texture.sum(cell)?;w.source_node_visits+=n;
                cache.insert(cell,v);Ok(v)
            })?;
            w.cover_tests+=row.node_tests;w.references+=row.summaries;
            gains.push(b.num);rows.push(row);
        }
        w.unique_cells=cache.len();
        Ok((Self{_chart:chart,texture,rows,gains,incidence},w))
    }
    pub fn rows(&self)->&[Filtered]{&self.rows}
    pub fn generation(&self)->u64{self.texture.generation()}
    pub fn into_texture(self)->SourceTexture{self.texture}
    /// A texel contributes to exactly one cover cell per affected endpoint.
    /// Probe only its ancestors, update those endpoints by the exact signed
    /// source defect, without revisiting apertures or other source samples.
    pub fn edit_texel(&mut self,x:u32,y:u32,rgb:[u8;3])->Result<SourceEditWork,&'static str>{
        let (old,n)=self.texture.sum(SourceCell{x,y,side:1})?;
        let mut w=SourceEditWork{old_source_visits:n,..SourceEditWork::default()};
        let new=rgb.map(|v|v as u128);
        if old==new{return Ok(w)}
        let mut staged=BTreeMap::new();let mut side=1;
        for _ in 0..=self.texture.depth{
            let c=SourceCell{x:x/side*side,y:y/side*side,side};
            w.incidence_lookups+=1;
            if let Some(rows)=self.incidence.get(&c){
                for &i in rows{
                    let mut value=self.rows[i].numerator;
                    for k in 0..3{
                        let a=old[k]*self.gains[i][k];let b=new[k]*self.gains[i][k];
                        value[k]=value[k].checked_sub(a).and_then(|v|v.checked_add(b)).ok_or("source defect range")?;
                    }
                    if staged.insert(i,value).is_some(){return Err("overlapping endpoint cover")}
                }
            }
            side*=3;
        }
        w.new_nodes=self.texture.edit_known_changed(x,y,rgb)?;
        w.affected_endpoints=staged.len();
        for (i,v) in staged{self.rows[i].numerator=v;}
        Ok(w)
    }
}
#[cfg(test)]
mod source_resident_tests{
    use super::*;
    #[test] fn shared_dag_batch_and_local_reopening(){
        let emitter=Surface{id:2,axis:2,bounds:Box3{lo:[0,0,9],hi:[9,9,9]},material:Material::Emitter};
        let(c,_)=Chart::compile(&[emitter],&[],2,Box3{lo:[0;3],hi:[0;3]}).unwrap();
        let t=Tile{origin:[0;3],x0:0,x1:9,y0:0,y1:9,focal:9};
        let small=Tile{x1:3,y1:3,..t};
        let remote=Tile{x0:6,y0:6,..t};
        let nodes=[TextureNode::Uniform([1;3]),TextureNode::Uniform([2;3]),
            TextureNode::Branch([0,1,0,1,0,1,0,1,0])];
        let source=SourceTexture::new(2,8,&nodes,2).unwrap();
        let (mut resident,w)=SourceResident::new(&c,source,&[t,t,small,remote],100).unwrap();
        assert_eq!(w.references,4);assert_eq!(w.unique_cells,3);
        let before=resident.rows().to_vec();
        let change=resident.edit_texel(0,0,[9;3]).unwrap();
        assert_eq!(change.affected_endpoints,3);assert!(change.new_nodes<=9);
        for i in 0..3{assert_eq!(resident.rows()[i].numerator,before[i].numerator.map(|v|v+8));}
        assert_eq!(resident.rows()[3],before[3]);
        let expected=resident.rows().to_vec();
        let (fresh,_)=SourceResident::new(&c,resident.into_texture(),&[t,t,small,remote],100).unwrap();
        assert_eq!(fresh.rows(),expected.as_slice());
    }
}


/// Exact compressed trajectory in a closed transverse mirror corridor.
/// The scene is restricted to two finite parallel mirror rectangles and
/// one transverse emitter. Every omitted crossing is certified by the
/// affine extrema on the non-reflecting axes; there are no other blockers.
/// Boundary/tie cases refuse. All coordinates share the original integer
/// geometry unit. No RGB reflectivity is silently interpreted as amplitude.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct MirrorRun{
    first:Option<u32>,second:Option<u32>,reflections:u64,
    emitter:u32,endpoint_num:[i128;3],endpoint_den:i128,
    outgoing:[i64;3],length_squared_num:i128,length_squared_den:i128,
}
impl MirrorRun{
    pub fn walls(self)->(Option<u32>,Option<u32>){(self.first,self.second)}
    pub fn reflection_count(self)->u64{self.reflections}
    pub fn emitter(self)->u32{self.emitter}
    pub fn endpoint(self)->([i128;3],i128){(self.endpoint_num,self.endpoint_den)}
    pub fn outgoing(self)->[i64;3]{self.outgoing}
    pub fn length_squared(self)->(i128,i128){(self.length_squared_num,self.length_squared_den)}
    /// Number of complete alternating pairs and possible first-wall tail.
    pub fn pairs(self)->(u64,bool){(self.reflections/2,self.reflections%2!=0)}
}
/// Discover an entire mirror word without allocation proportional to its
/// length. Check the literal scene, not a caller-provided visibility flag.
/// Refusal is NOT a scene miss.
pub fn acquire_mirror_run(surfaces:&[Surface],ray:Ray)->Result<MirrorRun,&'static str>{
    if surfaces.len()!=3||!ray.valid(){return Err("mirror run domain")}
    let scene=scene_map(surfaces)?;
    let mut mirrors=scene.values().copied().filter(|s|matches!(s.material,Material::Mirror(_)));
    let mut low=mirrors.next().ok_or("mirror run walls")?;
    let mut high=mirrors.next().ok_or("mirror run walls")?;
    if mirrors.next().is_some()||low.axis!=high.axis{return Err("mirror run walls")}
    let emitter=scene.values().copied().find(|s|s.material==Material::Emitter).ok_or("mirror run emitter")?;
    let a=low.axis;let e=emitter.axis;
    if a==e{return Err("mirror run transverse exit")}
    if low.bounds.lo[a]>high.bounds.lo[a]{std::mem::swap(&mut low,&mut high)}
    let l=low.bounds.lo[a] as i128;let h=high.bounds.lo[a] as i128-l;
    let y=ray.origin[a] as i128-l;
    if h<=0||y<=0||y>=h{return Err("mirror run interior")}
    let de=ray.direction[e] as i128;
    if de==0{return Err("mirror run no transverse exit")}
    let t=T::new(emitter.bounds.lo[e] as i128-ray.origin[e] as i128,de);
    if t.n<=0{return Err("mirror run exit behind ray")}
    let mut endpoint=std::array::from_fn::<_,3,_>(|i|
        ray.origin[i] as i128*t.d+ray.direction[i] as i128*t.n);
    // The non-reflecting coordinates are affine over the entire time
    // interval. If both endpoints are inside each mirror aperture, every
    // intermediate crossing is inside, independent of reflection count.
    for i in 0..3{if i!=a{
        let start=ray.origin[i] as i128*t.d;let end=endpoint[i];
        for wall in [low,high]{
            if start.min(end)<wall.bounds.lo[i] as i128*t.d||
                start.max(end)>wall.bounds.hi[i] as i128*t.d{
                return Err("mirror run aperture refinement")
            }
        }
    }}
    let u=endpoint[a]-l*t.d;let cell=h*t.d;
    if u.rem_euclid(cell)==0{return Err("mirror run simultaneous exit and wall")}
    let k=u.div_euclid(cell);
    let reflections=u64::try_from(k.unsigned_abs()).map_err(|_|"mirror run count")?;
    let r=u.rem_euclid(2*cell);
    endpoint[a]=l*t.d+if r<=cell{r}else{2*cell-r};
    for i in 0..3{
        if endpoint[i]<emitter.bounds.lo[i] as i128*t.d||
            endpoint[i]>emitter.bounds.hi[i] as i128*t.d{return Err("mirror run exit aperture")}
    }
    let (first,second)=if reflections==0{(None,None)}
        else if ray.direction[a]>0{(Some(high.id),Some(low.id))}
        else{(Some(low.id),Some(high.id))};
    let mut outgoing=ray.direction;if reflections%2!=0{outgoing[a]=-outgoing[a]}
    let norm2=ray.direction.iter().map(|&x|(x as i128)*(x as i128)).sum::<i128>();
    // Original scene/ray LIMIT ensures all these products fit i128.
    Ok(MirrorRun{first,second,reflections,emitter:emitter.id,
        endpoint_num:endpoint,endpoint_den:t.d,outgoing,
        length_squared_num:t.n*t.n*norm2,length_squared_den:t.d*t.d})
}
#[cfg(test)]
mod mirror_run_tests{
    use super::*;
    fn fixture()->[Surface;3]{
        [Surface{id:1,axis:1,bounds:Box3{lo:[0,0,-10],hi:[1000,0,10]},material:Material::Mirror([255;3])},
         Surface{id:2,axis:1,bounds:Box3{lo:[0,3,-10],hi:[1000,3,10]},material:Material::Mirror([255;3])},
         Surface{id:3,axis:0,bounds:Box3{lo:[1000,0,-10],hi:[1000,3,10]},material:Material::Emitter}]
    }
    #[test]fn compressed_escape_and_refusal(){
        let scene=fixture();
        let r=acquire_mirror_run(&scene,Ray{origin:[0,1,0],direction:[1,1000,0]}).unwrap();
        assert_eq!(r.reflections,333333);assert_eq!(r.first,Some(2));
        assert_eq!(r.endpoint_num,[1000,1,0]);assert_eq!(r.endpoint_den,1);
        assert_eq!(r.outgoing,[1,-1000,0]);assert_eq!(r.pairs(),(166666,true));
        let r=acquire_mirror_run(&scene,Ray{origin:[0,1,0],direction:[1,-999,0]}).unwrap();
        assert_eq!(r.reflections,333000);assert_eq!(r.first,Some(1));
        assert_eq!(r.endpoint_num,[1000,1,0]);
        assert!(acquire_mirror_run(&scene,Ray{origin:[0,1,0],direction:[1,-1000,0]}).is_err());
        let mut clipped=scene;clipped[0].bounds.hi[0]=500;
        assert!(acquire_mirror_run(&clipped,Ray{origin:[0,1,0],direction:[1,1000,0]}).is_err());
    }
}
