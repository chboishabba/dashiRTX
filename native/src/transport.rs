//! Finite diffuse transport on world-space sites. Geometry gates each link;
//! the retained operator is camera-independent. Integer finite-bounce target,
//! plus a separate bound relative to the unrounded *same* finite-site model.
//! No continuous rendering-equation quadrature or GPU error claim.
use super::{Frame,Primitive,Scene,Rect,MAX,dot,sub,cross};
use std::sync::atomic::{AtomicU64,Ordering};
static NEXT_KERNEL:AtomicU64=AtomicU64::new(1);
use std::collections::{BTreeMap,BTreeSet};
const SCALE:u64=65536;
const MAX_SITES:usize=1024;
const MAX_LINKS:usize=262144;
pub type Rgb=[u32;3];

#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Site{pub id:u32,pub point:[i64;3],pub emission:[u16;3]}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct DiffusePatch{
    pub site:Site,pub normal:[i8;3],pub area:u32,pub reflectance:[u16;3],
}
/// A directed source -> receiver quadrature link, Q16 coefficients.
/// Incoming row sums must be <= 1/2 in every channel, BEFORE occlusion.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct Link{pub from:u32,pub to:u32,pub weight:[u16;3]}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct Work{
    pub scene_records:u64,pub link_support_tests:u64,pub segment_tests:u64,
    pub reopened_links:u64,pub changed_links:u64,pub rows:u64,pub weighted_edges:u64,
    pub reverse_edges:u64,pub changed_cells:u64,
    pub bound_cells:u64,pub copied_cells:u64,
}
#[derive(Clone,Copy)]
struct Edge{from:usize,to:usize,weight:[u16;3],visible:bool}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct Refinement{pub work:Work,pub bounces:usize,pub bound:u64,pub admitted:bool,pub fixed_point:bool}
fn v(p:[i64;3])->[i128;3]{p.map(|x|x as i128)}
fn valid_point(p:[i64;3])->bool{p.iter().all(|x|(-MAX..=MAX).contains(x))}
/// Conservative segment bounding box overlap; inclusive at boundaries.
fn may_block(a:[i64;3],b:[i64;3],p:Primitive)->bool{
    let (lo,hi)=match p{
        Primitive::Sphere(s)=>(s.center.map(|x|x-s.radius),s.center.map(|x|x+s.radius)),
        Primitive::Triangle(t)=>(std::array::from_fn(|i|t.vertices.iter().map(|v|v[i]).min().unwrap()),
                                 std::array::from_fn(|i|t.vertices.iter().map(|v|v[i]).max().unwrap())),
    };
    (0..3).all(|i|lo[i]<=a[i].max(b[i])&&hi[i]>=a[i].min(b[i]))
}
#[derive(Clone,Copy)]
struct Ratio(i128,i128);
impl Ratio{
    fn new(n:i128,d:i128)->Self{if d<0{Self(-n,-d)}else{Self(n,d)}}
    fn cmp(self,b:Self)->std::cmp::Ordering{(self.0*b.1).cmp(&(b.0*self.1))}
}
/// Exact intersection with the open segment (a,b), closed solid sphere
/// or closed two-sided triangle. Touching only at either endpoint is not
/// obstruction. Coplanar triangles clip the segment against all halfplanes.
fn blocks(a:[i64;3],b:[i64;3],p:Primitive)->bool{
    if !may_block(a,b,p){return false;}
    let a=v(a);let b=v(b);let d=sub(b,a);
    match p{
        Primitive::Sphere(s)=>{
            let q=sub(v(s.center),a);let k=dot(q,q)-(s.radius as i128).pow(2);
            let end=sub(v(s.center),b);let endk=dot(end,end)-(s.radius as i128).pow(2);
            if k<0||endk<0{return true;}
            let dd=dot(d,d);let qd=dot(q,d);
            qd>0&&qd<dd&&dd*k<=qd*qd
        }
        Primitive::Triangle(t)=>{
            let p=t.vertices.map(v);let e1=sub(p[1],p[0]);let e2=sub(p[2],p[0]);
            let h=cross(d,e2);let mut det=dot(e1,h);
            let ao=sub(a,p[0]);let q=cross(ao,e1);
            if det!=0{
                let(mut u,mut vv,mut tt)=(dot(ao,h),dot(d,q),dot(e2,q));
                if det<0{det=-det;u=-u;vv=-vv;tt=-tt;}
                return u>=0&&vv>=0&&u+vv<=det&&tt>0&&tt<det;
            }
            let n=cross(e1,e2);
            if dot(n,ao)!=0{return false;}
            // Project onto the dominant normal's perpendicular coordinate
            // plane; all edge functions are affine in segment parameter.
            let axis=(0..3).max_by_key(|&i|n[i].abs()).unwrap();
            let j=(axis+1)%3;let k=(axis+2)%3;let sign=n[axis].signum();
            let edge=|x:[i128;3],y:[i128;3],z:[i128;3]|
                sign*((y[j]-x[j])*(z[k]-x[k])-(y[k]-x[k])*(z[j]-x[j]));
            let mut lo=Ratio(0,1);let mut hi=Ratio(1,1);
            for i in 0..3{
                let f=edge(p[i],p[(i+1)%3],a);let g=edge(p[i],p[(i+1)%3],b)-f;
                if g==0{if f<0{return false;}continue;}
                let cut=Ratio::new(-f,g);
                if g>0{if cut.cmp(lo).is_gt(){lo=cut;}}else if cut.cmp(hi).is_lt(){hi=cut;}
                if lo.cmp(hi).is_gt(){return false;}
            }
            lo.cmp(Ratio(1,1)).is_lt()&&hi.cmp(Ratio(0,1)).is_gt()
        }
    }
}
fn visibility(a:[i64;3],b:[i64;3],scene:&Scene,w:&mut Work)->bool{
    for &p in scene.0.values(){
        w.link_support_tests+=1;
        if may_block(a,b,p){w.segment_tests+=1;if blocks(a,b,p){return false;}}
    }true
}
fn ceil_div(a:u64,b:u64)->u64{a.div_ceil(b)}
/// All site values are fixed-point radiance units; 65535 maps to full
/// display intensity. Rows are nonnegative and strictly contractive.
pub struct Kernel{
    owner:u64,seq:u64,identity:u64,revision:u64,changed_final:BTreeSet<usize>,
    scene:Scene,sites:Vec<Site>,ids:BTreeMap<u32,usize>,
    edges:Vec<Edge>,incoming:Vec<Vec<usize>>,outgoing:Vec<Vec<usize>>,
    levels:Vec<Vec<Rgb>>,q:u64,
}
impl Kernel{
    /// Build point-quadrature Lambertian links for axis-unit normals.
    /// weight = floor(rho_Q16 * area_source * cos_i*cos_j/(pi*r^2)).
    /// Use rational 113/355 for 1/pi; no floating predicates. This is a
    /// declared point-quadrature model, not an area integral error bound.
    /// Reject noncontractive scenes instead of silently renormalizing.
    pub fn from_patches(frame:&Frame,patches:&[DiffusePatch],bounces:u8)->Result<(Self,Work),&'static str>{
        if patches.is_empty()||patches.len()>MAX_SITES{return Err("site capacity");}
        for p in patches{
            if !valid_point(p.site.point)||p.area==0||p.area>1_000_000||
               p.normal.iter().map(|&x|(x as i32).abs()).sum::<i32>()!=1{return Err("invalid diffuse patch");}
        }
        let mut links=Vec::new();
        for a in patches{for b in patches{
            if a.site.id==b.site.id{continue;}
            let d=sub(v(b.site.point),v(a.site.point));let r2=dot(d,d);
            if r2==0{return Err("coincident sites");}
            let ca=dot(a.normal.map(|x|x as i128),d);
            let cb=dot(b.normal.map(|x|x as i128),d.map(|x|-x));
            if ca<=0||cb<=0{continue;}
            let numerator=a.area as i128*ca*cb*113;let denominator=355*r2*r2;
            let mut weight=[0u16;3];
            for i in 0..3{
                let q=b.reflectance[i] as i128*numerator/denominator;
                weight[i]=u16::try_from(q).map_err(|_|"quadrature coefficient overflow")?;
            }
            if weight!=[0;3]{
                if links.len()==MAX_LINKS{return Err("link capacity");}
                links.push(Link{from:a.site.id,to:b.site.id,weight});
            }
        }}
        Self::new(frame,patches.iter().map(|p|p.site).collect(),&links,bounces)
    }
    pub fn new(frame:&Frame,sites:Vec<Site>,links:&[Link],bounces:u8)->Result<(Self,Work),&'static str>{
        if sites.is_empty()||sites.len()>MAX_SITES||links.len()>MAX_LINKS||bounces>32{return Err("transport capacity");}
        let mut ids=BTreeMap::new();
        for (i,s) in sites.iter().enumerate(){
            if !valid_point(s.point)||ids.insert(s.id,i).is_some(){return Err("invalid site");}
        }
        let n=sites.len();let mut edges=Vec::new();let mut pairs=BTreeSet::new();
        let mut incoming=vec![Vec::new();n];let mut outgoing=vec![Vec::new();n];
        let mut sums=vec![[0u64;3];n];
        // Validate complete graph and row budget before any visibility work.
        for l in links{
            let from=*ids.get(&l.from).ok_or("unknown source")?;
            let to=*ids.get(&l.to).ok_or("unknown receiver")?;
            if from==to||sites[from].point==sites[to].point||!pairs.insert((from,to)){return Err("invalid link");}
            for c in 0..3{sums[to][c]+=l.weight[c] as u64;
                if sums[to][c]>SCALE/2{return Err("noncontractive row");}}
            if l.weight==[0;3]{continue;}
            incoming[to].push(edges.len());outgoing[from].push(edges.len());
            edges.push(Edge{from,to,weight:l.weight,visible:false});
        }
        let q=sums.iter().flatten().copied().max().unwrap_or(0);
        let mut w=Work{scene_records:frame.scene.len() as u64,..Work::default()};
        for e in &mut edges{e.visible=visibility(sites[e.from].point,sites[e.to].point,&frame.scene,&mut w);}
        let identity=NEXT_KERNEL.fetch_update(Ordering::Relaxed,Ordering::Relaxed,|n|n.checked_add(1)).map_err(|_|"kernel identity exhausted")?;
        let mut k=Self{owner:frame.delta.owner,seq:frame.delta.seq,identity,revision:0,changed_final:BTreeSet::new(),scene:frame.scene.clone(),
            sites,ids,edges,incoming,outgoing,levels:vec![vec![[0;3];n];bounces as usize+1],q};
        for i in 0..n{k.levels[0][i]=k.sites[i].emission.map(u32::from);}
        for level in 1..k.levels.len(){for i in 0..n{
            let value=k.row(level,i,&mut w);k.levels[level][i]=value;
        }}
        Ok((k,w))
    }
    fn row(&self,level:usize,i:usize,w:&mut Work)->Rgb{
        w.rows+=1;let mut sum=[0u64;3];
        for &j in &self.incoming[i]{
            w.weighted_edges+=1;let e=self.edges[j];
            if e.visible{for c in 0..3{sum[c]+=e.weight[c] as u64*self.levels[level-1][e.from][c] as u64;}}
        }
        std::array::from_fn(|c|self.sites[i].emission[c] as u32+(sum[c]/SCALE) as u32)
    }
    // Recompute only rows touched by changed E, changed K, or a changed
    // predecessor. Unchanged integer output kills its downstream residual.
    fn reopen(&mut self,emit:&BTreeSet<usize>,changed_rows:&BTreeSet<usize>,w:&mut Work)->BTreeSet<usize>{
        let mut changed=BTreeSet::new();
        for &i in emit{
            let value=self.sites[i].emission.map(u32::from);
            if self.levels[0][i]!=value{self.levels[0][i]=value;changed.insert(i);w.changed_cells+=1;}
        }
        for level in 1..self.levels.len(){
            let mut dirty=changed_rows.clone();dirty.extend(emit.iter().copied());
            for i in changed{for &j in &self.outgoing[i]{w.reverse_edges+=1;
                let e=self.edges[j];if e.visible{dirty.insert(e.to);}
            }}
            changed=BTreeSet::new();
            for i in dirty{let value=self.row(level,i,w);
                if self.levels[level][i]!=value{self.levels[level][i]=value;changed.insert(i);w.changed_cells+=1;}
            }
        }
        changed
    }
    /// Local source edits: validate entire transaction, retain K and all
    /// unaffected bounce layers. No geometry or visibility work.
    pub fn set_emissions(&mut self,edits:&[(u32,[u16;3])])->Result<Work,&'static str>{
        let mut seen=BTreeSet::new();
        for &(id,_) in edits{if !seen.insert(*self.ids.get(&id).ok_or("unknown site")?){return Err("duplicate emission");}}
        let changed:BTreeSet<_>=edits.iter().filter_map(|&(id,value)|{
            let i=self.ids[&id];(self.sites[i].emission!=value).then_some(i)
        }).collect();
        if changed.is_empty(){return Ok(Work::default());}
        let next=self.revision.checked_add(1).ok_or("kernel revision exhausted")?;
        for &(id,value) in edits{let i=self.ids[&id];self.sites[i].emission=value;}
        let mut w=Work::default();self.changed_final=self.reopen(&changed,&BTreeSet::new(),&mut w);
        self.revision=next;Ok(w)
    }
    /// Frame owns actual geometry. Compare snapshots on a new generation
    /// (charged), then reopen links touching any old/new changed bound.
    /// Insertion of a previously unknown blocker cannot be missed.
    /// Sites/weights themselves are immutable: moving sites needs rebuild.
    pub fn sync_geometry(&mut self,frame:&Frame)->Result<Work,&'static str>{
        if frame.delta.owner!=self.owner||frame.delta.seq<self.seq{return Err("foreign or stale frame");}
        if frame.delta.seq==self.seq{return Ok(Work::default());}
        let next=self.revision.checked_add(1).ok_or("kernel revision exhausted")?;
        let mut w=Work{scene_records:(self.scene.len()+frame.scene.len()) as u64,..Work::default()};
        let mut changed=Vec::new();
        for (&id,&p) in &self.scene.0{
            if !frame.scene.get(id).is_some_and(|q|p.same_geometry(q)){changed.push(p);}
        }
        for (&id,&p) in &frame.scene.0{
            if !self.scene.get(id).is_some_and(|q|p.same_geometry(q)){changed.push(p);}
        }
        let mut rows=BTreeSet::new();
        // The operator owns fixed quadrature sites and coefficients. A
        // moved/deleted/inserted site-bound primitive cannot masquerade as
        // an ordinary moving blocker. Refuse before any state mutation.
        if changed.iter().any(|p|self.ids.contains_key(&p.id())){
            return Err("site-bound geometry changed; rebuild quadrature");
        }
        if !changed.is_empty(){
            for e in &mut self.edges{
                let a=self.sites[e.from].point;let b=self.sites[e.to].point;
                if changed.iter().any(|&p|{w.link_support_tests+=1;may_block(a,b,p)}){
                    w.reopened_links+=1;
                    let new=visibility(a,b,&frame.scene,&mut w);
                    if new!=e.visible{e.visible=new;rows.insert(e.to);w.changed_links+=1;}
                }
            }
        }
        self.scene=frame.scene.clone();self.seq=frame.delta.seq;
        self.changed_final=self.reopen(&BTreeSet::new(),&rows,&mut w);self.revision=next;Ok(w)
    }
    pub fn revision(&self)->u64{self.revision}
    pub fn radiance(&self,id:u32)->Option<Rgb>{self.ids.get(&id).map(|&i|self.levels.last().unwrap()[i])}
    pub fn layer(&self,bounce:usize)->Option<&[Rgb]>{self.levels.get(bounce).map(Vec::as_slice)}
    pub fn bounces(&self)->usize{self.levels.len()-1}
    /// Bound to the real-valued infinite-bounce solution of this exact
    /// quantized-weight discrete graph, in radiance units. Not a physical
    /// scene-discretization bound. Row bound uses all links, even blocked.
    pub fn infinite_model_error_bound(&self)->u64{
        self.bound(&mut Work::default()).0
    }
    // Independent a priori geometric tail plus accumulated floor bound,
    // tightened by the actual adjacent-layer residual (Banach posterior).
    fn bound(&self,w:&mut Work)->(u64,bool){
        let n=self.sites.len() as u64;
        w.bound_cells+=n;
        let e=self.sites.iter().flat_map(|s|s.emission).max().unwrap_or(0) as u64;
        if self.q==0||e==0{return (0,true);}
        let mut tail=ceil_div(e*SCALE,SCALE-self.q);
        for _ in 0..self.levels.len(){tail=ceil_div(tail*self.q,SCALE);}
        let mut bound=tail+if self.levels.len()==1{0}else{ceil_div(SCALE,SCALE-self.q)};
        if self.levels.len()==1{return (bound,false);}
        w.bound_cells+=n*2;
        let last=self.levels.last().unwrap();let prev=&self.levels[self.levels.len()-2];
        let delta=last.iter().zip(prev).flat_map(|(a,b)|(0..3).map(move |c|a[c].abs_diff(b[c]) as u64)).max().unwrap_or(0);
        // ||F(x_n)-x_n|| <= q ||x_n-x_(n-1)|| + 1 (units);
        // divide by 1-q. q here is stored scaled by SCALE.
        let posterior=ceil_div(self.q*delta+SCALE,SCALE-self.q);
        bound=bound.min(posterior);
        (bound,delta==0)
    }
    /// Coarse-first bounce acquisition. Budget is paid row evaluations,
    /// not time, allocations or edge work. Copy and bound scans are counted
    /// separately. Only a whole new layer can be published. If quantization
    /// reaches a fixed point above epsilon, refuse rather than promise more
    /// iterations will help. The bound is for the same discrete graph.
    pub fn refine_to_error(&mut self,epsilon:u64,max_bounces:u8,row_budget:u64)->Result<Refinement,&'static str>{
        if max_bounces>32||(max_bounces as usize)<self.bounces(){return Err("invalid refinement limit");}
        let original=self.bounces();let mut w=Work::default();
        let(mut bound,mut fixed)=self.bound(&mut w);
        let mut next_revision=None;
        while bound>epsilon&&!fixed&&self.bounces()<max_bounces as usize{
            let level=self.levels.len();let mut dirty=BTreeSet::new();
            if level==1{
                dirty.extend((0..self.sites.len()).filter(|&i|!self.incoming[i].is_empty()));
            }else{
                let prev=&self.levels[level-2];let last=&self.levels[level-1];
                w.bound_cells+=(self.sites.len()*2) as u64;
                for i in 0..self.sites.len(){if last[i]!=prev[i]{
                    for &j in &self.outgoing[i]{
                        w.reverse_edges+=1;let e=self.edges[j];if e.visible{dirty.insert(e.to);}
                    }
                }}
            }
            if dirty.len() as u64>row_budget-w.rows{break;}
            if next_revision.is_none(){next_revision=Some(self.revision.checked_add(1).ok_or("kernel revision exhausted")?);}
            let mut next=self.levels.last().unwrap().clone();w.copied_cells+=next.len() as u64;
            for i in dirty{
                let value=self.row(level,i,&mut w);
                if next[i]!=value{next[i]=value;w.changed_cells+=1;}
            }
            self.levels.push(next);(bound,fixed)=self.bound(&mut w);
        }
        if let Some(revision)=next_revision{
            let before=&self.levels[original];let after=self.levels.last().unwrap();
            w.bound_cells+=(before.len()*2) as u64;
            self.changed_final=before.iter().zip(after).enumerate().filter_map(|(i,(a,b))|(a!=b).then_some(i)).collect();
            self.revision=revision;
        }
        Ok(Refinement{work:w,bounces:self.bounces(),bound,admitted:bound<=epsilon,fixed_point:fixed})
    }
    /// Quantized display of an admitted discrete model. Finite target is
    /// still available via present(); a failed infinite-model budget is not
    /// silently promoted to a qualified physical output.
    pub fn present_bounded(&self,frame:&Frame,bg:[u8;3],epsilon:u64)->Result<Vec<LitSample>,&'static str>{
        if self.infinite_model_error_bound()>epsilon{return Err("transport error budget unresolved");}
        self.present(frame,bg)
    }
    /// Dense explicit presentation; one site per observed object ID.
    /// Unbound hits remain Unknown, not black. No geometric shading per
    /// pixel yet; point-quadrature sites must match the desired observer.
    pub fn present(&self,frame:&Frame,background:[u8;3])->Result<Vec<LitSample>,&'static str>{
        if frame.delta.owner!=self.owner||frame.delta.seq!=self.seq{return Err("geometry not synchronized");}
        Ok(frame.pixels().iter().map(|p|self.sample(*p,background)).collect())
    }
    fn sample(&self,p:super::Pixel,bg:[u8;3])->LitSample{
        match p{None=>LitSample::Known(bg),Some(h)=>match self.radiance(h.id){
            Some(v)=>LitSample::Known(display(v)),None=>LitSample::Unknown}}
    }
}
pub fn display(v:Rgb)->[u8;3]{v.map(|x|((x.min(65535)*255+32767)/65535) as u8)}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum LitSample{Known([u8;3]),Unknown}

/// Retained display samples. Frame delta gives primary visibility changes;
/// kernel revision gives radiance changes. Reuse the primary conservative
/// reverse tile incidence rather than building a duplicate pixel index.
/// Immediate-predecessor only: a missed delta needs a new checkpoint.
pub struct LitView{
    frame_owner:u64,frame_seq:u64,kernel_owner:u64,kernel_revision:u64,
    width:usize,height:usize,background:[u8;3],samples:Vec<LitSample>,
    unknown:usize,changed:Vec<usize>,previous_revision:Option<u64>,last_shift:Option<(i64,i64)>,
}
/// Borrowed latest committed view delta. Geometry shift is a separate chart;
/// no-shift changed indices identify precisely the writes to the lit buffer.
pub struct ViewDelta<'a>{
    pub previous_revision:u64,pub revision:u64,pub shift:Option<(i64,i64)>,
    pub changed_pixels:&'a[usize],
}
#[derive(Clone,Copy,Debug,Default,PartialEq,Eq)]
pub struct ViewWork{
    pub inspected_pixels:u64,pub writes:u64,pub shifted_pixels:u64,
    pub radiance_tiles:u64,pub full_fallbacks:u64,
    pub unknown_scan_pixels:u64,
}
impl LitView{
    pub fn checkpoint(frame:&Frame,kernel:&Kernel,background:[u8;3])->Result<Self,&'static str>{
        let samples=kernel.present(frame,background)?;
        let unknown=samples.iter().filter(|s|**s==LitSample::Unknown).count();
        Ok(Self{frame_owner:frame.delta.owner,frame_seq:frame.delta.seq,
            kernel_owner:kernel.identity,kernel_revision:kernel.revision,
            width:frame.camera.width,height:frame.camera.height,background,
            samples,unknown,changed:Vec::new(),previous_revision:None,last_shift:None})
    }
    pub fn samples(&self)->&[LitSample]{&self.samples}
    pub fn revision(&self)->u64{self.kernel_revision}
    pub fn extent(&self)->(usize,usize){(self.width,self.height)}
    pub fn unknown_count(&self)->usize{self.unknown}
    pub fn last_delta(&self)->Option<ViewDelta<'_>>{
        self.previous_revision.map(|previous_revision|ViewDelta{previous_revision,
            revision:self.kernel_revision,shift:self.last_shift,changed_pixels:&self.changed})
    }
    fn update_pixel(&mut self,i:usize,frame:&Frame,kernel:&Kernel,w:&mut ViewWork){
        let value=kernel.sample(frame.pixels()[i],self.background);
        if self.samples[i]!=value{
            if self.samples[i]==LitSample::Unknown{self.unknown-=1;}
            if value==LitSample::Unknown{self.unknown+=1;}
            self.samples[i]=value;self.changed.push(i);w.writes+=1;
        }
    }
    fn update_rect(&mut self,r:Rect,frame:&Frame,kernel:&Kernel,ids:Option<&BTreeSet<u32>>,w:&mut ViewWork){
        for y in r.y0..r.y1{for x in r.x0..r.x1{
            let i=y*self.width+x;w.inspected_pixels+=1;
            if ids.map_or(true,|ids|frame.pixels()[i].is_some_and(|h|ids.contains(&h.id))){
                self.update_pixel(i,frame,kernel,w);
            }
        }}
    }
    fn shift(&mut self,dx:i64,dy:i64,w:&mut ViewWork){
        let width=self.width as i64;let height=self.height as i64;
        // Producer only emits a shift with nonempty overlap.
        let x0=dx.max(0);let x1=(width+dx).min(width);
        let y0=dy.max(0);let y1=(height+dy).min(height);
        let len=(x1-x0) as usize;let sx=(x0-dx) as usize;
        for j in 0..(y1-y0){
            let y=if dy>0{y1-1-j}else{y0+j};let sy=(y-dy) as usize;
            let src=sy*self.width+sx;let dst=y as usize*self.width+x0 as usize;
            self.samples.copy_within(src..src+len,dst);
        }
        w.shifted_pixels+=len as u64*(y1-y0) as u64;
        self.unknown=self.samples.iter().filter(|s|**s==LitSample::Unknown).count();
        w.unknown_scan_pixels+=self.samples.len() as u64;
    }
    pub fn apply(&mut self,frame:&Frame,kernel:&Kernel)->Result<ViewWork,&'static str>{
        let d=&frame.delta;
        if d.owner!=self.frame_owner||kernel.identity!=self.kernel_owner||
            kernel.owner!=d.owner||kernel.seq!=d.seq||
            frame.camera.width!=self.width||frame.camera.height!=self.height{return Err("view owner, extent or geometry mismatch");}
        let frame_changed=d.seq!=self.frame_seq;
        let light_changed=kernel.revision!=self.kernel_revision;
        if frame_changed&&(d.parent!=Some(self.frame_seq)||self.frame_seq.checked_add(1)!=Some(d.seq)){
            return Err("missed frame delta; checkpoint required");
        }
        if light_changed&&self.kernel_revision.checked_add(1)!=Some(kernel.revision){
            return Err("missed light delta; checkpoint required");
        }
        let mut w=ViewWork::default();
        if !frame_changed&&!light_changed{return Ok(w);}
        self.changed.clear();self.previous_revision=Some(self.kernel_revision);self.last_shift=None;
        if frame_changed{
            if let Some((dx,dy))=d.shift{self.last_shift=Some((dx,dy));self.shift(dx,dy,&mut w);}
            for &r in &d.patches{self.update_rect(r,frame,kernel,None,&mut w);}
        }
        if light_changed&&!kernel.changed_final.is_empty(){
            let ids:BTreeSet<_>=kernel.changed_final.iter().map(|&i|kernel.sites[i].id).collect();
            if let Some(index)=&frame.index{
                let tiles:BTreeSet<_>=ids.iter().flat_map(|&id|index.tiles_for(id).iter().copied()).collect();
                w.radiance_tiles=tiles.len() as u64;
                for t in tiles{self.update_rect(index.rect(frame.camera,t),frame,kernel,Some(&ids),&mut w);}
            }else{
                w.full_fallbacks+=1;self.update_rect(Rect::full(frame.camera),frame,kernel,Some(&ids),&mut w);
            }
        }
        self.frame_seq=d.seq;self.kernel_revision=kernel.revision;Ok(w)
    }
}

#[cfg(test)]
mod tests{
    use super::*;use crate::{Camera,Frame,Sphere,Triangle,Edit};
    fn frame()->Frame{Frame::new(Camera{origin:[0;3],focal:40,cx:10,cy:10,width:21,height:21},Scene::default()).unwrap().0}
    fn sites()->Vec<Site>{vec![
        Site{id:1,point:[-10,0,20],emission:[60000,5000,0]},
        Site{id:2,point:[10,0,20],emission:[0;3]},
        Site{id:3,point:[20,0,20],emission:[0;3]},
        Site{id:4,point:[40,0,20],emission:[5;3]},
    ]}
    fn links()->Vec<Link>{vec![Link{from:1,to:2,weight:[16384;3]},Link{from:2,to:3,weight:[16384;3]}]}
    #[test]fn sparse_source_and_new_blocker_equal_full_rebuild(){
        let mut f=frame();let mut s=sites();let l=links();
        let(mut k,_)=Kernel::new(&f,s.clone(),&l,5).unwrap();
        assert_eq!(k.radiance(2),Some([15000,1250,0]));
        assert_eq!(k.radiance(3),Some([3750,312,0]));
        s[0].emission=[40000,8000,0];
        let w=k.set_emissions(&[(1,s[0].emission)]).unwrap();
        assert_eq!(w.segment_tests,0);
        assert!(w.rows<20);
        let fresh=Kernel::new(&f,s.clone(),&l,5).unwrap().0;assert_eq!(k.levels,fresh.levels);
        let p=Primitive::Sphere(Sphere{id:100,center:[0,0,20],radius:2,rgb:[1;3]});
        f.edit(&[Edit::Upsert(p)]).unwrap();assert!(k.present(&f,[0;3]).is_err());
        let w=k.sync_geometry(&f).unwrap();assert_eq!(w.changed_links,1);
        assert_eq!(k.radiance(2),Some([0;3]));assert_eq!(k.radiance(3),Some([0;3]));
        assert_eq!(k.levels,Kernel::new(&f,s.clone(),&l,5).unwrap().0.levels);
        f.edit(&[Edit::Remove(100)]).unwrap();k.sync_geometry(&f).unwrap();
        assert_eq!(k.levels,Kernel::new(&f,s,&l,5).unwrap().0.levels);
        assert_eq!(k.sync_geometry(&f).unwrap(),Work::default());
    }
    #[test]fn open_segment_boundary_and_coplanar_triangle(){
        let p=Primitive::Triangle(Triangle{id:1,vertices:[[0,0,0],[10,0,0],[0,10,0]],rgb:[0;3]});
        assert!(blocks([-1,1,0],[6,1,0],p));
        assert!(!blocks([-1,0,0],[0,0,0],p));
        assert!(blocks([1,1,-1],[1,1,1],p));
        assert!(!blocks([1,1,0],[1,1,1],p));
        let s=Primitive::Sphere(Sphere{id:2,center:[0;3],radius:2,rgb:[0;3]});
        assert!(blocks([-5,2,0],[5,2,0],s));assert!(!blocks([-5,2,0],[0,2,0],s));
        assert!(blocks([2,0,0],[-2,0,0],s));assert!(!blocks([2,0,0],[5,0,0],s));
    }
    #[test]fn offscreen_blocker_changes_visible_transport_and_retained_view(){
        let c=Camera{origin:[0;3],focal:48,cx:32,cy:24,width:65,height:49};
        let receiver=Primitive::Triangle(Triangle{id:2,vertices:[[-100,-100,60],[100,-100,60],[0,100,60]],rgb:[0;3]});
        let(mut f,_)=Frame::new(c,Scene::mixed([receiver]).unwrap()).unwrap();
        let p=[DiffusePatch{site:Site{id:1,point:[80,0,20],emission:[60000;3]},normal:[0,0,1],area:100_000,reflectance:[0;3]},
            DiffusePatch{site:Site{id:2,point:[0,0,60],emission:[0;3]},normal:[0,0,-1],area:100,reflectance:[32000;3]}];
        let(mut k,_)=Kernel::from_patches(&f,&p,6).unwrap();
        let mut v=LitView::checkpoint(&f,&k,[0;3]).unwrap();
        assert!(k.radiance(2).unwrap()[0]>0);
        assert_eq!(v.apply(&f,&k).unwrap(),ViewWork::default());
        let p=Primitive::Sphere(Sphere{id:3,center:[40,0,40],radius:2,rgb:[0;3]});
        let w=f.edit(&[Edit::Upsert(p)]).unwrap();assert_eq!(w.ray_tests,0);
        assert_eq!(k.sync_geometry(&f).unwrap().changed_links,1);
        assert_eq!(k.radiance(2),Some([0;3]));
        let w=v.apply(&f,&k).unwrap();assert!(w.writes>0);
        assert_eq!(v.samples(),k.present(&f,[0;3]).unwrap().as_slice());
        f.edit(&[Edit::Remove(3)]).unwrap();k.sync_geometry(&f).unwrap();v.apply(&f,&k).unwrap();
        let mut c=c;c.cx+=1;let scene=f.scene.clone();
        f.update(c,scene).unwrap();k.sync_geometry(&f).unwrap();v.apply(&f,&k).unwrap();
        assert_eq!(v.samples(),k.present(&f,[0;3]).unwrap().as_slice());
        k.set_emissions(&[(1,[50000;3])]).unwrap();k.set_emissions(&[(1,[40000;3])]).unwrap();
        assert!(v.apply(&f,&k).is_err());
    }
    #[test]fn moved_site_refuses_stale_quadrature(){
        let c=Camera{origin:[0;3],focal:40,cx:10,cy:10,width:21,height:21};
        let mut t=Triangle{id:1,vertices:[[-3,-3,20],[3,-3,20],[0,3,20]],rgb:[1;3]};
        let(mut f,_)=Frame::new(c,Scene::mixed([Primitive::Triangle(t)]).unwrap()).unwrap();
        let(mut k,_)=Kernel::new(&f,vec![Site{id:1,point:[0,0,20],emission:[500;3]}],&[],0).unwrap();
        let revision=k.revision();t.vertices.iter_mut().for_each(|p|p[0]+=1);
        f.edit(&[Edit::Upsert(Primitive::Triangle(t))]).unwrap();
        assert!(k.sync_geometry(&f).is_err());assert_eq!(k.revision(),revision);
        assert!(k.present(&f,[0;3]).is_err());
    }
    #[test]fn refine_budget_and_sparse_layers_match_fixed_depth(){
        let f=frame();let s=sites();let mut l=links();
        l.push(Link{from:3,to:1,weight:[16384;3]});
        let(mut k,_)=Kernel::new(&f,s.clone(),&l,0).unwrap();
        let before=k.revision();
        let refused=k.refine_to_error(0,12,0).unwrap();
        assert!(!refused.admitted);assert_eq!(k.revision(),before);assert_eq!(k.bounces(),0);
        let report=k.refine_to_error(20,12,1000).unwrap();
        assert!(report.admitted);assert!(report.bounces>0);
        let fresh=Kernel::new(&f,s,&l,report.bounces as u8).unwrap().0;
        assert_eq!(k.levels,fresh.levels);
        assert!(k.present_bounded(&f,[0;3],report.bound).is_ok());
    }
    #[test]fn patch_quadrature_and_contraction(){
        let f=frame();
        let p=[DiffusePatch{site:Site{id:1,point:[0,0,20],emission:[65535;3]},normal:[0,0,1],area:100,reflectance:[32000;3]},
               DiffusePatch{site:Site{id:2,point:[0,0,30],emission:[0;3]},normal:[0,0,-1],area:100,reflectance:[32000;3]}];
        let(k,_)=Kernel::from_patches(&f,&p,8).unwrap();
        assert!(k.radiance(2).unwrap()[0]>0);assert!(k.infinite_model_error_bound()<100);
        let bad=[Link{from:1,to:2,weight:[40000;3]}];
        assert!(Kernel::new(&f,sites(),&bad,1).is_err());
    }
}
