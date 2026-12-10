//! Restricted camera weld: an unobstructed Lambertian receiver plane,
//! exact pixel footprints, finite discrete thin-lens quadrature, achromatic
//! caustic geometry, caller-normalized spectral response and original
//! Frame/ResidentView/CIE. Not arbitrary visibility or continuous pupil.
use super::{PlaneDetector,SmoothError,R,batch::{BatchPull,BatchWork,LatticeWork}};
use crate::{Camera,Frame,FrameDelta,Primitive,Triangle,Scene,Rect,ResidentView,Pixel,MAX};
use crate::operator_chart::{Cie1931Samples,CieSupport,EnergyInterval,admit_xyz_srgb};
use std::collections::{BTreeMap,BTreeSet};
type Key=[i128;2];
type Flux=[u128;2];
const Q40:u128=1<<40;

#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub struct PupilSample{pub offset:[i64;2],pub weight:u64}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct Lens{pub focus:i64,pub samples:Vec<PupilSample>}
#[derive(Clone,Debug,Default)]
pub struct CameraWork{
    pub layout_links:usize,pub unique_demands:usize,pub demand_reuses:usize,
    pub support_ranges:usize,pub support_links:usize,pub reverse_links:usize,
    pub support_candidates:usize,pub support_sweep_visits:usize,
    pub region_visits:usize,pub clip_steps:usize,pub root_guards:usize,
    pub subdivision_nodes:usize,pub queried_demands:usize,pub colour_pixels:usize,
    pub frame_writes:usize,pub primary_ray_tests:u64,
    pub primary_pixel_writes:u64,pub transported_pixels:u64,
    pub batch_pairs:usize,pub batch_build_visits:usize,pub batch_sort_comparisons:usize,
    pub batch_build_nodes:usize,pub batch_snapshot_nodes:usize,pub batch_peak_pending:usize,
    pub batch_pending:usize,pub batch_rejected:usize,pub batch_accepted:usize,
    pub batch_leaf_pairs:usize,pub snapshot_demand_reads:usize,
    pub lattice_nodes:usize,pub lattice_rows:usize,pub lattice_keys:usize,
    pub lattice_index_links:usize,pub lattice_groups:usize,pub refined_facets:usize,
    pub precision_demand_reads:usize,
}
impl CameraWork{
    fn query_steps(&self)->usize{
        self.region_visits+self.batch_pairs+self.lattice_nodes+self.lattice_rows+self.lattice_keys+
            self.refined_facets+self.clip_steps+self.root_guards+self.subdivision_nodes
    }
    fn record_lattice(&mut self,b:&LatticeWork){
        self.lattice_nodes+=b.source_nodes;self.lattice_rows+=b.row_visits;
        self.lattice_keys+=b.key_visits;self.lattice_index_links+=b.index_links;
        self.lattice_groups+=b.groups;self.refined_facets+=b.refined_facets;
        self.clip_steps+=b.optical.clip_steps;self.root_guards+=b.optical.root_guards;
        self.subdivision_nodes+=b.optical.subdivision_nodes;
    }
    fn record_batch(&mut self,b:&BatchWork){
        self.batch_pairs+=b.pairs;self.batch_build_visits+=b.build_visits;
        self.batch_sort_comparisons+=b.sort_comparisons;self.batch_build_nodes+=b.build_nodes;
        self.batch_snapshot_nodes+=b.snapshot_nodes;self.batch_peak_pending=self.batch_peak_pending.max(b.peak_pending);
        self.batch_pending=b.pending_pairs;self.batch_rejected+=b.rejected_pairs;
        self.batch_accepted+=b.accepted_pairs;self.batch_leaf_pairs+=b.leaf_pairs;
        self.clip_steps+=b.optical.clip_steps;self.root_guards+=b.optical.root_guards;
        self.subdivision_nodes+=b.optical.subdivision_nodes;
    }
}
struct Layout{
    pitch:i128,bases:Vec<Key>,total:u128,
    rows:Vec<Vec<(Key,u64)>>,reverse:BTreeMap<Key,Vec<usize>>,
}
impl Layout{
    fn new(c:Camera,z:i64,lens:&Lens,budget:usize,w:&mut CameraWork)->R<Self>{
        if !c.valid()||!(-MAX..=MAX).contains(&z)||z<=c.origin[2]||
            !(1..=2*MAX).contains(&lens.focus)||lens.samples.is_empty()||lens.samples.len()>32{
            return Err("caustic camera regime")
        }
        let d=i128::from(z-c.origin[2]);let f=i128::from(c.focal);
        if d%f!=0||d/f%2!=0{return Err("camera footprint integer grid")}
        let pitch=d/f;
        let base=[i128::from(c.origin[0])-pitch*i128::from(c.cx)-pitch/2,
                  i128::from(c.origin[1])-pitch*i128::from(c.cy)-pitch/2];
        let inside=|v:Key|v[0]>=-i128::from(MAX)&&v[1]>=-i128::from(MAX)&&
            v[0]+pitch*c.width as i128<=i128::from(MAX)&&
            v[1]+pitch*c.height as i128<=i128::from(MAX);
        if !inside(base){return Err("camera receiver extent")}
        let mut merged=BTreeMap::<Key,u64>::new();
        for p in &lens.samples{
            if p.weight==0||p.weight>1_000_000||p.offset.iter().any(|v|v.unsigned_abs()>MAX as u64){
                return Err("camera pupil range")
            }
            let mut b=base;
            for k in 0..2{
                let n=i128::from(p.offset[k])*(i128::from(lens.focus)-d);
                if n%i128::from(lens.focus)!=0{return Err("camera pupil integer grid")}
                b[k]+=n/i128::from(lens.focus);
            }
            if !inside(b){return Err("camera pupil receiver extent")}
            *merged.entry(b).or_default()+=p.weight;
        }
        let (bases,weights):(Vec<_>,Vec<_>)=merged.into_iter().unzip();
        let total=weights.iter().map(|&v|u128::from(v)).sum();
        let n=c.width*c.height;
        let links=n.checked_mul(bases.len()).ok_or("camera layout size")?;
        if links>budget||links>1_000_000{return Err("camera layout budget")}
        w.layout_links=links;
        let mut rows=Vec::with_capacity(n);let mut reverse=BTreeMap::<Key,Vec<usize>>::new();
        for y in 0..c.height{for x in 0..c.width{
            let i=y*c.width+x;
            let mut row=Vec::with_capacity(bases.len());
            for (&b,&weight) in bases.iter().zip(&weights){
                let key=[b[0]+pitch*x as i128,b[1]+pitch*y as i128];
                row.push((key,weight));reverse.entry(key).or_default().push(i);
            }
            rows.push(row);
        }}
        w.unique_demands=reverse.len();
        Ok(Self{pitch,bases,total,rows,reverse})
    }
    fn rect(&self,key:Key)->[[i128;2];2]{
        [[key[0],key[0]+self.pitch],[key[1],key[1]+self.pitch]]
    }
    fn dirty(&self,c:Camera,p:&super::PlanePatch,budget:usize,w:&mut CameraWork)->R<BTreeSet<Key>>{
        // Rectangles on the same translated pixel lattice may share
        // exact source demands, even across different pupil samples.
        // Group by residue, then union rectangles BEFORE enumerating keys.
        let mut groups=BTreeMap::<Key,Vec<[i128;4]>>::new();
        for &(old,new) in &p.support{for hull in [old,new]{for &b in &self.bases{
            w.support_ranges+=1;
            if w.support_ranges>budget{return Err("camera support range budget")}
            let span=|k:usize,n:usize|{
                let lo=(hull[k][0]-b[k]).div_euclid(self.pitch).clamp(0,n as i128);
                let hi=((hull[k][1]-b[k]).div_euclid(self.pitch)+1).clamp(0,n as i128);
                (lo+b[k].div_euclid(self.pitch),hi+b[k].div_euclid(self.pitch))
            };
            let (x0,x1)=span(0,c.width);let(y0,y1)=span(1,c.height);
            let count=((x1-x0)*(y1-y0)) as usize;
            w.support_candidates=w.support_candidates.checked_add(count).ok_or("camera support candidates")?;
            if count!=0{groups.entry(b.map(|v|v.rem_euclid(self.pitch))).or_default().push([x0,x1,y0,y1]);}
        }}}
        let mut out=BTreeSet::new();
        for (residue,rs) in groups{
            let mut events=BTreeMap::<i128,Vec<([i128;2],bool)>>::new();
            for [x0,x1,y0,y1] in rs{
                events.entry(y0).or_default().push(([x0,x1],true));
                events.entry(y1).or_default().push(([x0,x1],false));
            }
            let mut active=BTreeMap::<[i128;2],usize>::new();
            let mut prev=None;
            for (y,changes) in events{
                if let Some(y0)=prev{
                    let mut merged:Vec<[i128;2]>=vec![];
                    for &[a,b] in active.keys(){
                        w.support_sweep_visits+=1;
                        if w.support_sweep_visits>budget{return Err("camera support sweep budget")}
                        if let Some(last)=merged.last_mut(){
                            if a<=last[1]{last[1]=last[1].max(b);continue}
                        }
                        merged.push([a,b]);
                    }
                    for [a,b] in merged{
                        let count=usize::try_from((y-y0)*(b-a)).map_err(|_|"camera support area")?;
                        w.support_links=w.support_links.checked_add(count).ok_or("camera support links")?;
                        if w.support_links>budget{return Err("camera support link budget")}
                        for j in y0..y{for i in a..b{
                            out.insert([residue[0]+self.pitch*i,residue[1]+self.pitch*j]);
                        }}
                    }
                }
                for (span,add) in changes{
                    w.support_sweep_visits+=1;
                    if w.support_sweep_visits>budget{return Err("camera support sweep budget")}
                    if add{*active.entry(span).or_default()+=1;}
                    else{
                        let n=active.get_mut(&span).ok_or("camera support event")?;
                        *n-=1;if *n==0{active.remove(&span);}
                    }
                }
                prev=Some(y);
            }
        }
        Ok(out)
    }
}
fn acquire_many(d:&PlaneDetector,l:&Layout,keys:&[Key],budget:usize,w:&mut CameraWork)
    ->R<BTreeMap<Key,Flux>>{
    if keys.is_empty(){return Ok(BTreeMap::new())}
    let left=budget.checked_sub(w.query_steps()).ok_or("camera optical budget")?;
    if keys.len()==1{
        let (v,q)=d.observe_rect(l.rect(keys[0]),left)?;
        w.region_visits+=q.region_nodes;w.clip_steps+=q.clip_steps;
        w.root_guards+=q.root_guards;w.subdivision_nodes+=q.subdivision_nodes;
        w.queried_demands+=1;return Ok(BTreeMap::from([(keys[0],v)]))
    }
    let (v,b)=d.observe_lattice(keys,l.pitch,left)?;
    w.record_lattice(&b);w.queried_demands+=keys.len();
    Ok(keys.iter().copied().zip(v).collect())
}
/// Input spectrum represents point-sampled energy at the bundled CIE
/// wavelengths, normalized by caller to D65 display XYZ for unit
/// relative receiver irradiance. Include Lambertian albedo/pi, lens
/// throughput and exposure in this calibration; no implicit adaptation.
/// Achromatic geometry and equal ideal pixel/pupil response only.
#[derive(Clone,Copy)]
pub struct ReceiverSpectrum{xyz:[EnergyInterval;3]}
impl ReceiverSpectrum{
    pub fn new(bins:&[u64],den:u128)->R<Self>{
        if bins.len()!=Cie1931Samples::BINS||den==0{return Err("camera spectrum extent")}
        let obs=Cie1931Samples::bundled()?.compile(CieSupport::PointSamples,&[])?;
        let energy:Vec<_>=bins.iter().map(|&v|EnergyInterval::exact(u128::from(v))).collect();
        Ok(Self{xyz:obs.observe_xyz(&energy,&[],&[],den)?})
    }
    fn colour(&self,flux:Flux,dx:i64,pitch:i128,total:u128,den:u128)->R<Option<[u8;3]>>{
        let area=(dx as u128).checked_mul(dx as u128).ok_or("camera source area")?;
        let p=pitch as u128;
        let denom=den.checked_mul(2).and_then(|v|v.checked_mul(p)).and_then(|v|v.checked_mul(p))
            .and_then(|v|v.checked_mul(total)).ok_or("camera flux normalization")?;
        let a=flux[0].checked_mul(area).ok_or("camera flux product")?;
        let b=flux[1].checked_mul(area).ok_or("camera flux product")?;
        let (lo,hi)=EnergyInterval::new(a,b)?.regrid_q40(denom)?.endpoints();
        let mut out=[EnergyInterval::exact(0);3];
        for (j,v) in self.xyz.iter().enumerate(){
            let (x,y)=v.endpoints();
            out[j]=EnergyInterval::new(x.checked_mul(lo).ok_or("camera XYZ product")?,
                y.checked_mul(hi).ok_or("camera XYZ product")?)?;
        }
        admit_xyz_srgb(out,Q40*Q40)
    }
}
fn shade(l:&Layout,i:usize,read:impl Fn(Key)->Flux,s:&ReceiverSpectrum,dx:i64,den:u128)
    ->R<Option<[u8;3]>>{
    let mut v=[0u128;2];
    for &(key,w) in &l.rows[i]{
        let q=read(key);
        for k in 0..2{
            v[k]=v[k].checked_add(q[k].checked_mul(u128::from(w)).ok_or("camera pupil product")?)
                .ok_or("camera pupil sum")?;
        }
    }
    s.colour(v,dx,l.pitch,l.total,den)
}
fn receiver(z:i64)->R<Scene>{
    let p=[[-MAX,-MAX,z],[MAX,-MAX,z],[-MAX,MAX,z],[MAX,MAX,z]];
    Scene::mixed([Primitive::Triangle(Triangle{id:1,vertices:[p[0],p[1],p[2]],rgb:[0;3]}),
        Primitive::Triangle(Triangle{id:2,vertices:[p[3],p[2],p[1]],rgb:[0;3]})])
}
/// Owns the original primary Frame, not a second primary renderer.
/// No geometry edits are exposed: fixed camera and unobstructed plane.
/// Unadmitted RGB is explicitly flagged separately; magenta is a
/// diagnostic placeholder only. Never treat it as certified colour.
pub struct CausticCamera{
    frame:Frame,z:i64,lens:Lens,layout:Layout,spectrum:ReceiverSpectrum,
    flux:BTreeMap<Key,Flux>,admission:Vec<bool>,source:u64,generation:u64,
    dx:i64,den:u128,smooth:bool,
    progressive:Option<(Vec<Key>,BatchPull)>,
    precision:BTreeMap<Key,Flux>,
}
impl CausticCamera{
    pub fn new(d:&PlaneDetector,c:Camera,z:i64,lens:Lens,spectrum:ReceiverSpectrum,budget:usize)
        ->R<(Self,CameraWork)>{
        Self::construct(d,c,z,lens,spectrum,budget,None)
    }
    /// Start with complete conservative coarse coverage. Subsequent
    /// refine calls resume the same source/demand cut and present only
    /// newly admitted or changed unresolved pixels. No world rebuild.
    pub fn new_progressive(d:&PlaneDetector,c:Camera,z:i64,lens:Lens,spectrum:ReceiverSpectrum,
        budget:usize,initial_pairs:usize)->R<(Self,CameraWork)>{
        Self::construct(d,c,z,lens,spectrum,budget,Some(initial_pairs))
    }
    fn construct(d:&PlaneDetector,c:Camera,z:i64,lens:Lens,spectrum:ReceiverSpectrum,budget:usize,
        initial_pairs:Option<usize>)->R<(Self,CameraWork)>{
        let mut w=CameraWork::default();let layout=Layout::new(c,z,&lens,budget,&mut w)?;
        let keys:Vec<_>=layout.reverse.keys().copied().collect();
        let (flux,progressive)=if let Some(limit)=initial_pairs{
            let rects:Vec<_>=keys.iter().map(|&k|layout.rect(k)).collect();
            let (mut p,b)=BatchPull::new(d,&rects,budget)?;w.record_batch(&b);
            let a=p.advance(d,limit,budget)?;w.record_batch(&a);
            let (v,n)=p.snapshot(d)?;w.batch_snapshot_nodes+=n;w.snapshot_demand_reads+=keys.len();
            let flux=keys.iter().copied().zip(v).collect();
            let p=if p.pending()==0{None}else{Some((keys,p))};
            (flux,p)
        }else{(acquire_many(d,&layout,&keys,budget,&mut w)?,None)};
        let (_,dx,_)=d.surface.extent();let den=d.denominator();
        let mut codes=Vec::with_capacity(layout.rows.len());
        for i in 0..layout.rows.len(){codes.push(shade(&layout,i,|k|flux[&k],&spectrum,dx,den)?);}
        w.colour_pixels=codes.len();
        let (mut frame,primary)=Frame::new(c,receiver(z)?)?;
        w.primary_ray_tests=primary.ray_tests;w.primary_pixel_writes=primary.pixel_writes;
        if frame.pixels.iter().any(|p|p.is_none()){return Err("camera primary receiver missing")}
        let admission=codes.iter().map(Option::is_some).collect();
        for (p,v) in frame.pixels.iter_mut().zip(codes){p.as_mut().unwrap().rgb=v.unwrap_or([255,0,255]);}
        w.frame_writes=frame.pixels.len();
        Ok((Self{frame,z,lens,layout,spectrum,flux,admission,source:d.owner,
            generation:d.generation,dx,den,smooth:false,progressive,precision:BTreeMap::new()},w))
    }
    pub fn frame(&self)->&Frame{&self.frame}
    pub fn admission(&self)->&[bool]{&self.admission}
    pub fn source_generation(&self)->u64{self.generation}
    pub fn unique_demands(&self)->usize{self.flux.len()}
    pub fn is_smooth(&self)->bool{self.smooth}
    pub fn pending_pairs(&self)->usize{self.progressive.as_ref().map_or(0,|(_,p)|p.pending())}
    /// Independent scalar comparator for qualification only. No shared
    /// lattice or progressive path, no partial coverage comparison.
    /// Compare the exact raw flux intervals AND the original colour
    /// admission result on every pixel, not just common admitted codes.
    pub fn audit_scalar(&self,d:&PlaneDetector,budget:usize)->R<CameraWork>{
        if d.owner!=self.source||d.generation!=self.generation||self.smooth||
            self.progressive.is_some()||!self.precision.is_empty(){
            return Err("scalar audit requires canonical completed baseline")
        }
        let mut w=CameraWork{unique_demands:self.flux.len(),..CameraWork::default()};
        let mut truth=BTreeMap::new();
        for &k in self.layout.reverse.keys(){
            let left=budget.checked_sub(w.query_steps()).ok_or("scalar audit budget")?;
            let (v,q)=d.observe_rect(self.layout.rect(k),left)?;
            w.region_visits+=q.region_nodes;w.clip_steps+=q.clip_steps;
            w.root_guards+=q.root_guards;w.subdivision_nodes+=q.subdivision_nodes;
            w.queried_demands+=1;
            if self.flux.get(&k)!=Some(&v){return Err("scalar flux mismatch")}
            truth.insert(k,v);
        }
        for i in 0..self.layout.rows.len(){
            let v=shade(&self.layout,i,|k|truth[&k],&self.spectrum,self.dx,self.den)?;
            let rgb=v.unwrap_or([255,0,255]);
            if self.admission[i]!=v.is_some()||
                self.frame.pixels[i].map(|p|p.rgb)!=Some(rgb){
                return Err("scalar colour/admission mismatch")
            }
            w.colour_pixels+=1;
        }
        Ok(w)
    }
    /// Logical payload inventory; excludes container/allocator overhead,
    /// tree spare capacity and temporary staging. Not process RSS.
    /// Called only at explicit diagnostic checkpoints.
    pub fn logical_inventory(&self)->CameraInventory{
        CameraInventory{
            pixels:self.frame.pixels.len(),
            demands:self.flux.len(),
            precision_demands:self.precision.len(),
            pupil_links:self.layout.rows.iter().map(Vec::len).sum(),
            reverse_links:self.layout.reverse.values().map(Vec::len).sum(),
            pending_pairs:self.pending_pairs(),
        }
    }

    /// Counts are about incoming optical flux, not visibility of the
    /// receiver (which is guaranteed here) or calibrated human luminance.
    /// Positive lower bound certifies illuminated support; zero upper
    /// bound certifies dark support. Uncertain support is separate.
    pub fn illumination_admission(&self)->R<IlluminationAdmission>{
        if self.smooth{return Err("planar illumination statistics only")}
        let mut s=IlluminationAdmission::default();
        for (i,row) in self.layout.rows.iter().enumerate(){
            let read=|k:&Key|self.precision.get(k).copied().unwrap_or(self.flux[k]);
            let positive=row.iter().any(|(k,_)|read(k)[0]>0);
            let possible=row.iter().any(|(k,_)|read(k)[1]>0);
            let admitted=self.admission[i] as usize;
            if positive{s.positive+=1;s.positive_admitted+=admitted;}
            else if possible{s.uncertain+=1;s.uncertain_admitted+=admitted;}
            else{s.dark+=1;s.dark_admitted+=admitted;}
        }
        Ok(s)
    }
    /// Monotone same-revision refinement. On a budget/error the
    /// private cut may have advanced, but no partial Frame is
    /// published. Retry on the same source revision can catch up.
    /// Snapshot and dependency scan costs are explicit.
    pub fn refine(&mut self,d:&PlaneDetector,pair_limit:usize,budget:usize)->R<CameraWork>{
        if d.owner!=self.source||d.generation!=self.generation||self.smooth{
            return Err("progressive source mismatch")
        }
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork{unique_demands:self.flux.len(),..CameraWork::default()};
        let mut staged=BTreeMap::new();let mut pixels=BTreeSet::new();
        let finished=if let Some((keys,p))=&mut self.progressive{
            let b=p.advance(d,pair_limit,budget)?;w.record_batch(&b);
            let (v,n)=p.snapshot(d)?;w.batch_snapshot_nodes+=n;w.snapshot_demand_reads+=keys.len();
            for (&key,value) in keys.iter().zip(v){
                let old=self.flux[&key];
                if value==old{continue}
                if value[0]<old[0]||value[1]>old[1]||value[0]>value[1]{
                    return Err("nonmonotone camera refinement")
                }
                staged.insert(key,value);
                for &i in &self.layout.reverse[&key]{
                    w.reverse_links+=1;
                    if w.reverse_links>budget{return Err("camera refinement dependency budget")}
                    if !self.admission[i]{pixels.insert(i);}
                }
            }
            p.pending()==0
        }else{true};
        let mut codes=Vec::new();
        for i in pixels{
            codes.push((i,shade(&self.layout,i,|k|staged.get(&k).copied().unwrap_or(self.flux[&k]),
                &self.spectrum,self.dx,self.den)?));
        }
        w.colour_pixels=codes.len();
        for (k,v) in staged{self.flux.insert(k,v);}
        if finished{self.progressive=None;}
        self.publish(codes,next,&mut w);Ok(w)
    }
    /// Refine arithmetic, not physical mesh. Only demands of unresolved
    /// pixels are opened; retain the meet with all previous enclosures.
    /// Overlay is same-source-revision only; explicitly restore baseline
    /// before changing source or camera. This preserves the canonical
    /// cold comparator and avoids silently reusing stale fine geometry.
    pub fn refine_precision(&mut self,d:&PlaneDetector,precision:i128,budget:usize)->R<CameraWork>{
        if self.smooth||self.progressive.is_some()||d.owner!=self.source||d.generation!=self.generation{
            return Err("precision requires completed same-revision planar cut")
        }
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork{unique_demands:self.flux.len(),..CameraWork::default()};
        let mut keys=BTreeSet::new();
        for (i,row) in self.layout.rows.iter().enumerate(){
            w.precision_demand_reads+=1;
            if self.admission[i]{continue}
            for &(k,_) in row{
                w.reverse_links+=1;if w.reverse_links>budget{return Err("precision demand budget")}
                keys.insert(k);
            }
        }
        let keys:Vec<_>=keys.into_iter().collect();
        let (v,b)=d.observe_lattice_at(&keys,self.layout.pitch,precision,budget)?;
        w.record_lattice(&b);w.queried_demands=keys.len();
        let mut staged=BTreeMap::new();let mut pixels=BTreeSet::new();
        for (k,value) in keys.into_iter().zip(v){
            let old=self.precision.get(&k).copied().unwrap_or(self.flux[&k]);
            let meet=[old[0].max(value[0]),old[1].min(value[1])];
            if meet[0]>meet[1]{return Err("empty precision meet")}
            if meet==old{continue}
            staged.insert(k,meet);
            for &i in &self.layout.reverse[&k]{
                w.reverse_links+=1;if w.reverse_links>budget{return Err("precision reverse budget")}
                if !self.admission[i]{pixels.insert(i);}
            }
        }
        let mut codes=Vec::new();
        for i in pixels{
            codes.push((i,shade(&self.layout,i,|k|staged.get(&k).copied()
                .or_else(||self.precision.get(&k).copied()).unwrap_or(self.flux[&k]),
                &self.spectrum,self.dx,self.den)?));
        }
        w.colour_pixels=codes.len();self.precision.extend(staged);
        self.publish(codes,next,&mut w);Ok(w)
    }
    pub fn restore_precision(&mut self,budget:usize)->R<CameraWork>{
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork::default();let mut pixels=BTreeSet::new();
        for k in self.precision.keys(){for &i in &self.layout.reverse[k]{
            w.reverse_links+=1;if w.reverse_links>budget{return Err("precision restore budget")}
            pixels.insert(i);
        }}
        let mut codes=Vec::new();
        for i in pixels{codes.push((i,shade(&self.layout,i,|k|self.flux[&k],
            &self.spectrum,self.dx,self.den)?));}
        w.colour_pixels=codes.len();self.precision.clear();self.publish(codes,next,&mut w);Ok(w)
    }
    fn publish(&mut self,codes:Vec<(usize,Option<[u8;3]>)>,next:u64,w:&mut CameraWork){
        let width=self.frame.camera.width;
        self.frame.delta=FrameDelta{owner:self.frame.delta.owner,seq:next,
            parent:Some(self.frame.delta.seq),shift:None,patches:vec![]};
        for (i,code) in codes{
            let rgb=code.unwrap_or([255,0,255]);let admitted=code.is_some();
            let p=self.frame.pixels[i].as_mut().expect("fixed receiver");
            if p.rgb==rgb&&self.admission[i]==admitted{continue}
            p.rgb=rgb;self.admission[i]=admitted;w.frame_writes+=1;
            let x=i%width;let y=i/width;
            if let Some(last)=self.frame.delta.patches.last_mut(){
                if last.y0==y&&last.y1==y+1&&last.x1==x{last.x1+=1;continue}
            }
            self.frame.delta.patches.push(Rect{x0:x,x1:x+1,y0:y,y1:y+1});
        }
    }
    /// Physical producer is already committed. On refusal this consumer
    /// remains at its predecessor and can retry; if the producer skips
    /// ahead a checkpoint is required. No partial consumer publication.
    pub fn sync(&mut self,d:&PlaneDetector,budget:usize)->R<CameraWork>{
        if self.smooth{return Err("restore planar before sparse source sync")}
        if self.progressive.is_some(){return Err("finish progressive cut before source sync")}
        if !self.precision.is_empty(){return Err("restore precision before source sync")}
        let p=d.last.as_ref().ok_or("camera source patch absent")?;
        if d.owner!=self.source||p.owner!=d.owner||p.parent!=self.generation||
            self.generation.checked_add(1)!=Some(p.generation)||p.generation!=d.generation{
            return Err("camera source checkpoint required")
        }
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork{unique_demands:self.flux.len(),..CameraWork::default()};
        let dirty=self.layout.dirty(self.frame.camera,p,budget,&mut w)?;
        let mut staged=BTreeMap::new();let mut pixels=BTreeSet::new();
        let keys:Vec<_>=dirty.into_iter().collect();
        let acquired=acquire_many(d,&self.layout,&keys,budget,&mut w)?;
        for (key,value) in acquired{
            if value==self.flux[&key]{continue}
            staged.insert(key,value);
            let deps=&self.layout.reverse[&key];
            w.reverse_links+=deps.len();
            if w.reverse_links>budget{return Err("camera reverse link budget")}
            pixels.extend(deps.iter().copied());
        }
        let mut codes=Vec::new();
        for i in pixels{
            codes.push((i,shade(&self.layout,i,|k|staged.get(&k).copied().unwrap_or(self.flux[&k]),
                &self.spectrum,self.dx,self.den)?));
        }
        w.colour_pixels=codes.len();
        for (k,v) in staged{self.flux.insert(k,v);}
        self.publish(codes,next,&mut w);self.generation=d.generation;Ok(w)
    }
    /// Charge the conditional smooth residual to every selected
    /// footprint at the same world epoch. This is not a claim that
    /// the supplied Hessian/phase/nodal evidence was actually proved.
    /// A blocked colour identifies a demand to refine, not a proven
    /// choice of which underlying physical approximation is dominant.
    pub fn qualify_smooth(&mut self,d:&PlaneDetector,error:SmoothError,budget:usize)
        ->R<SmoothReview>{
        if self.progressive.is_some(){return Err("finish progressive cut before smooth review")}
        if !self.precision.is_empty(){return Err("restore precision before smooth review")}
        if d.owner!=self.source||d.generation!=self.generation{return Err("camera source not synchronized")}
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork{unique_demands:self.flux.len(),..CameraWork::default()};
        let mut smooth=BTreeMap::new();
        for &k in self.layout.reverse.keys(){
            let left=budget.checked_sub(w.query_steps()).ok_or("smooth camera budget")?;
            let (v,q)=d.observe_smooth_rect(self.layout.rect(k),error,left)?;
            w.region_visits+=q.region_nodes;w.clip_steps+=q.clip_steps;
            w.root_guards+=q.root_guards;w.subdivision_nodes+=q.subdivision_nodes;w.queried_demands+=1;
            smooth.insert(k,v);
        }
        let mut codes=Vec::new();let mut reopen=BTreeSet::new();
        let(mut physical_blocked,mut planar_unresolved,mut smooth_unresolved)=(0,0,0);
        for i in 0..self.layout.rows.len(){
            let p=shade(&self.layout,i,|k|self.flux[&k],&self.spectrum,self.dx,self.den)?;
            let v=shade(&self.layout,i,|k|smooth[&k],&self.spectrum,self.dx,self.den)?;
            if p.is_none(){planar_unresolved+=1}
            if v.is_none(){
                smooth_unresolved+=1;
                if p.is_some(){physical_blocked+=1}
                for &(k,_) in &self.layout.rows[i]{
                    w.reverse_links+=1;
                    if w.reverse_links>budget{return Err("smooth reopening link budget")}
                    if smooth[&k]!=self.flux[&k]{reopen.insert(k);}
                }
            }
            codes.push((i,v));
        }
        w.colour_pixels=2*codes.len(); // planar and smooth admission evaluated
        let reopening_demands=reopen.into_iter().map(|k|self.layout.rect(k)).collect();
        self.publish(codes,next,&mut w);self.smooth=true;
        Ok(SmoothReview{work:w,physical_blocked,planar_unresolved,smooth_unresolved,reopening_demands})
    }
    /// Explicitly return to the exact quantized planar model. The
    /// planar flux cache was not mutated by smooth qualification.
    /// Source epoch is unchanged; a subsequent sparse sync must
    /// still satisfy the immediate-predecessor rule.
    pub fn restore_planar(&mut self)->R<CameraWork>{
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork::default();let mut codes=Vec::new();
        if self.smooth{
            for i in 0..self.layout.rows.len(){
                codes.push((i,shade(&self.layout,i,|k|self.flux[&k],
                    &self.spectrum,self.dx,self.den)?));
            }
        }
        w.colour_pixels=codes.len();self.publish(codes,next,&mut w);
        self.smooth=false;Ok(w)
    }
    /// Move the primary camera through its original Frame owner.
    /// Reuse optical rectangles only when the pitch also agrees.
    /// The exact principal-point shift transports old RGB and the
    /// admission sideband; all other camera changes use Frame's
    /// complete geometry path. Layout and colour staging remain dense.
    pub fn recamera(&mut self,d:&PlaneDetector,c:Camera,budget:usize)->R<CameraWork>{
        if self.smooth{return Err("restore planar before camera move")}
        if self.progressive.is_some(){return Err("finish progressive cut before camera move")}
        if !self.precision.is_empty(){return Err("restore precision before camera move")}
        if d.owner!=self.source||d.generation!=self.generation{return Err("camera source not synchronized")}
        if c.width!=self.frame.camera.width||c.height!=self.frame.camera.height{
            return Err("camera extent change requires checkpoint")
        }
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork::default();
        if c==self.frame.camera{self.publish(vec![],next,&mut w);return Ok(w)}
        let layout=Layout::new(c,self.z,&self.lens,budget,&mut w)?;
        let mut flux=BTreeMap::new();let mut missing=vec![];
        for &k in layout.reverse.keys(){
            let retained=if layout.pitch==self.layout.pitch{self.flux.get(&k).copied()}else{None};
            if let Some(v)=retained{w.demand_reuses+=1;flux.insert(k,v);}
            else{missing.push(k);}
        }
        flux.extend(acquire_many(d,&layout,&missing,budget,&mut w)?);
        let mut codes=Vec::new();
        for i in 0..layout.rows.len(){
            codes.push(shade(&layout,i,|k|flux[&k],&self.spectrum,self.dx,self.den)?);
        }
        w.colour_pixels=codes.len();
        // All fallible optical work is staged. Frame::update performs
        // the authoritative geometry/shift and owns the next sequence.
        let primary=self.frame.update(c,receiver(self.z)?)?;
        w.primary_ray_tests=primary.ray_tests;w.primary_pixel_writes=primary.pixel_writes;
        w.transported_pixels=primary.transported_pixels;
        let overlap=self.frame.delta.shift.map(|(dx,dy)|
            crate::shift_overlap(&mut self.admission,c.width,c.height,dx,dy)
                .expect("producer admitted frame shift"));
        for (i,code) in codes.into_iter().enumerate(){
            let rgb=code.unwrap_or([255,0,255]);let admitted=code.is_some();
            let p=self.frame.pixels[i].as_mut().expect("fixed receiver plane");
            if p.rgb==rgb&&self.admission[i]==admitted{continue}
            p.rgb=rgb;self.admission[i]=admitted;w.frame_writes+=1;
            let x=i%c.width;let y=i/c.width;
            // Full geometry update already owns its complete patch.
            // With a shift, only changed overlap pixels require an
            // additional disjoint replacement (normally none).
            if overlap.is_some_and(|r|r.x0<=x&&x<r.x1&&r.y0<=y&&y<r.y1){
                self.frame.delta.patches.push(Rect{x0:x,x1:x+1,y0:y,y1:y+1});
            }
        }
        self.layout=layout;self.flux=flux;Ok(w)
    }
    /// Rack focus / aperture-only change. Reuse identical footprint
    /// keys at the same source generation, stage the new incidence
    /// graph and all resulting codes, then publish only changed pixels.
    pub fn relens(&mut self,d:&PlaneDetector,lens:Lens,budget:usize)->R<CameraWork>{
        if self.smooth{return Err("restore planar before lens move")}
        if self.progressive.is_some(){return Err("finish progressive cut before lens move")}
        if !self.precision.is_empty(){return Err("restore precision before lens move")}
        if d.owner!=self.source||d.generation!=self.generation{return Err("camera source not synchronized")}
        let next=self.frame.delta.seq.checked_add(1).ok_or("camera sequence")?;
        let mut w=CameraWork::default();
        if lens==self.lens{self.publish(vec![],next,&mut w);return Ok(w)}
        let layout=Layout::new(self.frame.camera,self.z,&lens,budget,&mut w)?;
        let mut flux=BTreeMap::new();let mut missing=vec![];
        for &k in layout.reverse.keys(){
            if let Some(&v)=self.flux.get(&k){w.demand_reuses+=1;flux.insert(k,v);}
            else{missing.push(k);}
        }
        flux.extend(acquire_many(d,&layout,&missing,budget,&mut w)?);
        let mut codes=Vec::new();
        for i in 0..layout.rows.len(){codes.push((i,shade(&layout,i,|k|flux[&k],
            &self.spectrum,self.dx,self.den)?));}
        w.colour_pixels=codes.len();
        self.layout=layout;self.flux=flux;self.lens=lens;
        self.publish(codes,next,&mut w);Ok(w)
    }
}
/// Reuse the original trusted resident Frame receiver and carry the
/// corresponding admission bit with the very same patch rectangles.
#[derive(Clone,Debug,Default)]
pub struct CameraInventory{
    pub pixels:usize,pub demands:usize,pub precision_demands:usize,
    pub pupil_links:usize,pub reverse_links:usize,pub pending_pairs:usize,
}
#[derive(Clone,Debug,Default)]
pub struct IlluminationAdmission{
    pub positive:usize,pub positive_admitted:usize,pub uncertain:usize,pub uncertain_admitted:usize,
    pub dark:usize,pub dark_admitted:usize,
}
pub struct SmoothReview{
    pub work:CameraWork,pub physical_blocked:usize,pub planar_unresolved:usize,
    pub smooth_unresolved:usize,pub reopening_demands:Vec<[[i128;2];2]>,
}

pub struct CausticView{view:ResidentView,admission:Vec<bool>}
impl CausticView{
    pub fn checkpoint(c:&CausticCamera)->R<Self>{
        Ok(Self{view:ResidentView::checkpoint(c.frame())?,admission:c.admission.clone()})
    }
    pub fn pixels(&self)->&[Pixel]{self.view.pixels()}
    pub fn admission(&self)->&[bool]{&self.admission}
    pub fn apply(&mut self,c:&CausticCamera)->R<u64>{
        let count=self.view.apply(c.frame())?;
        let w=c.frame.camera.width;
        if let Some((dx,dy))=c.frame.delta.shift{
            crate::shift_overlap(&mut self.admission,w,c.frame.camera.height,dx,dy)
                .expect("producer admitted admission shift");
        }
        for r in &c.frame.delta.patches{for y in r.y0..r.y1{
            let a=y*w+r.x0;let b=y*w+r.x1;
            self.admission[a..b].copy_from_slice(&c.admission[a..b]);
        }}
        Ok(count)
    }
}
#[cfg(test)]
mod tests{
    use super::*;
    use crate::coarse_flow::{DispersiveSurface,SurfaceMode};
    fn spec()->ReceiverSpectrum{
        let mut s=vec![0;471];s[190]=1;s[250]=1;
        ReceiverSpectrum::new(&s,20).unwrap()
    }
    #[test]fn real_frame_warm_cold_focus_and_static(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let (mut d,_)=PlaneDetector::new_selected(s,0.,3,4,5,10000).unwrap();
        let c=Camera{origin:[9000,9000,0],focal:10,cx:3,cy:3,width:6,height:6};
        let lens=Lens{focus:20000,samples:vec![PupilSample{offset:[0,0],weight:1},
            PupilSample{offset:[4000,0],weight:1}]};
        let (mut f,_)=CausticCamera::new(&d,c,20000,lens.clone(),spec(),1000000).unwrap();
        let mut v=CausticView::checkpoint(&f).unwrap();
        let moved=Lens{focus:40000,samples:lens.samples.clone()};
        f.relens(&d,moved.clone(),1000000).unwrap();v.apply(&f).unwrap();
        let (cold,_)=CausticCamera::new(&d,c,20000,moved.clone(),spec(),1000000).unwrap();
        assert_eq!(v.pixels(),cold.frame().pixels());assert_eq!(v.admission(),cold.admission());
        let shifted=Camera{cx:c.cx+1,..c};
        let w=f.recamera(&d,shifted,1000000).unwrap();assert!(w.demand_reuses>0);
        assert_eq!(w.transported_pixels,30);v.apply(&f).unwrap();
        let (cold,_)=CausticCamera::new(&d,shifted,20000,moved.clone(),spec(),1000000).unwrap();
        assert_eq!(v.pixels(),cold.frame().pixels());assert_eq!(v.admission(),cold.admission());
        let w=f.recamera(&d,c,1000000).unwrap();assert!(w.demand_reuses>0);v.apply(&f).unwrap();
        // Conditional evidence fixture, not a verified smooth model.
        let error=d.conditional_smooth_error(400,2,1,100000).unwrap();
        let prior=v.pixels().to_vec();let status=v.admission().to_vec();
        let review=f.qualify_smooth(&d,error,1000000).unwrap();
        assert!(f.is_smooth());assert!(review.smooth_unresolved>=review.physical_blocked);
        v.apply(&f).unwrap();assert!(f.recamera(&d,c,1000000).is_err());
        f.restore_planar().unwrap();v.apply(&f).unwrap();
        assert_eq!(v.pixels(),prior.as_slice());assert_eq!(v.admission(),status.as_slice());
        d.advance(0.01,1000000).unwrap();
        assert!(f.sync(&d,0).is_err());assert_eq!(f.source_generation(),0);
        let work=f.sync(&d,1000000).unwrap();assert_eq!(v.apply(&f).unwrap(),work.frame_writes as u64);
        let (cold,_)=CausticCamera::new(&d,c,20000,moved,spec(),1000000).unwrap();
        assert_eq!(v.pixels(),cold.frame().pixels());assert_eq!(v.admission(),cold.admission());
        d.advance(0.01,0).unwrap();let w=f.sync(&d,0).unwrap();
        assert_eq!(w.queried_demands,0);assert_eq!(v.apply(&f).unwrap(),0);assert!(v.apply(&f).is_err());
    }
}

#[cfg(test)]
mod progressive_tests{
    use super::*;
    use crate::coarse_flow::{DispersiveSurface,SurfaceMode};
    #[test]fn progressive_shared_frame_matches_full(){
        let s=DispersiveSurface::new(9,2000,800000,1e-6,9.81,0.000072,
            vec![SurfaceMode{k:[1,0],amplitude:0.0001,phase:0.0}]).unwrap();
        let (d,_)=PlaneDetector::new_selected_precise(s,0.,3,4,8,100000,64).unwrap();
        let c=Camera{origin:[9000,9000,0],focal:10,cx:3,cy:3,width:6,height:6};
        let lens=Lens{focus:40000,samples:vec![PupilSample{offset:[0,0],weight:1},
            PupilSample{offset:[4000,0],weight:1}]};
        let mut bins=vec![0;471];bins[190]=1;bins[250]=1;
        let spec=ReceiverSpectrum::new(&bins,20).unwrap();
        let (mut f,_)=CausticCamera::new_progressive(&d,c,20000,lens.clone(),spec,1000000,0).unwrap();
        let mut v=CausticView::checkpoint(&f).unwrap();
        let mut old=f.admission().to_vec();
        while f.pending_pairs()!=0{
            let w=f.refine(&d,37,1000000).unwrap();
            assert_eq!(v.apply(&f).unwrap(),w.frame_writes as u64);
            for (a,b) in old.iter().zip(v.admission()){assert!(!a||*b);}
            old=v.admission().to_vec();
        }
        let (cold,_)=CausticCamera::new(&d,c,20000,lens,spec,1000000).unwrap();
        assert_eq!(f.flux,cold.flux);assert_eq!(v.pixels(),cold.frame().pixels());
        assert_eq!(v.admission(),cold.admission());
        let stats=f.illumination_admission().unwrap();
        assert_eq!(stats.positive+stats.uncertain+stats.dark,36);
        let baseline=v.pixels().to_vec();let mask=v.admission().to_vec();
        f.refine_precision(&d,256,1000000).unwrap();v.apply(&f).unwrap();
        for (a,b) in mask.iter().zip(v.admission()){assert!(!a||*b);}
        f.restore_precision(1000000).unwrap();v.apply(&f).unwrap();
        assert_eq!(v.pixels(),baseline.as_slice());assert_eq!(v.admission(),mask.as_slice());
    }
}
