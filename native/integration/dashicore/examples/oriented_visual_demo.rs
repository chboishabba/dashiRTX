//! Restricted, source-written first-hit scene demo using the original CIE observer.
//! PPM files are generated locally, not checked-in fabricated render results.
use dashi_native_fourier::selected_bounds::{Interval as I,SCALE};
use dashi_rtx_core_integration::bounded_oriented::{
    OrientedPatch,OrientedSurface,OrientedSceneResident,FirstHit,blocker_misses_ray,
};
use dashi_rtx::optical_chart::{Surface,Box3,Material};
use dashi_rtx::operator_chart::{Cie1931Samples,Cie1931Observer,CieSupport,
    EnergyInterval,admit_xyz_srgb,DISPLAY_SCALE};
use std::{fs,path::Path,time::Instant};
type R<T>=Result<T,Box<dyn std::error::Error>>;
const DEFAULT_W:usize=48;
const DEFAULT_H:usize=32;
const BINS:[usize;3]=[90,190,250]; // 450, 550, 610 nm point energies.
const DEN:u128=1u128<<80;
fn i(x:i128)->I{I::exact(x*SCALE)}
fn ratio(x:i128,y:i128)->I{I::ratio(x,y).expect("demo rational")}
fn blocker(x:i64)->Surface{
    Surface{id:99,axis:2,bounds:Box3{lo:[x,4,3],hi:[x+4,8,3]},material:Material::Opaque}
}
fn scene(band:usize,blocker_x:i64)->R<OrientedSceneResident>{
    let patches=[
        OrientedPatch::new([0,0,0],[12,0,0],[0,12,0])?,
        OrientedPatch::new([0,13,1],[12,0,0],[0,0,8])?,
        OrientedPatch::new([-1,0,1],[0,12,0],[0,0,8])?,
        OrientedPatch::new([13,12,1],[0,-12,0],[0,0,8])?,
        OrientedPatch::new([4,5,10],[0,3,0],[4,0,0])?,
    ];
    // Declared synthetic spectral material and detector units, not
    // measured material spectra. All omitted wavelength bins are zero.
    let rho=[[5,5,5],[5,5,5],[1,2,7],[7,3,1],[0,0,0]];
    let surfaces=patches.into_iter().enumerate().map(|(j,patch)|OrientedSurface{
        patch,emission:if j==4{ratio(1,2)}else{i(0)},
        reflectance:ratio(rho[j][band],8)
    }).collect();
    Ok(OrientedSceneResident::new_first_hit(surfaces,vec![blocker(blocker_x)],31,256,8192)?)
}
fn ppm(path:&Path,pixels:&[[u8;3]],w:usize,h:usize)->R<usize>{
    let mut bytes=format!("P6\n{} {}\n255\n",w,h).into_bytes();
    for p in pixels{bytes.extend_from_slice(p);}
    let len=bytes.len();fs::write(path,bytes)?;Ok(len)
}
fn energy(z:I)->R<EnergyInterval>{
    let [lo,hi]=z.endpoints();
    Ok(EnergyInterval::new(u128::try_from(lo)?.checked_mul(SCALE as u128).ok_or("energy overflow")?,
        u128::try_from(hi)?.checked_mul(SCALE as u128).ok_or("energy overflow")?)?)
}
fn render(out:&Path,name:&str,scenes:&[OrientedSceneResident],obs:&Cie1931Observer,
    w:usize,h:usize,cache:&mut Option<Vec<FirstHit>>)->R<Vec<Option<[u8;3]>>>{
    let clock=Instant::now();let mut ray_tests=0;let mut camera_queries=0;
    let mut domain_nodes=0;let mut observer_calls=0;let mut xyz_preview_calls=0;
    let mut cache_reads=0;
    // Caller owns the immutable camera/geometry epoch. Only reuse
    // across same-scene refinement; invalidate before a blocker edit.
    if cache.is_none(){
        let mut hits=Vec::with_capacity(w*h);
        for y in 0..h{for x in 0..w{
            let tx=ratio(18*(2*x+1) as i128,2*w as i128).sub(i(3))?;
            let tz=i(12).sub(ratio(14*(2*y+1) as i128,2*h as i128))?;
            let ray=[tx.sub(i(6))?,i(20),tz.sub(i(7))?];
            let (hit,tests)=scenes[0].first_hit_ray_counted([i(6),i(-10),i(7)],ray)?;
            hits.push(hit);ray_tests+=tests;camera_queries+=1;
        }}
        *cache=Some(hits);
    }else{cache_reads=w*h;}
    let hits=cache.as_ref().ok_or("demo camera cache")?;
    if hits.len()!=w*h{return Err("camera cache extent".into())}
    let mut accepted=Vec::new();let mut preview=Vec::new();let mut status=Vec::new();
    let mut admitted=Vec::new();
    let mut counts=[0usize;4]; // accepted, spectral unresolved, geometric unresolved, escape/absorbed
    for &hit in hits{
        let (a,p,m,k)=match hit{
            FirstHit::Surface{index,domain}=>{
                let mut e=vec![EnergyInterval::exact(0);Cie1931Samples::BINS];
                for (j,s) in scenes.iter().enumerate(){
                    let (density,nodes)=s.observe_domain_counted(index,domain)?;
                    domain_nodes+=nodes;e[BINS[j]]=energy(density)?;
                }
                observer_calls+=1;
                if let Some(code)=obs.admit_d65_srgb(&e,&[],&[],DEN)?{
                    (code,code,[255,255,255],0)
                }else{
                    // Explicitly non-certified diagnostic preview: use
                    // midpoint XYZ, never publish it as an admitted pixel.
                    xyz_preview_calls+=1;
                    let xyz=obs.observe_xyz(&e,&[],&[],DEN)?;
                    let mid=xyz.map(|v|{let (l,h)=v.endpoints();EnergyInterval::exact(l+(h-l)/2)});
                    let p=admit_xyz_srgb(mid,DISPLAY_SCALE)?.unwrap_or([255,0,255]);
                    ([255,0,255],p,[255,170,0],1)
                }
            },
            FirstHit::Unresolved=>([255,0,255],[255,0,255],[255,0,255],2),
            _=>([0,0,0],[0,0,0],[80,80,80],3),
        };
        accepted.push(a);preview.push(p);status.push(m);counts[k]+=1;
        // Compare actual surface code only; a black escape pixel does
        // not count as a spectral admission.
        admitted.push(if k==0{Some(a)}else{None});
    }
    let compute_us=clock.elapsed().as_micros();
    let write=Instant::now();
    let bytes=ppm(&out.join(format!("{name}_admitted.ppm")),&accepted,w,h)?
        +ppm(&out.join(format!("{name}_preview.ppm")),&preview,w,h)?
        +ppm(&out.join(format!("{name}_status.ppm")),&status,w,h)?;
    println!("work {name}: pixels={} camera_queries={camera_queries} ray_candidate_tests={ray_tests} camera_cache_reads={cache_reads} domain_nodes={domain_nodes} cie_calls={observer_calls} preview_xyz_calls={xyz_preview_calls} pixel_payload_bytes={} file_bytes={bytes} camera_cache_payload_bytes={} render_compute_us={compute_us} file_write_us={}",
        w*h,9*w*h,hits.len()*std::mem::size_of::<FirstHit>(),write.elapsed().as_micros());
    println!("{name}: accepted={} spectral_unresolved={} geometry_unresolved={} escape_or_absorbed={}",
        counts[0],counts[1],counts[2],counts[3]);
    Ok(admitted)
}
/// Persistent binary image cover. Node identity belongs to one fixed
/// camera and one declared scene edit stream; never reuse with a cold
/// scene merely because its integer generation happens to match.
type Rect=(usize,usize,usize,usize);
#[derive(Clone,Copy)]
struct TileCode{generation:[u64;3],epochs:[u64;3],rgb:[u8;3],class:usize}
struct TileNode{rect:Rect,hit:Option<FirstHit>,code:Option<TileCode>,children:Option<[usize;2]>}
struct TileResident{w:usize,h:usize,generation:u64,nodes:Vec<TileNode>}
#[derive(Default,Debug)]
struct TileEditWork{guard_nodes:usize,blocker_tests:usize,retained_subtrees:usize,invalidated_leaves:usize}
impl TileResident{
    fn new(w:usize,h:usize)->Self{
        Self{w,h,generation:0,nodes:vec![TileNode{
            rect:(0,0,w,h),hit:None,code:None,children:None}]}
    }
    fn ray(&self,rect:Rect)->R<[I;3]>{
        let (x,y,x1,y1)=rect;
        let horizontal=|x:usize|->R<I>{Ok(ratio(18*(2*x+1) as i128,2*self.w as i128).sub(i(9))?)};
        let vertical=|y:usize|->R<I>{Ok(i(5).sub(ratio(14*(2*y+1) as i128,2*self.h as i128))?)};
        Ok([I::new(horizontal(x)?.endpoints()[0],horizontal(x1-1)?.endpoints()[1])?,
            i(20),I::new(vertical(y1-1)?.endpoints()[0],vertical(y)?.endpoints()[1])?])
    }
    /// Guard an entire subtree before descending. Only if both old
    /// and new blocker provably miss its whole ray bundle can we keep
    /// all descendant geometry. Physical colour is generation-gated.
    /// The owner calls this once after each successful blocker edit.
    fn move_blocker(&mut self,old:Surface,new:Surface,next:u64)->R<TileEditWork>{
        if self.generation.checked_add(1)!=Some(next){return Err("tile revision order".into())}
        let mut work=TileEditWork::default();let mut stack=vec![0];let mut dirty=Vec::new();
        while let Some(id)=stack.pop(){
            work.guard_nodes+=1;
            let ray=self.ray(self.nodes[id].rect)?;
            let origin=[i(6),i(-10),i(7)];
            let a=blocker_misses_ray(old,origin,ray)?;
            let b=blocker_misses_ray(new,origin,ray)?;
            work.blocker_tests+=2;
            if a&&b{work.retained_subtrees+=1;continue}
            if let Some([l,r])=self.nodes[id].children{stack.extend([l,r]);}
            else{dirty.push(id);}
        }
        work.invalidated_leaves=dirty.len();
        for id in dirty{self.nodes[id].hit=None;self.nodes[id].code=None;}
        self.generation=next;Ok(work)
    }
    fn render(&mut self,out:&Path,name:&str,scenes:&[OrientedSceneResident],
        obs:&Cie1931Observer)->R<Vec<Option<[u8;3]>>>{
        if scenes.len()!=3||scenes.iter().any(|s|s.generation()!=self.generation){
            return Err("tile scene epoch".into())
        }
        let generations=std::array::from_fn(|j|scenes[j].generation());
        let epochs=std::array::from_fn(|j|scenes[j].field_epoch());
        let clock=Instant::now();let (w,h)=(self.w,self.h);
        let mut stack=vec![0usize];let mut admitted=vec![None;w*h];
        let mut pixels=vec![[255,0,255];w*h];let mut mask=vec![[255,0,255];w*h];
        let mut visits=0;let mut terminals=0;let mut ray_queries=0;let mut ray_tests=0;
        let mut hit_reuses=0;let mut code_reuses=0;let mut domain_nodes=0;
        let mut cie_calls=0;let mut filled=0;let mut counts=[0usize;4];
        while let Some(id)=stack.pop(){
            visits+=1;
            if let Some([a,b])=self.nodes[id].children{stack.extend([b,a]);continue}
            let rect=self.nodes[id].rect;let (x,y,x1,y1)=rect;
            let (code,k)=if let Some(c)=self.nodes[id].code.filter(|c|
                c.generation==generations&&(c.class!=1||c.epochs==epochs)){
                // An admitted code remains true for the SAME physical
                // field even as its enclosure is tightened. A spectral
                // refusal is retried after the field epoch changes.
                code_reuses+=1;(c.rgb,c.class)
            }else{
                let hit=if let Some(hit)=self.nodes[id].hit{hit_reuses+=1;hit}else{
                    let (hit,tests)=scenes[0].first_hit_ray_counted([i(6),i(-10),i(7)],self.ray(rect)?)?;
                    ray_queries+=1;ray_tests+=tests;self.nodes[id].hit=Some(hit);hit
                };
                let (code,k)=match hit{
                    FirstHit::Surface{index,domain}=>{
                        let mut bins=vec![EnergyInterval::exact(0);Cie1931Samples::BINS];
                        for (j,s) in scenes.iter().enumerate(){
                            let (density,n)=s.observe_domain_counted(index,domain)?;
                            domain_nodes+=n;bins[BINS[j]]=energy(density)?;
                        }
                        cie_calls+=1;
                        match obs.admit_d65_srgb(&bins,&[],&[],DEN)?{
                            Some(c)=>(c,0),None=>([255,0,255],1)
                        }
                    },
                    FirstHit::Unresolved=>([255,0,255],2),
                    _=>([0,0,0],3)
                };
                self.nodes[id].code=Some(TileCode{generation:generations,epochs,rgb:code,class:k});
                (code,k)
            };
            let width=x1-x;let height=y1-y;
            if (k==1||k==2)&&(width>1||height>1){
                let rects=if width>=height&&width>1{
                    let mid=x+width/2;[(x,y,mid,y1),(mid,y,x1,y1)]
                }else{
                    let mid=y+height/2;[(x,y,x1,mid),(x,mid,x1,y1)]
                };
                let a=self.nodes.len();let b=a+1;
                for rect in rects{self.nodes.push(TileNode{rect,hit:None,code:None,children:None});}
                self.nodes[id].children=Some([a,b]);
                self.nodes[id].hit=None;self.nodes[id].code=None;
                stack.extend([b,a]);continue
            }
            terminals+=1;counts[k]+=width*height;
            for yy in y..y1{for xx in x..x1{
                let j=yy*w+xx;pixels[j]=code;filled+=1;
                admitted[j]=if k==0{Some(code)}else{None};
                mask[j]=match k{0=>[255,255,255],1=>[255,170,0],2=>[255,0,255],_=>[80,80,80]};
            }}
        }
        assert_eq!(filled,w*h);
        let compute_us=clock.elapsed().as_micros();let write=Instant::now();
        let bytes=ppm(&out.join(format!("{name}_tiles_admitted.ppm")),&pixels,w,h)?
            +ppm(&out.join(format!("{name}_tiles_status.ppm")),&mask,w,h)?;
        println!("tile work {name}: pixels={} visits={visits} retained_nodes={} terminals={terminals} ray_queries={ray_queries} ray_candidate_tests={ray_tests} hit_reuses={hit_reuses} code_reuses={code_reuses} domain_nodes={domain_nodes} cie_calls={cie_calls} filled_pixels={filled} payload_bytes={} file_bytes={bytes} node_payload_capacity_bytes={} compute_us={compute_us} write_us={} classes={counts:?}",
            w*h,self.nodes.len(),6*w*h,self.nodes.capacity()*std::mem::size_of::<TileNode>(),write.elapsed().as_micros());
        Ok(admitted)
    }
}

fn refine(s:&mut OrientedSceneResident,depth:usize,angular_budget:usize)->R<()>{
    let clock=Instant::now();
    let mut children=s.roots().to_vec();
    for _ in 0..depth{
        let mut next=Vec::new();
        for r in children{let (kids,work)=s.refine_counted(r)?;next.extend(kids);println!("split work={work:?}");}
        children=next;
    }
    for step in 0..8{
        let (rows,w)=s.advance(children.len(),16,0)?;
        println!("sweep {step}: rows={rows} work={w:?}");
    }
    // Explicit angular cell budget; no uncharged first-hit traversal.
    for child in children{
        let a=s.angular_probe(child,angular_budget,0)?;
        println!("angular: {a:?}");
    }
    println!("refine_us={} inventory={:?} reverse={:?}",clock.elapsed().as_micros(),s.logical_inventory(),s.reverse_inventory());
    Ok(())
}
fn main()->R<()>{
    let mut args=std::env::args().skip(1);
    let out=args.next().unwrap_or_else(||"oriented_demo".into());
    let w=args.next().map(|v|v.parse::<usize>()).transpose()?.unwrap_or(DEFAULT_W);
    let h=args.next().map(|v|v.parse::<usize>()).transpose()?.unwrap_or(DEFAULT_H);
    let depth=args.next().map(|v|v.parse::<usize>()).transpose()?.unwrap_or(1);
    let angular_budget=args.next().map(|v|v.parse::<usize>()).transpose()?.unwrap_or(31);
    if w==0||h==0||w>2048||h>2048||!(1..=4).contains(&depth)||!(5..=1023).contains(&angular_budget){
        return Err("demo resolution, spatial depth or angular budget".into())
    }
    println!("config width={w} height={h} depth={depth} angular_budget={angular_budget}");
    let out=Path::new(&out);fs::create_dir_all(out)?;
    let clock=Instant::now();
    let setup=Instant::now();
    let mut scenes=(0..3).map(|j|scene(j,4)).collect::<R<Vec<_>>>()?;
    println!("setup_us={}",setup.elapsed().as_micros());
    for s in &scenes{println!("build={:?} inventory={:?}",s.build_work(),s.logical_inventory());}
    let mut cache=None;
    let obs=Cie1931Samples::bundled()?.compile(CieSupport::PointSamples,&[])?;
    let coarse=render(out,"00_coarse",&scenes,&obs,w,h,&mut cache)?;
    for s in &mut scenes{refine(s,depth,angular_budget)?;}
    let refined=render(out,"01_refined",&scenes,&obs,w,h,&mut cache)?;
    for (a,b) in coarse.iter().zip(&refined){
        if a.is_some()&&a!=b{return Err("same-scene admission lost or changed".into())}
    }
    let mut tile_view=TileResident::new(w,h);
    let tiled=tile_view.render(out,"01_refined",&scenes,&obs)?;
    let replay=tile_view.render(out,"01_static_replay",&scenes,&obs)?;
    if tiled!=replay{return Err("static tile replay mismatch".into())}
    let mut common_tiles=0;let mut dense_only=0;let mut tile_only=0;
    for (a,b) in refined.iter().zip(&tiled){
        match (a,b){
            (Some(a),Some(b))=>{if a!=b{return Err("dense/tile common code mismatch".into())}common_tiles+=1;},
            (Some(_),None)=>dense_only+=1,
            (None,Some(_))=>tile_only+=1,
            _=>()
        }
    }
    println!("dense/tile surface admission: common={common_tiles} dense_only={dense_only} tile_only={tile_only} (compare coverage before speed)");
    cache=None; // invalidate before physical geometry changes
    let revision=Instant::now();
    for s in &mut scenes{
        let w=s.edit_blocker(0,Some(blocker(7)),31)?;
        println!("edit: {w:?}");
        for _ in 0..4{
            let (rows,w)=s.advance_pending(5*(1usize<<depth),16,0)?;
            println!("warm pending: rows={rows} work={w:?}");
        }
        // Explicit fair passes still acquire cold and optional rows;
        // pending processing does not claim convergence on its own.
        for _ in 0..2{let (rows,w)=s.advance(5*(1usize<<depth),16,0)?;
            println!("warm fair sweep: rows={rows} work={w:?}");}
        println!("warm inventory={:?} reverse={:?}",s.logical_inventory(),s.reverse_inventory());
    }
    println!("revision_and_warm_refinement_us={}",revision.elapsed().as_micros());
    let moved=render(out,"02_moved",&scenes,&obs,w,h,&mut cache)?;
    let edit=tile_view.move_blocker(blocker(4),blocker(7),scenes[0].generation())?;
    println!("tile edit: {edit:?}");
    let moved_tiles=tile_view.render(out,"02_moved",&scenes,&obs)?;
    let mut common_warm_tiles=0;
    for (a,b) in moved.iter().zip(&moved_tiles){
        if let (Some(a),Some(b))=(a,b){
            if a!=b{return Err("moved dense/tile code mismatch".into())}
            common_warm_tiles+=1;
        }
    }
    println!("moved dense/tile common={common_warm_tiles}");
    let cold_setup=Instant::now();
    let mut cold=(0..3).map(|j|scene(j,7)).collect::<R<Vec<_>>>()?;
    println!("cold_setup_us={}",cold_setup.elapsed().as_micros());
    for s in &cold{println!("cold build={:?}",s.build_work());}
    for s in &mut cold{refine(s,depth,angular_budget)?;}
    let reference=render(out,"03_moved_cold",&cold,&obs,w,h,&mut None)?;
    let cold_tiles=TileResident::new(w,h).render(out,"03_moved_cold",&cold,&obs)?;
    let mut common_retained=0;
    for (a,b) in moved_tiles.iter().zip(&cold_tiles){
        if let (Some(a),Some(b))=(a,b){
            if a!=b{return Err("warm/cold tile code mismatch".into())}
            common_retained+=1;
        }
    }
    println!("warm/cold tile common={common_retained} (zero inconclusive)");
    let mut common=0;
    for (a,b) in moved.iter().zip(&reference){
        if let (Some(a),Some(b))=(a,b){
            if a!=b{return Err("warm/cold admitted code mismatch".into())}
            common+=1;
        }
    }
    println!("warm/cold common admitted surface pixels={common} (zero is inconclusive)");
    // Common-code agreement is weaker than matched admission coverage.
    // Publish both so the qualification driver cannot label a vacuous
    // comparison, or an unequal-fidelity timing, as a native pass.
    let coverage=|v:&[Option<[u8;3]>]|v.iter().filter(|p|p.is_some()).count();
    let mismatch=moved.iter().zip(&reference).filter(|(a,b)|a.is_some()!=b.is_some()).count();
    let tile_mismatch=moved_tiles.iter().zip(&cold_tiles).filter(|(a,b)|a.is_some()!=b.is_some()).count();
    println!("gate room replay warm={} cold={} common={common} coverage_mismatch={mismatch} tile_warm={} tile_cold={} tile_common={common_retained} tile_coverage_mismatch={tile_mismatch}",
        coverage(&moved),coverage(&reference),coverage(&moved_tiles),coverage(&cold_tiles));
    println!("gate room static exact=1 admitted={}",coverage(&tiled));
    println!("gate room refined admitted={} tile_admitted={}",coverage(&refined),coverage(&tiled));

    println!("elapsed_ms={} (CPU demo, not matched-quality GPU benchmark)",clock.elapsed().as_millis());
    Ok(())
}
