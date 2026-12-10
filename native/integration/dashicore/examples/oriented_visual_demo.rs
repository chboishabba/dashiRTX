//! Restricted, source-written first-hit scene demo using the original CIE observer.
//! PPM files are generated locally, not checked-in fabricated render results.
use dashi_native_fourier::selected_bounds::{Interval as I,SCALE};
use dashi_rtx_core_integration::bounded_oriented::{
    OrientedPatch,OrientedSurface,OrientedSceneResident,FirstHit,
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
fn refine(s:&mut OrientedSceneResident)->R<()>{
    let roots=s.roots().to_vec();
    let mut children=Vec::new();
    for &r in &roots{children.extend(s.refine(r)?);}
    for step in 0..8{
        let (rows,w)=s.advance(10,16,0)?;
        println!("sweep {step}: rows={rows} work={w:?}");
    }
    // Explicit angular cell budget; no uncharged first-hit traversal.
    for child in children{
        let a=s.angular_probe(child,31,0)?;
        println!("angular: cells={} acquired={} hit_tests={} term_evaluations={} priority_entries={} domain_nodes={} copied_cells={} unresolved={:?}",a.active_cells,a.acquired,a.hit_tests,a.term_evaluations,a.priority_entries,a.domain_nodes,a.copied_cells,a.unresolved_mass.endpoints());
    }
    Ok(())
}
fn main()->R<()>{
    let mut args=std::env::args().skip(1);
    let out=args.next().unwrap_or_else(||"oriented_demo".into());
    let w=args.next().map(|v|v.parse::<usize>()).transpose()?.unwrap_or(DEFAULT_W);
    let h=args.next().map(|v|v.parse::<usize>()).transpose()?.unwrap_or(DEFAULT_H);
    if w==0||h==0||w>2048||h>2048{return Err("demo resolution".into())}
    let out=Path::new(&out);fs::create_dir_all(out)?;
    let clock=Instant::now();
    let setup=Instant::now();
    let mut scenes=(0..3).map(|j|scene(j,4)).collect::<R<Vec<_>>>()?;
    println!("setup_us={}",setup.elapsed().as_micros());
    for s in &scenes{println!("build={:?} inventory={:?}",s.build_work(),s.logical_inventory());}
    let mut cache=None;
    let obs=Cie1931Samples::bundled()?.compile(CieSupport::PointSamples,&[])?;
    let coarse=render(out,"00_coarse",&scenes,&obs,w,h,&mut cache)?;
    for s in &mut scenes{refine(s)?;}
    let refined=render(out,"01_refined",&scenes,&obs,w,h,&mut cache)?;
    for (a,b) in coarse.iter().zip(&refined){
        if a.is_some()&&a!=b{return Err("same-scene admission lost or changed".into())}
    }
    cache=None; // invalidate before physical geometry changes
    let revision=Instant::now();
    for s in &mut scenes{
        let w=s.edit_blocker(0,Some(blocker(7)),31)?;
        println!("edit: {w:?}");
        for _ in 0..4{let (rows,w)=s.advance(10,16,0)?;println!("warm sweep: rows={rows} work={w:?}");}
        println!("warm inventory={:?}",s.logical_inventory());
    }
    println!("revision_and_warm_refinement_us={}",revision.elapsed().as_micros());
    let moved=render(out,"02_moved",&scenes,&obs,w,h,&mut cache)?;
    let cold_setup=Instant::now();
    let mut cold=(0..3).map(|j|scene(j,7)).collect::<R<Vec<_>>>()?;
    println!("cold_setup_us={}",cold_setup.elapsed().as_micros());
    for s in &cold{println!("cold build={:?}",s.build_work());}
    for s in &mut cold{refine(s)?;}
    let reference=render(out,"03_moved_cold",&cold,&obs,w,h,&mut None)?;
    let mut common=0;
    for (a,b) in moved.iter().zip(&reference){
        if let (Some(a),Some(b))=(a,b){
            if a!=b{return Err("warm/cold admitted code mismatch".into())}
            common+=1;
        }
    }
    println!("warm/cold common admitted surface pixels={common} (zero is inconclusive)");
    println!("elapsed_ms={} (CPU demo, not matched-quality GPU benchmark)",clock.elapsed().as_millis());
    Ok(())
}
