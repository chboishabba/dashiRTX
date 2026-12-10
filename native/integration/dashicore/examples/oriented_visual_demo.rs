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
const W:usize=48;
const H:usize=32;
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
fn ppm(path:&Path,pixels:&[[u8;3]])->R<()>{
    let mut bytes=format!("P6\n{} {}\n255\n",W,H).into_bytes();
    for p in pixels{bytes.extend_from_slice(p);}
    fs::write(path,bytes)?;Ok(())
}
fn energy(z:I)->R<EnergyInterval>{
    let [lo,hi]=z.endpoints();
    Ok(EnergyInterval::new(u128::try_from(lo)?.checked_mul(SCALE as u128).ok_or("energy overflow")?,
        u128::try_from(hi)?.checked_mul(SCALE as u128).ok_or("energy overflow")?)?)
}
fn render(out:&Path,name:&str,scenes:&[OrientedSceneResident],obs:&Cie1931Observer)->R<Vec<Option<[u8;3]>>>{
    let mut accepted=Vec::new();let mut preview=Vec::new();let mut status=Vec::new();
    let mut admitted=Vec::new();
    let mut counts=[0usize;4]; // accepted, spectral unresolved, geometric unresolved, escape/absorbed
    for y in 0..H{for x in 0..W{
        let tx=ratio(18*(2*x+1) as i128,2*W as i128).sub(i(3))?;
        let tz=i(12).sub(ratio(14*(2*y+1) as i128,2*H as i128))?;
        let ray=[tx.sub(i(6))?,i(20),tz.sub(i(7))?];
        let hit=scenes[0].first_hit_ray([i(6),i(-10),i(7)],ray)?;
        let (a,p,m,k)=match hit{
            FirstHit::Surface{index,domain}=>{
                let mut e=vec![EnergyInterval::exact(0);Cie1931Samples::BINS];
                for (j,s) in scenes.iter().enumerate(){
                    e[BINS[j]]=energy(s.observe_domain(index,domain)?)?;
                }
                if let Some(code)=obs.admit_d65_srgb(&e,&[],&[],DEN)?{
                    (code,code,[255,255,255],0)
                }else{
                    // Explicitly non-certified diagnostic preview: use
                    // midpoint XYZ, never publish it as an admitted pixel.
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
    }}
    ppm(&out.join(format!("{name}_admitted.ppm")),&accepted)?;
    ppm(&out.join(format!("{name}_preview.ppm")),&preview)?;
    ppm(&out.join(format!("{name}_status.ppm")),&status)?;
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
        println!("sweep {step}: rows={rows} acquired={} refreshed={} opened={}",w.acquired,w.refreshed,w.opened);
    }
    // Explicit angular cell budget; no uncharged first-hit traversal.
    for child in children{
        let a=s.angular_probe(child,31,0)?;
        println!("angular: cells={} acquired={} unresolved={:?}",a.active_cells,a.acquired,a.unresolved_mass.endpoints());
    }
    Ok(())
}
fn main()->R<()>{
    let out=std::env::args().nth(1).unwrap_or_else(||"oriented_demo".into());
    let out=Path::new(&out);fs::create_dir_all(out)?;
    let clock=Instant::now();
    let mut scenes=(0..3).map(|j|scene(j,4)).collect::<R<Vec<_>>>()?;
    let obs=Cie1931Samples::bundled()?.compile(CieSupport::PointSamples,&[])?;
    let coarse=render(out,"00_coarse",&scenes,&obs)?;
    for s in &mut scenes{refine(s)?;}
    let refined=render(out,"01_refined",&scenes,&obs)?;
    for (a,b) in coarse.iter().zip(&refined){
        if a.is_some()&&a!=b{return Err("same-scene admission lost or changed".into())}
    }
    for s in &mut scenes{
        let w=s.edit_blocker(0,Some(blocker(7)),31)?;
        println!("edit: pairs={} retained={} dirty={} transported={}",
            w.recertified_pairs,w.retained_pairs,w.dirty_terms,w.transported_nodes);
        for _ in 0..4{s.advance(10,16,0)?;}
    }
    let moved=render(out,"02_moved",&scenes,&obs)?;
    let mut cold=(0..3).map(|j|scene(j,7)).collect::<R<Vec<_>>>()?;
    for s in &mut cold{refine(s)?;}
    let reference=render(out,"03_moved_cold",&cold,&obs)?;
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
