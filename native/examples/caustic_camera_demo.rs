//! Restricted native camera demonstration: actual Frame/ResidentView
//! and bundled CIE admission on an unobstructed Lambertian plane.
//! Illustrative normalized two-wavelength spectrum, finite pupil,
//! no continuous aperture or certified smooth fluid claim.
use dashi_rtx::{Camera,caustic_chart::plane::{PlaneDetector,camera::{
    CausticCamera,CausticView,Lens,PupilSample,ReceiverSpectrum,CameraWork}},
    coarse_flow::{DispersiveSurface,SurfaceMode}};
use std::{fs,io::Write,path::Path,time::Instant};
type R<T>=Result<T,Box<dyn std::error::Error>>;
fn images(out:&Path,name:&str,w:usize,h:usize,v:&CausticView)->R<()>{
    for status in [false,true]{
        let suffix=if status{"admission"}else{"colour"};
        let mut f=std::io::BufWriter::new(fs::File::create(out.join(format!("{name}_{suffix}.ppm")))?);
        write!(f,"P6\n{w} {h}\n255\n")?;
        for (p,&a) in v.pixels().iter().zip(v.admission()){
            let rgb=if status{if a{[255;3]}else{[0;3]}}
                else if a{p.map_or([0;3],|x|x.rgb)}else{[255,0,255]};
            f.write_all(&rgb)?;
        }
        f.flush()?;
    }
    Ok(())
}
fn check(name:&str,d:&PlaneDetector,c:Camera,lens:&Lens,s:ReceiverSpectrum,
    f:&CausticCamera,v:&CausticView,budget:usize,w:&CameraWork,elapsed:u128)->R<()>{
    let t=Instant::now();
    let (cold,cw)=CausticCamera::new(d,c,20000,lens.clone(),s,budget)?;
    if v.pixels()!=cold.frame().pixels()||v.admission()!=cold.admission()||
       v.pixels()!=f.frame().pixels()||v.admission()!=f.admission(){
        return Err("camera cold/resident replay mismatch".into())
    }
    println!("{name} warm_us={elapsed} cold_camera_us={} warm={w:?} cold={cw:?} admitted={}/{} dense_payload_bytes={}",
        t.elapsed().as_micros(),v.admission().iter().filter(|&&a|a).count(),c.width*c.height,6*c.width*c.height);
    println!("{name} illuminated={:?}",f.illumination_admission()?);
    Ok(())
}
fn main()->R<()>{
    let out=std::env::args().nth(1).unwrap_or_else(||"caustic_camera_demo".into());
    let out=Path::new(&out);fs::create_dir_all(out)?;
    let budget=20_000_000;
    let surface=DispersiveSurface::new(18,2000,800000,1e-6,9.81,0.000072,vec![
        SurfaceMode{k:[1,0],amplitude:0.00022,phase:0.0},
        SurfaceMode{k:[0,1],amplitude:0.00018,phase:0.4}])?;
    let (mut d,setup)=PlaneDetector::new_selected_precise(surface,0.,3,4,8,budget,64)?;
    println!("source setup={setup:?}");
    let mut c=Camera{origin:[19000,19000,0],focal:10,cx:13,cy:13,width:26,height:26};
    let mut lens=Lens{focus:20000,samples:vec![
        PupilSample{offset:[0,0],weight:2},PupilSample{offset:[8000,0],weight:1},
        PupilSample{offset:[-8000,0],weight:1},PupilSample{offset:[0,8000],weight:1},
        PupilSample{offset:[0,-8000],weight:1}]};
    let mut bins=vec![0;471];bins[190]=1;bins[250]=1;
    let s=ReceiverSpectrum::new(&bins,20)?;
    let t=Instant::now();
    let (mut f,w)=CausticCamera::new_progressive(&d,c,20000,lens.clone(),s,budget,128)?;
    let mut v=CausticView::checkpoint(&f)?;
    println!("initial_us={} work={w:?} illuminated={:?}",t.elapsed().as_micros(),f.illumination_admission()?);
    images(out,"progress_0",c.width,c.height,&v)?;
    let mut round=0;
    while f.pending_pairs()!=0{
        round+=1;
        let t=Instant::now();let w=f.refine(&d,1024,budget)?;let copied=v.apply(&f)?;
        println!("progress={round} us={} copies={copied} work={w:?} illuminated={:?}",
            t.elapsed().as_micros(),f.illumination_admission()?);
        images(out,&format!("progress_{round}"),c.width,c.height,&v)?;
    }
    let (cold,_)=CausticCamera::new(&d,c,20000,lens.clone(),s,budget)?;
    if v.pixels()!=cold.frame().pixels()||v.admission()!=cold.admission(){
        return Err("progressive/lattice mismatch".into())
    }
    images(out,"focused",c.width,c.height,&v)?;
    for precision in [256,1024]{
        let t=Instant::now();let w=f.refine_precision(&d,precision,budget)?;let copied=v.apply(&f)?;
        println!("precision={precision} us={} copies={copied} work={w:?} illuminated={:?}",
            t.elapsed().as_micros(),f.illumination_admission()?);
        images(out,&format!("precision_{precision}"),c.width,c.height,&v)?;
    }
    f.restore_precision(budget)?;v.apply(&f)?;
    if v.pixels()!=cold.frame().pixels()||v.admission()!=cold.admission(){
        return Err("precision restore mismatch".into())
    }
    lens.focus=40000;
    let t=Instant::now();let w=f.relens(&d,lens.clone(),budget)?;let copied=v.apply(&f)?;
    println!("focus_receiver_copies={copied}");
    check("defocus",&d,c,&lens,s,&f,&v,budget,&w,t.elapsed().as_micros())?;
    images(out,"defocused",c.width,c.height,&v)?;
    c.cx+=1;
    let t=Instant::now();let w=f.recamera(&d,c,budget)?;let copied=v.apply(&f)?;
    println!("shift_receiver_copies={copied}");
    check("shift",&d,c,&lens,s,&f,&v,budget,&w,t.elapsed().as_micros())?;
    images(out,"shifted",c.width,c.height,&v)?;
    for (name,time) in [("moving",0.025),("static",0.025)]{
        let start=Instant::now();let p=d.advance(time,budget)?;
        println!("{name} source_us={} work={:?}",start.elapsed().as_micros(),p.work);
        let t=Instant::now();let w=f.sync(&d,budget)?;let copied=v.apply(&f)?;
        println!("{name} receiver_copies={copied}");
        check(name,&d,c,&lens,s,&f,&v,budget,&w,t.elapsed().as_micros())?;
        if name=="static"&&(w.queried_demands!=0||copied!=0){return Err("static acquisition".into())}
        images(out,name,c.width,c.height,&v)?;
    }
    Ok(())
}
