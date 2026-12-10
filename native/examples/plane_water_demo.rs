//! Restricted 2D water detector: diagnostic irradiance, NOT a CIE
//! camera render. Run after standalone native qualification.
use dashi_rtx::{caustic_chart::plane::{PlaneDetector,PlaneView},
    coarse_flow::{DispersiveSurface,SurfaceMode}};
use std::{fs,io::Write,path::Path,time::Instant};
type R<T>=Result<T,Box<dyn std::error::Error>>;
fn ppm(path:&Path,w:usize,p:&[[u8;3]])->R<()>{
    let mut out=std::io::BufWriter::new(fs::File::create(path)?);
    write!(out,"P6\n{} {}\n255\n",w,w)?;
    for v in p{out.write_all(v)?;}out.flush()?;Ok(())
}
fn main()->R<()>{
    let mut args=std::env::args().skip(1);
    let out=args.next().unwrap_or_else(||"plane_water_demo".into());
    let depth=args.next().map(|x|x.parse::<u8>()).transpose()?.unwrap_or(5);
    let out=Path::new(&out);fs::create_dir_all(out)?;
    let surface=DispersiveSurface::new(18,2000,800000,1e-6,9.81,0.000072,vec![
        SurfaceMode{k:[1,0],amplitude:0.00022,phase:0.0},
        SurfaceMode{k:[0,1],amplitude:0.00018,phase:0.4}])?;
    let edges:Vec<i128>=(-8..=44).map(|x|x*1000).collect();
    let w=edges.len()-1;let budget=10_000_000;
    let clock=Instant::now();
    let (mut d,work)=PlaneDetector::new(surface.clone(),0.,edges.clone(),edges.clone(),3,4,depth,budget)?;
    let mut view=PlaneView::checkpoint(&d);
    println!("cold setup {:?} us={} checkpoint_bins={}",work,clock.elapsed().as_micros(),w*w);
    for (frame,time) in [0.,0.0125,0.025,0.025].into_iter().enumerate(){
        if frame>0{
            let start=Instant::now();let patch=d.advance(time,budget)?;
            let copied=view.apply(&d)?;
            println!("frame={frame} warm_us={} work={:?} changed_bins={} receiver_copies={copied}",
                start.elapsed().as_micros(),patch.work,patch.changes.len());
        }
        let start=Instant::now();
        let (cold,work)=PlaneDetector::new(surface.clone(),time,edges.clone(),edges.clone(),3,4,depth,budget)?;
        if view.masses()!=cold.masses(){return Err("plane warm/cold mismatch".into())}
        println!("frame={frame} cold_us={} work={work:?}",start.elapsed().as_micros());
        // Unit incident flux per half-square source facet. Detector area
        // is half that facet area, hence relative irradiance = 2*mass.
        // Fixed linear diagnostic code: 40x incident irradiance -> 255.
        let den=d.denominator();let cap=20*den;
        let code=|x:u128|((x.min(cap)*255+cap/2)/cap) as u8;
        let mut admitted=Vec::with_capacity(w*w);let mut preview=Vec::with_capacity(w*w);
        let mut width=Vec::with_capacity(w*w);let mut resolved=0;
        for &[lo,hi] in view.masses(){
            let mid=code(lo+(hi-lo)/2);preview.push([mid;3]);width.push([code(hi-lo);3]);
            let a=code(lo);let b=code(hi);
            if a==b{admitted.push([a;3]);resolved+=1;}
            else{admitted.push([255,0,255]);}
        }
        ppm(&out.join(format!("frame_{frame}_admitted.ppm")),w,&admitted)?;
        ppm(&out.join(format!("frame_{frame}_preview.ppm")),w,&preview)?;
        ppm(&out.join(format!("frame_{frame}_width.ppm")),w,&width)?;
        println!("frame={frame} admitted={resolved}/{} dense_payload_bytes={} retained_terms={} peak_lower_irradiance={}",
            w*w,9*w*w,d.term_count(),2.0*view.masses().iter().map(|v|v[0]).max().unwrap_or(0) as f64/den as f64);
    }
    Ok(())
}
