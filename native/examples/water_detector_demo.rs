//! Restricted native physical water-detector demonstration.
//! Diagnostic grayscale flux, NOT an RGB camera image or nonlinear fluid solver.
use dashi_rtx::{caustic_chart::{WaterDetector,WaterView},coarse_flow::LinearSurface};
use std::{fs,path::Path,io::Write,time::Instant};
type R<T>=Result<T,Box<dyn std::error::Error>>;
fn code(x:u128)->u8{
    // Declared linear diagnostic: two incident-facet flux units -> 255.
    // Clip before multiply. This is not CIE or a calibrated display.
    let d=2*WaterDetector::MASS_DENOMINATOR;
    ((x.min(d)*255+d/2)/d) as u8
}
fn ppm(path:&Path,w:usize,h:usize,pixels:&[[u8;3]])->R<()>{
    let mut out=std::io::BufWriter::new(fs::File::create(path)?);
    write!(out,"P6\n{} {}\n255\n",w,h)?;
    for p in pixels{out.write_all(p)?;}
    out.flush()?;Ok(())
}
fn main()->R<()>{
    let out=std::env::args().nth(1).unwrap_or_else(||"water_demo".into());
    let out=Path::new(&out);fs::create_dir_all(out)?;
    let n=81usize;let dx=1000i64;let depth=10000i64;
    let r:Vec<i64>=(0..n).map(|j|(110.0*(-((j as f64-22.0)/3.0).powi(2)).exp()).round() as i64).collect();
    let l:Vec<i64>=(0..n).map(|j|(-90.0*(-((j as f64-43.0)/3.0).powi(2)).exp()).round() as i64).collect();
    // Same integer source state for warm and cold evolution.
    let state=LinearSurface::new(r.clone(),l.clone(),depth)?;
    let invariant=state.invariants();
    let edges:Vec<i128>=(-1000..=n as i128*1000+1000).step_by(1000).collect();
    let w=edges.len()-1;let frames=82usize;
    let t=Instant::now();let (mut d,setup)=WaterDetector::new(state,dx,3,4,edges.clone(),100000)?;
    let mut view=WaterView::checkpoint(&d);
    println!("setup_us={} setup_incidences={setup} checkpoint_bins={w}",t.elapsed().as_micros());
    let mut admitted=Vec::with_capacity(w*frames);let mut preview=Vec::with_capacity(w*frames);
    let mut status=Vec::with_capacity(w*frames);
    let mut changes=0usize;let mut local=0usize;let mut cold_work=0usize;
    for step in 0..frames{
        if step!=0{
            let time=Instant::now();let p=d.step(1,100000)?;
            let copied=view.apply(&d)?;
            println!("step={step} warm_us={} physical_samples={} changed_heights={} facets={} incidences={} touched_bins={} patch_bins={} receiver_copies={copied}",
                time.elapsed().as_micros(),p.physical_samples,p.changed_heights,p.facets,p.incidences,p.touched_bins,p.changes.len());
            changes+=copied;local+=p.incidences;
        }
        // Explicitly independent cold reconstruction; not runtime input.
        let s=LinearSurface::new((0..n).map(|j|r[(j+n-step%n)%n]).collect(),
            (0..n).map(|j|l[(j+step%n)%n]).collect(),depth)?;
        let start=Instant::now();
        let (cold,work)=WaterDetector::new(s,dx,3,4,edges.clone(),100000)?;
        if view.masses()!=cold.masses()||d.surface().invariants()!=invariant{
            return Err("water cold replay or conservation mismatch".into())
        }
        if step!=0{cold_work+=work;}
        println!("step={step} cold_us={} cold_incidences={work}",start.elapsed().as_micros());
        for &[a,b] in view.masses(){
            let (lo,hi)=(code(a),code(b));let mid=code(a+(b-a)/2);
            preview.push([mid;3]);
            if lo==hi{admitted.push([lo;3]);status.push([255;3]);}
            else{admitted.push([255,0,255]);status.push([255,170,0]);}
        }
    }
    let count=status.iter().filter(|&&p|p==[255;3]).count();
    ppm(&out.join("water_flux_admitted.ppm"),w,frames,&admitted)?;
    ppm(&out.join("water_flux_preview.ppm"),w,frames,&preview)?;
    ppm(&out.join("water_flux_status.ppm"),w,frames,&status)?;
    println!("admitted_detector_samples={count}/{} warm_incidences={local} cold_incidences={cold_work} receiver_copies={changes} dense_payload_bytes={} (not CIE/native GPU timing)",w*frames,9*w*frames);
    Ok(())
}
