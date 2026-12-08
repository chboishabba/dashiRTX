//! Optical chart acceptance, not a full-scene renderer.
use dashi_rtx::optical_chart::{Box3,Chart,Material,Ray,Surface,Tile};
use std::time::Instant;
fn s(id:u32,axis:usize,lo:[i64;3],hi:[i64;3],material:Material)->Surface{
    Surface{id,axis,bounds:Box3{lo,hi},material}
}
fn main(){
    let mut scene=vec![
        s(1,1,[-10,4,0],[10,4,20],Material::Mirror([255,220,255])),
        s(2,0,[4,-10,0],[4,10,20],Material::Mirror([220,255,255])),
        s(3,2,[1,-1,10],[3,1,10],Material::Emitter)];
    for id in 10..110{scene.push(s(id,2,[100,100,20],[110,110,20],Material::Opaque));}
    let start=Instant::now();let(mut chart,build)=Chart::compile(&scene,&[1,2],3,Box3{lo:[-1,-1,0],hi:[1,1,0]}).unwrap();
    println!("build_us={} build={build:?} candidates={}",start.elapsed().as_micros(),chart.candidate_count());
    let mut texture=std::array::from_fn(|i|[(i*4) as u8,64,128]);
    for (label,block,origin) in [("initial",false,[0,0,0]),("blocked",true,[0,0,0]),("moved_view",false,[1,0,0])]{
        let start=Instant::now();
        if block{chart.edit_blocker(0,Some(s(0,2,[2,3,5],[4,5,5],Material::Opaque))).unwrap();}
        if label=="moved_view"{chart.edit_blocker(0,None).unwrap();}
        let edit=start.elapsed();
        let tile=Tile{origin,x0:-120,x1:120,y0:-120,y1:120,focal:100};
        let start=Instant::now();let(patches,w)=chart.acquire_tile(tile).unwrap();let acquire=start.elapsed();
        let start=Instant::now();let mut image=vec![None;241*241];
        for p in &patches{let value=p.hit.as_ref().map(|h|h.shade(&texture));
            for y in p.tile.y0..=p.tile.y1{for x in p.tile.x0..=p.tile.x1{
                image[((y+120)*241+x+120) as usize]=value;
            }}
        }
        let present=start.elapsed();
        let start=Instant::now();let mut tests=0u64;
        for y in -120..=120{for x in -120..=120{
            let (h,w)=chart.reference(Ray{origin,direction:[x,y,100]},2).unwrap();tests+=w.blocker_tests;
            let expected=h.and_then(|(word,h)|if word==[1,2]&&h.emitter==3{Some(h.shade(&texture))}else{None});
            assert_eq!(image[((y+120)*241+x+120) as usize],expected);
        }}
        println!("{label}: edit_us={} acquisition_us={} present_us={} reference_us={} patches={} work={w:?} reference_tests={tests}",edit.as_micros(),acquire.as_micros(),present.as_micros(),start.elapsed().as_micros(),patches.len());
        texture.iter_mut().for_each(|c|c[2]=255);
    }
    println!("Exact finite fixed-word control; no full-coverage or optimized baseline speed claim.");
}
