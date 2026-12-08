//! Native end-to-end acceptance: actual geometry gates, retained transport,
//! sparse presentation, and causal residual replay. No simulated bounce cost.
use dashi_rtx::{Camera,Frame,Scene,Primitive,Triangle,Sphere,Edit};
use dashi_rtx::transport::{Kernel,DiffusePatch,Site,LitView};
use dashi_rtx::charts::{self,Reference,ImageShape,Shift};
use std::time::Instant;

fn verify_and_send(label:&str,frame:&Frame,k:&Kernel,v:&mut LitView,bytes:&mut Vec<u8>,generation:&mut u64){
    let start=Instant::now();
    let work=v.apply(frame,k).expect("lit delta");
    let view_time=start.elapsed();
    let start=Instant::now();
    let(packet,m)=charts::encode_sparse_view(v,Reference{generation:*generation,bytes}).expect("sparse chart");
    let encode_time=start.elapsed();
    let start=Instant::now();
    let writes=charts::decode_sparse_in_place(&packet,generation,bytes).expect("sparse replay");
    let decode_time=start.elapsed();
    // Full comparator ONLY in this acceptance workload, outside measured path.
    assert_eq!(bytes.as_slice(),charts::lit_bytes(&k.present(frame,[0;3]).unwrap()).unwrap().as_slice());
    assert_eq!(*generation,v.revision());
    println!("{label}: view_us={} encode_us={} replay_us={} inspected={} pixel_writes={} support_blocks={} logical_reference_bytes={} wire_bytes={} decoder_writes={} active_trits={:?}",
        view_time.as_micros(),encode_time.as_micros(),decode_time.as_micros(),
        work.inspected_pixels,work.writes,m.touched_blocks,m.reference_bytes,packet.len(),writes,m.charts.active_trits);
}
fn main(){
    let mut c=Camera{origin:[0;3],focal:48,cx:32,cy:24,width:65,height:49};
    let receiver=Primitive::Triangle(Triangle{id:2,vertices:[[-6,-6,60],[6,-6,60],[0,6,60]],rgb:[0;3]});
    let scene=Scene::mixed([receiver]).unwrap();
    let (mut frame,primary)=Frame::new(c,scene.clone()).unwrap();
    let patches=[
        DiffusePatch{site:Site{id:1,point:[80,0,20],emission:[60000;3]},normal:[0,0,1],area:100_000,reflectance:[0;3]},
        DiffusePatch{site:Site{id:2,point:[0,0,60],emission:[0;3]},normal:[0,0,-1],area:100,reflectance:[32000;3]},
    ];
    let start=Instant::now();
    let(mut k,initial)=Kernel::from_patches(&frame,&patches,0).unwrap();
    let refine=k.refine_to_error(10,16,100).unwrap();
    assert!(refine.admitted);
    println!("initial: primary={primary:?} transport={initial:?} refinement={refine:?} acquisition_us={}",start.elapsed().as_micros());
    let mut view=LitView::checkpoint(&frame,&k,[0;3]).unwrap();
    let mut bytes=charts::lit_bytes(view.samples()).unwrap();let mut generation=view.revision();
    assert!(k.radiance(2).unwrap()[0]>0);
    let start=Instant::now();let work=k.set_emissions(&[(1,[59000;3])]).unwrap();
    println!("light-only: {work:?} transport_us={}",start.elapsed().as_micros());
    assert_eq!(work.segment_tests,0);
    verify_and_send("light-only",&frame,&k,&mut view,&mut bytes,&mut generation);
    let blocker=Primitive::Sphere(Sphere{id:3,center:[40,0,40],radius:2,rgb:[0;3]});
    for (label,edit) in [("offscreen blocker",Edit::Upsert(blocker)),("disocclusion",Edit::Remove(3))]{
        let start=Instant::now();let w=frame.edit(&[edit]).unwrap();let work=k.sync_geometry(&frame).unwrap();
        println!("{label}: primary={w:?} transport={work:?} acquisition_us={}",start.elapsed().as_micros());
        assert_eq!(w.ray_tests,0);assert_eq!(work.changed_links,1);
        verify_and_send(label,&frame,&k,&mut view,&mut bytes,&mut generation);
    }
    c.cx+=2;
    frame.update(c,scene).unwrap();let work=k.sync_geometry(&frame).unwrap();
    assert_eq!(work.segment_tests,0);
    let w=view.apply(&frame,&k).unwrap();
    let target=charts::lit_bytes(view.samples()).unwrap();
    let shape=ImageShape{width:c.width as u16,height:c.height as u16};
    let(packet,m)=charts::encode_image(&target,shape,view.revision(),Some(Reference{generation,bytes:&bytes}),
        Some(Shift{dx:2,dy:0,fill:[0;3]})).unwrap();
    let(_,revision,decoded)=charts::decode_image(&packet,Some(Reference{generation,bytes:&bytes})).unwrap();
    assert_eq!(revision,view.revision());assert_eq!(decoded,target);
    assert_eq!(decoded,charts::lit_bytes(&k.present(&frame,[0;3]).unwrap()).unwrap());
    println!("camera translation chart: view={w:?} selected_warp={} predictor_bytes={} packet_bytes={}",m.warped,m.predictor_bytes,m.packet_bytes);
    println!("Finite site model and exact display-byte replay only. No continuous radiance, native GPU or FPS claim.");
}
