from pathlib import Path
p = Path("bal-reference/verify/main.rs")
src = p.read_text()
assert src.count(" if cap<jobs.len()")==1
Path("trial.rs").write_text(src.split(" if cap<jobs.len()")[0] + r""" assert!(open==0 && bad==0 && seen==n && leaves==19980 && jobs.len()==47539 && o==by.len());
 let _ = cap;
 let shard:usize=a[4].parse().unwrap();
 assert!(shard<16 && th>0);
 let targets=["0.3807601","0.38076001","0.38076000151","0.3807600015","0.380760001","0.3807600001","0.38076000001","0.380760000001","0.38076"];
 let tab=Arc::new(Tab::new());
 let nx=AtomicUsize::new(shard);
 let level=AtomicUsize::new(0);
 let count=AtomicUsize::new(0);
 std::thread::scope(|scope|{
  for _ in 0..th{scope.spawn(||loop{
   let i=nx.fetch_add(16,Ordering::Relaxed);
   if i>=jobs.len(){break;}
   let j=&jobs[i];
   let mut success=false;
   for k in level.load(Ordering::Relaxed)..targets.len(){
    let t=targets[k].parse::<f64>().unwrap().next_up();
    let (kind,margin)=match &m[&j.w.0][j.w.1]{
     Rec::Leaf{y,ct}=>("leaf",leaf(&tab,&j.l,&j.u,&j.b,ct,y,t)),
     Rec::Imp{y,ct,b1}=>("imp",if improve(&tab,&j.l,&j.u,&j.b,ct,y,b1,t){Some(0.)}else{None}),
     _=>unreachable!()
    };
    if let Some(v)=margin{
     if v.is_finite() && (kind=="imp" || v>0.){
      println!("PASS {} {} {} {} {} {:.17e}",i,kind,j.w.0,j.w.1,targets[k],v);
      success=true;break;
     }
    }
    println!("BLOCK {} {} {} {} {}",i,kind,j.w.0,j.w.1,targets[k]);
    level.fetch_max((k+1).min(targets.len()-1),Ordering::Relaxed);
   }
   if success{count.fetch_add(1,Ordering::Relaxed);}
  });}
 });
 assert_eq!(count.load(Ordering::Relaxed),(shard..jobs.len()).step_by(16).count());
 println!("COMPLETE {}",shard);
}
""")
