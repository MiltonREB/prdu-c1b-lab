// Finite local diagnostic only. Input constraints are NOT independently certified here.
// Compiled after the pinned interval kernels of Sonny (MIT, Zenodo 25755976).
fn main(){
 let args:Vec<_>=std::env::args().collect();
 assert_eq!(args.len(),4);
 let tt=args[1].parse::<f64>().unwrap().next_up();
 assert!(tt.is_finite() && tt>0.);
 let patches=load_patch_v2(&args[2]);
 let tab=Tab::new();
 let mut ids=patches.leaves.keys().copied().collect::<Vec<_>>();
 ids.sort();
 println!("BOX ONLY T={:.20} ids={}",tt,ids.len());
 for id in ids{
  let bytes=std::fs::read(format!("{}/{}.box",args[3],id)).unwrap();
  assert_eq!(bytes.len(),(2*K+HF)*8);
  let v:Vec<f64>=bytes.chunks_exact(8).map(|x|f64::from_le_bytes(x.try_into().unwrap())).collect();
  let (l,v)=v.split_at(K);
  let (u,b)=v.split_at(K);
  assert!(l.iter().zip(u).all(|(x,y)|x.is_finite() && y.is_finite() && x<y));
  assert!(b.iter().all(|x|x.is_finite() && *x>0.));
  let r=eval_leaf_node(&tab,l,u,b,&patches.leaves[&id],tt);
  println!("LOCAL {} {:.17e}",id,r.unwrap_or(-1.0));
 }
}
