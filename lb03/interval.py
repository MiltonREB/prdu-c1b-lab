"""Build a Rust replay from the pinned BalAlperen MIT source and LB03 data."""
from pathlib import Path
import json, struct, zlib, base64, math

here = Path(__file__).resolve().parent
src = Path("bal-reference/verify/main.rs").read_text()
rows = json.loads(zlib.decompress(base64.b64decode((here / "multipliers.b64").read_bytes())))
def floats(o, vals):
    assert all(math.isfinite(x) for x in vals)
    o.write(struct.pack("<"+"d"*len(vals),*vals))

def choices(o, opts):
    o.write(struct.pack("<Q",len(opts)))
    for opt in opts:
        dl, dm, packed = opt[:3] if isinstance(opt,list) else (opt*1e6,0,"")
        floats(o,[dl*1e-6,dm*1e-6])
        if packed:
            delta=[x*1e-7 for x in struct.unpack("<480h",zlib.decompress(base64.b64decode(packed)))]
        else:
            delta=opt[3] if isinstance(opt,list) and len(opt)>=4 else []
        sm=opt[4] if isinstance(opt,list) and len(opt)==5 else []
        assert len(delta) in (0,480) and len(sm) in (0,48)
        o.write(struct.pack("<QQ",len(delta),len(sm)))
        floats(o,delta)
        floats(o,sm)

with open("choices.bin","wb") as o:
    for j,opt in rows:
        if isinstance(opt,dict):
            factor,pre,post=opt["factor"],opt["before"],opt["after"]
        else:
            factor,pre,post=1.,[],opt
        o.write(struct.pack("<Qd",j,factor))
        choices(o,pre)
        choices(o,post)

def replace_once(text, old, new):
    assert text.count(old)==1,old
    return text.replace(old,new)

# Retain the original interval integrals, inertia test and rounding bounds.
src = replace_once(src, "((la[i]+dl)*(1.-w)+(la[i+1]+dl)*w).max(1e-7)",
                   "(((la[i]+dl)*(1.-w)+(la[i+1]+dl)*w).max(1e-7)+y.get(NY+c).copied().unwrap_or(0.)).max(1e-7)")
prefix = src[:src.index("fn leaf(")]
update = src[src.index("fn improve("):src.index("enum Rec")]
update = replace_once(update, "tt:f64)->bool", "tt:f64,options:&[Choice])->bool")
update = update[:update.index(" for (dl,stop) in")] + """
 for option in options.iter().cycle().take(4*options.len()){
  let r=option.prepare(t,y);let stop=1e-7;
  """ + update[update.index("let v=match even"):]
body = src[src.index("enum Rec"):src.index("// CACHE=file")] + src[src.index("fn main()"):src.index(" if cap<jobs.len()")]
helper = """
#[derive(Default,Clone)]
struct Choice {dl:f64,dm:f64,delta:Vec<f64>,sm:Vec<f64>}
impl Choice {
 fn prepare(&self,t:&Tab,y:&[f64])->Pre {
   let mut z=y.to_vec();z[NY-2]+=self.dm;z[NY-1]+=self.dm;
   if !self.sm.is_empty(){z[M+NL..M+NL+K].copy_from_slice(&self.sm);}
   z.extend_from_slice(&self.delta);
   assert!(z.iter().all(|x|x.is_finite()));
   prep(t,&z,self.dl)
 }
}
struct Reader<'a>(&'a [u8]);
impl Reader<'_>{
 fn word(&mut self)->usize{
    let n=u64::from_le_bytes(self.0[..8].try_into().unwrap());self.0=&self.0[8..];n as usize
 }
 fn number(&mut self)->f64{let x=f64::from_bits(self.word() as u64);assert!(x.is_finite());x}
 fn options(&mut self)->Vec<Choice>{
    (0..self.word()).map(|_|{
        let dl=self.number();let dm=self.number();
        let d=self.word();let s=self.word();assert!((d==480||d==0)&&(s==0||s==48));
        let delta=(0..d).map(|_|self.number()).collect();
        let sm=(0..s).map(|_|self.number()).collect();
        Choice{dl,dm,delta,sm}
    }).collect()
 }
}
"""
tail = """
 let shard=cap;assert!(shard<16 && th>0 && usize::BITS==64);
 assert!(open==0 && bad==0 && seen==n && leaves==19980 && jobs.len()==47539 && o==by.len());
 let stream=std::fs::read("choices.bin").unwrap();
 let mut rd=Reader(&stream);
 let mut choices=std::collections::HashMap::new();
 while !rd.0.is_empty(){
   let idx=rd.word();let factor=rd.number();assert!(idx<jobs.len() && factor>0. && factor<=1.);
   let before=rd.options();let after=rd.options();assert!(!after.is_empty());
   assert!(choices.insert(idx,(factor,before,after)).is_none());
 }
 let tab=Arc::new(Tab::new());let next=AtomicUsize::new(shard);
 let count=AtomicUsize::new(0);
 let default=(1.,vec![],vec![Choice::default()]);
 std::thread::scope(|scope|{
   for _ in 0..th{scope.spawn(||loop{
     let i=next.fetch_add(16,Ordering::Relaxed);
     if i>=jobs.len(){break;}
     let j=&jobs[i];let (fac,before,after)=choices.get(&i).unwrap_or(&default);
     let (kind,margin)=match &m[&j.w.0][j.w.1]{
       Rec::Imp{y,ct,b1}=>{
         assert!(choices.contains_key(&i) && before.is_empty() && *fac==1.);
         let mut ok=improve(&tab,&j.l,&j.u,&j.b,ct,y,b1,tt,after);
         if !ok{
           let mut extra=after.to_vec();
           for dl in [1e-5,2e-5,5e-5,1e-4,3e-4,1e-3,3e-3,1e-2]{
             extra.push(Choice{dl,..Choice::default()});
           }
           ok=improve(&tab,&j.l,&j.u,&j.b,ct,y,b1,tt,&extra);
           if ok{println!("EXTENDED {}",i);}
         }
         ("imp",if ok {Some(0.)}else{None})
       }
       Rec::Leaf{y,ct}=>{
         let b:Vec<f64>=j.b.iter().map(|x|x*fac).collect();
         assert!(b.iter().zip(&j.b).all(|(x,z)|*x>0. && x<=z));
         let mut result=None;
         if *fac==1. || improve(&tab,&j.l,&j.u,&j.b,ct,y,&b,tt,before){
           let additional=[0.,5e-7,2e-6,6e-6,1.5e-5,4e-5].map(|dl|Choice{dl,..Choice::default()});
           for opt in after.iter().chain(additional.iter()) {
             let r=opt.prepare(&tab,y);
             if let Some(v)=even(&tab,&j.l,&j.u,ct,&r,tt){
               if v>0. && r.ks.b>0. && odd(&gram(&tab,&r),&b,&r).1.is_some(){
                 result=Some(v/r.ks.b);break;
               }
             }
           }
         }
         ("leaf",result)
       }
       _=>unreachable!()
     };
     if let Some(v)=margin.filter(|x|x.is_finite()){
       println!("PASS {} {} {} {} {:.17e}",i,kind,j.w.0,j.w.1,v);
       count.fetch_add(1,Ordering::Relaxed);
     }else{println!("FAILED {} {} {} {}",i,kind,j.w.0,j.w.1);}
   });}
 });
 assert_eq!(count.load(Ordering::Relaxed),(shard..jobs.len()).step_by(16).count());
 println!("COMPLETE {}",shard);
}
"""
Path("check_interval.rs").write_text(prefix+helper+update+body+tail)
