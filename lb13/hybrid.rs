// LB13. BalAlperen interval kernels above, MIT, see reference LICENSE.
struct Input<'a>(std::str::SplitWhitespace<'a>);
impl<'a> Input<'a> {
    fn word(&mut self)->&'a str {self.0.next().unwrap()}
    fn num(&mut self)->usize {self.word().parse().unwrap()}
    fn real(&mut self)->f64 {
        let x:f64=self.word().parse().unwrap();
        assert!(x.is_finite()); x
    }
    fn vec(&mut self,n:usize)->Vec<f64> {(0..n).map(|_|self.real()).collect()}
    fn candidate(&mut self,t:&Tab)->(Pre,Vec<u64>){
        let y=self.vec(NY);
        let lam=self.vec(NC);
        assert!(lam.iter().all(|x|*x>0.));
        let ct:Vec<u64>=(0..2*KC).map(|_|self.num() as u64).collect();
        assert!(ct.iter().all(|x|*x<176));
        let r=prep(t,&y,&lam);
        assert!(r.ks.a>0. && r.ks.b.is_finite());
        (r,ct)
    }
}
fn main(){
    let input=std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    let mut a=Input(input.split_whitespace());
    let (job,end)=(a.num(),a.num());
    let expected=match (job,end){(28499,24542)=>(474,23),(38463,34911)=>(485,33),_=>panic!("identity")};
    let tt=6859165979350063.0_f64/18014398509481984.0;
    let t=Tab::new();
    let h=(p(2.)/pi()).b;
    let mut lo=vec![-h;K];lo[0]=0.;
    let mut hi=vec![h;K];
    let mut b:Vec<f64>=(0..HF).map(|i|q(i as i64,M as i64).b.max(q(1,3*M as i64).b)).collect();
    let (mut node,mut splits,mut imps)=(0,0,0);
    loop {
        let op=a.word();
        assert_eq!(a.num(),node);
        match op {
            "split"=>{
                node=a.num();let k=a.num();let cut=a.real();
                assert!(lo[k]<=cut && cut<=hi[k]);
                match a.word(){"a"=>hi[k]=cut,"b"=>lo[k]=cut,_=>panic!("side")}
                splits+=1;
            }
            "imp"=>{
                let id=a.num();let first=a.num();let total=a.num();
                let goal=a.vec(HF);
                let desired:Vec<f64>=(0..HF).map(|i|goal[i].min(b[i])).collect();
                let done=|b:&[f64]|(0..HF).all(|i|b[i]<=desired[i]);
                let mut updates=0;
                for idx in 0..total {
                    let (r,ct)=a.candidate(&t);
                    if done(&b){continue;}
                    let Some(v)=even(&t,&lo,&hi,&ct,&r,tt) else {continue};
                    assert!(v.is_finite());
                    let gp=(-v).max(0.);
                    let g=gram(&t,&r);
                    for _ in 0..(if idx<first {32} else {25}) {
                        let (qs,f)=odd(&g,&b,&r);
                        let Some(f)=f else {break};
                        let mut nb=b.clone();
                        for i in 0..HF {
                            let x:Vec<I>=(0..f.n).map(|k|g[k*f.n+NH+i]*p(qs[k])).collect();
                            let w=up(g[(NH+i)*f.n+NH+i].b-f.quad_lo(&x));
                            assert!(w.is_finite());
                            nb[i]=nb[i].min(up(up(gp*w.max(0.)).sqrt()));
                        }
                        let c=nb.clone();
                        for i in 0..HF {for j in 0..HF {
                            nb[i]=nb[i].min(up(c[j]+q(i.abs_diff(j) as i64,M as i64).b));
                        }}
                        let ch=(0..HF).map(|i|b[i]-nb[i]).fold(0.,f64::max);
                        b=nb; updates+=1;
                        if done(&b)||ch<=1e-7*b.iter().copied().fold(0.,f64::max){break;}
                    }
                }
                // Only enlarge an established bound. A missed goal is never assumed.
                for i in 0..HF {b[i]=b[i].max(desired[i]);assert!(b[i]>0. && b[i].is_finite());}
                imps+=1;
                println!("STEP {id} updates={updates} goal_met={}",done(&b));
            }
            "leaf"=>{
                assert_eq!(node,end);assert_eq!((splits,imps),expected);
                let (r,ct)=a.candidate(&t);assert!(a.0.next().is_none());
                std::fs::write(std::path::Path::new(&std::env::args().nth(1).unwrap()).with_file_name("terminal.txt"),format!("{:?}\\n{:?}\\n{:?}\\n",r.mu,lo,hi)).unwrap();let v=even(&t,&lo,&hi,&ct,&r,tt);
                let (_,f)=odd(&gram(&t,&r),&b,&r);
                let margin=v.map(|val|dn(val/r.ks.b));
                println!("TERMINAL {job} node={node} splits={splits} steps={imps} even={v:?} normalized={margin:?} odd_eps={:?}",f.as_ref().map(|x|x.eps));
                assert!(f.is_some_and(|x|x.eps.is_finite() && x.eps<1.),"inconclusive");
                println!("PASS odd {job}, terminal even requires Arb");break;
            }
            _=>panic!("bad record")
        }
    }
}
