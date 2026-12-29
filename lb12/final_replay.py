import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import full_replay_p as p
original_load=p.r.load_tree
def reference_load(source, **kwargs):
    return original_load(source,use_ldl=False,fast_gram=False)
p.r.load_tree=reference_load
if __name__=='__main__':
    raise SystemExit(p.main())
