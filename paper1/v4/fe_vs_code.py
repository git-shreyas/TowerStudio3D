import numpy as np
from scipy.io import loadmat
import os
base=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..') + '/'
for tw,cases in [(2,[(41,'v3/out'),(42,'v3/out'),(43,'v3/out')]),(1,[(1,'out'),(13,'out'),(14,'out')])]:
    A=loadmat('all_t%d_c2_both.mat'%tw); Pa=A['Pc_asce'].ravel(); Pe=loadmat('pc_en_t%d.mat'%tw)['Pc_en'].ravel()
    for c,d in cases:
        try: M=loadmat(base+d+'/case%02d.mat'%c if c<10 else base+d+'/case%d.mat'%c, squeeze_me=True, struct_as_record=False)
        except Exception as e: print('no',c,e); continue
        S=M[[k for k in M if not k.startswith('__')][0]]; N=np.ravel(S.mem.N); orig=np.ravel(S.orig).astype(int)
        # most compressed member per bar at the peak and its code resistance
        comp={}
        for k,(o,n) in enumerate(zip(orig,N)): comp[o]=max(comp.get(o,0),-n)
        ratio={o:comp[o]*1e0/Pa[o-1] for o in comp if Pa[o-1]>0}
        top=sorted(ratio,key=ratio.get,reverse=True)[:3]
        print('tower %d case %d: members above ASCE Pc at FE peak: %d of %d; top N/Pc_asce: %s'%(tw,c,sum(v>1 for v in ratio.values()),len(ratio),
              ', '.join('bar %d %.0f kN %.2f (EN %.2f)'%(o,comp[o]/1e3,ratio[o],comp[o]/Pe[o-1]) for o in top)))
