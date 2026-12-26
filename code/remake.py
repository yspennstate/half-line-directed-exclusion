"""Run from any directory. Use --plot to redraw from the archived files."""
import os, sys, subprocess, tempfile, resource
from pathlib import Path
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
cache=tempfile.TemporaryDirectory(prefix='dep-')
os.environ['MPLCONFIGDIR']=os.environ['XDG_CACHE_HOME']=cache.name
import numpy as np
root=Path(__file__).resolve().parents[1]
os.chdir(root)
for folder in ('figures','data'): Path(folder).mkdir(exist_ok=True)
sizes=[80,160,320,640]
R=40
def file(L,k): return f'data/dep-{L}-{k}.npz'
def generate():
    with tempfile.TemporaryDirectory() as tmp:
        exe=tmp+'/dep'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','code/paths.cpp','-o',exe],check=True)
        for L,k in [(n,0) for n in sizes]+[(640,2),(640,3),(640,4)]:
            seed=12262026+10*L+k
            print(f'L={L}, kind={k}, seed={seed}, paths={R}',flush=True)
            raw=subprocess.check_output([exe,str(L),str(k),str(R),str(seed)])
            a=np.frombuffer(raw,np.uint8).reshape(R,61,2*L+4)
            assert a.max()<=1
            np.savez_compressed(file(L,k),bits=np.packbits(a,axis=-1),L=L,kind=k,seed=seed)
    # Independent exact samples from stationary weights. Conditional on x>=2 the tail is geometric.
    rng=np.random.default_rng(77721)
    q=2**.5-1
    prob=(1+q)/(1+q+1/(1-q))
    x=np.where(rng.random(100000)<prob,1,1+rng.geometric(1-q,100000))
    np.save('data/one.npy',x)
def read(L,k=0):
    with np.load(file(L,k)) as f:
        return np.unpackbits(f['bits'],axis=-1,count=2*L+4).astype(np.int8)
if __name__=='__main__':
    if '--plot' not in sys.argv: generate()
    if '--generate' not in sys.argv:
        from plots import draw
        draw(read,sizes)
    for who in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN):
        print('High-water RSS (bytes on macOS, KiB on Linux)',resource.getrusage(who).ru_maxrss)
