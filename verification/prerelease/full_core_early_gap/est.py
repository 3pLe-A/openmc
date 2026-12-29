import re,glob,os,numpy as np,h5py
F=os.path.expandvars('$OPENMC_TD_ROOT/prerelease/full_core_feedback')
for f in sorted(glob.glob(F+'/tr/off_fd*/out.txt'))+[F+'/tr/space_comsol_s201/out.txt']:
    x=re.findall(r'step\s+(\d+)\s.*?\((\d+) src,\s+([\d.]+) s\)',open(f).read(),re.S); a=np.array([(int(i),float(s)) for i,_,s in x]); n=a[:,0].max(); print(f.split('/')[-2],'s/replica: steps1-12',sum(a[a[:,0]<=12,1])/ (len(a)/n),' all',a[:,1].sum()/(len(a)/n))
e={n:dict(np.load(f'{F}/eig/{n}/result.npz')) for n in('k0','k1','k1b','T1','ic')}
fu=e['k0']['fuelled']; p=lambda n:e[n]['P']/e[n]['P'].sum(); npn=e['k0']['npins']
import sys; sys.path.insert(0,F); import core
pc=h5py.File(F+'/eig/ic/initial_condition.h5')['precursors'][:]; h=7.5*core.PITCH
ix=((pc['x']+h)/core.PITCH).astype(int); iy=((pc['y']+h)/core.PITCH).astype(int); iz=((pc['z']-core.Z0)/(core.Z1-core.Z0)*8).astype(int).clip(0,7)
b=np.bincount(iz*225+iy*15+ix,weights=pc['wgt'],minlength=1800)[fu]; b/=b.sum()
adj=p('k1')/npn   # self-adjoint guess: importance ~ rods-out fission density
g=lambda s:(adj*s).sum()/(adj*p('k1')).sum()
sym=np.zeros(1800); sym[fu]=p('k0'); s=sym.reshape(8,15,15); s=(s+s[:,::-1]+s[:,:,::-1]+s[:,::-1,::-1])/4; s=s.ravel()[fu]
print('importance of the initial source relative to the rods-out shape (self-adjoint guess): IC bank',g(b),' long k0',g(p('k0')),' k0 folded symmetric',g(s))
for n in e:
    a=np.zeros(1800); a[fu]=p(n); a=a.reshape(8,15,15).sum(0); print(n,'lower half',a[:7].sum(),'left half',a[:,:7].sum(), 'upper half',a[8:].sum())
T=np.zeros(1800); T[fu]=np.load(F+'/T0.npy'); T=T.reshape(8,15,15); m=T>0; print('T0 mean lower/upper', T[:,:7][m[:,:7]].mean(), T[:,8:][m[:,8:]].mean())
import openmc
for n in('k0','k1','k1b','ic'):
    f=sorted(glob.glob(f'{F}/eig/{n}/statepoint*.h5'))[-1]; k=openmc.StatePoint(f).k_generation; q=k[40 if n!='ic' else 30:]; q=q[:len(q)//8*8].reshape(8,-1); print(n,'k by eighth',np.round(q.mean(1),5),'+-',np.round(q.std(1)/q.shape[1]**.5,5))
