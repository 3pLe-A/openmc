import glob, h5py, numpy as np
def blk(x):
    out=[]
    for b in (1,2,5,10,20,50,100):
        n=len(x)//b; y=x[:n*b].reshape(n,b).mean(1); out.append((b, round(1e5*y.std(ddof=1)/n**.5,2)))
    return out
for d in ['static_3d_k0','static_diag_3d_k0b','static_3d_ic','static_3d_prompt','static_3d_alpha','static_3d_rod_1_6','static_3d_rod_1_3','static_diag_3d_rod_1_12','static_diag_3d_rod_1_4']:
    for f in sorted(glob.glob(d+'/statepoint.*.h5'))[-1:]:
        h=h5py.File(f); k=h['k_generation'][()]; ni=int(h['n_inactive'][()]); a=k[ni:]; g=int(h['generations_per_batch'][()]) if 'generations_per_batch' in h else 1
        r=[np.corrcoef(a[:-l],a[l:])[0,1].round(3) for l in (1,2,3,5,10,20)]
        print(d,f.split('/')[-1],'np',h['n_particles'][()],'inact',ni,'act',len(a),'seed',h['seed'][()],'k_comb',h['k_combined'][()],'mean_gen',a.mean().round(6),'gen/batch',g)
        print('   block se pcm(k)',blk(a)); print('   autocorr',r); print('   quarters',[round(q.mean(),6) for q in np.array_split(a,4)],'first100',a[:100].mean().round(6))
