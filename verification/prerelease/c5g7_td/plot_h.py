import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
R=json.load(open('results_H.json')); S=json.load(open('results_rerun_series.json'))
fig,ax=plt.subplots(2,3,figsize=(13,6.8),dpi=130)
P=[('null','No change (2D)',R['null'],'F','err'),('TD0-1','TD0-1: rod steps (2D)',R['TD0-1'],'F','err'),('TD1-1','TD1-1: rod ramp (2D)',R['TD1-1'],'F','err'),('TD2-1','TD2-1: rod ramp (2D)',R['TD2-1'],'F','err'),('TD3-4','TD3-4: moderator density (2D)',R['TD3-4'],'F','err'),('TD4-1','TD4-1: rod bank, second run (3D)',S,'TD4-1','TD4-1_err')]
for a,(c,t,d,f,e) in zip(ax.flat,P):
    x,m,s=(np.array(d[k]) for k in('t',f,e)); a.fill_between(x,m-2*s,m+2*s,color='#257de0',alpha=.25,lw=0); a.plot(x,m,color='#257de0',lw=2,label='OpenMC dynamic (band: 2 standard errors)'); a.plot(x,d['pk'],'--',color='#f47230',lw=1.5,label='point kinetics from static OpenMC runs')
    a.set_title(t,loc='left',fontsize=10,color='#191919'); a.grid(axis='y',color='#efefef'); a.set_axisbelow(True); a.tick_params(colors='#666666'); [a.spines[k].set_visible(False) for k in('top','right')]
    if c=='null': a.set_ylim(.8,1.2)
for a in ax[1]: a.set_xlabel('time (s)',color='#666666')
for a in ax[:,0]: a.set_ylabel('fission rate / initial',color='#666666')
h,l=ax[0,0].get_legend_handles_labels(); fig.legend(h,l,loc='upper center',ncols=2,frameon=False); fig.tight_layout(rect=(0,0,1,.95)); fig.savefig('H_c5g7_td.png',metadata={'Software':None})
