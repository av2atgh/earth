import sys,json; sys.path.insert(0,'/Users/avazquez/av2atg/earth/scripts')
import h5py,numpy as np, etas, tsunami as TS, forecast_year as Y, forecast as F
with h5py.File(TS.RELIEF) as f: print(dict(f['z'].attrs)); print('raw min max',np.array(f['z']).min(),np.array(f['z']).max(), f['z'].dtype)
old=TS.relief
f27=np.load(etas.ROOT/'forecasts/year-2027/cells_without_core.npz'); f5=2.0**f27['log2_mw577'].astype(float).ravel(); arch=2.0**f27['log2_tsunami1m'].astype(float).ravel(); rc=Y.region(F.GLA,F.GLO); R=[]
for s in (1.,.5):
    TS.relief=lambda s=s:(old()[0]*s,old()[1]); z,l=TS.relief(); C,V,hit,H,_,_=TS.load(); ok=(C[:,0]>=etas.T0)&(C[:,0]<etas.T2)&(C[:,3]<=70)&(C[:,4]>=5.7667); C,V,H=C[ok],V[ok],H[ok]; X=TS.design(C,V,TS.around(z,l,C[:,1],C[:,2])[0],TS.to_sea(z,l,C[:,1],C[:,2])); b,se=TS.logit(X,(H>=1)*1.); p=TS.sig(X@b); print('scale',s,'coef',np.round(b,2),'loglik',round(TS.ll(p,(H>=1)*1.),2))
    P,_=Y.tsunami_cells(); t=f5*P; R.append((p,t)); print(' tsunamis from quakes 2027',round(t.sum(),3),'archived',round(arch.sum(),3)); print(' ',[round(float(1-np.exp(-t[rc==i].sum())),3) for i in range(14)])
print('max change of chance per past quake',np.abs(R[0][0]-R[1][0]).max(),'cells: sum |diff|/total',np.abs(R[0][1]-R[1][1]).sum()/R[0][1].sum())
