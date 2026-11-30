import h5py, numpy as np, math
path='/home/claude/mm/mri_sampling/data/zenodo_4600937/ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5'
with h5py.File(path,'r') as f:
    d=f['dataset']['data']; head=d['head'][:]; tr=d['traj'][:]
    hdr = f['dataset']['xml'][0] if 'xml' in f['dataset'] else None
flags=head['flags']; e1=head['idx']['kspace_encode_step_1']; e2=head['idx']['kspace_encode_step_2']
print('traj dims', np.unique(head['trajectory_dimensions']), 'nsamp', np.unique(head['number_of_samples']))
t0 = np.asarray(tr[0]).reshape(-1,3); print('traj[0] first/last rows', t0[0], t0[-1], 'kx range', t0[:,0].min(), t0[:,0].max())
pe=np.array([np.asarray(t).reshape(-1,3)[0,1:] for t in tr])
# check ky,kz constant along readout
var=np.array([np.ptp(np.asarray(t).reshape(-1,3)[:,1:],axis=0).max() for t in tr[:200]]); print('max ptp of ky,kz along readout (first 200):', var.max())
img=flags==0
lines={}
for i in np.flatnonzero(img): lines.setdefault(int(e2[i]),[]).append(i)
print('n lines', len(lines), 'e1 range', e1[img].min(), e1[img].max(), 'e2 range', e2[img].min(), e2[img].max())
# per line: direction from PCA, signed positions
full=0; half=0; seqang=[]; first=[]
for L,idx in sorted(lines.items()):
    P=pe[idx]; 
    u,s,vt=np.linalg.svd(P - 0, full_matrices=False)
    dvec=vt[0]; proj=P@dvec; perp=np.abs(P@np.array([-dvec[1],dvec[0]]))
    if proj.min()< -1e-6 and proj.max()>1e-6: full+=1
    else: half+=1
    if L<3: print('line',L,'n pts',len(idx),'proj range %.3f..%.3f'%(proj.min(),proj.max()),'max perp %.2e'%perp.max(), 'e1 of pts', e1[idx][:5], '...')
    first.append((min(idx), L, math.atan2(dvec[1],dvec[0])))
print('full diameters:', full, ' half-lines:', half)
first.sort()
ang=np.array([a for _,_,a in first]) % np.pi
inc=np.degrees(np.mod(np.diff(ang), np.pi))
print('increments mod 180 (first 10):', np.round(inc[:10],3), 'unique', np.unique(np.round(inc,2)))
# temporal interleaving: order of acquisitions by line
order_e2 = e2[img][:300]; print('first 40 e2 in acquisition order:', order_e2[:40])
print('first 40 e1 in acquisition order:', e1[img][:40])
# Does acquisition order go line by line (all points of a line consecutively) or interleave?
