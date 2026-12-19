import numpy as np
from scipy import sparse as sp
E=2200.
def stiffness(S,T,vol,fr):
    n=len(S);x,y,z=S.T
    pts=S[T];center=pts.mean(1);J=pts[:,1:]-pts[:,:1];G=np.linalg.inv(J);G=np.concatenate([-G.sum(2,keepdims=True),G],axis=2)
    B=np.zeros((len(T),6,12))
    for j in range(3):B[:,j,j::3]=G[:,j,:]
    for j,(k,l) in enumerate([(0,1),(1,2),(0,2)]):
        B[:,j+3,k::3]=G[:,l,:];B[:,j+3,l::3]=G[:,k,:]
    nu=.35;mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
    D=np.diag([2*mu]*3+[mu]*3);D[:3,:3]+=lam
    DB=D@B
    row=T[:,:,None]*3+np.arange(3)
    ids=row.reshape(-1,12);data=(B.transpose(0,2,1)@DB)*(vol*fr)[:,None,None]
    K=sp.coo_matrix((data.ravel(),(np.repeat(ids,12,axis=1).ravel(),np.tile(ids,(1,12)).ravel())),shape=(3*n,3*n)).tocsc()
    del B,data,G
    return K,DB,ids
