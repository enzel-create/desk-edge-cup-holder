from cases import *
import csv
def calc(v,h,scale,frac,n):
 a=Set(v,h)
 tau,w=a.params;a.params=(tau,w*scale)
 for ix in a.ix[:2]:
  top=ix[a.above[ix]];low=ix[a.below[ix]]
  off=max(0.,-a.delta[top].min()-a.delta[low].min())
  a.delta[low]+=off*(1-frac)
 T=np.unique(np.r_[0,np.geomspace(.02,345600,n),3600*np.array([.25,.5,1,2,4,8,12,24,48,72,96])])
 cases=[]
 for m in (0.,1.):
  a.reset();rows=[]
  for t in T:rows.append(a.step(m,dt=t-a.tm))
  cases.append(np.array(rows))
 return T/3600,cases[1][:,3]-cases[0][:,3],cases[0][:,2],cases[1][:,2]
if __name__=='__main__':
 with open('tables/perturb.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow('size_mm time_grid creep_factor fit_fraction G0_initial_mm S6_initial_mm G0_96h_mm S6_96h_mm G0_loaded96_N S6_loaded96_N first_cross_h'.split())
  for h,s,g,n in [(h,1,1,120)for h in [2.5,1.95,1.6]]+[(1.95,s,1,120)for s in [.25,.5,1.5]]+[(1.95,1,g,120)for g in [0,.5,.75,1.25]]+[(1.95,1,1,480)]:
   t,x,_,a=calc(13,h,s,g,n);_,y,_,b=calc(14,h,s,g,n)
   d=y-x;ii=np.where(d[1:]*d[:-1]<0)[0]
   cross=None
   if len(ii):
    j=ii[0];cross=t[j]-d[j]*(t[j+1]-t[j])/(d[j+1]-d[j])
   row=[h,n,s,g,x[0],y[0],x[-1],y[-1],a[-1],b[-1],cross]
   w.writerow(row);print(*['%.5g'%v if v!=None else '-' for v in row],flush=True)

