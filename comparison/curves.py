from figures import *
navy='#184675';teal='#007E78';clay='#BE5728';gray='#647284'
def clean(a,title,ylabel):
 a.set_title(title,loc='left',pad=7);a.set_ylabel(ylabel,fontsize=9)
 a.grid(axis='y',color='#e0e7ed',lw=.65);a.set_axisbelow(True);a.tick_params(length=2)
def legend(a):a.legend(frameon=False,fontsize=7.6,handlelength=1.35,ncol=3,loc='upper center',bbox_to_anchor=(.5,1.01),columnspacing=1.2)
def ver(a,seq,title,ylab):
 clean(a,title,ylab)
 x=np.arange(1,16)
 for i,(j,name) in enumerate(seq):
  val=[float(q[j]) if type(j)==int else j(q) for q in R];y=np.array(val)
  a.plot(x,y,lw=1.35,c=[navy,clay,teal][i],marker=['o','s','^'][i],ms=3,label=name)
 a.set_xticks(x,labels=['%02d'%i for i in x]);a.set_xlim(.55,15.45);a.tick_params(axis='x',labelsize=6.8)
 a.axvspan(13.55,15.45,color='#e2f3f0',zorder=-2)
 a.set_ylim(0,a.get_ylim()[1]*(1.32 if len(seq)>1 else 1.12))
 if len(seq)>1:legend(a)
def basic():
 fig,ax=axes(5.85,6.55,3,1);fig.subplots_adjust(hspace=.57)
 ver(ax[0],[(6,'Installed'),(lambda q:q[4] if q[1] not in ('M5','M6') else np.nan,'Plate total')],'(a)  PLA use','Mass (g)')
 ver(ax[1],[(lambda q:q[5]/3600 if q[1] not in ('M5','M6') else np.nan,'Run time')],'(b)  Sliced machine time','Time (h)')
 ver(ax[2],[(lambda q:q[4]*.02 if q[1] not in ('M5','M6') else np.nan,'Material'),(lambda q:q[4]*.02+q[5]/3600 if q[1] not in ('M5','M6')else np.nan,'Material + machine')],'(c)  Illustrative direct cost','Cost (USD)')
 ax[2].set_xlabel('Configuration ID');save(fig,'cost')
 fig,ax=axes(7.05,6.65,4,1);fig.subplots_adjust(hspace=.7)
 ver(ax[0],[(7,'Empty'),(8,'750 g'),(9,'1 kg')],'(a)  Combined lower normal reaction','Reaction (N)')
 ver(ax[1],[(11,'Initial'),(12,'96 h')],'(b)  Load-induced displacement at 1 kg','Drop (mm)')
 ver(ax[2],[(15,'Peak von Mises'),(17,'Arm P99.5'),(21,'Cyclic top 10 mm³')],'(c)  Static and cyclic stress indicators at 1 kg','Stress (MPa)')
 ver(ax[3],[(25,'Mass efficiency')],'(d)  Initial secant stiffness per gram installed','N mm⁻¹ g⁻¹')
 ax[3].set_xlabel('Configuration ID');save(fig,'mech')
def dur():
 fig,aa=axes(5.65,6.6,2,2);fig.subplots_adjust(wspace=.35,hspace=.58)
 a,b,c,e=aa.ravel()
 clean(a,'(a)  Empty assembly','Reaction (N)');clean(b,'(b)  Sustained 1 kg','Net drop (mm)')
 clean(c,'(c)  Repeated 1 kg load','End-of-hold force (N)');clean(e,'(d)  750 g release','Peak force (N)')
 for v,col,marker in [(7,gray,'^'),(8,'#8970aa','v'),(13,navy,'o'),(14,clay,'s')]:
  h=np.array(d['history'][v]);key=R[v][1];x=h[:,0]
  for ax,y in [(a,h[:,1]),(b,h[:,5])]:
   ax.plot(x,y,color=col,label=key);ax.set_xscale('symlog',linthresh=.15);ax.set_xticks([0,.25,1,4,24,96],labels=['0','0.25','1','4','24','96']);ax.set_xlabel('Time (h)');ax.set_xlim(0,120)
  points=np.array([q[4:9]for q in d['cycle'] if q[0]==R[v][0]and q[3]==1])
  c.plot(points[:,0],points[:,2],color=col,marker=marker,markevery=3,ms=3.1);c.set_xscale('log');c.set_xlabel('Cycle number')
  pp=np.array([q[4:6]for q in d['drop']if q[0]==R[v][0]and q[3]==.75]);e.plot(pp[:,0],pp[:,1],color=col,marker=marker,ms=3);e.set_xlabel('Release height (mm)')
 fig.legend(*a.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,1.0),frameon=False,ncol=4)
 save(fig,'dur')
 fig,axs=axes(2.6,6.7,1,2);fig.subplots_adjust(wspace=.36)
 for k,(a,col,mark)in enumerate(zip(axs,[navy,clay],['o','s'])):
  clean(a,['(a)  Net displacement','(b)  Loaded reaction'][k],['S6 minus G0 (mm)','S6 minus G0 (N)'][k])
  x=[2.5,1.95,1.6]
  def dl(j):return [next(q[j]for q in d['grid']if q[1]=='S6'and q[3]==i)-next(q[j]for q in d['grid']if q[1]=='G0'and q[3]==i)for i in x]
  a.axhline(0,c='#788892',lw=.7);a.plot(x,dl([7,6][k]),marker='o',c=navy,label='Initial')
  if k==0:a.plot(x,dl(8),marker='s',c=clay,label='96 h');a.legend(loc='center left',frameon=False,fontsize=8)
  a.set_xticks(x);a.set_xlim(2.66,1.44);a.set_xlabel('Nominal base size (mm)')
 save(fig,'gridcheck')
def overview():
 fig,ax=axes(2.3,6.7,1,3);fig.subplots_adjust(left=0,bottom=.01,top=.91,right=.995,wspace=.02)
 for a,v,t in zip(ax,[0,13,14],['(a)  Cup 01','(b)  Dual B4','(c)  M7 S6']):
  a.imshow(art(v,0));a.set_title(t);a.axis('off')
 save(fig,'overview')
if __name__=='__main__':basic();dur();overview()

