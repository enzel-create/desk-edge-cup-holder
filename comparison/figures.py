from grid import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numba
from PIL import Image
from functools import lru_cache
import scipy.ndimage as ndi
P=Path('fig');P.mkdir(exist_ok=True)
d=json.load(open('data.json'));R=d['rows']
cmap=LinearSegmentedColormap.from_list('vm',['#132d61','#16689e','#15999c','#70c99e','#f6e772','#ef9036','#c8423b','#740f37'])
palette=cmap(np.linspace(0,1,256))[:,:3]*255
@numba.njit(cache=True)
def draw(b,z,pts,T,cl):
 for k in range(len(T)):
  i,j,l=T[k]
  a,d,q=pts[i];u,v,r=pts[j];c,f,s=pts[l]
  dx=u-a;dy=v-d;ex=c-a;ey=f-d;det=dx*ey-dy*ex
  if abs(det)<1e-7:continue
  for y in range(max(int(np.floor(min(d,v,f))),0),min(int(np.ceil(max(d,v,f)))+1,b.shape[0])):
   for x in range(max(int(np.floor(min(a,u,c))),0),min(int(np.ceil(max(a,u,c)))+1,b.shape[1])):
    h=((x-a)*ey-(y-d)*ex)/det;g=((y-d)*dx-(x-a)*dy)/det
    if h< -1.e-6 or g< -1.e-6 or h+g>1.000001:continue
    t=h*r+g*s+(1-h-g)*q
    if t>z[y,x]:
     z[y,x]=t
     for idx in range(3):b[y,x,idx]=cl[k,idx]
@lru_cache(None)
def extra(a0,part):
 from pathlib import Path
 saved=np.load(f'accessory{a0}_{part}.npz');return saved['p'],saved['t']
def art(v,mode):
 side=mode==2
 camera=np.array([1.,0.,0.]) if side else np.array([1.,-.78,.65])
 camera/=np.linalg.norm(camera);horiz=np.cross([0,0,1.],camera);horiz/=np.linalg.norm(horiz);vert=np.cross(horiz,camera)
 basis=np.column_stack([horiz,vert,camera]);width,ht=1280,1056
 img=np.ones((ht,width,3),np.uint8)*255;depth=np.full((ht,width),-500.)
 def add(S,T,u,col,dx):
  p=(S+[dx,18.,39.])@basis
  p[:,:2]=p[:,:2]*(7.5 if side else 6.32)+[width/2,ht/2]
  if mode:
   cl=palette[np.rint(np.sqrt(np.clip(u/6.,0,1))*255).astype(int)]
  else:
   a,b,c=p[T].transpose(1,0,2);a[:,2]*=6.32;b[:,2]*=6.32;c[:,2]*=6.32
   norm=np.cross(b-a,c-a);norm/=np.linalg.norm(norm,axis=1)[:,None].clip(1e-10)
   norm*=np.sign(norm[:,2,None])
   lt=norm@np.array([-.43,-.77,.46])
   shade=.56+.35*lt+.12*norm[:,2]+.21*np.maximum(0,norm@[-.25,-.42,.871])**28
   cl=np.clip(np.array(col)[None,:]*shade[:,None]+[4,10,15],0,255)
  draw(img,depth,p,T,cl)
 cx=spec(v)[0]
 for j in range(len(collect(v))):
  if side and j!=1:continue
  q=np.load('v%d_%d.npz'%(v,j))
  add(q['S'],q['T'],q['vm'],[195,207,218] if j<2 else [130,192,188],[-cx,cx,0,0][j])
 if mode==0:
  for tag in ('pin','stop'):
   S,T=extra(min(v,2),tag)
   for x in (-cx,cx):add(S,T,0,[235,155,67],x)
  shadow=np.zeros_like(depth);ok=depth>-450
  for dy,dx in [(1,0),(-1,0),(0,-1),(0,1)]:
   for n in (4,12,28):
    diff=np.roll(depth,[dy*n,dx*n],(0,1))-depth
    shadow+=np.clip((diff-n*.15)/5,0,1)*np.exp(-np.maximum(diff,0)/35)
  img[ok]=(img[ok]*(1-np.clip(shadow[ok,None]*.082,0,.48))).astype('uint8')
 return img
def axes(h=7,w=6.55,nr=1,nc=1):
 mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#97aaba','axes.labelcolor':'#273e4d','axes.titlecolor':'#122f41','xtick.color':'#425767','ytick.color':'#425767','axes.titlesize':10,'axes.titleweight':'bold','xtick.labelsize':8,'ytick.labelsize':8,'lines.linewidth':1.55})
 return plt.subplots(nr,nc,figsize=(w,h),dpi=150)
def save(fig,name):
 fig.savefig(P/(name+'.png'),dpi=600,bbox_inches='tight',pad_inches=.045)
 fig.savefig(P/(name+'.pdf'),dpi=340,bbox_inches='tight',pad_inches=.045)
 plt.close(fig);a=Image.open(P/(name+'.png'));a.thumbnail((750,880));a.save(name+'.png')
def atlas(k):
 fig,ax=axes(7.35,6.7,5,3);fig.subplots_adjust(left=.093,bottom=.056,top=.962,right=.99,wspace=.02,hspace=.036)
 for i in range(5):
  v=k*5+i
  for j in range(3):
   a=ax[i,j];a.imshow(art(v,j));a.axis('off')
   if i==0:a.set_title(['Geometry','Assembly stress','Right arm stress'][j],fontsize=9,pad=2)
  a=ax[i,0];a.text(-.005,.55,R[v][0],ha='right',va='center',weight='bold',transform=a.transAxes,color='#16384c')
  a.text(-.005,.39,R[v][1],ha='right',va='center',transform=a.transAxes,fontsize=8,color='#39687a')
  if i<4:fig.add_artist(plt.Line2D([.012,.98],[ax[i,0].get_position().y0-.003]*2,color='#d9e3e7',lw=.55))
 cax=fig.add_axes([.406,.032,.537,.016]);c=fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.PowerNorm(.5,0,6),cmap=cmap),cax=cax,orientation='horizontal')
 c.set_ticks([0,.25,1,2,3,4,5,6],labels=['0','0.25','1','2','3','4','5','≥6']);c.outline.set_visible(False);c.ax.tick_params(length=2,pad=1)
 fig.text(.04,.035,'von Mises stress (MPa)   ·   1 kg',fontsize=9,color='#182e40')
 save(fig,'atlas'+str(k))
if __name__=='__main__':
 for i in range(3):atlas(i)

