"""The numbers in the filenames are the figure numbers in paper.tex."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
navy,teal,rust,gold='#143656','#00867c','#be492c','#d99a27'
colors=[navy,rust,teal]
plt.rcParams.update({'font.size':9,'axes.spines.right':False,'axes.spines.top':False,
 'axes.edgecolor':'#73818c','axes.linewidth':.6,'xtick.major.size':3,'ytick.major.size':3,
 'legend.frameon':False,'legend.fontsize':8,'pdf.fonttype':42,'lines.linewidth':1.45})
def axes(x,y):
    fig,ax=plt.subplots(figsize=(3.65,2.18),layout='constrained')
    ax.set(xlabel=x,ylabel=y)
    ax.set_axisbelow(True);ax.grid(axis='y',alpha=.24)
    return ax
def save(i):
    plt.savefig('figures/%02d.pdf'%i,dpi=240,metadata={'CreationDate':None,'ModDate':None})
    plt.close()

def drift_panel():
    # Maximal drift with the linear compensator, grouped by particle count.
    # Two terminal zeros allow all possible changes of the rightmost rank.
    # Scale by 64**11 to keep every rank weight integral.
    scale=64**11
    def potential(x):
        return sum(1 << (j+6*(11-i)) for i,j in
                   enumerate(k for k,b in enumerate(x,1) if b))
    top=[None]*12
    for mask in range(1,4096):
        x=[(mask>>i)&1 for i in range(12)]+[0,0]
        base=potential(x)
        value=base
        for i in range(12):
            j=i+1+(x[i]==x[i+1])
            if x[i]!=x[j]:
                x[i],x[j]=x[j],x[i]
                value+=10*(potential(x)-base)
                x[i],x[j]=x[j],x[i]
        rank=sum(x)-1
        if top[rank] is None or value>top[rank]:
            top[rank]=value
    assert max(top)*2147483648==5728864401*(10*scale)
    top=[value/(10*scale) for value in top]
    ax=axes('particle count  $n$',r'maximum of $\mathcal{L}P+P/10$')
    ax.axhline(10,ls='--',c=rust,label='uniform bound')
    ax.bar(range(1,13),top,color=navy)
    ax.set(xticks=range(1,13),ylim=(0,11));ax.legend(loc='center')
    save(8)

def draw(read,sizes):
    L=sizes[-1]; t=np.arange(61)/40
    a,d,alt,island=(read(L,k) for k in [0,2,3,4])
    cmap=LinearSegmentedColormap.from_list('dep',[navy,'#3686a5','#f9f4db','#dd843f','#8f302a'])
    ax=axes('position  $x$','Euler time  $t$')
    ax.grid(False)
    vals=d[:,:,:2*L].reshape(-1,len(t),80,16).mean((0,3))
    im=ax.imshow(vals,aspect='auto',origin='lower',extent=(0,2,-.0125,1.5125),cmap=cmap,
                 interpolation='nearest',vmin=0,vmax=.8)
    ax.figure.colorbar(im,ax=ax,label='density',ticks=[0,.2,.4,.6,.8])
    m=64/75
    ax.plot([0,.75*m,.75*m+.4375*(1.5-m)],[0,m,1.5],'k--',lw=1.2)
    ax.plot([.8,.75*m],[0,m],'k--',lw=1.2)
    save(1)
    ax=axes('position  $x$','density')
    for z,co,mk in [(0,teal,'o'),(60,rust,'x')]:
        bins=island[:,z,:2*L].reshape(len(island),40,-1).mean((0,2))
        ax.scatter((np.arange(40)+.5)/20,bins,s=14,c=co,marker=mk,label=f'$t={t[z]:g}$')
    ax.stairs([.5,0],[0,1,2],baseline=None,color='k',ls='--',lw=1,label='limit')
    ax.set(xlim=(0,2),ylim=(-.04,.62));ax.legend(loc='center right')
    save(2)
    ax=axes('word','frequency')
    def words(v):return 4*v[...,:-2]+2*v[...,1:-1]+v[...,2:]
    def freq(v):return np.bincount(v.ravel(),minlength=8)/v.size
    w=words(a[:,40])
    for i,(lo,hi,r) in enumerate([(0,L//2,.5),(L,2*L,.25)]):
        p=np.arange(8)+(i-.5)*.38
        ax.bar(p,freq(w[:,lo:hi]),width=.36,color=colors[i],alpha=.88,label=['behind','ahead'][i])
        ax.scatter(p,[r**s.bit_count()*(1-r)**(3-s.bit_count()) for s in range(8)],marker='_',s=58,color='black')
    ax.set_xticks(range(8),[f'{i:03b}' for i in range(8)],fontsize=8)
    ax.legend();save(3)
    ax=axes('Euler time  $t$','frequency of 11')
    avg=(alt[:,:,:L]*alt[:,:,1:L+1]).mean(2)
    ax.fill_between(t,*np.quantile(avg,[.1,.9],axis=0),color=teal,alpha=.2)
    ax.plot(t,avg.mean(0),color=navy,label='alternating start')
    ax.axhline(.25,color=rust,ls='--',label='positive-time limit')
    ax.set(xlim=(-.02,1.5),ylim=(-.015,.32));ax.legend(loc='center right')
    save(4)
    ax=axes('Euler time  $t$','mean signed rate')
    w=words(a)
    two=(w==6).astype(int)-(w==1)
    j=a[:,:,1:L]-a[:,:,2:L+1]+two[:,:,:L-1]+two[:,:,1:L]
    avg=j.mean(2)
    ax.plot(t,avg.mean(0),color=teal,label='paths')
    ax.plot(t,-.1875*np.maximum(0,1-.75*t),'k--',lw=1.1,label='entropy solution')
    ax.legend(loc='upper left');ax.set(xlim=(0,1.5),ylim=(-.219,.04));save(5)
    series=[]
    for n in sizes:
        v=read(n)[:,40]
        x=np.arange(1,2*n+1)/n
        height=np.abs(np.cumsum(v[:,:2*n],1)/n-np.minimum(x*.5,x*.25+.1875)).max(1)
        tv=np.array([abs(freq(z)-.125).sum()/2 for z in words(v)[:,:n//2]])
        series.append([height,tv])
    for i,label in enumerate(['maximum mass error','total variation']):
        ax=axes('scale  $L$',label)
        vals=np.array(series)[:,i,:]
        for l,row in enumerate(vals):
            ax.scatter(l+np.linspace(-.13,.13,len(row)),row,s=7,color=teal,alpha=.45,edgecolors='none')
        ax.plot(vals.mean(1),'-o',ms=4,color=navy,label='mean')
        ax.set_xticks(range(4),sizes);ax.set_ylim(bottom=0);ax.legend();save(6+i)
    drift_panel()
    ax=axes('scale  $L$',r'threshold in Euler units')
    n=np.arange(1,65)
    # X=1, first 2L particles and holes for two deterministic starts.
    for M,label,c in [(4*n,'alternating',navy),(4*n*n,'squares',rust)]:
        ax.plot(n,20*M/n+25,label=label,c=c)
    ax.set_yscale('log');ax.set(xlim=(1,64),ylim=(80,7000))
    ax.legend(loc='center right');save(9)
    pos=np.load('data/one.npy')
    ax=axes('inverse mesh  $L$','tested field')
    levels=2**np.arange(2,12)
    def f(x):
        y=(x-.25)*(.75-x)
        return np.exp(1-.0625/np.maximum(y,1e-6))
    means=[];upper=[];lower=[]
    for n in levels:
        scale=n**(-.25)*np.log(n)**(-.125)
        offset=-.5*f(np.arange(1,n+1)/n).sum()
        lower.append(scale*offset);upper.append(scale*(offset+1))
        means.append(scale*(offset+f(pos/n).mean()))
    ax.fill_between(levels,lower,upper,color=gold,alpha=.4,label='sector bounds')
    ax.plot(levels,means,'o-',color=navy,ms=3,label='sample mean')
    ax.set_xscale('log',base=2);ax.set_xticks(levels[::2],levels[::2]);ax.legend(loc='lower left')
    detail=ax.inset_axes([.155,.39,.39,.31])
    detail.fill_between(levels[:4],lower[:4],upper[:4],color=gold,alpha=.6)
    detail.plot(levels[:4],means[:4],'o-',color=navy,ms=2,lw=1)
    detail.set_xticks([4,16,32]);detail.tick_params(labelsize=7,pad=1)
    detail.set_yticks([-1,0])
    save(10)
    print('mean errors in Figs. 6 and 7 (rows by L):',np.array(series).mean(2))
