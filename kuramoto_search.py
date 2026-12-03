"""Finite integer search on reflection-symmetric seven-cluster Kuramoto graphs."""
import argparse
import numpy as np
from pathlib import Path

REFERENCE = 2760 / 3987


def templates(floor, offset, larger=False):
    for m in range(20, 530):
        for w in range(int((1.61 if larger else 1.63)*m), min(int(1.663*m)+1,4000-6*m)+1):
            for dm in range(1 if larger else 5):
                for dp in range(1 if larger else 5):
                    wm,wp=w-dm,w-dp
                    for d in range(1, min(55,m//7) if larger else 12):
                        degree=min(2*m-1+2*wm-d,2*m-1+2*wp+d+offset,2*m-1+wm+wp+offset)
                        if degree/(6*m+w-1)<floor:
                            continue
                        # i,j count missing edges on the almost complete A-B pairs.
                        for j in range(int(.85*d)+3):
                            for i in range(4):
                                x,z=m-i,m-j
                                t,y=wm-d-x,wp+d+offset-z
                                ratio=(x+y-z-t)/d
                                if .4<ratio<3.2:
                                    yield m,w,wm,wp,x,t,y,z,d,degree


def residual_jac(v,params):
    a,h,k=v.T
    m,w,wm,wp,x,t,y,z,d,deg=params.T
    am,ap=a-h,a+h
    def cm(x):return -2*np.sin(x/2)**2
    c1,c2,c3,c4=map(cm,(am+k,am-k,ap+k,ap-k))
    s1,s2,s3,s4=map(np.sin,(am+k,am-k,ap+k,ap-k))
    f1=m*np.sin(2*h)+(x+t-wm)+x*c1+t*c2-wm*cm(am)
    f2=-m*np.sin(2*h)+(y+z-wp)+y*c3+z*c4-wp*cm(ap)
    f3=m*np.sin(2*k)-(x+y-z-t)-x*c1-y*c3+z*c4+t*c2
    aa=-x*s1-t*s2+wm*np.sin(am)
    ab=-y*s3-z*s4+wp*np.sin(ap)
    ba=x*s1+y*s3-z*s4-t*s2
    bh=-x*s1+y*s3-z*s4+t*s2
    j=np.stack([aa,2*m*np.cos(2*h)-aa,-x*s1+t*s2,
                ab,ab-2*m*np.cos(2*h),-y*s3+z*s4,
                ba,bh,2*m*np.cos(2*k)+x*s1+y*s3+z*s4+t*s2],axis=-1)
    return np.array([f1,f2,f3]).T,j.reshape((-1,3,3))


def equilibrium(params):
    m,w,wm,wp,x,t,y,z,d,deg=params.T
    v=np.array([np.zeros(len(m)), d/(2*m), (x+y-z-t)/(2*m)]).T
    for _ in range(9):
        residual,jac=residual_jac(v,params)
        good=abs(np.linalg.det(jac))>1e-17
        v[good]-=np.linalg.solve(jac[good],residual[good,:,None])[:,:,0]
    return v


def template_hessian(params,v):
    m,w,wm,wp,x,t,y,z,d,deg=params.T
    a,h,k=v.T
    # Angles A-, A+, B-, B+, C-, C+, W. W is grounded for the six-dimensional test.
    angle=np.array([a-h,a+h,np.pi/2-k,np.pi/2+k,np.pi-a-h,np.pi-a+h,-np.pi/2+0*a]).T
    edges=((0,1,m),(2,3,m),(4,5,m),(0,2,x),(0,3,t),(1,2,y),(1,3,z),
           (2,4,z),(3,4,y),(2,5,t),(3,5,x),(0,6,wm),(5,6,wm),(1,6,wp),(4,6,wp))
    H=np.zeros((len(m),7,7))
    for i,j,weight in edges:
        c=weight*np.cos(angle[:,j]-angle[:,i])
        H[:,i,i]+=c
        H[:,j,j]+=c
        H[:,i,j]-=c
        H[:,j,i]-=c
    return H[:,:6,:6]


class FiniteGraph:
    """Six split blocks and a whole block fixed by reflection. Indices reflect identically."""
    def __init__(self,p,holes=0,bholes=0):
        self.m,self.w,wm,wp,x,t,y,z,self.d=map(int,p[:9]);m=self.m
        indices=np.arange(m)
        self.wm=np.full(m,wm);self.wp=np.full(m,wp)
        self.wp[:holes]-=1
        self.bholes=np.zeros(m);self.bholes[:bholes]=1
        self.offsets=[(np.arange(v)*m//v).astype(int) for v in (x,t,y,z)]
        self.weights=np.array([np.fft.rfft(np.bincount(s,minlength=m)) for s in self.offsets])
        self.count=np.array([x,t,y,z])

    def forces(self,u):
        m=self.m
        A,P,B=u
        angles=np.array([A,P,B])
        sine=np.sin(angles);cm=-2*np.sin(angles/2)**2
        cs=cm+1
        def linear(values,weights):
            return np.fft.irfft(np.fft.rfft(values)*weights,n=m)
        xm,xt,ym,yt=self.weights
        def diff(c,s,rc,rs):
            # cos(v-u)-1 for an aggregate of phases, omitting the input cm term.
            return c*rc+s*rs
        # Neighbours with offsets +s: apply the conjugate symbol in forward rows.
        field=[]; external=[]
        for idx,(q1,q2,wij,num) in enumerate(((xm,xt,self.wm,self.count[:2].sum()),
                                               (ym,yt,self.wp,self.count[2:].sum()))):
            c,s=cs[idx],sine[idx]
            ext=(num-wij)*c+diff(c,s,linear(cm[2],(q1+q2).conj()),linear(sine[2],(q1-q2).conj()))
            internal=c*(sine[0].sum()+sine[1].sum())-s*(2*m+cm[0].sum()+cm[1].sum())
            field.append(internal+ext);external.append(ext)
        x,t,y,z=self.count
        beta=(z+t-x-y)*cs[2]
        for idx,(minus,plus) in enumerate(((xm,xt),(ym,yt))):
            beta+=cs[2]*linear(cm[idx],plus-minus)-sine[2]*linear(sine[idx],minus+plus)
        beta-=2*sine[2]*(m+cm[2].sum())
        beta+=self.bholes*np.sin(2*B)
        return np.array([*field,beta]),sum(s.sum() for s in external)

    def assign_counts(self,total_m,total_p):
        for arr,total in ((self.wm,total_m),(self.wp,total_p)):
            base,extra=divmod(int(total),self.m)
            arr[:]=base
            if extra:arr[np.arange(extra)*self.m//extra]+=1

    def pinned(self,a,initial=None):
        m=self.m;x,t,y,z=self.count
        u=np.tile([[a-self.d/(2*m)],[a+self.d/(2*m)],[-(x+y-z-t)/(2*m)]],(1,m)) if initial is None else initial.copy()
        for _ in range(16):
            f,torque=self.forces(u)
            f[:2]-=torque/(2*m)
            u+=f/(2*m)
            u[:2]+=a-u[:2].mean()
        f,torque=self.forces(u)
        return u,torque

    def emit(self,dest,u):
        m,w=self.m,self.w
        n=6*m+w;A=np.zeros((n,n),dtype=bool)
        for start,count in ((0,2*m),(2*m,2*m),(4*m,2*m),(6*m,w)):A[start:start+count,start:start+count]=True
        ind=np.arange(m)
        for j in np.where(self.bholes>0)[0]:A[2*m+j,3*m+j]=A[3*m+j,2*m+j]=False
        for k,(ga,gb) in enumerate(((0,2),(0,3),(1,2),(1,3))):
            for shift in self.offsets[k]:
                b=(ind+shift)%m
                for aidx,bidx in ((ga,gb),(5-ga,5-gb)):
                    A[aidx*m+ind,bidx*m+b]=A[bidx*m+b,aidx*m+ind]=True
        for ga,degree in enumerate((self.wm,self.wp)):
            for j,q in enumerate(degree):
                neighbours=(j+np.arange(w-q))%w
                for aidx in (ga,5-ga):
                    A[aidx*m+j,6*m:]=True
                    A[aidx*m+j,6*m+neighbours]=False
                    A[6*m:,aidx*m+j]=A[aidx*m+j,6*m:]
        np.fill_diagonal(A,False)
        theta=np.r_[u[0],u[1],np.pi/2+u[2],np.pi/2-u[2],np.pi-u[1],np.pi-u[0],np.full(w,-np.pi/2)]
        grad=np.cos(theta)*(A@np.sin(theta))-np.sin(theta)*(A@np.cos(theta))
        print('n,degree,mu,max force:',n,min(A.sum(axis=1)),min(A.sum(axis=1))/(n-1),max(abs(grad)),flush=True)
        dest.mkdir(parents=True,exist_ok=True)
        with (dest/'graph.txt').open('w') as g:
            g.write(f'n {n}\nnonedges\n')
            for i,row in enumerate(A):
                g.writelines(f'{i} {j}\n' for j in np.flatnonzero(~row[i+1:])+i+1)
        np.savetxt(dest/'theta.txt',theta,fmt='%.17g')


def tune_graph(floor, dest, size_cap=4000):
    rows=[]
    for m in range(12,524):
        for w in range(round(1.60*m),min(size_cap-6*m,round(1.67*m))+1):
            for d,dp,j,c in ((5,3,0,-1.),(5,5,1,-.8),(3,2,0,-1.),(7,4,0,-1.),(2,1,0,-1.)):
                wm=w;wp=w-dp;x=m;z=m-j;t=wm-d-x;y=wp+d-z
                degree=min(2*m-1+wm+x+t,2*m-2+wp+y+z,2*m-2+x+y+z+t)
                mu=degree/(6*m+w-1)
                if mu>floor:rows.append([m,w,wm,wp,x,t,y,z,d,mu,c])
    if not rows:
        print('no eligible integer degrees');return
    pp=np.array(rows);m,w,wm,wp,x,t,y,z,d,mu,c=pp.T
    h=d/(2*m);k=(x+y-z-t)/(2*m);a=c*h*h
    v=np.array([a,h,k]).T
    for _ in range(3):
        f,jac=residual_jac(v,pp[:,:10])
        v[:,1:]-=np.linalg.solve(jac[:,::2,1:],f[:,::2,None])[:,:,0]
    f=residual_jac(v,pp[:,:10])[0][:,1]
    need=-m*f/np.cos(v[:,0]+v[:,1])
    qq=pp[:,:10].copy();qq[:,3]-=need/m
    margin=np.linalg.eigvalsh(template_hessian(qq,v))[:,0]
    indices=np.where((margin>8e-6)&(np.ceil(need)-need<.24)&(need>0))[0]
    indices=indices[np.argsort(-mu[indices])]
    print('shortlist',len(indices),flush=True)
    for idx in indices:
        p=pp[idx,:9];size=int(p[0]);a0=a[idx];holes=int(np.ceil(need[idx]))
        def make(b,trans):
            graph=FiniteGraph(p,holes,b)
            if trans:
                graph.wp[holes:holes+trans]+=1
                graph.wp[-trans:]-=1
            return graph
        g0=make(0,0)
        _,f0=g0.pinned(a0);_,fmax=make(size,0).pinned(a0)
        if not fmax<0<f0:continue
        b=int(size*f0/(f0-fmax))
        for num in (b-1,b,b+1):
            if not 0<=num<=size:continue
            transmax=(size-holes)//2
            _,fl=make(num,0).pinned(a0)
            _,fr=make(num,transmax).pinned(a0)
            if not fr<0<fl:continue
            pick=round(transmax*fl/(fl-fr))
            for tr in range(max(0,pick-1),min(transmax,pick+1)+1):
                graph=make(num,tr);point,err=graph.pinned(a0)
                da=1e-7
                slope=(graph.pinned(a0+da)[1]-err)/da
                if slope>=0 or abs(err/slope)>h[idx]**2*.7:continue
                aa=a0-err/slope
                for _ in range(3):
                    point,err=graph.pinned(aa)
                    slope=(graph.pinned(aa+da)[1]-err)/da
                    if abs(slope)<1.e-6:break
                    aa-=err/slope
                point,err=graph.pinned(aa)
                vv=np.array([[aa,(point[1].mean()-point[0].mean())/2,-point[2].mean()]])
                q=qq[idx:idx+1].copy();hh=template_hessian(q,vv)[0]
                eig=np.linalg.eigvalsh(hh)[0]
                if abs(err)<1e-8 and eig>3e-5:
                    print('candidate',p.astype(int).tolist(),holes,num,tr,aa,'mu bound',mu[idx],'projected margin',eig,flush=True)
                    graph.emit(dest,point)
                    return
    print('no candidate')


def fine_search(floor,dest,size_cap=4000):
    from itertools import islice
    def rows():
        for m in range(12,min(524,size_cap//7+1)):
            for t in range(int(.634*m),int(.67*m)+1):
                for i,j in ((0,0),(0,1),(0,2),(1,0),(1,1)):
                    x,z=m-i,m-j
                    for L in range(2,10):
                        y=t+L-x+z
                        for ratio in (1.394,1.396,1.397,1.398,1.3985,1.399,1.400,1.402):
                            d=L/ratio;wm=x+t+d;wp=y+z-d
                            for w in [int(np.ceil(max(wm,wp)))]:
                                deg=min(2*m-1+x+t+int(wm),2*m-1+y+z+int(wp),2*m-1+x+y+z+t)
                                if 6*m+w<=size_cap and deg>floor*(6*m+w-1):
                                    yield m,w,wm,wp,x,t,y,z,d,deg/(6*m+w-1)
    def shortlist(pp):
        m,w,wm,wp,x,t,y,z,d,mu=pp.T
        h=d/(2*m);k=(x+y-z-t)/(2*m)
        top=np.full(len(m),-1.);cref=np.zeros(len(m))
        for c in np.arange(-2.01,.011,.05):
            v=np.array([c*h*h,h,k]).T
            # h and k differ from the linear values only at cubic order.
            gap=np.linalg.eigvalsh(template_hessian(pp,v))[:,0]
            update=gap>top
            top[update]=gap[update];cref[update]=c
        # The two low eigenvalues switch at the maximum. A coarse angle sample
        # misses genuinely positive but very narrow intervals near the threshold.
        sel=np.where(top>-.035*(d*d/m))[0]
        if not len(sel):return []
        p=pp[sel];hh=h[sel];kk=k[sel]
        left=cref[sel]-.055;right=cref[sel]+.055
        def gap(c):return np.linalg.eigvalsh(template_hessian(p,np.array([c*hh*hh,hh,kk]).T))[:,0]
        for _ in range(16):
            u=(2*left+right)/3;v=(left+2*right)/3
            pos=gap(u)<gap(v)
            left=np.where(pos,u,left);right=np.where(pos,right,v)
        c=(left+right)/2;g=gap(c)
        return [(p[q],c[q],g[q]) for q in np.where(g>2e-7)[0]]
    it=iter(rows());good=[]
    while True:
        batch=list(islice(it,4000))
        if not batch:break
        good.extend(shortlist(np.array(batch)))
    good.sort(key=lambda item:(-item[0][-1],-item[2]))
    print('flexible group shortlist',len(good),flush=True)
    if good:print('leading relaxation',good[0],flush=True)
    covered=set()
    for p,c,margin in good:
        m,w,wm,wp,x,t,y,z,d,mu=p;m=int(m)
        subkey=tuple(p[[0,1,4,5,6,7]])
        if subkey in covered:continue
        covered.add(subkey)
        # A single W edge displaces one vertex. The reflected partner's torque cancels at W.
        for dm in range(-m//18,m//18+1,2):
            tm=round(m*wm)+dm
            if not 0<tm<=w*m:continue
            df=tm/m-x-t
            ap=c*(df/(2*m))**2
            v=np.array([[ap,df/(2*m),(x+y-z-t)/(2*m)]])
            p0=p.copy()
            p0[2]=tm/m;p0[3]=x+t+y+z-tm/m
            if not 0<p0[3]<=w:continue
            for _ in range(2):
                f,jac=residual_jac(v,p0[None,:])
                v[:,1:]-=np.linalg.solve(jac[:,::2,1:],f[:,::2,None])[:,:,0]
            tp0=m*(p0[3]+residual_jac(v,p0[None,:])[0][0,1]/np.cos(ap+v[0,1]))
            tp=int(np.floor(tp0))
            if tp0-tp>.19:continue
            def make(b,tr):
                graph=FiniteGraph(p,0,b)
                graph.assign_counts(tm,tp)
                low=np.where(graph.wp==graph.wp.min())[0];hi=np.where(graph.wp==graph.wp.max())[0]
                # Redistribute existing W neighbours among outside oscillators at fixed total.
                if tr and hi[0]!=low[0]:
                    ids=hi[graph.wp[hi]<w][:tr]
                    take=min(len(ids),len(low))
                    graph.wp[ids[:take]]+=1;graph.wp[low[:take]]-=1
                return graph
            g=make(0,0);v0,f0=g.pinned(ap)
            g=make(m,0);_,f1=g.pinned(ap)
            if f1==f0 or not 0<=f0/(f0-f1)<=1:continue
            b=int(m*f0/(f0-f1))
            for bn in range(max(0,b-2),min(m,b+2)+1):
                g=make(bn,0)
                tmax=min(np.sum(g.wp==g.wp.min()),np.sum(g.wp==g.wp.max()))
                if g.wp.max()>=w: tmax=0
                _,fl=g.pinned(ap)
                if tmax:
                    _,fr=make(bn,tmax).pinned(ap)
                    nt=round(tmax*fl/(fl-fr)) if fr!=fl else 0
                else:nt=0
                for tr in range(max(0,nt-2),min(tmax,nt+2)+1):
                    g=make(bn,tr);u,err=g.pinned(ap)
                    da=1e-7;aa=ap
                    for _ in range(4):
                        slope=(g.pinned(aa+da)[1]-err)/da
                        if slope>=0 or abs(err/slope)>1e-4:break
                        aa-=err/slope
                        u,err=g.pinned(aa)
                        if abs(err)<1e-10:break
                    if abs(err)>2e-9 or abs(aa-ap)>1e-4:continue
                    v=np.array([[aa,(u[1].mean()-u[0].mean())/2,-u[2].mean()]])
                    eig=np.linalg.eigvalsh(template_hessian(p0[None,:],v))[0,0]
                    deg=min(2*m-1+int(x+t)+min(g.wm),2*m-1+int(y+z)+min(g.wp),2*m-1+int(x+y+z+t)-(bn>0))
                    if eig>2e-5 and deg/(6*m+w-1)>floor:
                        print('flexible candidate',list(p),tm,tp,bn,tr,aa,'margin',eig,flush=True)
                        g.emit(dest,u)
                        return
    print('no flexible candidate',flush=True)


def replay_verified(dest,vertices):
    """Regenerate one of the three graphs certified by the unmodified checker."""
    witnesses={
        873: ([114,189,189,186,114,70,77,114,5],62,9,-0.0005121119808527171),
        1477: ([193,319,319,316,193,121,128,193,5],120,8,-0.00019000050985051856),
        3787: ([495,817,817,814,495,317,324,495,5],44,2,-2.7885382227477505e-5),
    }
    params,pairs,swaps,angle=witnesses[vertices]
    graph=FiniteGraph(params,holes=14,bholes=pairs)
    graph.wp[14:14+swaps]+=1
    graph.wp[-swaps:]-=1
    initial,_=graph.pinned(angle)
    graph.emit(dest,initial)


def quota_candidates(floor,limit=4000):
    # For fixed angles near a quarter-turn solve the two split equations.
    # Leave the A+ to W edge count free (it will be an integer number of holes).
    # The exceptional holes are spread over A+ vertices and mirrored at C-.
    best=[]
    for m in range(80,524):
        for w in range(round(1.61*m), min(round(1.67*m),limit-6*m)+1):
            for d in range(1,8):
                for dm in range(2):
                    for dp in range(9):
                        wm,wp=w-dm,w-dp
                        for j in range(d+3):
                            for i in range(3):
                                x,z=m-i,m-j
                                t,y=wm-d-x,wp+d-z
                                mu=min(2*m-1+2*wm-d,2*m-2+2*wp+d,2*m-1+wm+wp)/(6*m+w-1)
                                if mu>floor and .85<(x+y-z-t)/d<2.05:
                                    best.append([m,w,wm,wp,x,t,y,z,d,mu])
    rows=np.array(best,float)
    kept=[]; closest=(-np.inf,None)
    for start in range(0,len(rows),15000):
        pp=rows[start:start+15000]
        m,w,wm,wp,x,t,y,z,d,mu=pp.T
        for c in np.linspace(-4,4,41):
            h=d/(2*m);k=(x+y-z-t)/(2*m)
            a=c*h*h
            v=np.array([a,h,k]).T
            for _ in range(3):
                f,jac=residual_jac(v,pp)
                v[:,1:]-=np.linalg.solve(jac[:,::2,1:],f[:,::2,None])[:,:,0]
            f=residual_jac(v,pp)[0][:,1]
            # At A+ an extra W neighbor subtracts cos(a+h) from f.
            need=-m*f/np.cos(v[:,0]+v[:,1])
            qq=pp.copy();qq[:,3]-=need/m
            eig=np.linalg.eigvalsh(template_hessian(qq,v))[:,0]
            idx=np.argmax(eig/(d*d/m))
            if eig[idx]/(d[idx]*d[idx]/m[idx])>closest[0]:
                closest=(eig[idx]/(d[idx]*d[idx]/m[idx]),(pp[idx],c,need[idx]))
            for idx in np.where((eig>1e-9)&(need>0)&(need<m))[0]:
                kept.append((mu[idx],abs(need[idx]-round(need[idx])),float(need[idx]),float(c),list(map(int,pp[idx,:9])),eig[idx]))
    print('fractional candidates',len(kept),'closest',closest)
    for result in sorted(kept,key=lambda p:(-p[0],p[1]))[:5]:print(result)
    print('integer proximity')
    for result in sorted((p for p in kept if p[0]>REFERENCE),key=lambda p:p[1])[:8]:print(result)


def search(floor,offset,larger):
    rows=np.array(list(templates(floor,offset,larger)),dtype=float)
    if not len(rows):return
    found=[];best=-np.inf
    for start in range(0,len(rows),4000):
        p=rows[start:start+4000]
        v=equilibrium(p)
        errors=np.max(abs(residual_jac(v,p)[0]),axis=1)
        scores=np.linalg.eigvalsh(template_hessian(p,v))[:,0]
        ok=(errors<1e-10)&(np.max(abs(v),axis=1)<.15)
        if ok.any():best=max(best,max(scores[ok]))
        for row,point,gap in zip(p[ok & (scores>1e-10)],v[ok & (scores>1e-10)],scores[ok & (scores>1e-10)]):
            m,w,*rest=row
            found.append((row[-1]/(6*m+w-1),list(map(int,row)),list(point),gap))
    print('templates',len(rows),'positive quotient',len(found),'best grounded margin',best)
    for candidate in sorted(found,reverse=True)[:8]:print(candidate)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--floor',type=float,default=REFERENCE)
    parser.add_argument('--offset',type=int,default=0)
    parser.add_argument('--larger',action='store_true')
    parser.add_argument('--quota',action='store_true')
    parser.add_argument('--tune',type=Path)
    parser.add_argument('--fine',type=Path)
    parser.add_argument('--size-cap',type=int,default=4000)
    parser.add_argument('--replay-verified',type=Path)
    parser.add_argument('--vertices',type=int,choices=(873,1477,3787),default=3787)
    args=parser.parse_args()
    if args.replay_verified:replay_verified(args.replay_verified,args.vertices)
    elif args.fine:fine_search(args.floor,args.fine,args.size_cap)
    elif args.tune:tune_graph(args.floor,args.tune,args.size_cap)
    elif args.quota:quota_candidates(args.floor)
    else:search(args.floor,args.offset,args.larger)
