version 17.0
mata:
real scalar _ddid_if_version() return(711)
struct _ddid_if_state {
    real colvector y,d,t,id,fold,ui,g,target
    real matrix B,R,C,IF
    real scalar n,N,H,K,J,nt,q,h,vfloor,pclip,meanbound,variancebound,minvar
    string scalar design,method,varmethod
}
real matrix _ddid_if_inverse(real matrix A)
{
    real matrix AI
    AI=invsym(A)
    if(hasmissing(AI) | diag0cnt(AI)>0) {
        errprintf("Influence calculation: singular nuisance Hessian or Gram matrix\n")
        _error(459)
    }
    return(AI)
}
real scalar _ddid_if_count(real colvector z,real scalar value,real scalar strict)
{
    real scalar lo,hi,mid
    lo=0;hi=rows(z)+1
    while(hi-lo>1) {
        mid=floor((lo+hi)/2)
        if(strict ? z[mid]<value : z[mid]<=value) lo=mid
        else hi=mid
    }
    return(lo)
}
void _ddid_if_init(struct _ddid_if_state scalar s,
    string scalar y,string scalar d,string scalar t,string scalar id,
    string scalar fold,string scalar b,string scalar r,string scalar design,
    string scalar method,string scalar varmethod,string scalar grid,string scalar curves,
    real scalar vf,real scalar pc,real scalar mb,real scalar vb,real scalar bw)
{
    real scalar i,sc,iq
    real colvector yy
    s.y=st_data(.,y);s.d=st_data(.,d);s.t=st_data(.,t)
    s.id=st_data(.,id);s.fold=st_data(.,fold)
    s.n=rows(s.y);s.design=design;s.method=method;s.varmethod=varmethod
    s.B=s.R=J(s.n,1,1)
    if(b!="") s.B=(st_data(.,tokens(b)),J(s.n,1,1))
    if(r!="") s.R=(st_data(.,tokens(r)),J(s.n,1,1))
    s.K=cols(s.B);s.J=cols(s.R);s.g=st_matrix(grid)
    s.C=st_matrix(curves);s.C=s.C[,2..3];s.H=rows(s.g)
    s.target=(s.d:==1):&(s.t:==1);s.nt=sum(s.target)
    s.ui=J(s.n,1,1)
    for(i=2;i<=s.n;i++) s.ui[i]=s.ui[i-1]+(s.id[i]!=s.id[i-1])
    s.N=s.ui[s.n];s.q=s.nt/s.N
    s.IF=J(s.n,2*s.H,0)
    for(i=1;i<=s.H;i++) s.IF[,i]=s.target:*((s.y:<=s.g[i]):-s.C[i,1])/s.q
    s.vfloor=vf;s.pclip=pc;s.meanbound=mb;s.variancebound=vb;s.h=bw;s.minvar=.
    if(s.h<=0) {
        yy=sort(select(s.y,1:-s.target),1);sc=sqrt(variance(yy))
        iq=(yy[max((1,ceil(.75*rows(yy))))]-yy[max((1,ceil(.25*rows(yy))))])/1.34897950039216
        if(iq>0) sc=min((sc,iq))
        if(missing(sc) | sc<=0) _error(459)
        s.h=.9*sc*s.N^(-.2)
    }
    st_local("ddid_if_h",strofreal(s.h,"%24.17g"))
    st_local("ddid_if_N",strofreal(s.N))
}
// Gaussian QMLE scores: mean and log standard deviation. Full nuisance
// propagation uses the observed Hessian, retaining cross-score derivatives.
void _ddid_if_gaussian(struct _ddid_if_state scalar s,
    string scalar xn,string scalar mn,string scalar vn)
{
    real matrix X,S,HH,HI,ell,load,JZ,PS,PZS
    real colvector m,v,mraw,vraw,res,keep,z,phi,g,am,av,ti,ci,uc,us,zt,ztord
    real colvector atoms,ord,ha,hb
    real scalar P,i,j,k,nt,nc,np,lo,mid,hi,start,stop
    X=(st_data(.,tokens(xn)),J(s.n,1,1));P=cols(X)
    mraw=st_data(.,mn);vraw=st_data(.,vn);m=mraw;v=vraw
    s.minvar=min(vraw)
    am=(mraw:>-s.meanbound):&(mraw:<s.meanbound)
    av=(vraw:>s.vfloor):&(vraw:<s.variancebound)
    for(i=1;i<=s.n;i++) {
        m[i]=max((-s.meanbound,min((s.meanbound,mraw[i]))))
        v[i]=max((s.vfloor,min((s.variancebound,vraw[i]))))
    }
    res=s.y-mraw;keep=1:-s.target
    S=(X:*(keep:*res:/vraw),X:*(keep:*(res:^2:/vraw:-1)))
    HH=J(2*P,2*P,0)
    HH[1..P,1..P]=quadcross(X,keep:/vraw,X)
    HH[1..P,(P+1)..(2*P)]=quadcross(X,2:*keep:*res:/vraw,X)
    HH[(P+1)..(2*P),1..P]=HH[1..P,(P+1)..(2*P)]'
    HH[(P+1)..(2*P),(P+1)..(2*P)]=quadcross(X,2:*keep:*res:^2:/vraw,X)
    HI=_ddid_if_inverse(HH);ell=S*HI*s.N
    if(s.method=="gaussian") {
        for(j=1;j<=s.H;j++) {
            z=(s.g[j]:-m):/sqrt(v);phi=normalden(z);g=normal(z)
            load=(colsum(X:*(-s.target:*phi:/sqrt(v):*am)),
                colsum(X:*(-s.target:*phi:*z:*av)))/s.nt
            s.IF[,s.H+j]=s.target:*(g:-s.C[j,2])/s.q+ell*load'
        }
        return
    }
    // Flexible Link: both empirical projections plus moment corrections.
    // Prefix sums of transformed pair atoms avoid an H*nt*nc*P loop.
    ti=selectindex(s.target);ci=selectindex((s.d:==0):&(s.t:==1))
    nt=rows(ti);nc=rows(ci);np=nt*nc
    if(nt<1 | nc<2) _error(2001)
    uc=(s.y[ci]-m[ci]):/sqrt(v[ci]);us=sort(uc,1)
    atoms=J(np,1,.);JZ=J(np,2*P,.)
    for(k=1;k<=nt;k++) {
        i=ti[k];start=(k-1)*nc+1;stop=k*nc
        atoms[start..stop]=m[i]:+sqrt(v[i]):*uc
        JZ[start..stop,1..P]=J(nc,1,1)*(am[i]*X[i,])-X[ci,]:*(sqrt(v[i]):/sqrt(v[ci]):*am[ci])
        JZ[start..stop,(P+1)..(2*P)]=(J(nc,1,1)*(av[i]*X[i,])-X[ci,]:*av[ci]):*(sqrt(v[i]):*uc)
    }
    ord=order(atoms,1);atoms=atoms[ord];JZ=JZ[ord,]
    PS=PZS=J(np+1,2*P,0)
    for(k=1;k<=2*P;k++) {
        PS[2..np+1,k]=runningsum(JZ[,k])
        PZS[2..np+1,k]=runningsum(atoms:*JZ[,k])
    }
    JZ=J(0,0,.)
    for(j=1;j<=s.H;j++) {
        zt=(s.g[j]:-m[ti]):/sqrt(v[ti]);ztord=sort(zt,1)
        ha=J(nt,1,0);hb=J(nc,1,0)
        for(k=1;k<=nt;k++) ha[k]=_ddid_if_count(us,zt[k],0)/nc
        for(k=1;k<=nc;k++) hb[k]=1-_ddid_if_count(ztord,uc[k],1)/nt
        lo=_ddid_if_count(atoms,s.g[j]-s.h,0);mid=_ddid_if_count(atoms,s.g[j],0)
        hi=_ddid_if_count(atoms,s.g[j]+s.h,0)
        load=-((1-s.g[j]/s.h)*(PS[mid+1,]-PS[lo+1,])+
            (PZS[mid+1,]-PZS[lo+1,])/s.h+
            (1+s.g[j]/s.h)*(PS[hi+1,]-PS[mid+1,])-
            (PZS[hi+1,]-PZS[mid+1,])/s.h)/(s.h*np)
        s.IF[ti,s.H+j]=(ha:-s.C[j,2])*s.N/nt
        s.IF[ci,s.H+j]=(hb:-s.C[j,2])*s.N/nc
        s.IF[,s.H+j]=s.IF[,s.H+j]+ell*load'
    }
}
real colvector _ddid_if_logratio_derivative(real matrix P,real scalar c,
    real scalar k,real scalar pc)
{
    return(((P[,4]:>pc):&(P[,4]:<1-pc)):*((k==3):-P[,k+1])-
        ((P[,c]:>pc):&(P[,c]:<1-pc)):*((k==c-1):-P[,k+1]))
}
void _ddid_if_fold(struct _ddid_if_state scalar s,real scalar f,
    string scalar mn,string scalar sn,string scalar pn)
{
    real matrix M,S,P,V,MC,PC,AM,AV,SM,SP,QI,HI,HESS,LM,LP,CROSS,HVAR,LI
    real colvector test,train,base,cell,mustar,vstar,w,ac,kc,ind,tau,ker
    real colvector jm,jv,raw,logder,prob,z,eps,fitc,phi,g
    real scalar i,j,c,k,h,K,J,sgc,sg,ntr,nte,residual
    M=st_data(.,tokens(mn));S=st_data(.,tokens(sn));P=st_data(.,tokens(pn))
    K=s.K;J=s.J;cell=2:*s.d+s.t
    test=(s.fold:==f);train=(s.fold:!=f)
    // Fold zero is explicit full-sample estimation. Preserve the full
    // nuisance score, including the residual mean-to-variance correction.
    if(f==0 & all(s.fold:==0)) train=test=J(s.n,1,1)
    if(s.method=="kw") test=train=J(s.n,1,1)
    base=J(s.n,1,1);if(s.design=="panel") base=(s.t:==0)
    ntr=sum(train:*base);nte=sum(test:*base)
    if(ntr<=0 | nte<=0) _error(2000)
    residual=s.varmethod=="residual"
    V=(residual ? S : S-M:^2);MC=M;PC=P
    s.minvar=min((s.minvar,min(V)))
    AM=(M:>-s.meanbound):&(M:<s.meanbound);AV=(V:>s.vfloor):&(V:<s.variancebound)
    for(i=1;i<=s.n;i++) {
        for(c=1;c<=3;c++) {
            MC[i,c]=max((-s.meanbound,min((s.meanbound,M[i,c]))))
            V[i,c]=max((s.vfloor,min((s.variancebound,V[i,c]))))
        }
        for(c=1;c<=4;c++) PC[i,c]=max((s.pclip,min((1-s.pclip,P[i,c]))))
    }
    mustar=MC[,3]+MC[,2]-MC[,1];vstar=V[,3]:*V[,2]:/V[,1]
    SM=J(s.n,6*K,0)
    if(any(s.method:==("flexible","sieve_gaussian"))) {
        for(c=1;c<=3;c++) {
            fitc=train:*(cell:==c-1);eps=s.y-M[,c]
            QI=_ddid_if_inverse(quadcross(s.B,fitc,s.B))
            LI=(s.B:*(fitc:*eps))*QI*s.N
            SM[,(2*c-2)*K+1..(2*c-1)*K]=LI
            if(residual) {
                HVAR=quadcross(s.B,fitc:*eps:^2:/S[,c],s.B);HI=_ddid_if_inverse(HVAR)
                CROSS=quadcross(s.B,fitc:*eps:/S[,c],s.B)
                SM[,(2*c-1)*K+1..(2*c)*K]=
                    ((s.B:*(fitc:*(eps:^2:/S[,c]:-1)))*s.N-2*LI*CROSS')*HI
            }
            else SM[,(2*c-1)*K+1..(2*c)*K]=(s.B:*(fitc:*(s.y:^2-S[,c])))*QI*s.N
        }
    }
    SP=J(s.n,0,0)
    if(s.method!="sieve_gaussian") {
        if(s.design=="panel") {
            prob=P[,4]
            HI=_ddid_if_inverse(quadcross(s.R,train:*base:*prob:*(1:-prob),s.R))
            SP=(s.R:*(train:*base:*(s.d-prob)))*HI*s.N
        }
        else {
            HESS=J(3*J,3*J,0);SP=J(s.n,3*J,0)
            for(c=1;c<=3;c++) {
                for(k=1;k<=3;k++) HESS[((c-1)*J+1)..c*J,((k-1)*J+1)..k*J]=
                    quadcross(s.R,train:*P[,c+1]:*((c==k):-P[,k+1]),s.R)
                SP[,((c-1)*J+1)..c*J]=s.R:*(train:*((cell:==c)-P[,c+1]))
            }
            SP=SP*_ddid_if_inverse(HESS)*s.N
        }
    }
    for(j=1;j<=s.H;j++) {
        LM=J(1,6*K,0);LP=J(1,cols(SP),0);raw=J(s.n,1,0)
        if(s.method=="sieve_gaussian") {
            z=(s.g[j]:-mustar):/sqrt(vstar);phi=normalden(z);g=normal(z)
            raw=test:*s.target:*(g:-s.C[j,2])/s.q
            for(h=1;h<=3;h++) {
                sg=(h==1 ? -1 : 1)
                jm=-sg:*phi:/sqrt(vstar):*AM[,h]
                if(!residual) jm=jm+sg:*phi:*z:*M[,h]:*AV[,h]:/V[,h]
                jv=-.5*sg:*phi:*z:*AV[,h];if(!residual) jv=jv:/V[,h]
                LM[,(2*h-2)*K+1..(2*h-1)*K]=colsum(s.B:*(test:*s.target:*jm))/s.nt
                LM[,(2*h-1)*K+1..2*h*K]=colsum(s.B:*(test:*s.target:*jv))/s.nt
            }
            s.IF[,s.H+j]=s.IF[,s.H+j]+raw+SM*LM'
            continue
        }
        for(c=1;c<=3;c++) {
            sgc=(c==1 ? -1 : 1);w=PC[,4]:/PC[,c]
            if(s.design=="panel" & c==3) w=J(s.n,1,1)
            tau=sgc:*test:*(cell:==c-1):*w
            if(s.method=="flexible") { kc=sqrt(V[,c]:/vstar);ac=MC[,c]+kc:*(s.g[j]:-mustar); }
            else ac=J(s.n,1,s.g[j])
            ind=(s.y:<=ac);raw=raw+tau:*ind
            if(s.design=="panel") {
                if(c!=3) LP=LP+colsum(s.R:*(tau:*ind:*(P[,4]:>s.pclip):*(P[,4]:<1-s.pclip)))/s.nt
            }
            else for(k=1;k<=3;k++) {
                logder=_ddid_if_logratio_derivative(P,c,k,s.pclip)
                LP[,((k-1)*J+1)..k*J]=LP[,((k-1)*J+1)..k*J]+colsum(s.R:*(tau:*ind:*logder))/s.nt
            }
            if(s.method=="flexible") {
                z=(ac-s.y)/s.h;ker=(1:-abs(z)):*(abs(z):<=1)/s.h
                for(h=1;h<=3;h++) {
                    sg=(h==1 ? -1 : 1)
                    jm=((c==h):-kc:*sg):*AM[,h]
                    jv=.5:*kc:*(s.g[j]:-mustar):*((c==h)-sg):*AV[,h]
                    if(!residual) { jm=jm-2:*M[,h]:*jv:/V[,h];jv=jv:/V[,h]; }
                    LM[,(2*h-2)*K+1..(2*h-1)*K]=LM[,(2*h-2)*K+1..(2*h-1)*K]+colsum(s.B:*(tau:*ker:*jm))/s.nt
                    LM[,(2*h-1)*K+1..2*h*K]=LM[,(2*h-1)*K+1..2*h*K]+colsum(s.B:*(tau:*ker:*jv))/s.nt
                }
            }
        }
        s.IF[,s.H+j]=s.IF[,s.H+j]+(raw-test:*s.target:*s.C[j,2])/s.q+SM*LM'+SP*LP'
    }
}
void _ddid_if_finish(struct _ddid_if_state scalar s,string scalar ifn,string scalar uidn)
{
    real matrix ans
    real colvector ids
    real scalar i
    ans=J(s.N,2*s.H,0);ids=J(s.N,1,.)
    for(i=1;i<=s.n;i++) { ans[s.ui[i],]=ans[s.ui[i],]+s.IF[i,];ids[s.ui[i]]=s.id[i]; }
    if(hasmissing(ans)) { errprintf("Influence calculation produced missing values\n");_error(459); }
    st_matrix(ifn,ans);st_matrix(uidn,ids)
    st_local("ddid_if_minvar",strofreal(s.minvar,"%24.17g"))
}
end
