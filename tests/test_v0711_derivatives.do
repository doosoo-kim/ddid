version 17.0
clear all
set more off
set matsize 11000
args package outdir
capture log close
log using "`outdir'/v0711_derivatives_native.log", replace text
adopath ++ "`package'"
set obs 300
gen long id=_n
gen byte d=mod(id,2)
gen double x=(mod(floor((id-1)/2),5)-2)/2
gen byte fold=0
gen double e=invnormal((mod(id*47,307)+.5)/308)
expand 2
bysort id: gen byte t=_n-1
gen double y=2+.4*x+.3*x*x+.25*d+.2*t+exp(.25*x)*e+.35*sin(id*1.618+t*.7)+.3*d*t
mata: st_matrix("G",(-1::6))
_ddid_if y d t, method(sieve_gaussian) design(panel) grid(G) id(id) fold(fold) moments(x) pscore(x) varmethod(residual)
matrix IF=r(influence)
matrix CUR=r(curves)
mata:
real colvector v079_gamma(real matrix B,real colvector e2,real colvector w)
{
    real colvector gam,v,sc,step,can
    real scalar it,old,newobj,ls
    gam=J(cols(B),1,0);gam[cols(B)]=ln(sum(w:*e2)/sum(w))
    for(it=1;it<=100;it++) {
        v=exp(B*gam);sc=quadcross(B,w:*(e2:/v:-1));step=invsym(quadcross(B,w:*e2:/v,B))*sc
        if(max(abs(sc))<1e-11) return(gam)
        old=sum(w:*(B*gam+e2:/v));ls=1
        while(ls>1e-12) {
            can=gam+ls*step;newobj=sum(w:*(B*can+e2:/exp(B*can)))
            if(newobj<=old+1e-12) break
            ls=ls/2
        }
        gam=can
    }
    assert(max(abs(sc))<1e-8)
    return(gam)
}
real matrix v079_sg_w(real matrix W,real colvector w,real colvector G)
{
    real matrix B,M,V,C
    real colvector tr,te,cc,b,gm,fw,tar,mu,va
    real scalar f,c,j,nt
    B=(W[,6],J(rows(W),1,1));M=V=J(rows(W),3,.);C=J(rows(G),2,0)
    tar=(W[,2]:==1):&(W[,3]:==1);nt=sum(w:*tar)
    for(f=0;f<=0;f++) {
        te=tr=J(rows(W),1,1)
        for(c=1;c<=3;c++) {
            cc=(2*W[,2]+W[,3]):==c-1;fw=w:*tr:*cc
            b=invsym(quadcross(B,fw,B))*quadcross(B,fw,W[,1]);M[,c]=B*b
            gm=v079_gamma(B,(W[,1]-M[,c]):^2,fw);V[,c]=exp(B*gm)
        }
        mu=M[,3]+M[,2]-M[,1];va=V[,3]:*V[,2]:/V[,1]
        for(j=1;j<=rows(G);j++) C[j,2]=C[j,2]+sum(w:*te:*tar:*normal((G[j]:-mu):/sqrt(va)))/nt
    }
    for(j=1;j<=rows(G);j++) C[j,1]=sum(w:*tar:*(W[,1]:<=G[j]))/nt
    return(C)
}
W=st_data(.,tokens("y d t id fold x"));N=rows(W)/2;delta=sin((1::N)*.371)+.2*cos((1::N)*.91)
dd=delta[W[,4]];ep=1e-5;g=st_matrix("G")
C0=v079_sg_w(W,J(rows(W),1,1),g)
assert(max(abs(C0-st_matrix("CUR")[,2..3]))<1e-7)
FD=vec((v079_sg_w(W,1:+ep*dd,g)-v079_sg_w(W,1:-ep*dd,g))/(2*ep))'
IFD=delta'*st_matrix("IF")/N
printf("Residual SG weighted derivative maximum absolute error = %12.6g\n",max(abs(FD-IFD)))
assert(max(abs(FD-IFD))<2e-7)
end
display as result "V0711_FULLSAMPLE_WEIGHTED_DERIVATIVE_PASSED"
log close
exit, clear
