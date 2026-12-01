version 17.0
mata:
real scalar _ddid_sep_version() return(700)

// Recession inequalities for the unpenalized multinomial likelihood:
// (b_observed-b_alternative)'X >= 0, with category-zero coefficients fixed
// at zero. A strictly positive average margin certifies complete or quasi
// separation. Binary logit is the two-category special case. One-vs-rest
// certificates are deliberately not used to diagnose multinomial logit.
real rowvector _ddid_sep_check(real matrix X,real colvector d,
    real scalar categories,real rowvector rawcert)
{
    class LinearProgram scalar lp
    real matrix T,Z,A,L,B,U,Vt,Vr
    real colvector margins,rownorm,sv,bind,keep
    real rowvector b,ans
    real scalar obj,rc,k,n,q,feasible,pass,i,j,r,yi
    n=rows(X); k=cols(X); q=(categories-1)*k
    rawcert=J(1,q,.)
    ans=(0,.,.,.,0,459)
    if(n<1 | hasmissing(X) | hasmissing(d) | rows(d)!=n) return(ans)
    if(any(d:<0) | any(d:>=categories) | any(d:!=floor(d))) return(ans)
    L=cholesky(quadcross(X,X)/n)
    if(hasmissing(L)) return(ans)
    T=luinv(L'); Z=X*T
    A=J(n*(categories-1),q,0); r=0
    for(i=1;i<=n;i++) {
        yi=d[i]
        for(j=0;j<categories;j++) if(j!=yi) {
            r++
            if(yi>0) A[r,(yi-1)*k+1..yi*k]=Z[i,]
            if(j>0) A[r,(j-1)*k+1..j*k]=-Z[i,]
        }
    }
    rownorm=sqrt(rowsum(A:^2))
    if(min(rownorm)<=0 | hasmissing(rownorm)) return(ans)
    A=A:/rownorm
    lp=LinearProgram()
    lp.setCoefficients(mean(A))
    lp.setMaxOrMin("max")
    lp.setInequality(-A,J(rows(A),1,0))
    lp.setBounds(-J(1,q,1),J(1,q,1))
    lp.setTrace("off")
    // A second deterministic solve allows numerical recovery from a thin
    // feasible cone, but every returned direction is independently checked.
    for(pass=1;pass<=2;pass++) {
        if(pass==1) lp.setTol(1e-12)
        else lp.setTol(1e-8)
        obj=lp.optimize()
        rc=lp.returncode()
        if(!lp.converged() & rc==0) rc=430
        b=lp.parameters()
        if(cols(b)!=q | hasmissing(b) | missing(obj)) {
            ans=(0,.,.,.,lp.converged(),max((rc,459)))
            if(pass==1) continue
            return(ans)
        }
        b=b/max((1,max(abs(b))))
        margins=A*b'
        feasible=(min(margins)>=-1e-9 & max(abs(b))<=1+1e-9)
        if(pass==2 & rc==0 & lp.converged() & !feasible) {
            bind=selectindex(abs(margins):<=1e-6)
            if(rows(bind)>0) {
                B=A[bind,]
                if(rows(B)<q) B=(B\J(q-rows(B),q,0))
                svd(B,U,sv,Vt)
                if(!hasmissing(sv)) {
                    keep=selectindex(sv:>1e-10*max((1,max(sv))))
                    if(rows(keep)>0) {
                        Vr=Vt[keep,]
                        b=(b'-Vr'*(Vr*b'))'
                    }
                    b=b/max((1,max(abs(b))))
                    margins=A*b'
                }
            }
        }
        obj=mean(margins)
        feasible=(min(margins)>=-1e-9 & max(abs(b))<=1+1e-9)
        if(!feasible & rc==0) rc=459
        ans=(0,obj,min(margins),max(abs(b)),lp.converged(),rc)
        if(rc==0 & lp.converged() & feasible) {
            if(obj>1e-6) {
                ans[1]=1
                for(j=1;j<categories;j++) rawcert[1,(j-1)*k+1..j*k]=(T*b[1,(j-1)*k+1..j*k]')'
            }
            return(ans)
        }
    }
    return(ans)
}

void _ddid_sep_stata(string scalar dn,string scalar xn,string scalar usen,
    real scalar categories,string scalar diagn,string scalar certn)
{
    real matrix X
    real colvector keep,d
    real rowvector cert,ans
    X=J(st_nobs(),1,1)
    if(xn!="") X=(st_data(.,tokens(xn)),X)
    keep=st_data(.,usen)
    X=select(X,keep); d=select(st_data(.,dn),keep)
    ans=_ddid_sep_check(X,d,categories,cert)
    st_matrix(diagn,ans); st_matrix(certn,cert)
}
end
