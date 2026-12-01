version 17.0
mata:
real scalar _ddid_shape_version() return(708)

// CFMW (2020), Appendix A: range restriction followed by increasing
// rearrangement. Work on a copy: never reorder paired bootstrap draws.
real colvector _ddid_shape_vector(real colvector x)
{
    real colvector z
    z=rowmin((J(rows(x),1,1),rowmax((J(rows(x),1,0),x))))
    return(sort(z,1))
}

real matrix _ddid_shape_matrix(real matrix X)
{
    real matrix Z
    real scalar a
    Z=X
    for(a=1;a<=cols(X);a++) Z[,a]=_ddid_shape_vector(X[,a])
    return(Z)
}

real scalar _ddid_residual_cdf(real colvector z, real scalar value)
{
    real scalar lo,hi,mid
    lo=0; hi=rows(z)+1
    while(hi-lo>1) {
        mid=floor((lo+hi)/2)
        if(z[mid]<=value) lo=mid
        else hi=mid
    }
    return(lo/rows(z))
}

void _ddid_link_curve(string scalar out,string scalar gn,string scalar yn,
    string scalar mun,string scalar vvn,string scalar un,string scalar dn,string scalar tn,
    string scalar dist)
{
    real matrix X,T,C,A
    real colvector z,G,ok,ci,ti
    real scalar j,k,nc,nt
    X=st_data(.,(yn,mun,vvn,un,dn,tn))
    ok=X[,4]:==1
    ci=selectindex(ok:&(X[,5]:==0):&(X[,6]:==1))
    ti=selectindex(ok:&(X[,5]:==1):&(X[,6]:==1))
    nc=rows(ci); nt=rows(ti)
    if(!nc | !nt) _error(2000)
    z=sort((X[ci,1]-X[ci,2]):/sqrt(X[ci,3]),1)
    T=X[ti,(2,3)]; G=st_matrix(gn); C=st_matrix(out)
    for(j=1;j<=rows(G);j++) {
        C[j,3]=0
        for(k=1;k<=nt;k++) C[j,3]=C[j,3]+_ddid_residual_cdf(z,(G[j]-T[k,1])/sqrt(T[k,2]))/nt
    }
    st_matrix(out,C)
    if(dist!="") {
        // Exact finite mixture of transformed empirical residual atoms.
        // Only needed once to choose fitted percentile reporting domains.
        A=J(nt*nc,3,0)
        for(k=1;k<=nt;k++) {
            A[(k-1)*nc+1..k*nc,1]=T[k,1]:+sqrt(T[k,2]):*z
            A[(k-1)*nc+1..k*nc,2]=J(nc,1,1/(nt*nc))
        }
        _ddid_distribution_put(dist,A)
    }
}
end
