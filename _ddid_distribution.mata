// ddid 0.8.1: fitted marginal-distribution representations and exact endpoints.
// Columns: location/knot, mixture weight (possibly signed for DDID), sd.
// sd==0 denotes an atom. Gaussian and step components are never mixed within
// a public method/report. Aggregation weights are applied before inversion.
mata:
real scalar _ddid_distribution_version() return(801)

void _ddid_distribution_put(string scalar name, real matrix R)
{
    pointer scalar p
    p=findexternal(name)
    if(p==NULL) p=crexternal(name)
    *p=R
}

void _ddid_distribution_empirical(string scalar out,string scalar y,
    string scalar use,string scalar d,string scalar t,real scalar nt)
{
    real matrix R
    R=select(st_data(.,y),(st_data(.,use):==1):&(st_data(.,d):==1):&(st_data(.,t):==1))
    _ddid_distribution_put(out,(R,J(rows(R),1,1/nt),J(rows(R),1,0)))
}

void _ddid_distribution_gaussian(string scalar out,string scalar mu,string scalar vv,
    string scalar use,string scalar d,string scalar t,real scalar nt)
{
    real matrix R
    R=select(st_data(.,(mu,vv)),(st_data(.,use):==1):&(st_data(.,d):==1):&(st_data(.,t):==1))
    _ddid_distribution_put(out,(R[,1],J(rows(R),1,1/nt),sqrt(R[,2])))
}

void _ddid_distribution_atoms(string scalar out,string scalar knot,string scalar wt,string scalar use)
{
    real matrix R
    R=select(st_data(.,(knot,wt)),st_data(.,use):==1)
    _ddid_distribution_put(out,(R,J(rows(R),1,0)))
}

real scalar _ddid_distribution_q(real matrix R, real scalar p)
{
    real scalar i,j,s,z,lo,hi,mid,cdf,tol
    real matrix V
    real colvector levels,knots,ix
    if(rows(R)==0 | cols(R)!=3 | hasmissing(R) | p<=0 | p>=1) return(.)
    if(all(R[,3]:==0)) {
        R=sort(R,1); s=0; i=1
        // Equal positive atom weights are an ordinary empirical distribution:
        // use the order statistic directly, avoiding cumulative-roundoff ties.
        if(max(abs(R[,2]:-1/rows(R)))<=1e-14/rows(R))
            return(R[max((1,ceil(rows(R)*p))),1])
        V=J(0,2,.)
        while(i<=rows(R)) {
            z=R[i,1]; j=i
            while(j<=rows(R)) {
                if(R[j,1]!=z) break
                s=s+R[j,2]; j++
            }
            V=V\(z,s)
            i=j
        }
        levels=_ddid_shape_vector(V[,2]); knots=V[,1]
        ix=selectindex(levels:>=p)
        if(rows(ix)) return(knots[ix[1]])
        // An unavailable fitted percentile is not a search-boundary estimate.
        return(.)
    }
    if(any(R[,3]:<=0) | any(R[,2]:<0) | abs(sum(R[,2])-1)>1e-8) return(.)
    // Every Gaussian component is below p at the minimum component p-quantile
    // and above p at the maximum. These brackets adapt to the fitted mixture.
    lo=min(R[,1]+invnormal(p)*R[,3])
    hi=max(R[,1]+invnormal(p)*R[,3])
    for(i=1;i<=200;i++) {
        mid=lo+(hi-lo)/2
        cdf=sum(R[,2]:*normal((mid:-R[,1]):/R[,3]))
        if(cdf>=p) hi=mid
        else lo=mid
        tol=1e-10*(1+max(abs((lo,hi))))
        if(hi-lo<=tol) break
    }
    return(hi)
}

void _ddid_distribution_add(string scalar store, string scalar src,
    real scalar report, real scalar method, real scalar first)
{
    real matrix R,S
    R=*findexternal(src)
    S=(J(rows(R),1,report),J(rows(R),1,method),R)
    if(!first) S=(*findexternal(store))\S
    _ddid_distribution_put(store,S)
    rmexternal(src)
}

void _ddid_distribution_aggregate(string scalar store,string scalar meta,
    string scalar selected,real scalar report,real scalar A)
{
    real matrix S,M,R,Z
    real rowvector js
    real scalar i,a,total,w
    S=*findexternal(store); M=st_matrix(meta); js=strtoreal(tokens(selected))
    total=sum(M[js,9]); Z=J(0,5,.)
    for(a=1;a<=A;a++) for(i=1;i<=cols(js);i++) {
        R=select(S,(S[,1]:==js[i]):&(S[,2]:==a))
        w=M[js[i],9]/total; R[,1]=J(rows(R),1,report)
        R[,4]=w*R[,4]; Z=Z\R
    }
    _ddid_distribution_put(store,S\Z)
}

void _ddid_distribution_domains(string scalar store,string scalar out,
    real scalar reports,real scalar A,real rowvector probs)
{
    real matrix S,D,R
    real scalar r,a,k
    S=*findexternal(store); D=J(reports*A,2,.)
    for(r=1;r<=reports;r++) for(a=1;a<=A;a++) {
        R=select(S[,3..5],(S[,1]:==r):&(S[,2]:==a)); k=(r-1)*A+a
        D[k,1]=_ddid_distribution_q(R,probs[1])
        D[k,2]=_ddid_distribution_q(R,probs[2])
    }
    st_matrix(out,D)
    rmexternal(store)
}

// Estimated reporting intervals are quantiles of the same globally shaped
// marginal CDF curves that the public results report. The numerical grid is
// retained in full; these intervals supply masks, not observation exclusions.
void _ddid_distribution_grid_domains(string scalar curves,string scalar grid,
    string scalar out,real rowvector probs)
{
    real matrix C,D
    real colvector G,ix
    real scalar a,k
    C=_ddid_shape_matrix(st_matrix(curves));G=st_matrix(grid)
    if(cols(probs)!=2 | probs[1]<=0 | probs[2]>=1 | probs[1]>=probs[2]) _error(198)
    D=J(cols(C),2,.)
    for(a=1;a<=cols(C);a++) for(k=1;k<=2;k++) {
        ix=selectindex(C[,a]:>=probs[k])
        // Convex aggregation can round an exact probability level down by
        // one unit in the last place. Only rescue a missing crossing within
        // 64 double-precision ulps at one; leave the fitted CDF unchanged.
        // This is endpoint arithmetic, not an SE floor or substantive gap.
        if(!rows(ix)) ix=selectindex(abs(C[,a]:-probs[k]):<=64*2^(-52))
        if(!rows(ix)) {
            errprintf("Reported marginal CDF %g does not cross probability %g on the numerical grid (largest value %21.17g; gap %21.17g); widen grid() or choose explicit yrange().\n",a,probs[k],max(C[,a]),probs[k]-max(C[,a]))
            _error(459)
        }
        D[a,k]=G[ix[1]]
    }
    if(any(D[,1]:>=D[,2])) {
        errprintf("A fitted marginal CDF has coincident percentile endpoints; widen ypercentiles(), refine grid(), or specify yrange().\n")
        _error(459)
    }
    st_matrix(out,D)
}
end
