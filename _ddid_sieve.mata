/* ddid 0.8.1 -- fixed categorical contrasts and nested continuous functions.
   Continuous indices are element orders. Categorical index 0 is constant;
   positive indices identify nonreference levels, never powers of codes.
   Ordering grades continuous order plus number of active categorical blocks.
   Within a grade, patterns descend lexicographically; category levels ascend.
   This preserves every legacy continuous-only prefix and affine invariance. */
version 17.0
mata:
mata set matastrict on

void _ddid_sieve_loaded() {}

void _ddid_sieve_expandcats(real scalar p, real rowvector caps,
    real scalar pos, real rowvector pattern, real rowvector v,
    real matrix A, real scalar r)
{
    real scalar j
    if(r>rows(A)) return
    if(pos>cols(v)) {
        A[r,.]=v
        r++
        return
    }
    if(pattern[pos]>0) {
        for(j=1;j<=caps[pos-p] & r<=rows(A);j++) {
            v[pos]=j
            _ddid_sieve_expandcats(p,caps,pos+1,pattern,v,A,r)
        }
    }
    else {
        v[pos]=0
        _ddid_sieve_expandcats(p,caps,pos+1,pattern,v,A,r)
    }
}

void _ddid_sieve_compositions(real scalar p, real rowvector caps,
    real scalar pos, real scalar left, real rowvector v, real matrix A,
    real scalar r, real scalar additive)
{
    real scalar j, m, active
    real rowvector expanded
    m=cols(v)
    if(r>rows(A)) return
    if(pos>m) {
        active=sum(v:>0)
        if(left==0 & (!additive | active==1)) {
            expanded=v
            _ddid_sieve_expandcats(p,caps,p+1,v,expanded,A,r)
        }
        return
    }
    if(pos<=p) {
        for(j=left;j>=0 & r<=rows(A);j--) {
            v[pos]=j
            _ddid_sieve_compositions(p,caps,pos+1,left-j,v,A,r,additive)
        }
    }
    else {
        if(left>0 & caps[pos-p]>0) {
            v[pos]=1
            _ddid_sieve_compositions(p,caps,pos+1,left-1,v,A,r,additive)
        }
        v[pos]=0
        _ddid_sieve_compositions(p,caps,pos+1,left,v,A,r,additive)
    }
}

real matrix _ddid_sieve_indices(real scalar p, real rowvector caps,
    real scalar k, string scalar structure)
{
    real matrix A
    real rowvector v
    real scalar r, level, m, j, h
    m=p+cols(caps)
    if(k==0) return(J(1,m,0))
    A=J(k,m,0)
    r=1
    level=1
    while(r<=k) {
        if(structure=="additive") {
            for(j=1;j<=p & r<=k;j++) {
                A[r,j]=level
                r++
            }
            if(level==1) {
                for(j=1;j<=cols(caps) & r<=k;j++) {
                    for(h=1;h<=caps[j] & r<=k;h++) {
                        A[r,p+j]=h
                        r++
                    }
                }
            }
        }
        else {
            v=J(1,m,0)
            _ddid_sieve_compositions(p,caps,1,level,v,A,r,0)
        }
        level++
        if(p==0 & level>cols(caps)+1 & r<=k) {
            errprintf("Requested dimension exceeds the finite categorical basis.\n")
            _error(198)
        }
    }
    return(A)
}


// Complete polynomial degree and complete nested linear-spline spaces.
// The old dimension-indexed ordering is unchanged when neither is requested.
real scalar _ddid_sieve_polydim(real scalar p, real rowvector caps,
    real scalar degree, string scalar structure)
{
    real rowvector c, old
    real scalar j,h,dim
    if(structure=="additive") return(1+p*degree+sum(caps))
    c=J(1,cols(caps)+1,0); c[1]=1
    for(j=1;j<=cols(caps);j++) {
        old=c
        for(h=1;h<=j;h++) c[h+1]=old[h+1]+caps[j]*old[h]
    }
    dim=0
    for(h=0;h<=min((cols(caps),degree));h++) {
        if(p==0) dim=dim+c[h+1]
        else dim=dim+c[h+1]*comb(p+degree-h,degree-h)
    }
    return(dim)
}

void _ddid_sieve_rectangle(real rowvector caps, real scalar pos,
    real rowvector v, real matrix A, real scalar r)
{
    real scalar j
    if(pos>cols(caps)) {
        if(sum(v)>0) {
            A[r,.]=v
            r++
        }
        return
    }
    for(j=0;j<=caps[pos];j++) {
        v[pos]=j
        _ddid_sieve_rectangle(caps,pos+1,v,A,r)
    }
}

real matrix _ddid_sieve_complete(real scalar p, real rowvector caps,
    string scalar structure, real scalar degree, real scalar level, real scalar splineorder)
{
    real matrix A, key
    real rowvector allcaps,v
    real scalar dim,k,r,i,j,top,grade,stage
    if(degree>0) {
        dim=_ddid_sieve_polydim(p,caps,degree,structure)
        if(dim>10000) {
            errprintf("Complete basis exceeds 10000 terms; reduce the degree.\n")
            _error(198)
        }
        return(_ddid_sieve_indices(p,caps,dim-1,structure))
    }
    top=2^level+splineorder-2
    if(structure=="additive") {
        dim=1+p*top+sum(caps)
        if(dim>10000) {
            errprintf("Complete basis exceeds 10000 terms; reduce the level.\n")
            _error(198)
        }
        return(_ddid_sieve_indices(p,caps,dim-1,structure))
    }
    allcaps=(J(1,p,top),caps)
    dim=1
    for(j=1;j<=cols(allcaps);j++) dim=dim*(allcaps[j]+1)
    if(dim>10000) {
        errprintf("Complete tensor basis exceeds 10000 terms; reduce the level or use additive structure.\n")
        _error(198)
    }
    k=dim-1
    if(k==0) return(J(1,cols(allcaps),0))
    A=J(k,cols(allcaps),0); v=J(1,cols(allcaps),0); r=1
    _ddid_sieve_rectangle(allcaps,1,v,A,r)
    key=J(k,2,0)
    for(i=1;i<=k;i++) {
        top=1; grade=0
        for(j=1;j<=p;j++) {
            top=max((top,A[i,j]))
            grade=grade+A[i,j]
        }
        for(j=p+1;j<=cols(A);j++) grade=grade+(A[i,j]>0)
        stage=0
        while(2^stage<top) stage++
        key[i,.]=(stage,grade)
    }
    // First group by dyadic refinement, then grade; main effects come first.
    // Within a grade preserve the legacy continuous/categorical ordering.
    if(p>0) key=(key,-A[,1..p])
    for(j=p+1;j<=cols(A);j++) key=(key,-(A[,j]:>0),A[,j])
    A=A[order(key,1..cols(key)),.]
    // Category values ascend within each active categorical pattern.
    // Numerical coding affects only named contrasts, never polynomial powers.
    return(A)
}

real scalar _ddid_sieve_cutoff(real matrix A, real scalar p,
    real scalar degree, real scalar level)
{
    real scalar i,j,grade,keep,n
    n=1
    for(i=1;i<=rows(A);i++) {
        grade=0; keep=1
        for(j=1;j<=p;j++) {
            grade=grade+A[i,j]
            if(level>=0 & A[i,j]>2^level) keep=0
        }
        for(j=p+1;j<=cols(A);j++) grade=grade+(A[i,j]>0)
        if(degree>0 & grade>degree) keep=0
        if(keep & sum(A[i,.])>0) n++
    }
    return(n)
}

// Descriptive full-input diagnostics, not population-envelope estimates.
// A full-rank empirical normalized row norm is invariant to basis coordinates.
void _ddid_sieve_diagnostics(string scalar sample, string scalar mvars,
    string scalar pvars, string scalar result)
{
    real colvector obs
    real matrix X,Q,R
    string scalar vars
    real scalar j,n,k,r,normmax
    obs=selectindex(st_data(.,sample):==1)
    R=J(2,4,.)
    for(j=1;j<=2;j++) {
        vars=mvars
        if(j==2) vars=pvars
        X=J(rows(obs),1,1)
        if(vars!="") X=(X,st_data(obs,tokens(vars)))
        n=rows(X); k=cols(X)
        Q=quadcross(X,X)/n
        r=rank(Q)
        normmax=.
        if(r==k) normmax=sqrt(max(rowsum((X*invsym(Q)):*X)))
        R[j,.]=(n,k,r,normmax)
    }
    st_matrix(result,R)
}

void _ddid_sieve_plan(string scalar continuous, string scalar categorical,
    string scalar sample, string scalar structure, real scalar requested,
    real scalar defaultdim, real scalar degree, real scalar level, real scalar splineorder, string scalar mapname, string scalar levelname,
    string scalar specname)
{
    real colvector obs, lev
    real matrix C, levels, A
    real rowvector caps
    real scalar p,q,j,h,minimum,maximum,dim
    obs=selectindex(st_data(.,sample):==1)
    p=cols(tokens(continuous)); q=cols(tokens(categorical))
    caps=J(1,q,0)
    levels=J(0,4,.)
    if(q>0) {
        C=st_data(obs,tokens(categorical))
        for(j=1;j<=q;j++) {
            lev=uniqrows(sort(C[,j],1))
            caps[j]=rows(lev)-1
            for(h=1;h<=rows(lev);h++) levels=levels\(j,h-1,lev[h],h==1)
        }
    }
    minimum=1+p+sum(caps)
    maximum=.
    if(p==0) {
        if(structure=="additive") maximum=minimum
        else {
            maximum=1
            for(j=1;j<=q;j++) maximum=maximum*(caps[j]+1)
        }
    }
    if(degree>0 | level>=0) {
        A=_ddid_sieve_complete(p,caps,structure,degree,level,splineorder)
        dim=1+sum(rowsum(A):>0)
    }
    else if(requested==0) {
        dim=max((minimum,defaultdim))
        if(maximum<.) dim=min((dim,maximum))
    }
    else dim=requested
    if(dim<minimum) {
        errprintf("Sieve dimension must include the intercept and all continuous/categorical main effects (minimum %g).\n",minimum)
        _error(198)
    }
    if(maximum<. & dim>maximum) {
        errprintf("Requested sieve dimension exceeds the finite categorical space (maximum %g).\n",maximum)
        _error(198)
    }
    if(degree==0 & level<0) A=_ddid_sieve_indices(p,caps,dim-1,structure)
    st_matrix(mapname,A)
    if(q==0) levels=J(1,4,.)
    st_matrix(levelname,levels)
    st_matrix(specname,(minimum,maximum,dim))
}

real colvector _ddid_sieve_univariate(real colvector z, real scalar q,
    string scalar basis)
{
    real scalar j, dyadic, knot
    real colvector a,b,c
    if(q==0) return(J(rows(z),1,1))
    if(q==1) return(z)
    if(basis=="spline") {
        j=q-1
        dyadic=1
        while(2*dyadic<=j) dyadic=2*dyadic
        knot=-1+(2*(j-dyadic)+1)/dyadic
        return((z:-knot):*(z:>knot))
    }
    a=J(rows(z),1,1); b=z
    for(j=2;j<=q;j++) {
        c=((2*j-1):*z:*b:-(j-1):*a)/j
        a=b; b=c
    }
    return(b)
}

// Open uniform B-splines, order = polynomial degree + 1. The final column
// is omitted from the generated regressors because all fits add an intercept.
// On the closed interval the full columns are nonnegative and sum to one.
real matrix _ddid_sieve_bspline(real colvector z, real scalar level,
    real scalar splineorder)
{
    real rowvector knots
    real matrix B,N
    real scalar intervals,i,k,n,den
    intervals=2^level
    knots=J(1,splineorder,-1)
    for(i=1;i<intervals;i++) knots=(knots,(-1+2*i/intervals))
    knots=(knots,J(1,splineorder,1))
    n=cols(knots)-1
    B=J(rows(z),n,0)
    for(i=1;i<=n;i++) B[,i]=(z:>=knots[i]):&(z:<knots[i+1])
    for(k=2;k<=splineorder;k++) {
        N=J(rows(z),n-k+1,0)
        for(i=1;i<=cols(N);i++) {
            den=knots[i+k-1]-knots[i]
            if(den>0) N[,i]=N[,i]+((z:-knots[i])/den):*B[,i]
            den=knots[i+k]-knots[i+1]
            if(den>0) N[,i]=N[,i]+((knots[i+k]:-z)/den):*B[,i+1]
        }
        B=N
    }
    for(i=1;i<=rows(z);i++) if(z[i]==1) B[i,cols(B)]=1
    return(B)
}

void _ddid_sieve_build(string scalar continuous, string scalar categorical,
    string scalar sample, string scalar outvars, string scalar basis,
    string scalar boundstext, string scalar mapping, string scalar levelname,
    string scalar outside, string scalar boundsout, real scalar level,
    real scalar splineorder)
{
    real colvector obs,v,out,lev
    real matrix X,Z,C,A,levels,B
    real rowvector limits
    string rowvector outputs
    real scalar p,q,k,i,j,lo,hi,center,width,span
    obs=selectindex(st_data(.,sample):==1)
    p=cols(tokens(continuous)); q=cols(tokens(categorical))
    X=J(rows(obs),0,.); C=J(rows(obs),0,.)
    if(p>0) X=st_data(obs,tokens(continuous))
    if(q>0) C=st_data(obs,tokens(categorical))
    outputs=tokens(outvars); k=cols(outputs)
    A=st_matrix(mapping); levels=st_matrix(levelname)
    out=J(rows(obs),1,0)
    limits=J(1,2*p,.)
    if(boundstext=="") {
        for(j=1;j<=p;j++) {
            lo=min(X[,j]); hi=max(X[,j])
            if(lo==hi) {
                center=lo; lo=center-1; hi=center+1
                if(lo>=hi | missing(lo) | missing(hi)) {
                    width=.01*abs(center); lo=center-width; hi=center+width
                }
                if(lo>=hi | missing(lo) | missing(hi)) {
                    lo=min((0,center)); hi=max((0,center))
                }
            }
            limits[2*j-1]=lo; limits[2*j]=hi
        }
    }
    else limits=strtoreal(tokens(boundstext))
    Z=X
    for(j=1;j<=p;j++) {
        lo=limits[2*j-1]; hi=limits[2*j]; span=hi-lo
        if(missing(span)) Z[,j]=2:*((X[,j]:/2:-lo/2)/(hi/2-lo/2)):-1
        else if(hasmissing(X[,j]:-lo)) Z[,j]=2:*((X[,j]:/2:-lo/2)/(span/2)):-1
        else Z[,j]=2:*((X[,j]:-lo)/span):-1
        out=out:|((X[,j]:<lo):|(X[,j]:>hi))
    }
    if(hasmissing(Z)) {
        errprintf("Sieve scaling exceeded the numeric range; rescale variables or bounds.\n")
        _error(3498)
    }
    if(basis=="bspline" & sum(out)>0) {
        errprintf("B-spline observations lie outside the fixed bounds; enlarge prespecified bounds.\n")
        _error(198)
    }
    for(i=1;i<=k;i++) {
        v=J(rows(obs),1,1)
        for(j=1;j<=p;j++) if(A[i,j]>0) {
            if(basis=="bspline") {
                B=_ddid_sieve_bspline(Z[,j],level,splineorder)
                v=v:*B[,A[i,j]]
            }
            else v=v:*_ddid_sieve_univariate(Z[,j],A[i,j],basis)
        }
        for(j=1;j<=q;j++) if(A[i,p+j]>0) {
            lev=select(levels[,3],(levels[,1]:==j):&(levels[,2]:==A[i,p+j]))
            v=v:*(C[,j]:==lev[1])
        }
        if(hasmissing(v)) {
            errprintf("Sieve terms exceeded the numeric range; use suitable bounds or a smaller dimension.\n")
            _error(3498)
        }
        st_store(obs,outputs[i],v)
    }
    st_numscalar(outside,sum(out))
    if(p>0) st_local(boundsout,invtokens(strofreal(limits,"%24.17g")))
    else st_local(boundsout,"")
}
end
