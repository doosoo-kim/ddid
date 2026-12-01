*! ddid 0.8.1 30nov2026 -- independent likelihood curvature checks
version 17.0
mata:
real scalar _ddid_stationarity_version() return(708)

// Return minimum/maximum eigenvalues, their ratio, Newton-step norm,
// mean-gradient norm, and the numerical acceptance indicator. This is a
// conservative local numerical check, not a global maximum certificate.
real rowvector _ddid_check_curvature(real matrix H, real colvector g, real scalar tolerance)
{
    real rowvector result, eigenvalues
    real colvector step
    real scalar lo, hi
    result=J(1,6,.)
    result[6]=0
    if (rows(H)!=cols(H) | rows(H)!=rows(g) | cols(g)!=1) return(result)
    if (hasmissing(H) | hasmissing(g) | missing(tolerance) | tolerance<=0) return(result)
    H=(H+H')/2
    eigenvalues=symeigenvalues(H)
    if (hasmissing(eigenvalues)) return(result)
    lo=min(eigenvalues); hi=max(eigenvalues)
    result[1]=lo; result[2]=hi
    result[5]=sqrt(quadcross(g,g))
    if (hi<=0 | lo<=1e-10*hi) return(result)
    result[3]=lo/hi
    step=cholsolve(H,g)
    if (hasmissing(step)) return(result)
    result[4]=sqrt(quadcross(step,step))
    result[6]=(result[4]<=tolerance)
    return(result)
}

void _ddid_gaussian_curvature(string scalar outcome, string scalar fittedmean,
    string scalar fittedvariance, string scalar design, string scalar sample,
    real scalar tolerance, string scalar destination)
{
    real colvector y, mu, v, r, precision, g
    real matrix B, H11, H12, H22, H
    real scalar n
    y=st_data(.,outcome,sample)
    mu=st_data(.,fittedmean,sample)
    v=st_data(.,fittedvariance,sample)
    n=rows(y)
    B=st_data(.,tokens(design),sample),J(n,1,1)
    r=y-mu; precision=1:/v
    H11=quadcross(B,precision,B)/n
    H12=quadcross(B,2:*r:*precision,B)/n
    H22=quadcross(B,2:*r:^2:*precision,B)/n
    H=H11,H12\H12',H22
    g=quadcross(B,r:*precision)/n \ quadcross(B,r:^2:*precision:-1)/n
    st_matrix(destination,_ddid_check_curvature(H,g,tolerance))
}

void _ddid_variance_curvature(string scalar squaredresidual,
    string scalar fittedvariance, string scalar design, string scalar sample,
    real scalar tolerance, string scalar destination)
{
    real colvector R, v, ratio, g
    real rowvector scales
    real matrix B, H
    real scalar n, j
    R=st_data(.,squaredresidual,sample)
    v=st_data(.,fittedvariance,sample)
    n=rows(R)
    if (strtrim(design)=="") B=J(n,0,.)
    else B=st_data(.,tokens(design),sample)
    B=B,J(n,1,1)
    scales=J(1,cols(B),1)
    for (j=1;j<=cols(B);j++) scales[j]=max((1,sqrt(quadcross(B[,j],B[,j])/n)))
    B=B:/scales
    ratio=R:/v
    H=.5*quadcross(B,ratio,B)/n
    g=.5*quadcross(B,ratio:-1)/n
    st_matrix(destination,_ddid_check_curvature(H,g,tolerance))
}
end
