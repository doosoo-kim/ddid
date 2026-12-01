version 17.0
mata:
string scalar ddid_jobmath_build()
{
    return("0.8.1-20261130")
}

real matrix ddid_jobs_center_if(real matrix A, string scalar groups)
{
    real colvector g, levels, ix
    real scalar j
    if (rows(A)<2 | hasmissing(A)) _error(503)
    if (groups!="") {
        g=st_matrix(groups)
        if (rows(g)!=rows(A) | cols(g)!=1 | hasmissing(g)) _error(503)
        levels=uniqrows(sort(g,1))
        for (j=1;j<=rows(levels);j++) {
            ix=selectindex(g:==levels[j])
            if (rows(ix)<2) {
                errprintf("Each fixed-wave multiplier group needs at least two observations.\n")
                _error(2001)
            }
            A[ix,.]=A[ix,.]:-mean(A[ix,.])
        }
    }
    else A=A:-mean(A)
    return(A)
}

// Conditional SD of N^{-1} sum_i xi_i IF_i, using the same centered
// influences as the multiplier draws instead of their random sample SD.
void ddid_jobs_scale_if(string scalar influence, string scalar groups,
    real scalar H, string scalar out)
{
    real matrix A
    real rowvector se
    A=ddid_jobs_center_if(st_matrix(influence),groups)
    if (H<1 | mod(cols(A),H)!=0) _error(503)
    se=sqrt(colsum(A:^2))/rows(A)
    st_matrix(out,colshape(se',H)')
}

void ddid_jobs_save_if(string scalar path, string scalar influence,
    string scalar curves, string scalar groups)
{
    real matrix A
    real rowvector C
    real scalar fh
    A=ddid_jobs_center_if(st_matrix(influence),groups)
    C=vec(st_matrix(curves))'
    if (cols(A)!=cols(C) | hasmissing(C)) {
        errprintf("Influence matrix and CDF dimensions are incompatible or contain missing values.\n")
        _error(503)
    }
    fh=fopen(path,"w")
    fputmatrix(fh,ddid_jobmath_build())
    fputmatrix(fh,A)
    fputmatrix(fh,C)
    fclose(fh)
}

void ddid_jobs_drop_if()
{
    if (findexternal("_ddid_job_if_A")!=NULL) rmexternal("_ddid_job_if_A")
    if (findexternal("_ddid_job_if_C")!=NULL) rmexternal("_ddid_job_if_C")
    if (findexternal("_ddid_job_if_path")!=NULL) rmexternal("_ddid_job_if_path")
}

// _ddid_jobguard verifies this immutable job before each worker loads it.
// Retain the binary in memory for the worker rather than rereading per draw.
void ddid_jobs_load_if(string scalar path)
{
    pointer(real matrix) scalar pA
    pointer(real rowvector) scalar pC
    pointer(string scalar) scalar pPath
    real scalar fh
    string scalar build
    pPath=findexternal("_ddid_job_if_path")
    if (pPath!=NULL) {
        if (*pPath==path & findexternal("_ddid_job_if_A")!=NULL &
            findexternal("_ddid_job_if_C")!=NULL) return
    }
    ddid_jobs_drop_if()
    fh=fopen(path,"r")
    build=fgetmatrix(fh)
    if (build!=ddid_jobmath_build()) {
        fclose(fh)
        _error(499)
    }
    pA=crexternal("_ddid_job_if_A")
    pC=crexternal("_ddid_job_if_C")
    pPath=crexternal("_ddid_job_if_path")
    *pA=fgetmatrix(fh)
    *pC=fgetmatrix(fh)
    fclose(fh)
    if (rows(*pA)<2 | cols(*pA)!=cols(*pC) | rows(*pC)!=1 |
        hasmissing(*pA) | hasmissing(*pC)) {
        ddid_jobs_drop_if()
        _error(503)
    }
    *pPath=path
}

void ddid_jobs_cached_scale(string scalar path, real scalar H, string scalar out)
{
    pointer(real matrix) scalar pA
    real rowvector se
    ddid_jobs_load_if(path)
    pA=findexternal("_ddid_job_if_A")
    if (H<1 | mod(cols(*pA),H)!=0) _error(503)
    se=sqrt(colsum((*pA):^2))/rows(*pA)
    st_matrix(out,colshape(se',H)')
}

// Keep the same panel rows and centering used to generate the common draws.
// This includes within-wave centering under fixed-wave sampling.
void ddid_jobs_get_influence(string scalar path, string scalar out)
{
    pointer(real matrix) scalar pA
    ddid_jobs_load_if(path)
    pA=findexternal("_ddid_job_if_A")
    st_matrix(out,*pA)
    ddid_jobs_drop_if()
}

void ddid_jobs_multiplier(string scalar path, string scalar out)
{
    pointer(real matrix) scalar pA
    pointer(real rowvector) scalar pC
    ddid_jobs_load_if(path)
    pA=findexternal("_ddid_job_if_A")
    pC=findexternal("_ddid_job_if_C")
    st_matrix(out,((*pC)+quadcross(rnormal(rows(*pA),1,0,1),(*pA))/rows(*pA))')
}
end
