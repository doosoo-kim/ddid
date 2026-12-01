// ddid 0.8.1 -- finite-support CDF estimation and support-point inversion.
// Raw levels are retained for joint CDF calibration. Experimental close-level
// grouping and direct discrete-QTT bands are not part of this release.
mata:
real scalar _ddid_finite_version() return(801)

void _ddid_fs_support(real colvector S)
{
    if (rows(S)<2 | cols(S)!=1 | any(missing(S))) _error(3300)
    if (any(S[|2\rows(S)|]:<=S[|1\rows(S)-1|])) _error(3300)
}

real scalar _ddid_fs_quantile(real colvector x, real scalar p)
{
    real colvector z
    // Sort a local copy: paired bootstrap columns must never be reordered.
    z=sort(x,1)
    return(z[max((1,min((rows(z),ceil(p*rows(z))))))])
}

real matrix _ddid_fs_shape(real matrix C)
{
    real matrix R
    real scalar j
    R=C
    for(j=1;j<=cols(R);j++) {
        if(any(missing(R[,j]))) continue
        R[,j]=sort(rowmin((J(rows(R),1,1),rowmax((J(rows(R),1,0),R[,j])))),1)
        R[rows(R),j]=1
    }
    return(R)
}

real matrix _ddid_fs_moments(real matrix W)
{
    real colvector cells, ix1, ix0, a, b, c
    real matrix R
    real scalar k,n1,n0,m10,m01,m00,v10,v01,v00
    // W=(Y_pre,Y_post,D,finite covariate-cell identifier), one row per panel.
    cells=uniqrows(sort(W[,4],1)); R=J(rows(cells),11,.)
    for(k=1;k<=rows(cells);k++) {
        ix1=selectindex((W[,3]:==1):&(W[,4]:==cells[k]))
        ix0=selectindex((W[,3]:==0):&(W[,4]:==cells[k]))
        n1=rows(ix1);n0=rows(ix0)
        R[k,1..3]=(cells[k],n1,n0)
        if(n1<2 | n0<2) continue
        a=W[ix1,1];b=W[ix0,2];c=W[ix0,1]
        m10=mean(a);m01=mean(b);m00=mean(c)
        v10=mean((a:-m10):^2);v01=mean((b:-m01):^2);v00=mean((c:-m00):^2)
        R[k,4..9]=(m10,m01,m00,v10,v01,v00)
        if(min((v10,v01,v00))<=0) continue
        R[k,10]=m10+m01-m00;R[k,11]=v10*v01/v00
    }
    return(R)
}

real matrix _ddid_fs_cutpoints(real colvector S, real matrix M, real scalar r)
{
    real matrix T, cand, R
    real colvector loc, ord
    real scalar k,c,s,j,l,L0,u,dist,best
    _ddid_fs_support(S)
    L0=3*rows(M)*rows(S);loc=J(L0,1,.);j=0
    for(k=1;k<=rows(M);k++) for(c=1;c<=3;c++) for(s=1;s<=rows(S);s++) {
        j++;loc[j]=M[k,10]+sqrt(M[k,11]/M[k,6+c])*(S[s]-M[k,3+c])
    }
    R=J(rows(S)-1,3,.)
    for(j=1;j<rows(S);j++) {
        // The candidate set and its center-out order are fixed in advance.
        cand=J(L0+1,3,.)
        for(l=1;l<=L0+1;l++) {
            u=S[j]+(S[j+1]-S[j])*l/(L0+2)
            cand[l,]=(abs(l/(L0+2)-.5),l,u)
        }
        cand=sort(cand,(1,2));R[j,1]=cand[1,3];R[j,2]=0
        if(any(missing(loc))) continue
        for(l=1;l<=rows(cand);l++) {
            dist=min(abs(loc:-cand[l,3]))
            if(dist>r) { R[j,]=(cand[l,3],1,dist);break; }
        }
    }
    return(R)
}

void _ddid_fs_fit(real matrix W, real colvector S, string scalar method,
    real matrix frozen, real scalar sep, string rowvector out)
{
    real matrix M,C,CP
    real colvector mid, u,ix1,ix0,ix, vals, rawloc, celllevel, donorlevel
    real scalar N,N1,N0,k,l,j,cf,z,thr,r1,r0,fail,hasfrozen
    _ddid_fs_support(S)
    N=rows(W);N1=sum(W[,3]:==1);N0=N-N1
    if(N1==0 | N0==0 | any(missing(W))) _error(459)
    if(!any(method:==("flexible","flexible_link"))) _error(198)
    for(j=1;j<=N;j++) {
        if(min(abs(S:-W[j,1]))>1e-12*max((1,max(abs(S)))) |
           min(abs(S:-W[j,2]))>1e-12*max((1,max(abs(S))))) _error(459)
    }
    M=_ddid_fs_moments(W)
    if(any(missing(M)) | any(M[,7..9]:<=0)) _error(459)
    mid=(S[|1\rows(S)-1|]+S[|2\rows(S)|])/2
    if(sep<0) sep=.05*min(S[|2\rows(S)|]-S[|1\rows(S)-1|])*N^(-1/3)
    if(missing(sep) | sep<=0) _error(198)
    hasfrozen=rows(frozen)>0
    if(hasfrozen) {
        if(rows(frozen)!=rows(S)-1 | cols(frozen)!=1 | any(missing(frozen))) _error(503)
        if(any(frozen:<=S[|1\rows(S)-1|]) | any(frozen:>=S[|2\rows(S)|])) _error(459)
    }
    fail=any(missing(M)) | any(M[,7..9]:<=0)
    CP=(mid,J(rows(mid),1,1),J(rows(mid),1,.))
    if(method=="flexible") {
        if(hasfrozen) CP[,1]=frozen
        else CP=_ddid_fs_cutpoints(S,M,sep)
        if(any(CP[,2]:==0)) fail=1
    }
    C=(S,J(rows(S),2,.));ix1=selectindex(W[,3]:==1)
    for(j=1;j<rows(S);j++) C[j,2]=mean(W[ix1,2]:<=mid[j])
    C[rows(S),2..3]=(1,1)
    if(!any(missing(M)) & !any(M[,7..9]:<=0)) {
        for(j=1;j<rows(S);j++) {
            celllevel=J(rows(M),1,.)
            for(k=1;k<=rows(M);k++) {
                r1=M[k,2]/N1
                if(method=="flexible") {
                    z=(CP[j,1]-M[k,10])/sqrt(M[k,11])
                    ix1=selectindex((W[,3]:==1):&(W[,4]:==M[k,1]))
                    ix0=selectindex((W[,3]:==0):&(W[,4]:==M[k,1]))
                    celllevel[k]=(mean(W[ix1,1]:<=(M[k,4]+sqrt(M[k,7])*z))+
                        mean(W[ix0,2]:<=(M[k,5]+sqrt(M[k,8])*z))-
                        mean(W[ix0,1]:<=(M[k,6]+sqrt(M[k,9])*z)))
                }
                else {
                    z=(mid[j]-M[k,10])/sqrt(M[k,11])
                    donorlevel=J(rows(M),1,.)
                    for(l=1;l<=rows(M);l++) {
                        ix0=selectindex((W[,3]:==0):&(W[,4]:==M[l,1]))
                        r0=M[l,3]/N0
                        thr=M[l,5]+sqrt(M[l,8])*z
                        donorlevel[l]=mean(W[ix0,2]:<=thr)
                    }
                    celllevel[k]=donorlevel[1]+quadcross(M[,3]/N0,donorlevel:-donorlevel[1])
                }
            }
            // Difference centering preserves exact constants in weighted means.
            cf=celllevel[1]+quadcross(M[,2]/N1,celllevel:-celllevel[1])
            C[j,3]=cf
        }
    }
    st_matrix(out[1],C);st_matrix(out[2],CP[,1]);st_matrix(out[3],M)
    st_matrix(out[4],CP)
    st_numscalar(out[5],fail);st_numscalar(out[6],sep)
    st_numscalar(out[7],N);st_numscalar(out[8],N1)
}

void _ddid_fs_fit_stata(string scalar y, string scalar d, string scalar t,
    string scalar cell, string scalar grid, string scalar frozen,
    string scalar method, real scalar sep,string rowvector out)
{
    real colvector Y,D,T,X,i0,i1,S
    real matrix W,F
    Y=st_data(.,y);D=st_data(.,d);T=st_data(.,t);X=st_data(.,cell)
    i0=selectindex(T:==0);i1=selectindex(T:==1)
    if(rows(i0)!=rows(i1)) _error(459)
    W=(Y[i0],Y[i1],D[i0],X[i0]);S=st_matrix(grid)
    F=J(0,1,.);if(frozen!="") F=st_matrix(frozen)
    _ddid_fs_fit(W,S,method,F,sep,out)
}

real matrix _ddid_fs_inverse(real matrix C,real colvector S,real colvector tau)
{
    real matrix Q
    real colvector ix
    real scalar i,j
    Q=J(rows(tau),cols(C),.)
    for(j=1;j<=cols(C);j++) if(!any(missing(C[,j]))) {
        for(i=1;i<=rows(tau);i++) {
            ix=selectindex(C[,j]:>=tau[i])
            if(rows(ix)>0) Q[i,j]=S[ix[1]]
        }
    }
    return(Q)
}

real matrix _ddid_fs_point_steps(real matrix C,real colvector S)
{
    real colvector b,t
    real matrix Q
    if(any(missing(C))) return((0,1,.,S[1]-S[rows(S)],S[rows(S)]-S[1]))
    b=vec(C)
    b=uniqrows(sort((0\select(b,(b:>0):&(b:<1))\1),1))
    t=b[|2\rows(b)|];Q=_ddid_fs_inverse(C,S,t)
    return((b[|1\rows(b)-1|],t,Q[,1]-Q[,2],
        J(rows(t),1,S[1]-S[rows(S)]),J(rows(t),1,S[rows(S)]-S[1])))
}

end
