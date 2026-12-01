// ddid 0.8.1 -- finite-support full influence functions.
// Saturated cell frequencies and empirical CDFs are differentiated jointly.
// Moment derivatives vanish only after the checked support-gap restriction.
mata:
real scalar _ddid_finite_if_version() return(801)

void _ddid_finite_if_stata(string scalar y,string scalar d,string scalar t,
    string scalar id,string scalar cell,string scalar cs,string scalar ms,
    string scalar cps,string scalar method,real scalar sep,string rowvector out)
{
    real matrix W,M,C,I,A, indicators
    real colvector Y,D,T,X,ID,i0,i1,ix1,ix0,S,CP,mid,aa,bb,cc,iv,dist, levels, means, r, dev
    real scalar N,N1,N0,H,k,l,j,z,thr,a,b,c,v,r1,r0,mindist,fail
    Y=st_data(.,y);D=st_data(.,d);T=st_data(.,t);X=st_data(.,cell);ID=st_data(.,id)
    i0=selectindex(T:==0);i1=selectindex(T:==1)
    W=(Y[i0],Y[i1],D[i0],X[i0]);N=rows(W);N1=sum(W[,3]);N0=N-N1
    C=st_matrix(cs);M=st_matrix(ms);CP=st_matrix(cps);S=C[,1];H=rows(S)
    mid=(S[|1\H-1|]+S[|2\H|])/2
    I=J(N,2*H,0);A=J(H-1,3,.);fail=0
    for(j=1;j<H;j++) {
        ix1=selectindex(W[,3]:==1)
        I[ix1,j]=(N/N1)*((W[ix1,2]:<=mid[j]):-C[j,2])
        mindist=.
        if(method=="flexible") {
            levels=means=J(rows(M),1,.)
            for(k=1;k<=rows(M);k++) {
                z=(CP[j]-M[k,10])/sqrt(M[k,11])
                ix1=selectindex((W[,3]:==1):&(W[,4]:==M[k,1]))
                ix0=selectindex((W[,3]:==0):&(W[,4]:==M[k,1]))
                aa=W[ix1,1]:<=(M[k,4]+sqrt(M[k,7])*z)
                bb=W[ix0,2]:<=(M[k,5]+sqrt(M[k,8])*z)
                cc=W[ix0,1]:<=(M[k,6]+sqrt(M[k,9])*z)
                a=mean(aa);b=mean(bb);c=mean(cc)
                levels[k]=a+b-c;means[k]=a
                I[ix1,H+j]=(N/N1)*(aa:-a)
                I[ix0,H+j]=(N*M[k,2]/(N1*M[k,3]))*((bb:-b)-(cc:-c))
                for(l=1;l<=3;l++) {
                    dist=abs(M[k,10]:+sqrt(M[k,11]/M[k,6+l])*(S:-M[k,3+l]):-CP[j])
                    mindist=min((mindist,min(dist)))
                }
            }
            r=M[,2]/N1;dev=levels:-levels[1]
            dev=dev:-quadcross(r,dev)
            for(k=1;k<=rows(M);k++) {
                ix1=selectindex((W[,3]:==1):&(W[,4]:==M[k,1]))
                I[ix1,H+j]=I[ix1,H+j]:+(N/N1)*dev[k]
            }
            A[j,]=(CP[j],mindist>sep,mindist)
        }
        else {
            ix0=selectindex(W[,3]:==0);indicators=J(N0,rows(M),.)
            for(k=1;k<=rows(M);k++) {
                z=(mid[j]-M[k,10])/sqrt(M[k,11])
                for(l=1;l<=rows(M);l++) {
                    dist=selectindex(W[ix0,4]:==M[l,1])
                    thr=M[l,5]+sqrt(M[l,8])*z
                    indicators[dist,k]=W[ix0[dist],2]:<=thr
                    // Only observed positive-mass source values are atoms.
                    iv=abs(M[k,10]:+sqrt(M[k,11]/M[l,8])*(W[ix0[dist],2]:-M[l,5]):-mid[j])
                    mindist=min((mindist,min(iv)))
                }
            }
            levels=colsum(indicators)'/N0;r=M[,2]/N1
            for(k=1;k<=rows(M);k++) {
                ix1=selectindex((W[,3]:==1):&(W[,4]:==M[k,1]))
                I[ix1,H+j]=J(rows(ix1),1,(N/N1)*quadcross(r,levels[k]:-levels))
            }
            I[ix0,H+j]=(N/N0)*(indicators:-levels')*r
            A[j,]=(mid[j],mindist>sep,mindist)
        }
        if(A[j,2]!=1) fail=1
    }
    if(any(missing(I))) _error(459)
    st_matrix(out[1],I);st_matrix(out[2],ID[i0]);st_matrix(out[3],A)
    st_numscalar(out[4],fail);st_numscalar(out[5],min(M[,7..9]))
}
end
