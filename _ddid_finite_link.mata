version 17.0
mata:
real scalar _ddid_finite_link_version() return(801)

// Only observed donor-recipient pairs matter under the common-link model.
// Zero-mass values in the declared support must not create artificial atoms.
// Sample separation is a diagnostic, not evidence that the model is correct.
void _ddid_finite_link_stata(string scalar yn,string scalar dn,string scalar tn,
    string scalar idn,string scalar mn,string scalar vn,string scalar sn,
    real scalar sep,real scalar vf,real scalar mb,real scalar vb,
    string rowvector out)
{
    real colvector y,d,t,id,m,v,pre,post,ti,ci,S,mu,va,donor,transport,
        a,iv,centered_donor,dev,mid,uid
    real matrix C,I,A
    real scalar N,N1,N0,H,j,k,cf,aa,md,failed,nfloor,nclip,minv
    y=st_data(.,yn);d=st_data(.,dn);t=st_data(.,tn);id=st_data(.,idn)
    m=st_data(.,mn);v=st_data(.,vn);S=st_matrix(sn)
    _ddid_fs_support(S)
    if(hasmissing((y,d,t,id,m,v)) | min(v)<=0 | vf<=0 | mb<=0 | vb<=vf) _error(459)
    pre=selectindex(t:==0);post=selectindex(t:==1)
    if(rows(pre)!=rows(post) | any(id[pre]:!=id[post])) _error(459)
    N=rows(post);uid=id[post];H=rows(S)
    ti=selectindex(d[post]:==1);ci=selectindex(d[post]:==0)
    N1=rows(ti);N0=rows(ci)
    if(N1<2 | N0<2) _error(2001)
    for(k=1;k<=rows(y);k++)
        if(min(abs(S:-y[k]))>1e-12*max((1,max(abs(S))))) _error(459)
    minv=min(v);nfloor=sum((v:<vf):|(v:>vb));nclip=sum(abs(m):>mb)
    m=rowmin((J(rows(m),1,mb),rowmax((J(rows(m),1,-mb),m))))
    v=rowmin((J(rows(v),1,vb),rowmax((J(rows(v),1,vf),v))))
    mu=m[post];va=v[post]
    donor=(y[post[ci]]-mu[ci]):/sqrt(va[ci])
    mid=(S[|1\H-1|]+S[|2\H|])/2
    if(sep<0) sep=.05*min(S[|2\H|]-S[|1\H-1|])*N^(-1/3)
    if(missing(sep) | sep<=0) _error(198)
    C=(S,J(H,2,.));I=J(N,2*H,0);A=J(H-1,3,.);failed=0
    for(j=1;j<H;j++) {
        iv=y[post[ti]]:<=mid[j]
        C[j,2]=sum(iv)/N1
        I[ti,j]=(N/N1)*(iv:-C[j,2])
        a=J(N1,1,.);centered_donor=J(N0,1,0);md=.
        for(k=1;k<=N1;k++) {
            transport=mu[ti[k]]:+sqrt(va[ti[k]])*donor
            md=min((md,min(abs(transport:-mid[j]))))
            iv=transport:<=mid[j];aa=sum(iv)/N0;a[k]=aa
            // Center each indicator vector before summing. If constant,
            // this is exactly zero, without any arbitrary scale threshold.
            centered_donor=centered_donor+(iv:-aa)
        }
        dev=a:-a[1];cf=a[1]+sum(dev)/N1
        C[j,3]=cf
        I[ti,H+j]=(N/N1)*(dev:-sum(dev)/N1)
        I[ci,H+j]=(N/N0)*centered_donor/N1
        A[j,]=(mid[j],md>sep,md)
        if(md<=sep | missing(md)) failed=1
    }
    C[H,2..3]=(1,1)
    st_matrix(out[1],C);st_matrix(out[2],I);st_matrix(out[3],uid)
    st_matrix(out[4],A);st_numscalar(out[5],sep);st_numscalar(out[6],failed)
    st_numscalar(out[7],minv);st_numscalar(out[8],N);st_numscalar(out[9],N1)
    st_matrix(out[10],(nfloor,nclip))
}
end
