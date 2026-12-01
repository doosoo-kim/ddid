// ddid 0.8.1 -- matrix alignment and mixture influence calculations
mata:
string scalar _ddid_stack_version() return("0.8.1")
void _ddid_result_stripe(string scalar name,real scalar h,real scalar a,
    real scalar reports,string scalar methods)
{
    string matrix stripe
    string rowvector names
    real scalar s,m,j,k
    names=("factual",tokens(methods));stripe=J(h*a*reports,2,"");k=0
    for(s=1;s<=reports;s++) for(m=1;m<=a;m++) for(j=1;j<=h;j++) {
        k++;stripe[k,1]="r"+strofreal(s)+"_"+names[m]
        stripe[k,2]="y"+strofreal(j)
    }
    st_matrixcolstripe(name,stripe)
}
void _ddid_embed_if(string scalar dest, string scalar src, string scalar id,
    string scalar master, real scalar j, real scalar m, real scalar a,
    real scalar h, real scalar scale)
{
    real matrix D,S
    real colvector I,M,ix
    real scalar r,c
    D=st_matrix(dest); S=st_matrix(src); I=st_matrix(id); M=st_matrix(master)
    for(r=1;r<=rows(I);r++) {
        ix=selectindex(M:==I[r]); if(rows(ix)!=1) _error(459)
        c=(j-1)*a*h
        D[ix,c+1..c+h]=scale*S[r,1..h]
        D[ix,c+m*h+1..c+(m+1)*h]=scale*S[r,h+1..2*h]
    }
    st_matrix(dest,D)
}
void _ddid_embed_count(string scalar dest,string scalar id,string scalar master,real scalar j)
{
    real matrix D
    real colvector I,M,ix
    real scalar r
    D=st_matrix(dest);I=st_matrix(id);M=st_matrix(master)
    for(r=1;r<=rows(I);r++) {
        ix=selectindex(M:==I[r]);if(rows(ix)!=1) _error(459)
        D[ix,j]=1
    }
    st_matrix(dest,D)
}
void _ddid_agg_groups(string scalar meta,string scalar out,string scalar kind)
{
    real matrix M
    real scalar k
    M=st_matrix(meta)
    k=(kind=="event" ? 5 : (kind=="cohort" ? 2 : 3))
    st_matrix(out,kind=="overall" ? 0 : uniqrows(sort(M[,k],1)))
}
void _ddid_aggregate_if(string scalar src,string scalar curves,string scalar agg,
    string scalar counts,string scalar waves,string scalar meta,string scalar out,string scalar selected,
    string scalar design,
    real scalar a,real scalar h,real scalar n)
{
    real matrix S,C,A,T,W,M,R
    real colvector mass_if
    real rowvector js
    real scalar i,j,total,w
    S=st_matrix(src);C=st_matrix(curves);A=st_matrix(agg)
    T=st_matrix(counts);W=st_matrix(waves);M=st_matrix(meta);js=strtoreal(tokens(selected))
    total=sum(M[js,9]);R=J(n,h*a,0)
    for(i=1;i<=cols(js);i++) {
        j=js[i];w=M[j,9]/total
        R=R+w*S[,(j-1)*a*h+1..j*a*h]
        // Panel masses are counts; RCS masses are within-wave shares. The
        // RCS term includes estimation of each wave-count denominator.
        if(design=="rcs") mass_if=(n/M[j,8])*(T[,j]-M[j,9]*W[,j])
        else mass_if=n*T[,j]
        R=R+(mass_if/total)*(vec(C[,(j-1)*a+1..j*a]-A))'
    }
    st_matrix(out,R)
}
void _ddid_multiplier(string scalar curves,string scalar influence,string scalar out,
    real scalar reps,real scalar seed,string scalar groups)
{
    real matrix C,I,D
    real colvector G,u,ix
    real scalar b,j,n
    C=st_matrix(curves);I=st_matrix(influence);n=rows(I)
    if(groups!="") {
        G=st_matrix(groups);u=uniqrows(sort(G,1))
        for(j=1;j<=rows(u);j++) {
            ix=selectindex(G:==u[j]);I[ix,]=I[ix,]:-mean(I[ix,])
        }
    }
    else I=I:-mean(I)
    D=J(reps,cols(I),.)
    for(b=1;b<=reps;b++) {
        rseed(mod(seed+104729*b,2147483646)+1)
        D[b,]=vec(C)'+rnormal(1,n,0,1)*I/n
    }
    st_matrix(out,D)
}
end
