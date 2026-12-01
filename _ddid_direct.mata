version 17.0
mata:
real scalar _ddid_direct_version() return(801)

real scalar _ddid_cont_inverse(real colvector F,real colvector G,real scalar p)
{
    real colvector ix
    real scalar k,w
    if(hasmissing(F) | hasmissing(G)) return(.)
    if(p<=F[1]) return(G[1])
    if(p>F[rows(F)]) return(G[rows(G)])
    ix=selectindex(F:>=p)
    if(!rows(ix)) return(G[rows(G)])
    k=ix[1]
    if(k<2) return(G[1])
    if(F[k]==p) return(G[k])
    if(F[k]<=F[k-1]) return(.)
    w=(p-F[k-1])/(F[k]-F[k-1])
    return(G[k-1]+w*(G[k]-G[k-1]))
}

real matrix _ddid_direct_boundary(real matrix C,real colvector G,
    real matrix M,real rowvector tau)
{
    real matrix Z,R
    real colvector ix
    real scalar a
    Z=_ddid_shape_matrix(C);R=J(cols(C),2,.)
    for(a=1;a<=cols(C);a++) {
        ix=selectindex(M[,a])
        if(hasmissing(Z[ix,a])) continue
        R[a,]=(sum(tau:<=Z[ix[1],a]),sum(tau:>=Z[ix[rows(ix)],a]))
    }
    return(R)
}

real matrix _ddid_direct_quantiles(real matrix C,real colvector G,
    real matrix M,real rowvector taus)
{
    real matrix Q,Z
    real colvector ix
    real scalar a,q
    Z=_ddid_shape_matrix(C);Q=J(cols(taus),cols(C),.)
    for(a=1;a<=cols(C);a++) {
        ix=selectindex(M[,a])
        for(q=1;q<=cols(taus);q++) Q[q,a]=_ddid_cont_inverse(Z[ix,a],G[ix],taus[q])
    }
    return(Q)
}

real matrix _ddid_direct_effects(real matrix Q,real scalar A)
{
    real matrix T
    real scalar r,a,R
    R=cols(Q)/A;T=J(rows(Q),R*(A-1),.)
    for(r=0;r<R;r++) for(a=1;a<A;a++) T[,r*(A-1)+a]=Q[,r*A+1]-Q[,r*A+a+1]
    return(T)
}

// Direct quantile perturbations from common RAW CDF draws. Estimate marginal
// densities by Gaussian smoothing of shaped increments on the full declared
// computational grid, with exterior mass at endpoints (v4_10).
real matrix _ddid_qlinear_errors(real matrix C,real colvector G,
    real matrix Q,real matrix D,real scalar A,real scalar N,real scalar override,
    real matrix density,real colvector bandwidth, | string scalar ifname,
    real rowvector influence_se)
{
    real matrix Z,Delta,EQ,E,IF,left,weight
    real colvector F,mass,hit,score
    real scalar H,J,K,B,a,q,k,offset,mu,sd,iqr,h,quart1,quart3,w,r,b,c,lb,lc
    H=rows(C);J=cols(C);K=rows(Q);B=rows(D)
    if(args()<10) ifname=""
    if(ifname!="") {
        IF=st_matrix(ifname)
        if(rows(IF)<2 | cols(IF)!=H*J | hasmissing(IF)) _error(503)
        influence_se=J(1,K*(J-J/A),.)
        left=weight=J(K,J,.)
    }
    Z=_ddid_shape_matrix(C);Delta=D:-vec(C)'
    density=J(K,J,.);bandwidth=J(J,1,.);EQ=J(B,K*J,.)
    if(N<2 | missing(N)) return(J(B,K*(J-J/A),.))
    for(a=1;a<=J;a++) {
        F=Z[,a];mass=F[1] \ (F[2..H]-F[1..H-1])
        mass[H]=mass[H]+1-F[H]
        if(hasmissing(mass) | min(mass)<0) return(J(B,K*(J-J/A),.))
        mu=sum(mass:*G);sd=sqrt(sum(mass:*(G:-mu):^2));h=override
        if(h==0) {
            h=sd;quart1=quart3=.
            if(.25>F[1] & .25<F[H]) quart1=_ddid_cont_inverse(F,G,.25)
            if(.75>F[1] & .75<F[H]) quart3=_ddid_cont_inverse(F,G,.75)
            iqr=(quart3-quart1)/1.349
            if(!missing(iqr) & iqr>0) h=min((h,iqr))
            h=.9*h*N^(-.2)
        }
        if(missing(h) | h<=0) return(J(B,K*(J-J/A),.))
        bandwidth[a]=h
        for(q=1;q<=K;q++) {
            density[q,a]=sum(mass:*normalden((Q[q,a]:-G)/h))/h
            if(missing(density[q,a]) | density[q,a]<=0) continue
            hit=selectindex(G:>=Q[q,a]);if(!rows(hit)) continue
            k=hit[1];if(k==1) k=2
            offset=(a-1)*H;w=(Q[q,a]-G[k-1])/(G[k]-G[k-1])
            if(ifname!="") {
                left[q,a]=offset+k-1
                weight[q,a]=w
            }
            EQ[,(a-1)*K+q]=-((1-w)*Delta[,offset+k-1]+
                w*Delta[,offset+k])/density[q,a]
        }
    }
    E=J(B,K*(J-J/A),.)
    for(r=0;r<J/A;r++) for(a=1;a<A;a++) {
        E[,(r*(A-1)+a-1)*K+1..(r*(A-1)+a)*K]=
            EQ[,r*A*K+1..r*A*K+K]-EQ[,(r*A+a)*K+1..(r*A+a+1)*K]
        if(ifname!="") {
            b=r*A+1;c=b+a
            for(q=1;q<=K;q++) {
                lb=left[q,b];lc=left[q,c]
                if(missing(lb) | missing(lc)) continue
                // Q_b-Q_c has influence -IF_b/f_b + IF_c/f_c. Subtract
                // at the panel level so both within-panel covariance and
                // the cancellation in paired comparisons are preserved.
                score=((1-weight[q,c])*IF[,lc]+weight[q,c]*IF[,lc+1])/density[q,c] -
                      ((1-weight[q,b])*IF[,lb]+weight[q,b]*IF[,lb+1])/density[q,b]
                score=score:-score[1]
                score=score:-mean(score)
                influence_se[(r*(A-1)+a-1)*K+q]=sqrt(quadcross(score,score))/rows(IF)
            }
        }
    }
    return(E)
}

void _ddid_direct(string scalar cn,string scalar gn,string scalar dn,string scalar mn,
    real scalar A,real scalar report,real rowvector show,real rowvector calibration,
    real scalar level,string rowvector out, | string scalar algorithm,
    real scalar densitybw,real scalar N,string scalar ifname)
{
    real matrix C,G,M,Q,T,D,CB,QB,TB,E,S,TS,QS,LS,US,SES,BD,BDraw,density,FULL
    real colvector tt,si,bw
    real rowvector tau,influence_se
    real scalar H,J,B,b,q,a,crit,ok,lo,hi,status,k,index
    if(args()<11) algorithm="indirect"
    if(args()<12) densitybw=0
    if(args()<13) N=0
    if(args()<14) ifname=""
    if(algorithm!="direct" & algorithm!="indirect") _error(198)
    if(algorithm=="direct" & dn!="" & ifname=="") {
        errprintf("Direct QTT bands require the fitted panel influences.\n")
        _error(498)
    }
    C=st_matrix(cn);G=st_matrix(gn);H=rows(C);J=cols(C)
    if(A<2 | mod(J,A) | report<1 | report>J/A) _error(503)
    M=_ddid_domain_mask(G,J,mn)
    if(!cols(calibration)) calibration=show
    tt=uniqrows(sort((calibration,show)',1));tau=tt'
    Q=_ddid_direct_quantiles(C,G,M,tau);T=_ddid_direct_effects(Q,A)
    BD=J(J,9,0);BD[,1]=ceil((1::J)/A);BD[,2]=mod((0::J-1),A)
    BD[,3..4]=_ddid_direct_boundary(C,G,M,tau);BD[,9]=J(J,1,cols(tau))
    crit=.;ok=0;status=100
    S=J(2,rows(T)*cols(T),.);density=J(rows(T),J,.);bw=J(J,1,.)
    if(dn!="") {
        D=st_matrix(dn);B=rows(D);BD[,8]=J(J,1,B)
        if(B<2 | cols(D)!=H*J | hasmissing(D)) _error(503)
        E=J(B,rows(T)*cols(T),.)
        ok=!hasmissing(Q) & !any(BD[,3..4]:>0);status=103
        if(algorithm=="direct") {
            if(ok) {
                E=_ddid_qlinear_errors(C,G,Q,D,A,N,densitybw,density,bw,ifname,influence_se)
                status=104;ok=!hasmissing(E) & !hasmissing(density) & min(density)>0
            }
        }
        else {
            for(b=1;b<=B;b++) {
                CB=colshape(D[b,],H)';QB=_ddid_direct_quantiles(CB,G,M,tau)
                BDraw=_ddid_direct_boundary(CB,G,M,tau)
                BD[,5..6]=BD[,5..6]+BDraw;BD[,7]=BD[,7]+(rowsum(BDraw):>0)
                if(hasmissing(QB)) ok=0
                TB=_ddid_direct_effects(QB,A);E[b,]=vec(TB-T)'
            }
        }
        if(ok) {
            if(algorithm=="direct") S=influence_se \ (influence_se:==0)
            else S=_ddid_scale(E)
            status=105
            // No positive floor: a sample SE check does not establish the
            // maintained positive limiting-scale condition.
            ok=!hasmissing(S) & all(S[1,]:>0)
            if(ok) {
                crit=_ddid_maxt(E,S[1,],level)
                ok=!missing(crit)
            }
            if(ok) status=0
        }
    }
    QS=J(cols(show),A,.);TS=LS=US=SES=J(cols(show),A-1,.)
    lo=(report-1)*A+1;hi=report*A
    for(q=1;q<=cols(show);q++) {
        si=selectindex(tt:==show[q]);a=si[1]
        QS[q,]=Q[a,lo..hi];TS[q,]=T[a,(report-1)*(A-1)+1..report*(A-1)]
        if(ok) {
            for(b=1;b<A;b++) SES[q,b]=S[1,((report-1)*(A-1)+b-1)*rows(T)+a]
            LS[q,]=TS[q,]-crit:*SES[q,];US[q,]=TS[q,]+crit:*SES[q,]
        }
    }
    // Complete union of reported and calibration ordinates. Columns: tau,
    // effect, point, se, lower, upper, critical, status, available.
    FULL=J(rows(T)*cols(T),9,.)
    for(a=1;a<=cols(T);a++) for(k=1;k<=rows(T);k++) {
        index=(a-1)*rows(T)+k
        FULL[index,]=(tt[k],a,T[k,a],.,.,.,crit,status,ok)
        if(ok) FULL[index,4..6]=(S[1,index],T[k,a]-crit*S[1,index],T[k,a]+crit*S[1,index])
    }
    st_matrix(out[1],QS);st_matrix(out[2],TS);st_matrix(out[3],LS);st_matrix(out[4],US)
    st_matrix(out[5],SES);st_matrix(out[6],tt);st_matrix(out[7],(crit,ok,status));st_matrix(out[8],BD)
    if(cols(out)>=9) st_matrix(out[9],(tt,density))
    if(cols(out)>=10) st_matrix(out[10],((1::J),bw))
    if(cols(out)>=11) st_matrix(out[11],FULL)
}
end
