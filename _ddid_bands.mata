version 17.0
mata:
real scalar _ddid_bands_version() return(801)

// A prespecified tolerance is checked on the entire supplied band grid.
real scalar _ddid_pair_agreement(real matrix limits,real scalar tolerance)
{
    if(hasmissing(limits) | !rows(limits)) return(.)
    return(all(limits[,1]:>-tolerance) & all(limits[,2]:<tolerance))
}

real matrix _ddid_pair_subset(real matrix table,real rowvector show)
{
    real matrix result
    real colvector ix
    real scalar q
    result=J(0,cols(table),.)
    for(q=1;q<=cols(show);q++) {
        ix=selectindex(table[,1]:==show[q])
        if(rows(ix)!=1) _error(503)
        result=result \ table[ix,.]
    }
    return(result)
}

real scalar _ddid_empquant(real colvector x, real scalar p)
{
    real colvector z
    if (rows(x)==0) return(.)
    z=sort(x,1)
    return(z[max((1,min((rows(z),ceil(rows(z)*p)))))])
}

// Multiplier standard deviation. Codes 0=positive SD, 2=no variation.
// When available the analytic influence-function SD replaces Monte Carlo SD.
// No arbitrary positive scale floor is imposed.
real matrix _ddid_scale(real matrix E)
{
    real matrix S
    real scalar j
    S=J(2,cols(E),0)
    for(j=1;j<=cols(E);j++) {
        S[1,j]=sqrt(variance(E[,j]))
        if(S[1,j]==0) S[2,j]=2
    }
    return(S)
}

real scalar _ddid_maxt(real matrix E,real rowvector s,real scalar level)
{
    real colvector keep
    keep=selectindex(s':>0)
    if(rows(keep)==0) return(0)
    return(_ddid_empquant(rowmax(abs(E[,keep']:/s[keep'])),level))
}

// Each marginal has a frozen inversion interval. CDF calibration and shaping
// use the full computational grid, including nodes outside this interval.
real matrix _ddid_domain_mask(real colvector G,real scalar A,string scalar name)
{
    real matrix M,D
    real scalar a
    M=J(rows(G),A,1)
    if(name=="") return(M)
    D=st_matrix(name)
    if(rows(D)!=A | cols(D)!=2 | hasmissing(D)) _error(503)
    for(a=1;a<=A;a++) {
        if(D[a,1]>=D[a,2]) _error(459)
        M[,a]=(G:>=D[a,1]):&(G:<=D[a,2])
        if(sum(M[,a])<2) _error(459)
    }
    return(M)
}

real matrix _ddid_effect_mask(real matrix M,real scalar A)
{
    real matrix K
    real scalar r,a,R,H
    H=rows(M); R=cols(M)/A; K=J(H,(A-1)*R,0)
    for(r=0;r<R;r++) for(a=1;a<A;a++)
        K[,r*(A-1)+a]=M[,r*A+1]:&M[,r*A+a+1]
    return(K)
}

real scalar _ddid_masked_critical(real matrix E,real matrix S,
    real matrix M,real scalar level)
{
    real colvector ix
    ix=selectindex(vec(M))
    if(rows(ix)==0) return(.)
    return(_ddid_maxt(E[,ix'],S[1,ix'],level))
}

// CFMW Definition 2 on the finite retained domain: the first crossing node,
// with sup(domain) when the crossing set is empty.  No interpolation, earlier
// node, or artificial infinite endpoint is inserted.
real scalar _ddid_grid_inverse(real colvector F,real colvector G,real scalar q)
{
    real colvector ix
    ix=selectindex(F:>=q)
    return(rows(ix) ? G[ix[1]] : G[rows(G)])
}

// CDF columns are grouped in reports: factual, counterfactual methods.
real matrix _ddid_contrasts(real matrix E,real scalar H,real scalar A)
{
    real matrix V
    real scalar r,a,k,R
    R=cols(E)/(H*A)
    if(R!=floor(R)) _error(503)
    V=J(rows(E),H*(A-1)*R,.)
    k=0
    for(r=0;r<R;r++) for(a=1;a<A;a++) {
        V[,k*H+1..(k+1)*H]=E[,r*A*H+1..r*A*H+H]-
            E[,(r*A+a)*H+1..(r*A+a+1)*H]
        k++
    }
    return(V)
}

void _ddid_bands(string scalar cn, string scalar gn, string scalar dn,
    real rowvector taus, real scalar level, real scalar gc, real scalar fc,
    real scalar delta, real scalar radius, string scalar jcn,
    string scalar jdn, string rowvector out, string scalar mn,
    string scalar jmn,real scalar knownsupport,real scalar continuous, | string scalar sn,
    real scalar factualdiscrete)
{
    real matrix C,G,D,E,L,U,SE,Q,QL,QU,QT,QTL,QTU,V,TR,CP,JC,JD,JE
    real matrix S,JS,SS,DE,DS,JDE,JDS,DT,DL,DU,DSE,DSS,QLI,QUI,QE,QTLI,QTUI,QTE
    real matrix M,DM,JM,JDM,QBL,QBU,QTBL,QTBU,IM
    real colvector cmx,ix,diff,CE,inside,ci,mesh,LE,UE
    real scalar H,A,B,j,k,q,nq,rad,crit,dcrit,empty,cp,cpr,cps,mcs,a,finite
    if(args()<18) factualdiscrete=0
    C=st_matrix(cn); G=st_matrix(gn)
    if (cols(G)>1 & rows(G)==1) G=G'
    H=rows(C); A=cols(C); B=0; nq=cols(taus)
    if(H<2 | A<2 | rows(G)!=H | cols(G)!=1 | hasmissing(C) | hasmissing(G)) _error(503)
    if(min(G[2..H]-G[1..H-1])<=0) _error(198)
    if(gc<0 | gc>A | fc<0 | fc>A | gc==1 | fc==1) _error(198)
    // Shape and calibrate on the full computational grid. The narrower
    // frozen marginal domains govern inversion only (v4_10).
    IM=_ddid_domain_mask(G,A,mn); M=J(H,A,1); DM=_ddid_effect_mask(M,A)
    mesh=J(A,1,0)
    if(continuous & !knownsupport) for(a=1;a<=A;a++) {
        ix=selectindex(IM[,a])
        mesh[a]=max(G[ix[2..rows(ix)]]-G[ix[1..rows(ix)-1]])
    }
    L=U=SE=SS=J(H,A,.)
    Q=QL=QU=QLI=QUI=QE=J(nq,A,.)
    QT=QTL=QTU=QTLI=QTUI=QTE=J(nq,A-1,.)
    QBL=QBU=J(nq,A,.)
    QTBL=QTBU=J(nq,A-1,.)
    DT=DL=DU=DSE=DSS=J(H,A-1,.)
    for(a=2;a<=A;a++) DT[,a-1]=C[,1]-C[,a]
    V=J(nq,1,0); TR=J(nq,A,0); CE=J(A,1,0)
    CP=J(H,4,.); CP[,1]=G
    rad=crit=dcrit=cp=cpr=cps=mcs=.; empty=0
    if(dn!="") {
        D=st_matrix(dn); B=rows(D)
        if(cols(D)!=H*A | B<2 | hasmissing(D)) _error(503)
        E=D:-vec(C)'; S=_ddid_scale(E)
        if(args()>=17) if(sn!="") {
            SE=st_matrix(sn)
            if(rows(SE)!=H | cols(SE)!=A | hasmissing(SE) | min(SE)<0) _error(503)
            S[1,]=vec(SE)'; S[2,]=2:*(S[1,]:==0)
        }
        for(a=1;a<=A;a++) {
            SE[,a]=S[1,(a-1)*H+1..a*H]'
            SS[,a]=S[2,(a-1)*H+1..a*H]'
        }
        DE=_ddid_contrasts(E,H,A); DS=_ddid_scale(DE)
        for(a=1;a<A;a++) {
            DSE[,a]=DS[1,(a-1)*H+1..a*H]'
            DSS[,a]=DS[2,(a-1)*H+1..a*H]'
        }
        crit=_ddid_masked_critical(E,S,M,level)
        ix=selectindex(vec(M))
        rad=crit*max(S[1,ix']); mcs=sqrt(level*(1-level)/B)
        if(gc>0 & fc>0) {
            ci=selectindex(M[,gc]:&M[,fc])
            if(rows(ci)) {
                diff=C[ci,gc]-C[ci,fc]
                cmx=rowmax(abs(D[,(gc-1)*H:+ci']-
                    D[,(fc-1)*H:+ci']:-diff'))
                cps=max(abs(diff)); cpr=_ddid_empquant(cmx,level)
                cp=(1+sum(cmx:>=cps))/(B+1)
                CP[ci,2..4]=(diff,diff:-cpr,diff:+cpr)
            }
        }
    }
    if(jcn!="") {
        if(dn=="") _error(198)
        JC=st_matrix(jcn); JD=st_matrix(jdn)
        if(rows(JC)!=H | mod(cols(JC),A)!=0 | cols(JD)!=rows(JC)*cols(JC) |
            rows(JD)!=B | hasmissing(JC) | hasmissing(JD)) _error(503)
        JE=JD:-vec(JC)'; JS=_ddid_scale(JE)
        JM=J(H,cols(JC),1)
        JDM=_ddid_effect_mask(JM,A)
        crit=_ddid_masked_critical(JE,JS,JM,level)
        ix=selectindex(vec(JM)); rad=crit*max(JS[1,ix'])
    }
    if(radius>=0 & radius<.) {
        // Internal deterministic-radius interface retained for validation.
        rad=radius; crit=.; L=C:-rad; U=C:+rad
    }
    else if(crit<.) {
        L=C:-crit:*SE; U=C:+crit:*SE
        for(a=1;a<=A;a++) for(j=1;j<=H;j++) if(SS[j,a]==2) {
            L[j,a]=0; U[j,a]=1
        }
    }
    if(rad<.) {
        // Structural only for a complete known finite support, never for a
        // continuous numerical search grid or estimated percentile interval.
        if(knownsupport) {L[H,]=J(1,A,1);U[H,]=J(1,A,1);}
        if(gc>0) {
            L[,gc]=L[,gc]:-delta; U[,gc]=U[,gc]:+delta
        }
        // Shape the endpoints on the same full computational grid as the
        // point curve. Unknown zero-scale coordinates retain [0,1] after
        // range restriction; they are not declared population constants.
        for(a=1;a<=A;a++) {
            ix=selectindex(M[,a])
            LE=rowmin((J(rows(ix),1,1),rowmax((J(rows(ix),1,0),L[ix,a]))))
            UE=rowmin((J(rows(ix),1,1),rowmax((J(rows(ix),1,0),U[ix,a]))))
            L[ix,a]=_ddid_shape_vector(LE)
            U[ix,a]=_ddid_shape_vector(UE)
            // Shape-only bands also cover rearranged signed working targets.
            // Intersecting with monotonicity of the RAW curve would impose an
            // additional correct-CDF restriction and is deliberately omitted.
            CE[a]=any(L[ix,a]:>U[ix,a])
        }
        empty=sum(CE)
    }
    // Preserve raw CDFs and raw paired draws for calibration; shape reported
    // point estimates only after all maxima and diagnostics are computed.
    for(a=1;a<=A;a++) {
        ix=selectindex(M[,a]); C[ix,a]=_ddid_shape_vector(C[ix,a])
    }
    for(a=2;a<=A;a++) {
        DT[,a-1]=C[,1]-C[,a]
        if(rad<.) {
            // CDF effects inherit the same joint CDF band; no fourth band
            // method or separately calibrated CDF-effect family is used.
            DL[,a-1]=L[,1]-U[,a]
            DU[,a-1]=U[,1]-L[,a]
        }
    }
    dcrit=crit
    // Values outside the relevant domains are deliberately not bands.
    for(a=1;a<=A;a++) {
        ix=selectindex(!M[,a])
        if(rows(ix)) {
            L[ix,a]=J(rows(ix),1,.)
            U[ix,a]=J(rows(ix),1,.)
            SE[ix,a]=J(rows(ix),1,.)
            SS[ix,a]=J(rows(ix),1,.)
        }
    }
    for(a=1;a<A;a++) {
        ix=selectindex(!DM[,a])
        if(rows(ix)) {
            DL[ix,a]=J(rows(ix),1,.)
            DU[ix,a]=J(rows(ix),1,.)
            DSE[ix,a]=J(rows(ix),1,.)
            DSS[ix,a]=J(rows(ix),1,.)
        }
    }
    for(q=1;q<=nq;q++) {
        finite=(rad<.)
        for(a=1;a<=A;a++) {
            inside=selectindex(IM[,a])
            ix=selectindex(C[inside,a]:>=taus[q])
            if(rows(ix)==0) {
                Q[q,a]=G[inside[rows(inside)]]
                TR[q,a]=1
            }
            else {
                k=ix[1]
                Q[q,a]=G[inside[k]]
                if(k==1) TR[q,a]=-1
                // Continuous point quantiles use the same interpolation as
                // the studentized routes; changing a band must not change
                // the fitted QTT. Known support retains the left inverse.
                if(continuous & !knownsupport & !(factualdiscrete & a==1) & k>1) {
                    if(C[inside[k],a]>C[inside[k-1],a])
                        Q[q,a]=G[inside[k-1]]+
                            (taus[q]-C[inside[k-1],a])/
                            (C[inside[k],a]-C[inside[k-1],a])*
                            (G[inside[k]]-G[inside[k-1]])
                }
            }
            if(rad<.) {
                QE[q,a]=(CE[a]>0)
                QLI[q,a]=0
                QUI[q,a]=0
                if(CE[a]) {
                    finite=0
                    continue
                }
                inside=selectindex(IM[,a])
                QL[q,a]=_ddid_grid_inverse(U[inside,a],G[inside],taus[q])
                QU[q,a]=_ddid_grid_inverse(L[inside,a],G[inside],taus[q])
                // Record grid-boundary diagnostics before outward numerical
                // corrections or open-tail markers change the endpoints.
                QBL[q,a]=(QL[q,a]==G[inside[1]] | QL[q,a]==G[inside[rows(inside)]])
                QBU[q,a]=(QU[q,a]==G[inside[1]] | QU[q,a]==G[inside[rows(inside)]])
                // The numerical inverse is restricted; ordinary quantile
                // bounds outside an unknown tail must remain open.
                if(!knownsupport) {
                    QLI[q,a]=(taus[q]<=U[inside[1],a])
                    QUI[q,a]=(taus[q]>L[inside[rows(inside)],a])
                    if(QLI[q,a]) QL[q,a]=.
                    if(QUI[q,a]) QU[q,a]=.
                }
                // Nodal CDF bounds imply an ordinary quantile lies between
                // crossing nodes. Correct each marginal lower bound once;
                // QTT bounds below then subtract these opposite endpoints.
                if(QL[q,a]<.) QL[q,a]=QL[q,a]-mesh[a]
            }
        }
        V[q]=finite
        for(a=2;a<=A;a++) {
            QT[q,a-1]=Q[q,1]-Q[q,a]
            if(rad<.) {
                QTE[q,a-1]=(QE[q,1] | QE[q,a])
                QTLI[q,a-1]=(QLI[q,1] | QUI[q,a])
                QTUI[q,a-1]=(QUI[q,1] | QLI[q,a])
                if(!QTE[q,a-1]) {
                    QTL[q,a-1]=QL[q,1]-QU[q,a]
                    QTU[q,a-1]=QU[q,1]-QL[q,a]
                    QTBL[q,a-1]=(QBL[q,1] | QBU[q,a])
                    QTBU[q,a-1]=(QBU[q,1] | QBL[q,a])
                }
            }
        }
    }
    st_matrix(out[1],C); st_matrix(out[2],L); st_matrix(out[3],U)
    st_matrix(out[4],SE); st_matrix(out[5],Q); st_matrix(out[6],QL)
    st_matrix(out[7],QU); st_matrix(out[8],QT); st_matrix(out[9],QTL)
    st_matrix(out[10],QTU); st_matrix(out[11],V); st_matrix(out[12],TR)
    st_matrix(out[13],CP); st_matrix(out[14],SS)
    st_matrix(out[15],QLI); st_matrix(out[16],QUI); st_matrix(out[17],QE)
    st_matrix(out[18],QTLI); st_matrix(out[19],QTUI); st_matrix(out[20],QTE)
    st_matrix(out[21],DT); st_matrix(out[22],DL); st_matrix(out[23],DU)
    st_matrix(out[24],DSE); st_matrix(out[25],DSS)
    st_matrix(out[26],QBL); st_matrix(out[27],QBU)
    st_matrix(out[28],QTBL); st_matrix(out[29],QTBU)
    st_local("ddid_radius",strofreal(rad,"%24.17g"))
    st_local("ddid_critical",strofreal(crit,"%24.17g"))
    st_local("ddid_dte_critical",strofreal(dcrit,"%24.17g"))
    st_local("ddid_reps",strofreal(B)); st_local("ddid_mcse",strofreal(mcs,"%24.17g"))
    st_local("ddid_cmp_p",strofreal(cp,"%24.17g"))
    st_local("ddid_cmp_rad",strofreal(cpr,"%24.17g"))
    st_local("ddid_cmp_stat",strofreal(cps,"%24.17g"))
    st_local("ddid_empty",strofreal(empty))
}
end
