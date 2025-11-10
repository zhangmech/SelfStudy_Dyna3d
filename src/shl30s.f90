      subroutine shl30s(cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic material with  kinematic hardening
c
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 sign11(128),sig33s(128),da4(128),
     2 da5(128),da6(128),t456(128),d1d2(128),da1(128),
     3 da2(128),da3(128),deps(128),ak2(128),
     4 aj2(128),depn(128),aks(128),scl1(128),scle(128),depi(128),
     5 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128),
     6 epslst(128),epsnew(128),sg3new(128),sg3old(128),
     7 sg3lst(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),  ep(128),epx1(128),epx2(128),
     3 epx4(128),epx5(128),epx6(128),eps1(128),eps2(128),xlampr(128),
     a epx3(128),aux(128,39),
     b    eta1(128),eta2(128),eta4(128),etat1(128),etat2(128),
     1          etat4(128),phib(128),r(128),
     2          xlamkp1(128),gamht11(128),gamht12(128),
     3          gamht22(128),gamht33(128),
     4          ahat(128),bhat(128),bkfac(128)
      common/aux18/dd(128),def(128)
      common/aux19/
     1 sign0(128),sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
c
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/double/iprec,ncpw,unit
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/shlopt/istrn,istupd,ibelyt,miter
      dimension  cm(1)
c
      data sixth/0.1666666666667/
      data two3/0.6666666666667/
      data sqtwo3/0.8164965809/
      data third/0.3333333333333/
c
      mx=48*(mxt(lft)-1)
      qh=cm(mx+26)
      qb=cm(mx+21)
      qs=cm(mx+11)
      ym=cm(mx+1)
      pr=cm(mx+6)
      ss=cm(mx+2)
      qbqh=qb*qh
      qa  =1.-qb
      qaqh = qa*qh
      ymod=ym
      gmod=capa*ym/(2*(1.+pr))
      g=ym/(1.+pr)
      blk=-ym/(1.-2.*pr)
      sndspt=.66666666666667*g+third*blk
      sndspt=ym/(1.-pr**2)
      sndspd=max(sndspt,sndspd)
c
      if (qb.lt.0.9999999.and.ibelyt.le.1) then
c
      do 10 i=lft,llt
      epx3(i)=-epx1(i)-epx2(i)
      a11(i) =epx1(i)*s11(i)+epx4(i)*s12(i)+epx6(i)*s13(i)
      a12(i) =epx1(i)*s21(i)+epx4(i)*s22(i)+epx6(i)*s23(i)
      a13(i) =epx1(i)*s31(i)+epx4(i)*s32(i)+epx6(i)*s33(i)
      a21(i) =epx4(i)*s11(i)+epx2(i)*s12(i)+epx5(i)*s13(i)
      a22(i) =epx4(i)*s21(i)+epx2(i)*s22(i)+epx5(i)*s23(i)
      a23(i) =epx4(i)*s31(i)+epx2(i)*s32(i)+epx5(i)*s33(i)
      a31(i) =epx6(i)*s11(i)+epx5(i)*s12(i)+epx3(i)*s13(i)
      a32(i) =epx6(i)*s21(i)+epx5(i)*s22(i)+epx3(i)*s23(i)
      a33(i) =epx6(i)*s31(i)+epx5(i)*s32(i)+epx3(i)*s33(i)
   10 continue
      do 20 i=lft,llt
      epx1(i)=s11(i)*a11(i)+s12(i)*a21(i)+s13(i)*a31(i)
      epx2(i)=s21(i)*a12(i)+s22(i)*a22(i)+s23(i)*a32(i)
      epx4(i)=s11(i)*a12(i)+s12(i)*a22(i)+s13(i)*a32(i)
      epx5(i)=s21(i)*a13(i)+s22(i)*a23(i)+s23(i)*a33(i)
      epx6(i)=s11(i)*a13(i)+s12(i)*a23(i)+s13(i)*a33(i)
   20 continue
      endif
      if (ibelyt.eq.0) then
      do 25 i=lft,llt
      sign0(i)=sign3(i)+ym*d3(i)
      sign3(i)=sign0(i)
   25 continue
      endif
      d11 = ym/(1. - pr**2)
      d12 = pr*d11
      d22 = d11
      d33 = ym/(2.0*(1. + pr))
      do 30 i=lft,llt
      eyld(i)=qs
      etanmd(i)=qh
      sig5(i) = capa*d33*d5(i) + sig5(i)
      sig6(i) = capa*d33*d6(i) + sig6(i)
c
      cb(i)=ss
c
      t1(i) = d11*d1(i) + d12*d2(i) + sig1(i)
      t2(i) = d12*d1(i) + d22*d2(i) + sig2(i)
      t4(i) = d33*d4(i) + sig4(i)
      eta1(i) = t1(i) - epx1(i)
      eta2(i) = t2(i) - epx2(i)
      eta4(i) = t4(i) - epx4(i)
      r(i) = sqrt(2./3.)*(qs + qbqh*ep(i))
      phib(i) = sixth*(eta1(i) + eta2(i))**2 +
     1              0.5*(eta2(i) - eta1(i))**2 + 2.0*eta4(i)*eta4(i)
c
   30 continue
c
      do 34 i=lft,llt
      ak2(i) = phib(i) - r(i)**2
      scle(i) = .50 + sign(0.5*unit,ak2(i))
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
   34 continue
      scl = 0.
      do 40 i=lft,llt
   40 scl=scl+scle(i)
      if (nint(scl).eq.0.) then
      do 46 i=lft,llt
      ebar(i)=ymod
      sig1(i) = d11*d1(i) + d12*d2(i) + sig1(i)
      sig2(i) = d12*d1(i) + d22*d2(i) + sig2(i)
      sig3(i) = 0.0
      sig4(i) = d33*d4(i) + sig4(i)
      d3(i) = -pr/ym*(sig1(i) + sig2(i)) - (eps1(i) + eps2(i))
c
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   46 continue
      go to 75
      endif
      alfaht = ym/(3.*(1. - pr)) + two3*qaqh
      betaht = ym/(1. + pr) + two3*qaqh
      call lamex3(eta1,eta2,eta4,r,scle,alfaht,betaht,ym,
     1                 lft,llt,xlamkp1)
c
      do 60 i=lft,llt
      ahat(i) = 1./(1. + alfaht*xlamkp1(i))
      bhat(i) = 1./(1. + betaht*xlamkp1(i))
      gamht11(i) = 0.5*( ahat(i) + bhat(i) )
      gamht12(i) = 0.5*( ahat(i) - bhat(i) )
      gamht22(i) = gamht11(i)
      gamht33(i) = bhat(i)
      etat1(i) = gamht11(i)*eta1(i) + gamht12(i)*eta2(i)
      etat2(i) = gamht12(i)*eta1(i) + gamht22(i)*eta2(i)
      etat4(i) = gamht33(i)*eta4(i)
      eta1(i) = etat1(i)
      eta2(i) = etat2(i)
      eta4(i) = etat4(i)
   60 continue
      do 70 i=lft,llt
      ebar(i)=scle(i)*qh + (1.-scle(i))*ymod
      bkfac(i) = two3*xlamkp1(i)*qaqh
      epx1(i) = epx1(i) + bkfac(i)*eta1(i)
      epx2(i) = epx2(i) + bkfac(i)*eta2(i)
      epx4(i) = epx4(i) + bkfac(i)*eta4(i)
      sig1(i) = eta1(i) + epx1(i)
      sig2(i) = eta2(i) + epx2(i)
      sig3(i) = 0.0
      sig4(i) = eta4(i) + epx4(i)
      phib(i) = two3*(eta1(i)**2 - eta1(i)*eta2(i)
     1                + eta2(i)**2) + 2.*eta4(i)**2
      ep(i) = ep(i) + xlamkp1(i)*sqrt(two3*phib(i))
      eps1(i) = eps1(i) + xlamkp1(i)*(two3*eta1(i) - third*eta2(i))
      eps2(i) = eps2(i) + xlamkp1(i)*(-third*eta1(i) + two3*eta2(i))
      d3(i) = -pr/ym*(sig1(i) + sig2(i)) - (eps1(i) + eps2(i))
c
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   70 continue
c
   75 if (qb.lt.0.9999999.and.ibelyt.le.1) then
      do 80 i=lft,llt
      epx3(i)=-epx1(i)-epx2(i)
      a11(i)=epx1(i)*s11(i)+epx4(i)*s21(i)+epx6(i)*s31(i)
      a12(i)=epx1(i)*s12(i)+epx4(i)*s22(i)+epx6(i)*s32(i)
      a13(i)=epx1(i)*s13(i)+epx4(i)*s23(i)+epx6(i)*s33(i)
      a21(i)=epx4(i)*s11(i)+epx2(i)*s21(i)+epx5(i)*s31(i)
      a22(i)=epx4(i)*s12(i)+epx2(i)*s22(i)+epx5(i)*s32(i)
      a23(i)=epx4(i)*s13(i)+epx2(i)*s23(i)+epx5(i)*s33(i)
      a31(i)=epx6(i)*s11(i)+epx5(i)*s21(i)+epx3(i)*s31(i)
      a32(i)=epx6(i)*s12(i)+epx5(i)*s22(i)+epx3(i)*s32(i)
      a33(i)=epx6(i)*s13(i)+epx5(i)*s23(i)+epx3(i)*s33(i)
   80 continue
      do 90 i=lft,llt
      epx1(i)=s11(i)*a11(i)+s21(i)*a21(i)+s31(i)*a31(i)
      epx2(i)=s12(i)*a12(i)+s22(i)*a22(i)+s32(i)*a32(i)
      epx4(i)=s11(i)*a12(i)+s21(i)*a22(i)+s31(i)*a32(i)
      epx5(i)=s12(i)*a13(i)+s22(i)*a23(i)+s32(i)*a33(i)
      epx6(i)=s11(i)*a13(i)+s21(i)*a23(i)+s31(i)*a33(i)
   90 continue
      endif
      return
      end