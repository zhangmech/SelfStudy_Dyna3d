      subroutine shl3s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic material with isotropic and kinematic hardening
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
     3 epx4(128),epx5(128),epx6(128),epx3(128),aux(128,43),
     4 sg1a(128),sg2a(128),d7(128),fac1(128),fac2(128),g(128),
     5 fac1qh(128),fac2qh(128),wq1(128),wq2(128),wq3(128),
     6 wq4(128),blk(128),blkg(128),qbqh(128),qh(128),ym(128)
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
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/tsarry/tslimt,tsarry(128)
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/shlopt/istrn,istupd,ibelyt,miter
      common/double/iprec,ncpw,unit
      dimension  cm(*)
      data third/-.3333333333333/
c
      mx=48*(mxt(lft)-1)
      qb=cm(mx+21)
      qs=cm(mx+11)
      pr=cm(mx+6)
      ss=cm(mx+2)
      qa=1.-qb
      fac3=pr/((1.0+pr)*(1.0-2.0*pr))
      fac4=1./(1.+pr)
      fac5=-1./(1.-2.*pr)
      ymod=cm(mx+1)
      gmod=.5*ymod/(1+pr)
      sndspd=cm(mx+1)/(1.-pr**2)
c
      do 5 i=lft,llt
      ym(i)  =tsarry(i)*cm(mx+1)
      qh(i)  =tsarry(i)*cm(mx+26)
      g(i)   =fac4*ym(i)
      qbqh(i)=qb*qh(i)
      fac1(i)=1.5*g(i)
      blk(i) =fac5*ym(i)
      wq1(i) =fac3*ym(i)
      wq2(i) =.5*g(i)
      wq3(i) =1./(wq1(i)+2.0*wq2(i))
      wq4(i) =capa*wq2(i)
      eyld(i)=qs
      etanmd(i)=qh(i)
    5 continue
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
      sign0(i)=sign3(i)+ym(i)*d3(i)
      sign3(i)=sign0(i)
   25 continue
      endif
c
c     compute stress increment and add to rotated stresses
c
      scl=0.
      do 30 i=lft,llt
      blkg(i)=third*(blk(i)+g(i))
      cb(i)  =ss
      d1d2(i)=d1(i)+d2(i)
      d3(i)=-(sig3(i)+wq1(i)*d1d2(i))*wq3(i)
      da4(i)=sig4(i)+wq2(i)*d4(i)
      da5(i)=sig5(i)+wq4(i)*d5(i)
      da6(i)=sig6(i)+wq4(i)*d6(i)
      t4(i)  =da4(i)-epx4(i)
      t5(i)  =da5(i)-epx5(i)
      t6(i)  =da6(i)-epx6(i)
      t456(i)=3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
      ak(i)  =qs+qbqh(i)*ep(i)
      aks(i) =ak(i)*ak(i)
   30 continue
      do 34 i=lft,llt
      sg1a(i)=sig1(i)+g(i)*d1(i)
      sg2a(i)=sig2(i)+g(i)*d2(i)
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)-epx1(i)
      t2(i)=p(i)+da2(i)-epx2(i)
      t3(i)=-(t1(i)+t2(i))
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      ak2(i)=aj2(i)-aks(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
      scl1(i)=1.-scle(i)
      depi(i)=0.0
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
   34 continue
      do 40 i=lft,llt
   40 scl=scl+scle(i)
      if (nint(scl).eq.0.) then
      do 46 i=lft,llt
      ebar(i)=ym(i)
      sig1(i)=da1(i)
      sig2(i)=da2(i)
      sig3(i)=0.
      sig4(i)=da4(i)
      sig5(i)=da5(i)
      sig6(i)=da6(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   46 continue
      go to 75
      endif
      do 60 i=lft,llt
      fac1qh(i)=1./(fac1(i)+qh(i))
      fac2qh(i)=fac1(i)*fac1qh(i)
      fac2(i)  =qa*qh(i)/fac1(i)
      sg3new(i)=da3(i)
      epsnew(i)=d3(i)
      d3(i)=scle(i)*(-d1d2(i))+d3(i)*(1.-scle(i))
      ckdev=.5+sign(.5*unit,abs(d3(i)-epsnew(i))-1.e-14)
      d7(i)=ckdev*d3(i) + .5*(1. - ckdev)*d2(i)
      d3(i)=scle(i)*d7(i) + (1. - scle(i))*epsnew(i)
c
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)-epx1(i)
      t2(i)=p(i)+da2(i)-epx2(i)
      t3(i)=-(t1(i)+t2(i))
      aj1(i)=sqrt(1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i))+scl1(i)
   60 continue
      do 65 i=lft,llt
      deps(i)=scle(i)*(aj1(i)-ak(i))*fac2qh(i)/aj1(i)
      sg3lst(i)=sg3new(i)
      sg3new(i)=da3(i)  -deps(i)*t3(i)
      epslst(i)=epsnew(i)
      epsnew(i)=d3(i)
      demn=1.e-14+(sg3new(i)-sg3lst(i))
      d3(i)=scle(i)*(epslst(i)-sg3lst(i)*(epsnew(i)-epslst(i))/demn)
     &     +d3(i)*scl1(i)
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)-epx1(i)
      t2(i)=p(i)+da2(i)-epx2(i)
      t3(i)=-(t1(i)+t2(i))
      aj1(i)=sqrt(1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i))+scl1(i)
      deps(i)=scle(i)*(aj1(i)-ak(i))*fac2qh(i)/aj1(i)
      sg3lst(i)=sg3new(i)
      sg3new(i)=da3(i)  -deps(i)*t3(i)
      epslst(i)=epsnew(i)
      epsnew(i)=d3(i)
      demn=1.e-14+(sg3new(i)-sg3lst(i))
      d3(i)=scle(i)*(epslst(i)-sg3lst(i)*(epsnew(i)-epslst(i))/demn)
     &     +d3(i)*scl1(i)
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)-epx1(i)
      t2(i)=p(i)+da2(i)-epx2(i)
      t3(i)=-(t1(i)+t2(i))
      aj1(i)=sqrt(1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i))+scl1(i)
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh(i)
      deps(i)=fac1(i)*depi(i)/aj1(i)
   65 continue
      do 70 i=lft,llt
      ebar(i)=qh(i)*scle(i)+ym(i)*(1.-scle(i))
      depn(i)=fac2(i)*deps(i)
      sig1(i)=da1(i) -deps(i)*t1(i)
      sig2(i)=da2(i) -deps(i)*t2(i)
      sig3(i)=0.0
      sig4(i)=da4(i) -deps(i)*t4(i)
      sig5(i)=da5(i) -deps(i)*t5(i)
      sig6(i)=da6(i) -deps(i)*t6(i)
      epx1(i)=epx1(i)+depn(i)*t1(i)
      epx2(i)=epx2(i)+depn(i)*t2(i)
      ep(i)  =  ep(i)+depi(i)
      epx4(i)=epx4(i)+depn(i)*t4(i)
      epx5(i)=epx5(i)+depn(i)*t5(i)
      epx6(i)=epx6(i)+depn(i)*t6(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   70 continue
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