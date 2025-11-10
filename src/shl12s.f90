      subroutine shl12s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     plasticity subroutine based on simple radial return
c
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 sign11(128),sig33s(128),da4(128),
     2 da5(128),da6(128),t456(128),d1d2(128),da1(128),
     3 da2(128),da3(128),deps(128),ak2(128),
     4 aj2(128),depn(128),aks(128),scl1(128),scle(128),depi(128),
     5 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128),
     6 epslst(128),epsnew(128),sg3new(128),sg3lst(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),  ep(128),epx1(128),epx2(128),
     3 epx4(128),epx5(128),epx6(128),epx3(128),aux(128,56),
     4 sg1a(128),sg2a(128)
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
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/shlopt/istrn,istupd,ibelyt
      common/double/iprec,ncpw,unit
      dimension cm(*)
      data third/-.3333333333333/
c
      mx=48*(mxt(lft)-1)
      g =cm(mx+ 1)
      qs=cm(mx+ 2)
      qh=cm(mx+ 3)
      ym=cm(mx+10)
      pr=cm(mx+11)
      blk=-ym/(1.-2.*pr)
      c11=ym/(1.-pr*pr)
      c12=pr*c11
      wq1=ym*pr/((1.0+pr)*(1.0-2.0*pr))
      wq2=g
      wq3=wq1+2.0*wq2
      wq4=capa*wq2
      wq3=1./wq3
      ymod=ym
      gmod=wq4
      sndspd=c11
c
      if (ibelyt.eq.0) then
      do 25 i=lft,llt
      sign0(i)=sign3(i)+ym*d3(i)
      sign3(i)=sign0(i)
   25 continue
      endif
c
c     compute stress increment and add to rotated stresses
c
      fac1qh=1./(3.*g+qh)
      do 30 i=lft,llt
      ebar(i)=ym
      eyld(i)=qs
      etanmd(i)=qh
      cb(i)=sndspd
      d1d2(i)=d1(i)+d2(i)
      d3(i)=-(sig3(i)+wq1*d1d2(i))*wq3
      da1(i)=sig1(i)+c11*d1(i)+c12*d2(i)
      da2(i)=sig2(i)+c12*d1(i)+c11*d2(i)
      da4(i)=sig4(i)+wq2*d4(i)
      da5(i)=sig5(i)+wq4*d5(i)
      da6(i)=sig6(i)+wq4*d6(i)
      t456(i)=3.*(da4(i)*da4(i)+da5(i)*da5(i)+da6(i)*da6(i))
      ak(i)  =qs+qh*ep(i)
      aj2(i)=sqrt(da1(i)**2+da2(i)**2-da1(i)*da2(i)+t456(i))
      ak2(i)=aj2(i)-ak(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
      ep(i)=ep(i)+scle(i)*fac1qh*ak2(i)
      ak(i)  =qs+qh*ep(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
      sig3(i)=0.
   30 continue
      do 70 i=lft,llt
      ebar(i)=qh*scle(i)+ym*(1.-scle(i))
      scalef=1.-scle(i)+scle(i)*ak(i)/(aj2(i)+1.e-30)
      sig1(i)=scalef*da1(i)
      sig2(i)=scalef*da2(i)
      sig4(i)=scalef*da4(i)
      sig5(i)=scalef*da5(i)
      sig6(i)=scalef*da6(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   70 continue
      end