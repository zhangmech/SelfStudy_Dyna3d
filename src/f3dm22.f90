      subroutine f3dm22 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c     composite failure model (chang-chang)
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),
     &sig5(128),sig6(128),check(128),ef(128),em(128),ed(128),
     &efs(128),ems(128),eds(128),el(128),els(128),
     &q11(128),q12(128),q13(128),q31(128),
     &q32(128),q33(128),q21(128),q22(128),q23(128),
     &q2(128),ef2(128),em2(128),ed2(128),el2(128),c11(128),
     &c12(128),c13(128),c22(128),c23(128),c33(128),
     &c44(128),c55(128),c66(128),prx(128),pry(128),ex(128),
     & ey(128),gxy(128),pxy(128),sg42(128),sg44(128),eg(128),
     &eh(128),stg1(128),stg2(128),stg4(128),sg22(128),
     &stg3(128),stg5(128),stg6(128)
      common/aux18/dd(128),def(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),z11(128),z12(128),z13(128),
     3 z21(128),z22(128),z23(128),z31(128),z32(128),z33(128)
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/sound/ss,sndsp(128),diagm(128),sarea(128),dxl(128)
      dimension  cm(*),bqs(*)
      data zero,half /0.0,0.5/
c
      mx  =48*(mxt(lft)-1)
      sc  =cm(mx+26)
      sc2 =sc*sc
      xt  =cm(mx+27)
      yt  =cm(mx+28)
      yc  =cm(mx+29)
      xt2 =1./(xt*xt)
      yt2 =1./(yt*yt)
      sd2 =.25/sc2
      sn2 =cm(mx+45)
      syz2=cm(mx+46)
      szx2=cm(mx+47)
      bulk=cm(mx+48)
      ycsc=sd2*yc*yc
      alp =cm(mx+30)
      d13 =cm(mx+22)
      d23 =cm(mx+23)
      ap3 =3.0*alp
      ap34=.75*alp
      od2g=.5/cm(mx+7)
      xmlt1=1./(sc2*(od2g+ap34*sc2))
      xmlt2=(yc*yc*sd2-1.)/yc
c
c     global to local element axes transformation matrix
c
      call lcsm22
c
c     global to material axes transformation matrix
c     q is the transformation matrix from element axes to material axes
c
      do 10 i=lft,llt
      q21(i)=q32(i)*q13(i)-q12(i)*q33(i)
      q22(i)=q33(i)*q11(i)-q13(i)*q31(i)
      q23(i)=q31(i)*q12(i)-q11(i)*q32(i)
      z11(i)=a11(i)*q11(i)+a21(i)*q12(i)+a31(i)*q13(i)
      z12(i)=a12(i)*q11(i)+a22(i)*q12(i)+a32(i)*q13(i)
      z13(i)=a13(i)*q11(i)+a23(i)*q12(i)+a33(i)*q13(i)
      z21(i)=a11(i)*q21(i)+a21(i)*q22(i)+a31(i)*q23(i)
      z22(i)=a12(i)*q21(i)+a22(i)*q22(i)+a32(i)*q23(i)
      z23(i)=a13(i)*q21(i)+a23(i)*q22(i)+a33(i)*q23(i)
      z31(i)=a11(i)*q31(i)+a21(i)*q32(i)+a31(i)*q33(i)
      z32(i)=a12(i)*q31(i)+a22(i)*q32(i)+a32(i)*q33(i)
      z33(i)=a13(i)*q31(i)+a23(i)*q32(i)+a33(i)*q33(i)
   10 continue
c
c     transform stresses and strains to local system
c
      call ldsm22
      call ldem22
c
c     constitutive matrix for trial stresses
c
      do 20 i=lft,llt
      eg(i) =em(i)*ef(i)
      eh(i) =eg(i)*ed(i)
      s11=1./cm(mx+1)
      s22=1./cm(mx+2)
      s33=1./cm(mx+3)
      s44=1./cm(mx+7)
      s55=1./cm(mx+8)
      s66=1./cm(mx+9)
      s12=-cm(mx+4)*s22
      s13=-cm(mx+5)*s33
      s23=-cm(mx+6)*s33
      s1122=s11*s22
      s1123=s11*s23
      s2213=s22*s13
      s1212=s12*s12
      s1223=s12*s23
      si=1./(s1122*s33-s1123*s23-s2213*s13-s33*s1212+2.*s1223*s13)
      c11(i)=si*(s22*s33-s23*s23)
      c22(i)=si*(s33*s11-s13*s13)
      c33(i)=si*(s1122-s1212)
      cb(i) =  max(c11(i),c22(i),c33(i))
      si    =dt1*si
      c11(i)=dt1*c11(i)
      c22(i)=dt1*c22(i)
      c33(i)=dt1*c33(i)
      c12(i)=si*(s13*s23-s33*s12)
      c23(i)=si*(s12*s13-s1123)
      c13(i)=si*(s1223-s2213)
      c44(i)=dt1/s44
      c55(i)=dt1/s55
      c66(i)=dt1/s66
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
   20 continue
c
c     stress update
c
      do 30 i=lft,llt
      sig1(i)=sig1(i)+c11(i)*d1(i)+c12(i)*d2(i)+c13(i)*d3(i)
      sig2(i)=sig2(i)+c12(i)*d1(i)+c22(i)*d2(i)+c23(i)*d3(i)
      sig3(i)=sig3(i)+c13(i)*d1(i)+c23(i)*d2(i)+c33(i)*d3(i)
      sig4(i)=sig4(i)+c44(i)*d4(i)
      sig5(i)=sig5(i)+c55(i)*d5(i)
      sig6(i)=sig6(i)+c66(i)*d6(i)
      sg42(i)=sig4(i)*sig4(i)
      sg44(i)=xmlt1*sg42(i)*(od2g+ap34*sg42(i))
   30 continue
      do 40 i=lft,llt
c
c     fiber breakage
c
      if (sig1(i).gt.0.) then
      ef2(i) =xt2*  max(zero,sig1(i))**2+sg44(i)-1.0
      else
      ef2(i)=-1.
      endif
c
c     matrix cracking
c
      if (sig2(i).gt.0.) then
      em2(i) =yt2*  max(zero,sig2(i))**2+sg44(i)-1.0
      ed2(i)=-1.
      else
c
c     matrix crushing
c
      em2(i)=-1.
      ed2(i) =sd2*  min(zero,sig2(i))**2+xmlt2*sig2(i)+sg44(i)-1.0
      endif
c
c     delamination
c
      el2(i) =sn2*  max(zero,sig3(i))**2+syz2*sig5(i)**2+szx2*
     1        sig6(i)**2-1.0
   40 continue
c
      do 50 i=lft,llt
      ef(i)  =ef(i)*(.5-sign(half,ef2(i)))
      em(i)  =em(i)*(.5-sign(half,em2(i)))
      ed(i)  =ed(i)*(.5-sign(half,ed2(i)))
      el(i)  =el(i)*(.5-sign(half,el2(i)))
      efs(i) =efs(i)-.01*(1.-ef(i))
      ems(i) =ems(i)-.01*(1.-em(i))
      eds(i) =eds(i)-.01*(1.-ed(i))
      els(i) =els(i)-.01*(1.-el(i))
      efs(i) =  max(zero,efs(i))
      ems(i) =  max(zero,ems(i))
      eds(i) =  max(zero,eds(i))
      els(i) =  max(zero,els(i))
      efsels =efs(i)*els(i)
      sig1(i)=  min(sig1(i),efs(i)*sig1(i))
      sig2(i)=  min(sig2(i),efs(i)*sig2(i))
      sig3(i)=  min(sig3(i),efsels*sig3(i))
      sig4(i)=ems(i)*efs(i)*sig4(i)
      sig5(i)=efsels*sig5(i)
      sig6(i)=efsels*sig6(i)
      if (ed(i)*em(i).eq.0.0) then
      sig2(i)=  min(ems(i)*eds(i)*sig2(i),sig2(i))
      endif
   50 continue
c
      do 60 i=lft,llt
      prtr    =bulk*log(def(i))
      if (prtr.lt.0.0) then
      prssur  =(1.-ef(i))*  min(prtr,zero)
      sig1(i) =ef(i)*sig1(i)+prssur
      sig2(i) =ef(i)*sig2(i)+prssur
      sig3(i) =ef(i)*sig3(i)+prssur
      endif
      check(i)=(ef(i)+em(i)+eh(i))/3.0
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
   60 continue
c
c     global stresses
c
      call gblm22
c
      return
      end
      subroutine lcsm22
c     implicit double precision (a-h,o-z)                                    dp
c
c     lamina coordinate system
c
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux36/lft,llt
      common/aux40/
     1 s11(128),s12(128),s13(128),s21(128),s22(128),s23(128),
     2 s31(128),s32(128),s33(128),b11(128),b12(128),b13(128),
     3 b21(128),b22(128),b23(128),b31(128),b32(128),b33(128)
c
      do 10 i=lft,llt
      x21=x2(i)-x1(i)
      y21=y2(i)-y1(i)
      z21=z2(i)-z1(i)
      x31=x3(i)-x1(i)
      y31=y3(i)-y1(i)
      z31=z3(i)-z1(i)
      x41=x4(i)-x1(i)
      y41=y4(i)-y1(i)
      z41=z4(i)-z1(i)
      x42=x4(i)-x2(i)
      y42=y4(i)-y2(i)
      z42=z4(i)-z2(i)
      c1=y31*z42-z31*y42
      c2=z31*x42-x31*z42
      c3=x31*y42-y31*x42
      xl=1./sqrt(c1*c1+c2*c2+c3*c3)
      s31(i)=c1*xl
      s32(i)=c2*xl
      s33(i)=c3*xl
      xl=x21*s31(i)+y21*s32(i)+z21*s33(i)
      c1=x21-s31(i)*xl
      c2=y21-s32(i)*xl
      c3=z21-s33(i)*xl
      xl=1./sqrt(c1*c1+c2*c2+c3*c3)
      s11(i)=c1*xl
      s12(i)=c2*xl
      s13(i)=c3*xl
      s21(i)=s32(i)*s13(i)-s33(i)*s12(i)
      s22(i)=s33(i)*s11(i)-s31(i)*s13(i)
      s23(i)=s31(i)*s12(i)-s32(i)*s11(i)
   10 continue
      return
      end