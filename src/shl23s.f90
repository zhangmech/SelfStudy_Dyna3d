      subroutine shl23s (cm,capa,tnew,fval,thrmpr,npc,plc,x)
c     implicit double precision (a-h,o-z)                                    dp
      common/bk01/itherm,itemp,ntmp0,ntmp1
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/e1(128),e2(128),d3(128),e4(128),e5(128),e6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),
     &sig5(128),sig6(128),otmp(128),q1(128),q2(128),
     &ctmp(128),d1t(128),d2t(128),d3t(128),deltem(128),c22(128),
     &s11o(128),s12o(128),s13o(128),s22o(128),s23o(128),s33o(128),
     &s11n(128),s12n(128),s13n(128),s22n(128),s23n(128),s33n(128),
     &s44o(128),s55o(128),s66o(128),s44n(128),s55n(128),s66n(128),
     &c11o(128),c12o(128),c13o(128),c22o(128),c23o(128),c33o(128),
     &c11n(128),c12n(128),c13n(128),c22n(128),c23n(128),c33n(128),
     &c44o(128),c55o(128),c66o(128),c44n(128),c55n(128),c66n(128),
     &alao(128),albo(128),alco(128),alan(128),albn(128),alcn(128),
     &g1(128),g2(128),g3(128),g4(128),g5(128),g6(128),
     &h1(128),h2(128),h3(128),h4(128),h5(128),h6(128),
     &a11(128),a12(128),a21(128),a22(128),d1(128),d2(128),
     &d4(128),d5(128),d6(128),stg5(128),stg6(128),scale(128),
     &dist(128),value(128)
      common/aux19/
     1 sign0(128),sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/shlopt/istrn,istupd,ibelyt,miter
      common/double/iprec,ncpw,unit
      dimension  cm(*),d(6,6),thrmpr(48,*),thrmo(21),thrmn(21),
     1 fval(*),npc(*),plc(*),x(3,*)
      mx=48*(mxt(lft)-1)
      sndspd=cm(mx+21)
      ymod=sndspd
      gmod=  max(thrmpr(1,11),thrmpr(1,12),thrmpr(1,13))
      numpts=nint(cm(mx+1))
      numlcr=nint(cm(mx+2))
      numlcp=nint(cm(mx+3))
      xcentr=cm(mx+4)
      ycentr=cm(mx+5)
      zcentr=cm(mx+6)
      do 10 i=lft,llt
      ebar(i)=ymod
      eyld(i)=-1.0
      etanmd(i)=ymod
      einc(i)=e1(i)*sig1(i)+e2(i)*sig2(i)+e4(i)*sig4(i)+e5(i)*sig5(i)
     1       +e6(i)*sig6(i)
      a11(i) =q1(i)*sig1(i)-q2(i)*sig4(i)
      a12(i) =q2(i)*sig1(i)+q1(i)*sig4(i)
      a21(i) =q1(i)*sig4(i)-q2(i)*sig2(i)
      a22(i) =q2(i)*sig4(i)+q1(i)*sig2(i)
      sig1(i)=q1(i)*a11(i)-q2(i)*a21(i)
      sig2(i)=q2(i)*a12(i)+q1(i)*a22(i)
      sig4(i)=q1(i)*a12(i)-q2(i)*a22(i)
      stg5(i)=sig5(i)
      stg6(i)=sig6(i)
      sig5(i)=q2(i)*stg6(i)+q1(i)*stg5(i)
      sig6(i)=q1(i)*stg6(i)-q2(i)*stg5(i)
   10 continue
      do 20 i=lft,llt
      d4(i)  =.5*e4(i)
      a11(i) =q1(i)*e1(i)-q2(i)*d4(i)
      a12(i) =q2(i)*e1(i)+q1(i)*d4(i)
      a21(i) =q1(i)*d4(i)-q2(i)*e2(i)
      a22(i) =q2(i)*d4(i)+q1(i)*e2(i)
      d1(i)  =q1(i)*a11(i)-q2(i)*a21(i)
      d2(i)  =q2(i)*a12(i)+q1(i)*a22(i)
      d4(i)  =2.*(q1(i)*a12(i)-q2(i)*a22(i))
      d5(i)  =q2(i)*e6(i)+q1(i)*e5(i)
      d6(i)  =q1(i)*e6(i)-q2(i)*e5(i)
   20 continue
      if (ibelyt.eq.0) then
      do 25 i=lft,llt
      sign0(i)=sign3(i)+ymod*d3(i)
      sign3(i)=sign0(i)
   25 continue
      endif
      if (itemp.gt.0) then
      do 30 i=lft,llt
   30 ctmp(i)=fval(itemp)
      if (numlcr.gt.0) then
      radius =fval(numlcr)+1.e-07
      radsqr =radius*radius
      do 32 i=lft,llt
      xcec=.25*(x(1,ix1(i))+x(1,ix2(i))+x(1,ix3(i))+x(1,ix4(i)))
      ycec=.25*(x(2,ix1(i))+x(2,ix2(i))+x(2,ix3(i))+x(2,ix4(i)))
      zcec=.25*(x(3,ix1(i))+x(3,ix2(i))+x(3,ix3(i))+x(3,ix4(i)))
      dist(i)=(xcec-xcentr)**2+(ycec-ycentr)**2+(zcec-zcentr)**2
      scale(i)=.5+sign(.5*unit,radsqr-dist(i))
      ctmp (i)=scale(i)*ctmp(i)
   32 continue
      do 33 i=lft,llt
      dist(i)=  min(sqrt(dist(i))/radius,.999999*unit)
   33 continue
      i2= npc(numlcp)
      n1=(npc(numlcp+1)-i2)/2
      call gtpcve(plc(i2),dist,n1,value,lft,llt)
      do 34 i=lft,llt
      ctmp(i)=value(i)*ctmp(i)
   34 continue
      endif
      else
      do 40 i=lft,llt
      ctmp(i)=.25*(tnew(ix1(i))+tnew(ix2(i))+tnew(ix3(i))+tnew(ix4(i)))
   40 continue
      endif
      do 60 i=lft,llt
      call itrpo (thrmpr,otmp(i),thrmpr(1,2),thrmo,numpts)
      s11o(i)=1./thrmo(1)
      s22o(i)=1./thrmo(2)
      s33o(i)=1./thrmo(3)
      s44o(i)=1./thrmo(10)
      s55o(i)=1./thrmo(11)
      s66o(i)=1./thrmo(12)
      s12o(i)=-thrmo(4)*s22o(i)
      s13o(i)=-thrmo(5)*s33o(i)
      s23o(i)=-thrmo(6)*s33o(i)
      alao(i)=thrmo(7)
      albo(i)=thrmo(8)
      alco(i)=thrmo(9)
      call itrpo (thrmpr,ctmp(i),thrmpr(1,2),thrmn,numpts)
      s11n(i)=1./thrmn(1)
      s22n(i)=1./thrmn(2)
      s33n(i)=1./thrmn(3)
      s44n(i)=1./thrmn(10)
      s55n(i)=1./thrmn(11)
      s66n(i)=1./thrmn(12)
      s12n(i)=-thrmn(4)*s22n(i)
      s13n(i)=-thrmn(5)*s33n(i)
      s23n(i)=-thrmn(6)*s33n(i)
      alan(i)=thrmn(7)
      albn(i)=thrmn(8)
      alcn(i)=thrmn(9)
   60 continue
      do 70 i=lft,llt
      deltem(i)=ctmp(i)-otmp(i)
      s1122=s11o(i)*s22o(i)
      s1123=s11o(i)*s23o(i)
      s2213=s22o(i)*s13o(i)
      s1212=s12o(i)*s12o(i)
      s1223=s12o(i)*s23o(i)
      si=1./(s1122*s33o(i)-s1123*s23o(i)-s2213*s13o(i)-
     1  s33o(i)*s1212+2.*s1223*s13o(i))
      c11o(i)=si*(s22o(i)*s33o(i)-s23o(i)*s23o(i))
      c12o(i)=si*(s13o(i)*s23o(i)-s33o(i)*s12o(i))
      c22o(i)=si*(s33o(i)*s11o(i)-s13o(i)*s13o(i))
      c23o(i)=si*(s12o(i)*s13o(i)-s1123)
      c33o(i)=si*(s1122-s1212)
      c13o(i)=si*(s1223-s2213)
      c44o(i)=1./s44o(i)
      c55o(i)=1./s55o(i)
      c66o(i)=1./s66o(i)
   70 continue
      do 80 i=lft,llt
      s1122=s11n(i)*s22n(i)
      s1123=s11n(i)*s23n(i)
      s2213=s22n(i)*s13n(i)
      s1212=s12n(i)*s12n(i)
      s1223=s12n(i)*s23n(i)
      si=1./(s1122*s33n(i)-s1123*s23n(i)-s2213*s13n(i)-
     1  s33n(i)*s1212+2.*s1223*s13n(i))
      c11n(i)=si*(s22n(i)*s33n(i)-s23n(i)*s23n(i))
      c12n(i)=si*(s13n(i)*s23n(i)-s33n(i)*s12n(i))
      c22n(i)=si*(s33n(i)*s11n(i)-s13n(i)*s13n(i))
      c23n(i)=si*(s12n(i)*s13n(i)-s1123)
      c33n(i)=si*(s1122-s1212)
      c13n(i)=si*(s1223-s2213)
      c44n(i)=1./s44n(i)
      c55n(i)=1./s55n(i)
      c66n(i)=1./s66n(i)
   80 continue
      do 90 i=lft,llt
      s11m=.50*(s11o(i)+s11n(i))
      s22m=.50*(s22o(i)+s22n(i))
      s33m=.50*(s33o(i)+s33n(i))
      s44m=.50*(s44o(i)+s44n(i))
      s55m=.50*(s55o(i)+s55n(i))
      s66m=.50*(s66o(i)+s66n(i))
      s12m=.50*(s12o(i)+s12n(i))
      s13m=.50*(s13o(i)+s13n(i))
      s23m=.50*(s23o(i)+s23n(i))
      h1(i)=s11m*sig1(i)+s12m*sig2(i)+s13m*sig3(i)
      h2(i)=s22m*sig2(i)+s12m*sig1(i)+s23m*sig3(i)
      h3(i)=s33m*sig3(i)+s13m*sig1(i)+s23m*sig2(i)
      h4(i)=sig4(i)*s44m
      h5(i)=sig5(i)*s55m
   90 h6(i)=sig6(i)*s66m
c
      do 100 i=lft,llt
      d11t=c11n(i)-c11o(i)
      d12t=c12n(i)-c12o(i)
      d22t=c22n(i)-c22o(i)
      d23t=c23n(i)-c23o(i)
      d33t=c33n(i)-c33o(i)
      d13t=c13n(i)-c13o(i)
      d44t=c44n(i)-c44o(i)
      d55t=c55n(i)-c55o(i)
      d66t=c66n(i)-c66o(i)
      g1(i)=d11t*h1(i)+d12t*h2(i)+d13t*h3(i)
      g2(i)=d22t*h2(i)+d12t*h1(i)+d23t*h3(i)
      g3(i)=d33t*h3(i)+d23t*h2(i)+d13t*h1(i)
      g4(i)=d44t*h4(i)
      g5(i)=d55t*h5(i)
  100 g6(i)=d66t*h6(i)
      do 110 i=lft,llt
      d1(i)=d1(i)-.5*(alao(i)+alan(i))*deltem(i)
      d2(i)=d2(i)-.5*(albo(i)+albn(i))*deltem(i)
      c11n(i)=.50*(c11n(i)+c11o(i))
      c12n(i)=.50*(c12n(i)+c12o(i))
      c22n(i)=.50*(c22n(i)+c22o(i))
      c23n(i)=.50*(c23n(i)+c23o(i))
      c33n(i)=.50*(c33n(i)+c33o(i))
      c13n(i)=.50*(c13n(i)+c13o(i))
      c44n(i)=.50*(c44n(i)+c44o(i))
      c55n(i)=.50*(c55n(i)+c55o(i))
      c66n(i)=.50*(c66n(i)+c66o(i))
      d3(i)=-(c13n(i)*d1(i)+c23n(i)*d2(i)+g3(i))/c33n(i)
      sig1(i)=sig1(i)+c11n(i)*d1(i)+c12n(i)*d2(i)+c13n(i)*d3(i)+g1(i)
      sig2(i)=sig2(i)+c12n(i)*d1(i)+c22n(i)*d2(i)+c23n(i)*d3(i)+g2(i)
      sig3(i)=0.
      sig4(i)=sig4(i)+g4(i)+c44n(i)*d4(i)
      sig5(i)=sig5(i)+g5(i)+c55n(i)*d5(i)
  110 sig6(i)=sig6(i)+g6(i)+c66n(i)*d6(i)
      do 160 i=lft,llt
      a11(i) = sig1(i)*q1(i)+sig4(i)*q2(i)
      a12(i) =-sig1(i)*q2(i)+sig4(i)*q1(i)
      a21(i) = sig4(i)*q1(i)+sig2(i)*q2(i)
      a22(i) =-sig4(i)*q2(i)+sig2(i)*q1(i)
      sig1(i)= q1(i)*a11(i)+q2(i)*a21(i)
      sig2(i)=-q2(i)*a12(i)+q1(i)*a22(i)
      sig4(i)= q1(i)*a12(i)+q2(i)*a22(i)
      stg5(i)=sig5(i)
      stg6(i)=sig6(i)
      sig5(i)=-q2(i)*stg6(i)+q1(i)*stg5(i)
      sig6(i)= q1(i)*stg6(i)+q2(i)*stg5(i)
      otmp(i)=ctmp(i)
      einc(i)=e1(i)*sig1(i)+e2(i)*sig2(i)+e4(i)*sig4(i)+e5(i)*sig5(i)
     1       +e6(i)*sig6(i)+einc(i)
  160 continue
      return
      end