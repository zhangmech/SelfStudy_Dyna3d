      subroutine shl22s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux2/e1(128),e2(128),d3(128),e4(128),e5(128),e6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),
     &sig5(128),sig6(128),ef(128),em(128),ed(128),q1(128),
     &q2(128),efail(128),ef2(128),em2(128),ed2(128),c11(128),
     &c12(128),c13(128),c22(128),c23(128),c33(128),
     &c44(128),c55(128),c66(128),prx(128),pry(128),ex(128),
     & ey(128),gxy(128),pxy(128),sg42(128),sg44(128),eg(128),
     &eh(128),stg1(128),stg2(128),stg4(128),sg22(128),si(128),
     &a11(128),a12(128),a21(128),a22(128),d1(128),d2(128),
     &d4(128),d5(128),d6(128),stg5(128),stg6(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/failu/sieu(128),fail(128)
      common/ssbsis/h(8,5,5),hpr(8,5,5),hps(8,5,5),hpt(8,5,5),ipt,
     1 nip,wgts(5,5),zet(5,5)
      dimension  cm(1),d(6,6),qq1(128),qq2(128)
      data zero,half /0.0,0.5/
      mx=48*(mxt(lft)-1)
      sndspd=  max(sndspd,cm(mx+21))
      gmod  =  max(cm(mx+7),cm(mx+8),cm(mx+9))
      ymx =cm(mx+1)
      ymy =cm(mx+2)
      xnuy =cm(mx+4)
      xnux =xnuy*ymx/ymy
      sxy =cm(mx+7)
      syz =capa*cm(mx+8)
      szx =capa*cm(mx+9)
      sc  =cm(mx+26)
      sc2 =sc*sc
      xt  =cm(mx+27)
      yt  =cm(mx+28)
      yc  =cm(mx+29)
      xt2 =1./(xt*xt)
      yt2 =1./(yt*yt)
      sd2 =.25/sc2
      ycsc=sd2*yc*yc
      alp =cm(mx+30)
      d13 =cm(mx+22)
      d23 =cm(mx+23)
      ap3 =3.0*alp
      ap34=.75*alp
      od2g=.5/sxy
      xmlt1=1./(sc2*(od2g+ap34*sc2))
      xmlt2=(yc*yc*sd2-1.)/yc
      ymod=  min(ymx,ymy)
      if (ipt.eq.1) then
      do 10 i=lft,llt
      fail(i)=0.0
   10 continue
      endif
      do 20 i=lft,llt
      ebar(i)=ymod
      eyld(i)=-1.0
      etanmd(i)=ymod
      stg5(i)=sig5(i)
      stg6(i)=sig6(i)
      a11(i) =q1(i)*sig1(i)-q2(i)*sig4(i)
      a12(i) =q2(i)*sig1(i)+q1(i)*sig4(i)
      a21(i) =q1(i)*sig4(i)-q2(i)*sig2(i)
      a22(i) =q2(i)*sig4(i)+q1(i)*sig2(i)
      sig1(i)=q1(i)*a11(i)-q2(i)*a21(i)
      sig2(i)=q2(i)*a12(i)+q1(i)*a22(i)
      sig4(i)=q1(i)*a12(i)-q2(i)*a22(i)
      sig5(i)=q2(i)*stg6(i)+q1(i)*stg5(i)
      sig6(i)=q1(i)*stg6(i)-q2(i)*stg5(i)
   20 continue
      do 30 i=lft,llt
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
   30 continue
      do 40 i=lft,llt
      eg(i) =em(i)*ef(i)
      eh(i) =eg(i)*ed(i)
      ex(i) =ef(i)*ymx
      ey(i) =eh(i)*ymy
      prx(i)=eh(i)*xnux
      pry(i)=eh(i)*xnuy
      gxy(i)=1.e-17+eg(i)*sxy
      pxy(i)=1.0/(1.-prx(i)*pry(i))
      c11(i)=pxy(i)*ex(i)
      c12(i)=pxy(i)*prx(i)*ey(i)
      c22(i)=pxy(i)*ey(i)
      c44(i)=1.0/(1.0/gxy(i)+ap3*sig4(i)*sig4(i))
      d3(i) =-(d13*d1(i)+d23*d2(i))
   40 continue
      do 50 i=lft,llt
      stg1(i)=sig1(i)+c11(i)*d1(i)+c12(i)*d2(i)
      stg2(i)=sig2(i)+c12(i)*d1(i)+c22(i)*d2(i)
      stg4(i)=sig4(i)+c44(i)*d4(i)
      sg42(i)=stg4(i)*stg4(i)
      sg44(i)=xmlt1*sg42(i)*(od2g+ap34*sg42(i))
      if (stg1(i).gt.0.) then
      ef2(i) =xt2*  max(zero,stg1(i))**2+sg44(i)-1.0
      else
      ef2(i)=-1.
      endif
      if (stg2(i).gt.0.) then
      em2(i) =yt2*  max(zero,stg2(i))**2+sg44(i)-1.0
      ed2(i)=-1.
      else
      em2(i)=-1.
      ed2(i) =sd2*  min(zero,stg2(i))**2+xmlt2*stg2(i)+sg44(i)-1.0
      endif
      ef(i)  =ef(i)*(.5-sign(half,ef2(i)))
      em(i)  =em(i)*(.5-sign(half,em2(i)))
      ed(i)  =ed(i)*(.5-sign(half,ed2(i)))
   50 continue
      do 60 i=lft,llt
      efail(i)=efail(i)-.01*(1.-ef(i))
      efail(i)=  max(zero,efail(i))
      fail(i) =  max(fail(i),(.5+sign(half,efail(i)-.01)))
      eg(i) =em(i)*ef(i)
      eh(i) =eg(i)*ed(i)
      ex(i) =ef(i)*ymx
      ey(i) =eh(i)*ymy
      prx(i)=eh(i)*xnux
      pry(i)=eh(i)*xnuy
      gxy(i)=1.e-17+eg(i)*sxy
      pxy(i)=1.0/(1.-prx(i)*pry(i))
      c11(i)=pxy(i)*ex(i)
      c12(i)=pxy(i)*prx(i)*ey(i)
      c22(i)=pxy(i)*ey(i)
      c44(i)=1.0/(1.0/gxy(i)+0.0*sig4(i)*sig4(i))
      sig1(i)=sig1(i)+c11(i)*d1(i)+c12(i)*d2(i)
      sig2(i)=sig2(i)+c12(i)*d1(i)+c22(i)*d2(i)
      sig3(i)=0.0
      sig4(i)=sig4(i)+c44(i)*d4(i)
      sig5(i)=sig5(i)+syz*d5(i)
      sig6(i)=sig6(i)+szx*d6(i)
   60 continue
      do 70 i=lft,llt
      stg5(i)=sig5(i)
      stg6(i)=sig6(i)
      a11(i) = sig1(i)*q1(i)+sig4(i)*q2(i)
      a12(i) =-sig1(i)*q2(i)+sig4(i)*q1(i)
      a21(i) = sig4(i)*q1(i)+sig2(i)*q2(i)
      a22(i) =-sig4(i)*q2(i)+sig2(i)*q1(i)
      qq1(i) =efail(i)*q1(i)
      qq2(i) =efail(i)*q2(i)
      sig1(i)= qq1(i)*a11(i)+qq2(i)*a21(i)
      sig2(i)=-qq2(i)*a12(i)+qq1(i)*a22(i)
      sig4(i)= qq1(i)*a12(i)+qq2(i)*a22(i)
      sig5(i)=-qq2(i)*stg6(i)+qq1(i)*stg5(i)
      sig6(i)= qq1(i)*stg6(i)+qq2(i)*stg5(i)
   70 continue
      return
      end