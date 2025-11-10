      subroutine shl1s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),  ep(128),epx1(128),
     3 epx2(128),epx4(128),epx5(128),epx6(128),aux(128,59)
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
      dimension  cm(1)
      data third/-.3333333333333/
      mx=48*(mxt(lft)-1)
      ym=cm(mx+1)
      pr=cm(mx+6)
      ss=cm(mx+2)
      g=ym/(1.+pr)
      blk =-ym/(1.-2.*pr)
      wq1=ym*pr/((1.0+pr)*(1.0-2.0*pr))
      wq2=.5*g
      wq3=wq1+2.0*wq2
      wq4=capa*wq2
      wq3=1./wq3
      ymod=ym
      gmod=wq4
      sndspd=.66666666666667*g+third*blk
      if (ibelyt.eq.0) then
      do 10 i=lft,llt
      sign0(i)=sign3(i)+ym*d3(i)
      sign3(i)=sign0(i)
   10 continue
      endif
      do 30 i=lft,llt
      eyld(i)=-1.0
      etanmd(i)=ym
      ebar(i)=ymod
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
      cb(i)  =ss
      d3(i)  =-wq1*(d1(i)+d2(i))*wq3
      sig4(i)=sig4(i)+wq2*d4(i)
      sig5(i)=sig5(i)+wq4*d5(i)
      sig6(i)=sig6(i)+wq4*d6(i)
      davg(i)=third*(d1(i)+d2(i)+d3(i))
      p(i)   =blk*davg(i)
      sig1(i)=sig1(i)+p(i)+g*(d1(i)+davg(i))
      sig2(i)=sig2(i)+p(i)+g*(d2(i)+davg(i))
      sig3(i)=0.0
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   30 continue
      return
      end