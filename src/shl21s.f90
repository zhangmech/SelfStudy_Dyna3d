      subroutine shl21s (cm,capa,tnew,fval)
c     implicit double precision (a-h,o-z)                                    dp
      common/bk01/itherm,itemp,ntmp0,ntmp1
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),c11(128),c12(128),c13(128),c14(128),
     3  c22(128),c23(128),c24(128),c33(128),c34(128),c44(128),
     4  c55(128),c56(128),c66(128),tref(128),otmp(128),ctmp(128),
     5  t11(128),t12(128),t14(128),epsr(128),epss(128),epst(128),
     6 deltem(128),e1(128),e2(128),e4(128),e5(128),e6(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      dimension  cm(*),tnew(*),fval(*),d(6,6)
      k=48*(mxt(lft)-1)+13
      do 10 i=1,6
      do 10 j=i,6
      d(i,j)=cm(k)
      d(j,i)=cm(k)
   10 k=k+1
      sndspd=  max(d(1,1),d(2,2),d(3,3))
      ymod   =sndspd
      gmod   =  max(d(4,4),capa*d(5,5),capa*d(6,6))
      if (itemp.ge.0) then
      do 20 i=lft,llt
   20 ctmp(i)=fval(itemp)
      else
      do 30 i=lft,llt
      ctmp(i)=.25*(tnew(ix1(i))+tnew(ix2(i))+tnew(ix3(i))+tnew(ix4(i)))
   30 continue
      endif
      k=48*(mxt(lft)-1)+46
      ar=cm(k)
      as=cm(k+1)
      at=cm(k+2)
      do 40 i=lft,llt
      ebar(i)=sndspd
      eyld(i)=-1.0
      etanmd(i)=sndspd
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
      deltem(i)=ctmp(i)-otmp(i)
      epsr(i)=ar*deltem(i)
      epss(i)=as*deltem(i)
      epst(i)=at*deltem(i)
      e1(i)=d1(i)-t11(i)*epsr(i)-t12(i)*epss(i)
      e2(i)=d2(i)-t12(i)*epsr(i)-t11(i)*epss(i)
      e4(i)=d4(i)+2.*t14(i)*(epss(i)-epsr(i))
      otmp(i)=ctmp(i)
   40 continue
      do 50 i=lft,llt
      cb(i)=  max(c11(i),c22(i),c33(i))
      d3(i)=-(c13(i)*e1(i)+c23(i)*e2(i)+c34(i)*e4(i))/c33(i)
      sig1(i)=sig1(i)+c11(i)*e1(i)+c12(i)*e2(i)+c13(i)*d3(i)+c14(i)*e4
     1 (i)
      sig2(i)=sig2(i)+c12(i)*e1(i)+c22(i)*e2(i)+c23(i)*d3(i)+c24(i)*e4
     1 (i)
      sig3(i)=0.0
      sig4(i)=sig4(i)+c14(i)*e1(i)+c24(i)*e2(i)+c34(i)*d3(i)+c44(i)*e4
     1 (i)
      sig5(i)=sig5(i)+capa*(c55(i)*d5(i)+c56(i)*d6(i))
      sig6(i)=sig6(i)+capa*(c56(i)*d5(i)+c66(i)*d6(i))
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   50 continue
      return
      end