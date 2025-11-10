      subroutine shl2s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),c11(128),c12(128),c13(128),c14(128),
     3  c22(128),c23(128),c24(128),c33(128),c34(128),c44(128),
     4  c55(128),c56(128),c66(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      dimension  cm(*),d(6,6)
      mx=48*(mxt(lft)-1)+13
      call blkcpy(cm(mx),d,36)
      sndspd=  max(d(1,1),d(2,2),d(3,3))
      ymod   =sndspd
      gmod   =  max(d(4,4),capa*d(5,5),capa*d(6,6))
      do 10 i=lft,llt
      ebar(i)=ymod
      eyld(i)=-1.0
      etanmd(i)=ymod
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
      cb(i)=  max(c11(i),c22(i),c33(i))
      d3(i)=-(c13(i)*d1(i)+c23(i)*d2(i)+c34(i)*d4(i))/c33(i)
      sig1(i)=sig1(i)+c11(i)*d1(i)+c12(i)*d2(i)+c13(i)*d3(i)+c14(i)*d4
     1 (i)
      sig2(i)=sig2(i)+c12(i)*d1(i)+c22(i)*d2(i)+c23(i)*d3(i)+c24(i)*d4
     1 (i)
      sig3(i)=0.0
      sig4(i)=sig4(i)+c14(i)*d1(i)+c24(i)*d2(i)+c34(i)*d3(i)+c44(i)*d4
     1 (i)
      sig5(i)=sig5(i)+capa*(c55(i)*d5(i)+c56(i)*d6(i))
      sig6(i)=sig6(i)+capa*(c56(i)*d5(i)+c66(i)*d6(i))
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   10 continue
      return
      end