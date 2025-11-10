      subroutine lcsm26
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
      common/aux40/
     1 a11(128),a12(128),b13(128),a21(128),a22(128),b23(128),
     2 a31(128),a32(128),b33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      common/aux36/lft,llt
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