      subroutine ldem26
c     implicit double precision (a-h,o-z)                                    dp
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzz(128),wyy(128),wxx(128)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      do 10 i=lft,llt
      d4(i)=.5*d4(i)
      d5(i)=.5*d5(i)
   10 d6(i)=.5*d6(i)
      do 30 i=lft,llt
      a11(i)=d1(i)*s11(i)+d4(i)*s12(i)+d6(i)*s13(i)
      a12(i)=d1(i)*s21(i)+d4(i)*s22(i)+d6(i)*s23(i)
      a13(i)=d1(i)*s31(i)+d4(i)*s32(i)+d6(i)*s33(i)
      a21(i)=d4(i)*s11(i)+d2(i)*s12(i)+d5(i)*s13(i)
      a22(i)=d4(i)*s21(i)+d2(i)*s22(i)+d5(i)*s23(i)
      a23(i)=d4(i)*s31(i)+d2(i)*s32(i)+d5(i)*s33(i)
      a31(i)=d6(i)*s11(i)+d5(i)*s12(i)+d3(i)*s13(i)
      a32(i)=d6(i)*s21(i)+d5(i)*s22(i)+d3(i)*s23(i)
      a33(i)=d6(i)*s31(i)+d5(i)*s32(i)+d3(i)*s33(i)
   30 continue
      do 40 i=lft,llt
      d1(i)=    s11(i)*a11(i)+s12(i)*a21(i)+s13(i)*a31(i)
      d2(i)=    s21(i)*a12(i)+s22(i)*a22(i)+s23(i)*a32(i)
      d3(i)=    s31(i)*a13(i)+s32(i)*a23(i)+s33(i)*a33(i)
      d4(i)=2.*(s11(i)*a12(i)+s12(i)*a22(i)+s13(i)*a32(i))
      d5(i)=2.*(s21(i)*a13(i)+s22(i)*a23(i)+s23(i)*a33(i))
      d6(i)=2.*(s11(i)*a13(i)+s12(i)*a23(i)+s13(i)*a33(i))
   40 continue
      return
      end