      subroutine gblm22
c     implicit double precision (a-h,o-z)                                    dp
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),
     3 epx3(128),epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      do 10 i=lft,llt
      a11(i)=sig1(i)*s11(i)+sig4(i)*s21(i)+sig6(i)*s31(i)
      a12(i)=sig1(i)*s12(i)+sig4(i)*s22(i)+sig6(i)*s32(i)
      a13(i)=sig1(i)*s13(i)+sig4(i)*s23(i)+sig6(i)*s33(i)
      a21(i)=sig4(i)*s11(i)+sig2(i)*s21(i)+sig5(i)*s31(i)
      a22(i)=sig4(i)*s12(i)+sig2(i)*s22(i)+sig5(i)*s32(i)
      a23(i)=sig4(i)*s13(i)+sig2(i)*s23(i)+sig5(i)*s33(i)
      a31(i)=sig6(i)*s11(i)+sig5(i)*s21(i)+sig3(i)*s31(i)
      a32(i)=sig6(i)*s12(i)+sig5(i)*s22(i)+sig3(i)*s32(i)
      a33(i)=sig6(i)*s13(i)+sig5(i)*s23(i)+sig3(i)*s33(i)
   10 continue
      do 20 i=lft,llt
      sig1(i)=s11(i)*a11(i)+s21(i)*a21(i)+s31(i)*a31(i)
      sig2(i)=s12(i)*a12(i)+s22(i)*a22(i)+s32(i)*a32(i)
      sig3(i)=s13(i)*a13(i)+s23(i)*a23(i)+s33(i)*a33(i)
      sig4(i)=s11(i)*a12(i)+s21(i)*a22(i)+s31(i)*a32(i)
      sig5(i)=s12(i)*a13(i)+s22(i)*a23(i)+s32(i)*a33(i)
      sig6(i)=s11(i)*a13(i)+s21(i)*a23(i)+s31(i)*a33(i)
   20 continue
      return
      end