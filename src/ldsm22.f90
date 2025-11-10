      subroutine ldsm22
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
      do 30 i=lft,llt
      a11(i)=sig1(i)*s11(i)+sig4(i)*s12(i)+sig6(i)*s13(i)
      a12(i)=sig1(i)*s21(i)+sig4(i)*s22(i)+sig6(i)*s23(i)
      a13(i)=sig1(i)*s31(i)+sig4(i)*s32(i)+sig6(i)*s33(i)
      a21(i)=sig4(i)*s11(i)+sig2(i)*s12(i)+sig5(i)*s13(i)
      a22(i)=sig4(i)*s21(i)+sig2(i)*s22(i)+sig5(i)*s23(i)
      a23(i)=sig4(i)*s31(i)+sig2(i)*s32(i)+sig5(i)*s33(i)
      a31(i)=sig6(i)*s11(i)+sig5(i)*s12(i)+sig3(i)*s13(i)
      a32(i)=sig6(i)*s21(i)+sig5(i)*s22(i)+sig3(i)*s23(i)
      a33(i)=sig6(i)*s31(i)+sig5(i)*s32(i)+sig3(i)*s33(i)
   30 continue
      do 40 i=lft,llt
      sig1(i)=s11(i)*a11(i)+s12(i)*a21(i)+s13(i)*a31(i)
      sig2(i)=s21(i)*a12(i)+s22(i)*a22(i)+s23(i)*a32(i)
      sig3(i)=s31(i)*a13(i)+s32(i)*a23(i)+s33(i)*a33(i)
      sig4(i)=s11(i)*a12(i)+s12(i)*a22(i)+s13(i)*a32(i)
      sig5(i)=s21(i)*a13(i)+s22(i)*a23(i)+s23(i)*a33(i)
      sig6(i)=s11(i)*a13(i)+s12(i)*a23(i)+s13(i)*a33(i)
   40 continue
      return
      end