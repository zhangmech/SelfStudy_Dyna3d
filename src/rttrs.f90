      subroutine rttrs
c     implicit double precision (a-h,o-z)                                    dp
c
c     rotate stresses
c
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzz(128),wyy(128),wxx(128)
      common/aux11/po(128),
     1 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),t7(128,2),
     2 s1(128),s2(128),s3(128),s4(128),s5(128),s6(128),s7(128,2),
     3 q1(128),q2(128),q3(128),q4(128),q5(128),q6(128),q7(128,2)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),
     3 epx3(128),epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux36/lft,llt
c
      do 10 i=lft,llt
      s1(i)=sig1(i)
      s2(i)=sig2(i)
      s3(i)=sig3(i)
      s4(i)=sig4(i)
      s5(i)=sig5(i)
   10 s6(i)=sig6(i)
      do 20 i=lft,llt
      q1(i)=2.*s4(i)*wzz(i)
      q2(i)=2.*s6(i)*wyy(i)
   20 q3(i)=2.*s5(i)*wxx(i)
      do 30 i=lft,llt
      sig1(i)=s1(i)-q1(i)+q2(i)
      sig2(i)=s2(i)+q1(i)-q3(i)
      sig3(i)=s3(i)-q2(i)+q3(i)
      sig4(i)=s4(i)+wzz(i)*(s1(i)-s2(i))+wyy(i)*s5(i)-wxx(i)*s6(i)
      sig5(i)=s5(i)+wxx(i)*(s2(i)-s3(i))+wzz(i)*s6(i)-wyy(i)*s4(i)
   30 sig6(i)=s6(i)+wyy(i)*(s3(i)-s1(i))+wxx(i)*s4(i)-wzz(i)*s5(i)
c
      return
      end