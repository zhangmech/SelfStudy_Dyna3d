      subroutine fzero
c     implicit double precision (a-h,o-z)                                    dp
c
c***  zeroes stresses after equations of state for
c***  material model 17
c
      common/aux11/po(128),
     1 sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128),ep(128),da1(128),
     3 da2(128),da3(128),deps(128),ak2(128),
     4 aj2(128),depn(128),scle(128),depi(128),
     5 q1(128),q2(128),q3(128),q4(128),q5(128),q6(128),ak(128)
      common/aux14/epx2(128),epx3(128),epx4(128),
     &      ff(128),e11(128),e21(128),e31(128),
     &      e12(128),e22(128),e32(128),
     &      s56(128),s45(128),c11(128),ui1(128),ui2(128),
     &      ui3(128),ui1s(128),q(128),rp(128),xmod(128),
     &      scl0(128),scl1(128),scl2(128),sdetm(128),ct3(128),
     &      st3(128),el1(128),el2(128),el3(128),s44(128),
     &      s55(128),s66(128),pn(128)
      common/aux15/qp(128),sie(128),dvol(128),volold(128),r2v(128),
     1 r1v(128),b2df(128),facm(128),pnew(128)
      common/aux18/dd(128),def(128)
      common/aux36/lft,llt
      common/energy/xinen
      common/double/iprec,ncpw,unit
c
      do 10 i=lft,llt
      scl0(i)=.50*(sign(1.0*unit,ff(i)+.50)+sign(1.0*unit,2.5-ff(i)))
      scl1(i)=1.-(.5+sign(.5*unit,ff(i)-2.5))
     1  *(.5+sign(.5*unit,def(i)-1.))
      fpnew=scl0(i)*pnew(i)
      sign1(i)=scl1(i)*(sign1(i)+fpnew)
      sign2(i)=scl1(i)*(sign2(i)+fpnew)
      sign3(i)=scl1(i)*(sign3(i)+fpnew)
   10 continue
c
      do 20 i=lft,llt
      xinen=xinen-max(scl0(i),scl1(i))*epx2(i)
   20 continue
c
      return
      end