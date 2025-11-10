      subroutine frcmap(xx,eta,ierr)
c     implicit double precision (a-h,o-z)                                    dp
c
      common/bkfr/x(3,8)
c
      dimension eta(3),a(3),b(3),c(3),d(3),e(3),f(3),g(3),h(3),
     1          xe(3,3),dje(3),di(3),xs(3),xg(3),hh(3,3),eto(3),
     1          xx(3)
c
      kk=0
c
      do 10 i=1,3
      x12=x(i,1)+x(i,2)
      x12b=x(i,2)-x(i,1)
      x34=x(i,3)+x(i,4)
      x34b=x(i,3)-x(i,4)
      x56=x(i,5)+x(i,6)
      x56b=x(i,6)-x(i,5)
      x78=x(i,7)+x(i,8)
      x78b=x(i,7)-x(i,8)
      x1234=x12+x34
      x1234p=x12-x34
      x5678=x56+x78
      x5678p=x56-x78
      x1234b=x12b+x34b
      x1234y=x12b-x34b
      x5678b=x56b+x78b
      x5678y=x56b-x78b
      a(i)=x1234+x5678
      b(i)=x1234b+x5678b
      c(i)=-x1234p-x5678p
      d(i)=x5678-x1234
      e(i)=-x1234y-x5678y
      f(i)=x1234p-x5678p
      g(i)=x5678b-x1234b
      h(i)=x1234y-x5678y
      eta(i)=0.
      eto(i)=1.
      xg(i)=a(i)
      xs(i)=8.0*xx(i)+a(i)
   10 continue
c
      do 100 ll=1,4
c
      do 20 i=1,3
      di(i)=xs(i)-xg(i)
      comt=e(i)+h(i)*eta(3)
      xe(i,1)=b(i)+comt*eta(2)+g(i)*eta(3)
      xe(i,2)=c(i)+comt*eta(1)+f(i)*eta(3)
      xe(i,3)=d(i)+(f(i)+h(i)*eta(1))*eta(2)+g(i)*eta(1)
   20 continue
c
      call fslv(di,xe,eta)
c
      if ((eta(1)-eto(1))**2+(eta(2)-eto(2))**2
     1   +(eta(3)-eto(3))**2.lt.1.e-10) return
c
      do 30 i=1,3
      eto(i)=eta(i)
      xg(i)=a(i)+(b(i)+(e(i)+h(i)*eta(3))*eta(2)
     1     +g(i)*eta(3))*eta(1)+(c(i)+f(i)*eta(3))*eta(2)
     2     +d(i)*eta(3)
   30 continue
c
  100 continue
c
      do 200 kk=1,10
c
      do 120 i=1,3
      di(i)=xs(i)-xg(i)
      comt=e(i)+h(i)*eta(3)
      xe(i,1)=b(i)+comt*eta(2)+g(i)*eta(3)
      xe(i,2)=c(i)+comt*eta(1)+f(i)*eta(3)
      xe(i,3)=d(i)+(f(i)+h(i)*eta(1))*eta(2)+g(i)*eta(1)
  120 continue
c
      do 140 ii=1,3
      dje(ii)=di(1)*xe(1,ii)+di(2)*xe(2,ii)+di(3)*xe(3,ii)
      do 130 i=1,3
      hh(i,ii)=xe(1,ii)*xe(1,i)+xe(2,ii)*xe(2,i)+xe(3,i)*xe(3,ii)
  130 continue
  140 continue
c
      dih=di(1)*h(1)+di(2)*h(2)+di(3)*h(3)
      hh(1,2)=hh(1,2)-di(1)*e(1)-di(2)*e(2)-di(3)*e(3)-dih*eta(3)
      hh(2,1)=hh(1,2)
      hh(1,3)=hh(1,3)-di(1)*g(1)-di(2)*g(2)-di(3)*g(3)-dih*eta(2)
      hh(3,1)=hh(1,3)
      hh(2,3)=hh(2,3)-di(1)*f(1)-di(2)*f(2)-di(3)*f(3)-dih*eta(1)
      hh(3,2)=hh(2,3)
c
      call fslv(dje,hh,eta)
c
      if ((eta(1)-eto(1))**2+(eta(2)-eto(2))**2
     1   +(eta(3)-eto(3))**2.lt.1.e-10) return
c
      do 160 i=1,3
      eto(i)=eta(i)
      xg(i)=a(i)+(b(i)+(e(i)+h(i)*eta(3))*eta(2)
     1     +g(i)*eta(3))*eta(1)+(c(i)+f(i)*eta(3))*eta(2)
     1     +d(i)*eta(3)
  160 continue
c
  200 continue
c
      write(13,1)
    1 format(' convergence failure in routine frcmap')
      write(13,2) xs,x
    2 format(1x/' xs='/3(1x,1pe14.7)/' xnodes='/(3(1x,1pe14.7)))
      call empty(13)
c
      return
      end