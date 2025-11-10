      subroutine sl1ds3 (x, nsv, msr, ssm, ilocs, i, is)
c     implicit double precision (a-h,o-z)                                    dp
      parameter (nel = 128)
      dimension x(3,*), nsv(*), msr(*), ssm(*), ilocs(*)
      common /aux14 /  y1(nel), y2(nel), y3(nel),xa1(nel),xa2(nel),
     .                 xa3(nel),xb1(nel),xb2(nel),xb3(nel), xn1(nel),
     .                 xn2(nel),xn3(nel), ss(nel),d(nel),dmax(nel),
     .                 hpa(nel),hpb(nel),pf(nel),press(nel),
     .                 xbxa1(nel),xbxa2(nel),xbxa3(nel),xbxal(nel),
     .                 yxa1(nel),yxa2(nel),yxa3(nel),xbxali(nel),
     .                 ydist1(nel),ydist2(nel),ydist3(nel),
     .                 f1(nel),f2(nel),f3(nel),fa1(nel),fa2(nel),
     .                 fa3(nel),fb1(nel),fb2(nel),fb3(nel)
c     --  update vector n and coordinate ss for slave node ss  --
      js  = nsv(is)
      im  = ilocs(is)
      jma = msr(im)
      jmb = msr(im+1)
      xbxa1(i) = x(1,jmb) - x(1,jma)
      xbxa2(i) = x(2,jmb) - x(2,jma)
      xbxa3(i) = x(3,jmb) - x(3,jma)
      xbxal(i) = xbxa1(i)*xbxa1(i) + xbxa2(i)*xbxa2(i) +
     .           xbxa3(i)*xbxa3(i)
      xbxal(i) = sqrt(xbxal(i))
      xbxali(i) = 1. / (xbxal(i) + 1.e-10)
      xn1(i) = xbxa1(i) * xbxali(i)
      xn2(i) = xbxa2(i) * xbxali(i)
      xn3(i) = xbxa3(i) * xbxali(i)
      yxa1(i) = y1(i) - x(1,jma)
      yxa2(i) = y2(i) - x(2,jma)
      yxa3(i) = y3(i) - x(3,jma)
      ss(i) = (yxa1(i)*xn1(i) + yxa2(i)*xn2(i) + yxa3(i)*xn3(i)) *
     .        xbxali(i)
      ydist1(i) = yxa1(i) - ss(i) * xbxa1(i)
      ydist2(i) = yxa2(i) - ss(i) * xbxa2(i)
      ydist3(i) = yxa3(i) - ss(i) * xbxa3(i)
      ssm(is) = ss(i)
      return
      end