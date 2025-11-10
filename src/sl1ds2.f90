      subroutine sl1ds2 (last, ssm)
c     implicit double precision (a-h,o-z)                                    dp
      dimension ssm(*)
      parameter (nel = 128)
      common /aux14 /  y1(nel), y2(nel), y3(nel),xa1(nel),xa2(nel),
     .                 xa3(nel),xb1(nel),xb2(nel),xb3(nel), xn1(nel),
     .                 xn2(nel),xn3(nel), ss(nel),d(nel),dmax(nel),
     .                 hpa(nel),hpb(nel),pf(nel),press(nel),
     .                 xbxa1(nel),xbxa2(nel),xbxa3(nel),xbxal(nel),
     .                 yxa1(nel),yxa2(nel),yxa3(nel),xbxali(nel),
     .                 ydist1(nel),ydist2(nel),ydist3(nel),
     .                 f1(nel),f2(nel),f3(nel),fa1(nel),fa2(nel),
     .                 fa3(nel),fb1(nel),fb2(nel),fb3(nel)
c
c     . given a point y and two points xa and xb, this subroutine
c       calculates:
c       1) the unitary vector parallel to the vector xb-xa,
c       2) the curvilinear coordinate s of the projection of point y
c          along the axis aligned with vector xb-xa with origin in xa
c          and scale 1 = | xb-xa |
c          s = [ (y-xa) * (xb-xa) ] / [ (xb-xa) * (xb-xa) ]
c       3) the distance vector of y from line (xb-xa)
c
      do 10 i = 1, last
        xbxa1(i) = xb1(i) - xa1(i)
        xbxa2(i) = xb2(i) - xa2(i)
        xbxa3(i) = xb3(i) - xa3(i)
        xbxal(i) = xbxa1(i)*xbxa1(i) + xbxa2(i)*xbxa2(i) +
     .              xbxa3(i)*xbxa3(i)
        xbxal(i) = sqrt(xbxal(i))
        xbxali(i) = 1. / (xbxal(i) + 1.e-10)
        yxa1(i) = y1(i) - xa1(i)
        yxa2(i) = y2(i) - xa2(i)
        yxa3(i) = y3(i) - xa3(i)
        xn1(i) = xbxa1(i) * xbxali(i)
        xn2(i) = xbxa2(i) * xbxali(i)
        xn3(i) = xbxa3(i) * xbxali(i)
        ss(i) = (yxa1(i)*xn1(i) + yxa2(i)*xn2(i) + yxa3(i)*xn3(i))
     .          * xbxali(i)
        ydist1(i) = yxa1(i) - ss(i) * xbxa1(i)
        ydist2(i) = yxa2(i) - ss(i) * xbxa2(i)
        ydist3(i) = yxa3(i) - ss(i) * xbxa3(i)
        d(i) = (ss(i) - ssm(i)) * xbxal(i)
        ssm(i) = ss(i)
   10 continue
      return
      end