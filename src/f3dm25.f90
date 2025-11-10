      subroutine f3dm25(cm)                                             vax75
c     implicit double precision (a-h,o-w,y-z)                           vax75dp
c     implicit double precision (x)                                     vax75
      common/bk02/iburn,dt1,dt2,isdo                                    vax75
      common/aux2/dd1(128),dd2(128),dd3(128),dd4(128),dd5(128),         vax75
     1 dd6(128),wzzdt(128),wyydt(128),wxxdt(128)                        vax75
      common/aux14/                                                     vax75
     1 sig1(128),sig2(128),sig3(128),sig4(128),                         vax75
     2 sig5(128),sig6(128),epx1(128),epx2(128),epa1(128),epa2(128),     vax75
     3 epa4(128),epa5(128),epa6(128)                                    vax75
      common/aux18/dd(128),def(128)                                     vax75
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),        vax75
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel             vax75
      common/aux35/rhoa(128),cb(128),davg(128),p(128)                   vax75
      common/aux36/lft,llt                                              vax75
      dimension  cm(*)                                                  vax75
      common/dbk02/jiburn,xdt1,xdt2,jisdo                               vax75
      common/daux2/xdd1(128),xdd2(128),xdd3(128),xdd4(128),xdd5(128),   vax75
     1 xdd6(128),xwzzdt(128),xwyydt(128),xwxxdt(128)                    vax75
      common/daux14/                                                    vax75
     1 xsig1(128),xsig2(128),xsig3(128),xsig4(128),                     vax75
     2 xsig5(128),xsig6(128),xepx1(128),xepx2(128),xepa1(128),          vax75
     3 xepa2(128),xepa4(128),xepa5(128),xepa6(128)                      vax75
      common/daux18/xdd(128),xdef(128)                                  vax75
      common/daux33/jix1(128),jix2(128),jix3(128),jix4(128),jix5(128),  vax75
     1        jix6(128),jix7(128),jix8(128),jmxt(128),jnmel             vax75
      common/daux35/xrhoa(128),xcb(128),xdavg(128),xp(128)              vax75
      common/daux36/jlft,jllt                                           vax75
      dimension  xcm(19)                                                vax75
c
      jiburn=iburn                                                      vax75
      xdt1=dble(dt1)                                                    vax75
      xdt2=dble(dt2)                                                    vax75
      jisdo=isdo                                                        vax75
      jnmel=nmel                                                        vax75
      jlft=lft                                                          vax75
      jllt=llt                                                          vax75
      do 10 i=lft,llt                                                   vax75
      xdd1(i)=dble(dd1(i))                                              vax75
      xdd2(i)=dble(dd2(i))                                              vax75
      xdd3(i)=dble(dd3(i))                                              vax75
      xdd4(i)=dble(dd4(i))                                              vax75
      xdd5(i)=dble(dd5(i))                                              vax75
      xdd6(i)=dble(dd6(i))                                              vax75
      xsig1(i)=dble(sig1(i))                                            vax75
      xsig2(i)=dble(sig2(i))                                            vax75
      xsig3(i)=dble(sig3(i))                                            vax75
      xsig4(i)=dble(sig4(i))                                            vax75
      xsig5(i)=dble(sig5(i))                                            vax75
      xsig6(i)=dble(sig6(i))                                            vax75
      xepx1(i)=dble(epx1(i))                                            vax75
      xepx2(i)=dble(epx2(i))                                            vax75
      xepa1(i)=dble(epa1(i))                                            vax75
      xepa2(i)=dble(epa2(i))                                            vax75
      xepa4(i)=dble(epa4(i))                                            vax75
      xepa5(i)=dble(epa5(i))                                            vax75
      xepa6(i)=dble(epa6(i))                                            vax75
      xdd(i)=dble(dd(i))                                                vax75
      xdef(i)=dble(def(i))                                              vax75
      jmxt(i)=mxt(i)                                                    vax75
      xrhoa(i)=dble(rhoa(i))                                            vax75
      xcb(i)=dble(cb(i))                                                vax75
      xdavg(i)=dble(davg(i))                                            vax75
      xp(i)=dble(p(i))                                                  vax75
   10 continue                                                          vax75
      mx=48*(mxt(lft)-1)                                                vax75
      do 15 i=1,19                                                      vax75
      xcm(i)=dble(cm(mx+i))                                             vax75
   15 continue                                                          vax75
c
      call f3dm25a(xcm)                                                 vax75
c
      do 20 i=lft,llt                                                   vax75
      sig1(i)=xsig1(i)                                                  vax75
      sig2(i)=xsig2(i)                                                  vax75
      sig3(i)=xsig3(i)                                                  vax75
      sig4(i)=xsig4(i)                                                  vax75
      sig5(i)=xsig5(i)                                                  vax75
      sig6(i)=xsig6(i)                                                  vax75
      epx1(i)=xepx1(i)                                                  vax75
      epx2(i)=xepx2(i)                                                  vax75
      epa1(i)=xepa1(i)                                                  vax75
      epa2(i)=xepa2(i)                                                  vax75
      epa4(i)=xepa4(i)                                                  vax75
      epa5(i)=xepa5(i)                                                  vax75
      epa6(i)=xepa6(i)                                                  vax75
      cb(i)=xcb(i)                                                      vax75
      davg(i)=xdavg(i)                                                  vax75
      p(i)=xp(i)                                                        vax75
   20 continue                                                          vax75
c
      return                                                            vax75
      end