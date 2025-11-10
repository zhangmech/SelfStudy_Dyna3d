      subroutine printm (n,mod,ro,cm,ieost,eosp,ihgq,hgq,iqtype,bqs,
     1 csprop,head,itype,angles,thrmpr,nip,ishlfm)
c     implicit double precision (a-h,o-z)                                    dp
c
c     subroutine to print out material properties
c
      real*8 head                                                       vax75
      common/bk22/prop(48)
      common/visc/ihgqdf,hgqcdf,ibqsdf,bqs1df,bqs2df
      dimension cm(*),eosp(*),bqs(*),csprop(*),head(2,12),angles(*),
     1 thrmpr(48,*)
c
      print*, 'start of printm'
      if (n.eq.1) then
      write (13,310)
      write (13,320)
      write(13,321)
      write (13,330)
      write (13,340)
      write (13,350)
      write (13,360) ihgqdf,hgqcdf,ibqsdf,bqs1df,bqs2df
      endif
      write (13,370) (head(1,j),j=1,12)
      write (13,380) n,mod,ieost,ihgq,iqtype,ro,hgq,(bqs(j),j=1,2),itype
      if (itype.eq.2) then
      if (ihgq.le.3) ihgq=1
      if (ihgq.gt.3) ihgq=3
      endif
c
      go to (10,20,30,40,50,60,70,80,90,100,110,120,130,140,150,160,170,
     1 180,190,10,200,210,230,250,260,270,272,30,274,30,
     1   275,276,277,278,279), mod
c
c     model = 1    l i n e a r   i s o t r o p i c
c
   10 if (mod.ne.20) then
      write (13,390) (prop(i),i=1,2)
      else
      write (13,1000)(prop(i),i=1,5)
      endif
      go to 280
c
c     model = 2    l i n e a r   o r t h o t r o p i c
c
   20 write (13,400) (prop(i),i=1,10)
      write (13,440) (prop(i),i=20,22),(prop(i),i=11,17),(prop(i),i=23,2
     1 5)
      go to 280
c
c     model = 3    e l a s t o p l a s t i c (von mises yield criterion)
c
   30 write (13,480) (prop(i),i=1,5)
c
      go to 280
c
c     model = 4    t h e r m o e l a s t i c  -  p l a s t i c
c
   40 write (13,490) (cm(i),i=1,48)
c
      go to 280
c
c     model = 5    s o i l  a n d  c r u s h a b l e  f o a m
c
   50 write (13,500) (prop(i),i=1,6),(prop(i),i=11,19),(prop(i),i=21,29)
c
      go to 280
c
c     model = 6    v i s c o e l a s t i c
c
   60 if (prop(5).eq.0) then
      write (13,510) (prop(i),i=1,4)
      else
      write(13,512) (prop(i),i=1,4)
      endif
c
      go to 280
c
c     model = 7    f i n i t e   e l a s t i c   r u b b e r
c
   70 if (cm(2).eq.0.0) cm(2)=.463
      write (13,520) (cm(i),i=1,2)
c
      go to 280
c
c     model = 8    j w l   h i g h   e x p l o s i v e
c
   80 write (13,530) (prop(i),i=1,3)
c
      go to 280
c
c     model = 9    n u l l   m a t e r i a l
c
   90 write (13,540) (cm(i),i=1,2)
c
      go to 280
c
c     model = 10   h y d r o d y n a m i c
c                         e l a s t i c  -  p l a s t i c
c
  100 write (13,550) (prop(i),i=1,7),(prop(i),i=17,48)
c
      go to 280
c
c     model = 11   s t e i n b e r g - g u i n a n   m o d e l
c
  110 write (13,560) (prop(i),i=1,10)
      write (13,570) (prop(i),i=11,17)
      write (13,580) (prop(i),i=23,32)
c
      go to 280
c
c     model = 12    h y d r o d y n a m i c
c                         e l a s t i c  -  p l a s t i c
c
  120 write (13,760) (prop(i),i=1,3),prop(6)
c
      go to 280
c
c     model = 13    e l a s t i c - p l a s t i c   w i t h
c                         f a i l u r e    m o d e l
c
  130 write (13,770) (prop(i),i=1,6)
c
      go to 280
c
c     model = 14    s o i l   a n d   c r u s h a b l e   f o a m
c                            w i t h   f a i l u r e   m o d e l
c
  140 write (13,505) (prop(i),i=1,5),cm(47),prop(6),cm(48),
     1            (prop(i),i=11,19),(prop(i),i=21,29)
c
      go to 280
c
c     model = 15  j o h n s o n   p l a s t i c i t y   m o d e l
c
  150 write (13,610) (prop(i),i=1,13)
      write (13,620) (prop(i),i=17,21),
     1               (prop(i),i=41,43)
c
      go to 280
c
c     model = 16   p s e u d o   t e n s o r
c        c o n c r e t e / g e o l o g i c a l   m o d e l
c
  160 continue
      call prmt16 (13,cm,ieost,eosp,head)
c
      go to 280
c
c     model = 17    e l a s t o p l a s t i c (von mises yield criterion
c     with fracture
c
  170 write (13,820) (prop(i),i=1,5)
c
      go to 280
c
c     model = 18  p o w e r   l a w   p l a s t i c i t y
c
  180 write (13,840) (cm(i),i=1,4)
c
      go to 280
c
c     model = 19  s t r a i n r a t e   s e n s i t i v e
c                 p l a s t i c i t y
c
  190 write (13,850) (cm(i),i=1,8)
c
      go to 280
c
c     model = 21  t h e r m a l   o r t h o t r o p i c
c
  200 write (13,410) (prop(i),i=1,6),(prop(i),i=23,25),(prop(i),i=7,10)
      write (13,440) (prop(i),i=20,22),(prop(i),i=11,18),(prop(i),i=17,1
     1 9)
c
      go to 280
c
c     model = 22  o r t h o t r o p i c   d a m a g e   m o d e l
c
  210 write (13,400) (prop(i),i=1,10)
      if (itype.eq.0) then
      write (13,405)  prop(11)
      endif
      write (13,420) (prop(i),i=26,30),(prop(i),i=45,48)
      write (13,450) (prop(i),i=13,18)
      if (itype.ne.0) then
      write (13,460) (angles(i),i=1,nip)
      endif
      write (13,470)
      do 220 i=1,nip
      angles(i)=angles(i)/57.29577951
  220 continue
c
      go to 280
c
c     model = 23  t h e r m a l   o r t h o t r o p i c   c u r v e s
c
  230 write (13,430) (prop(i),i=1,6),prop(10)
      write (13,450) (prop(i),i=13,18)
      numpts=nint(prop(1))
      write (13,980) (thrmpr(i,1),i=1,numpts)
      write (13,860) (thrmpr(i,2),i=1,numpts)
      write (13,870) (thrmpr(i,3),i=1,numpts)
      write (13,880) (thrmpr(i,4),i=1,numpts)
      write (13,890) (thrmpr(i,5),i=1,numpts)
      write (13,900) (thrmpr(i,6),i=1,numpts)
      write (13,910) (thrmpr(i,7),i=1,numpts)
      write (13,920) (thrmpr(i,8),i=1,numpts)
      write (13,930) (thrmpr(i,9),i=1,numpts)
      write (13,940) (thrmpr(i,10),i=1,numpts)
      write (13,950) (thrmpr(i,11),i=1,numpts)
      write (13,960) (thrmpr(i,12),i=1,numpts)
      write (13,970) (thrmpr(i,13),i=1,numpts)
      if (nip.gt.0) then
      write (13,460) (thrmpr(i,14),i=1,nip)
      endif
      write (13,470)
      do 240 i=1,nip
      thrmpr(i,14)=thrmpr(i,14)/57.29577951
  240 continue
c
      go to 280
c
c     model = 24   i s o t r o p i c   p l a s t i c i t y
c
  250 write (13,990) (cm(i),i=1,21),cm(48),cm(47)
      go to 280
c
c     model = 25   t w o - i n v a r i a n t   c a p   m o d e l
c
  260 write (13,630) (cm(i),i=1,13),cm(16),cm(15),cm(17),
     1 cm(18),cm(19)
      call empty (13)
      return
c
  270 write (13,640) (cm(i),i=1,14)
      return
c
  272 write (13,644) (cm(i),i=1,3)
      go to 280
c
  274 write (13,645) (cm(i),i=1,2),(cm(i),i=9,16),(cm(i),i=17,24)
      go to 280
c
c     model = 31 f r a z e r   n a s h   r u b b e r
c
  275 write (13,1010) (cm(i),i=1,10)
      write (13,1020)  cm(11),cm(16),cm(17)
      return
c
c     model = 32    r a m b e r g  - o s g o o d   m o d e l
c
  276 continue
      write (13,1022) (prop(i),i=1,5)
c
      go to 280
c
c     model = 33 anisotropic plasticity  (roger logan model)
c
  277 write (13,995) (cm(i),i=1,11)
      go to 280
c
c     model = 34 anisotropic plasticity  (whirley-engelmann model)
c
  278 write (13,996) (cm(i),i=1,21,5)
      go to 280
c
c     model = 35 forming limit plasticity (logan model)
c
  279 write (13,997) cm(1),cm(9),cm(17),cm(25),cm(26),cm(10),
     1 cm(11),cm(12),cm(13),cm(18)
      go to 280
c
  280 if (itype.eq.0.and.ieost.eq.0) return
      if (itype.eq.0) go to 300
      if (csprop(1).gt.1.0.and.csprop(1).gt.csprop(2)) then
      csprop(2)=csprop(1)
      csprop(1)=1.0
      endif
      if (itype.eq.1) then
      if (csprop(2).lt.0.) csprop(3)=2.0
      write (13,780) (csprop(i),i=1,3)
      write (13,790) ishlfm,(csprop(i),i=9,16)
      return
      endif
      if (csprop(3).eq.0.) csprop(3)=3.0
      if (itype.eq.3) go to 290
      if (ishlfm.eq.3) then
      csprop(2)=csprop(2)/3.
      write (13,800) (csprop(i),i=1,4)
      csprop(2)=3.*csprop(2)
      else
      write (13,800) (csprop(i),i=1,4)
      endif
      write (13,810) ishlfm,(csprop(i),i=9,16)
      return
  290 if (csprop(2).eq.2.) csprop(2)=3.
      if (csprop(2).eq.4.) csprop(2)=5.
      write (13,830) (csprop(i),i=1,2)
      return
c
c     write out equation-of-state data when applicable
c
  300 write (13,650) (head(2,j),j=1,12)
      if (eosp(9).eq.0.0.and.ieost.eq.1) eosp(9)=1.0
      if (eosp(7).eq.0.0.and.ieost.eq.2) eosp(7)=1.0
      if (eosp(7).eq.0.0.and.ieost.eq.3) eosp(7)=1.0
      if (eosp(8).eq.0.0.and.ieost.eq.4) eosp(8)=1.0
      if (eosp(34).eq.0.0.and.ieost.eq.5) eosp(34)=1.0
      if (eosp(9).eq.0.0.and.ieost.eq.6) eosp(9)=1.0
      if (eosp(34).eq.0.0.and.ieost.eq.7) eosp(34)=1.0
c
      if (ieost.eq.1) write (13,660) (eosp(i),i=1,9)
      if (ieost.eq.2) write (13,670) (eosp(i),i=1,7)
      if (ieost.eq.3) write (13,680) (eosp(i),i=1,7)
      if (ieost.eq.4) write (13,690) (eosp(i),i=1,8)
      if (ieost.eq.5) write (13,700) (eosp(i),i=1,12)
      if (ieost.eq.5) write (13,710) (eosp(i),i=13,20)
      if (ieost.eq.5) write (13,720) (eosp(i),i=21,34)
      if (ieost.eq.6) write (13,730) (eosp(i),i=1,10)
      if (ieost.eq.7) write (13,590) (eosp(i),i=1,12)
      if (ieost.eq.7) write (13,600) (eosp(i),i=13,22),(eosp(j),j=30,32)
      if (ieost.eq.8) write (13,740) (eosp(i),i=1,43)
      if (ieost.eq.9) write (13,750) (eosp(i),i=1,33)
      if (ieost.eq.11) call pres11 (13,eosp)
c
      return
c
  310 format('1',//' m a t e r i a l   d e f i n i t i o n '///,
     1   ' material models                       '/,
     2   '     eq.1   isotropic elastic          '/,
     3   '     eq.2   orthotropic elastic        '/,
     4   '     eq.3   kinematic/isotropic elastic-plastic '/,
     5   '     eq.4   thermo-elastic-plastic     '/,
     6   '     eq.5   soil and crushable foam    '/,
     7   '     eq.6   viscoelastic         '/,
     8   '     eq.7   blatz-ko hyperelastic rubber  '/,
     9   '     eq.8   high explosive        '/,
     $   '     eq.9   fluid material              '/,
     $   '     eq.10  isotropic elastic-plastic hydrodynamic'/,
     $   '     eq.11  steinberg-guinan high-rate elastic-plastic'/,
     $   '     eq.12  isotropic elastic-plastic '/,
     $   '     eq.13  elastic-plastic with failure '/,
     $   '     eq.14  soil and crushable foam with failure ')
  320 format(
     1   '     eq.15  johnson/cook elastic-plastic '/,
     2   '     eq.16  concrete/geological material '/,
     3   '     eq.17  elastic-plastic with oriented cracks'/,
     4   '     eq.18  power law isotropic elastic-plastic  '/,
     5   '     eq.19  strain rate dependent elastic-plastic'/,
     6   '     eq.20  rigid      '/,
     7   '     eq.21  thermal orthotropic elastic'/,
     8   '     eq.22  fiber composite with  damage  '/,
     9   '     eq.23  thermal orthotropic elastic w/ variable props'/,
     $   '     eq.24  rate-dependent tabular elastic-plastic'/,
     $   '     eq.25  extended two-invariant geologic cap'/,
     $   '     eq.26  crushable metallic honeycomb    '/,
     $   '     eq.27  compressible mooney-rivlin hyperelastic rubber'/,
     $   '     eq.28  resultant plasticity '/,
     $   '     eq.29  not currently available')
  321 format(
     $   '     eq.30  closed form update elastic-plastic for shells '/,
     $   '     eq.31  frazer-nash hyperelastic rubber'/,
     $   '     eq.32  ramberg osgood elastic-plastic'/,
     $   '     eq.33  hill general anisotropic plasticity'/,
     $   '     eq.34  hill normal anisotropic plasticity for shells'/
     $   '     eq.35  elastic-plastic with forming limit diagram'/)
  330 format(
     1   ' equation-of-state models             '/,
     2   '     eq.1   linear polynomial         '/,
     3   '     eq.2   jwl high explosive        '/,
     4   '     eq.3   sack high explosive    '/,
     5   '     eq.4   gruneisen                 '/,
     6   '     eq.5   ratio of polynomials      '/,
     7   '     eq.6   linear polynomial with energy deposition'/,
     8   '     eq.7   initiation and reaction in he  '/,
     9   '     eq.8   compaction                '/,
     $   '     eq.9   tabulated                 '/,
     $   '     eq.10  not currently available'/,
     $   '     eq.11  pore collapse      '//)
  340 format(
     1   ' hourglass viscosity models                     '/,
     2   '     eq.1   standard                            '/,
     3   '     eq.2   flanagan-belytschko viscous form    '/,
     4   '     eq.3   full flanagan-belytschko viscous form    '/,
     5   '            (belytschko constant stress elements)    '/,
     6   '     eq.4   flanagan-belytschko stiffness form  '/,
     7   '     eq.5   full flanagan-belytschko stiffness form  '/,
     8   '            (belytschko constant stress elements)    '//)
  350 format(
     1   ' bulk viscosity models                '/,
     2   '     eq.1   standard                  '////)
  360 format(
     1   ' default viscosities                  '/,
     2   '     hourglass viscosity type..............',i5,/,
     3   '     hourglass viscosity coefficient.......',e12.4,/,
     4   '     bulk viscosity type...................',i5,/,
     5   '     quadratic bulk viscosity coefficient..',e12.4,/,
     6   '     linear bulk viscosity coefficient.....',e12.4,////)
  370 format(/1x,12a6/)
  380 format(' material constants set number .... ',i5//,
     1        10x,' material model ............. ',i5/,
     2        10x,' equation-of-state model .... ',i5/,
     3        10x,' hourglass viscosity model .. ',i5/,
     4        10x,' bulk viscosity model ....... ',i5//,
     5 5x,'den .............................. =', e12.4/,
     6 5x,'hourglass viscosity .............. =', e12.4/,
     7 5x,'quadratic bulk viscosity ......... =', e12.4/,
     8 5x,'linear bulk viscosity ............ =', e12.4/,
     9 5x,'element type ..................... =', i5/
     $ 5x,'     eq.0: 8-node solid element       '/
     $ 5x,'     eq.1: 2-node beam or truss element    '/
     $ 5x,'     eq.2: 4-node membrane or shell element'/
     $ 5x,'     eq.3: 8-node membrane or shell element'/)
  390 format(
     1 5x,'e ................................ =', e12.4/,
     2 5x,'vnu .............................. =', e12.4///)
  400 format(
     1 5x,'e(a) ............................. =', e12.4/,
     2 5x,'e(b) ............................. =', e12.4/,
     3 5x,'e(c) ............................. =', e12.4/,
     4 5x,'vnu(ba) .......................... =', e12.4/,
     5 5x,'vnu(ca) .......................... =', e12.4/,
     6 5x,'vnu(cb) .......................... =', e12.4/,
     7 5x,'g(ab) ............................ =', e12.4/,
     8 5x,'g(bc) ............................ =', e12.4/,
     9 5x,'g(ca) ............................ =', e12.4/,
     $ 5x,'material axes option ............. =', e12.4)
  405 format(
     $ 5x,'material axes change flag (solid). =', e12.4/
     $ 5x,'     eq.1: default                     '/
     $ 5x,'     eq.2: switch material axes a and b'/
     $ 5x,'     eq.3: switch material axes a and c'/)
  410 format(
     1 5x,'e(a) ............................. =', e12.4/,
     2 5x,'e(b) ............................. =', e12.4/,
     3 5x,'e(c) ............................. =', e12.4/,
     4 5x,'vnu(ba) .......................... =', e12.4/,
     5 5x,'vnu(ca) .......................... =', e12.4/,
     6 5x,'vnu(cb) .......................... =', e12.4/,
     7 5x,'alpha(a) ......................... =', e12.4/
     8 5x,'alpha(b) ......................... =', e12.4/
     9 5x,'alpha(c) ......................... =', e12.4/
     $ 5x,'g(ab) ............................ =', e12.4/,
     $ 5x,'g(bc) ............................ =', e12.4/,
     $ 5x,'g(ca) ............................ =', e12.4/,
     $ 5x,'material axes option ............. =', e12.4)
  420 format(
     $ 5x,'sc, shear strength ............... =', e12.4/,
     $ 5x,'xt, longitudinal tensile strength  =', e12.4/,
     $ 5x,'yt, transverse tensile strength .. =', e12.4/,
     $ 5x,'yc, transverse compressive strength=', e12.4/,
     $ 5x,'nonlinear shear stress prameter .. =', e12.4//,
     $ 5x,' **********************************************'/,
     $/2x,' the following input pertains to solid elements  '/,
     $ 5x,'sn, normal tensile strength ...... =', e12.4/,
     $ 5x,'syz, transverse shear strength ... =', e12.4/,
     $ 5x,'szx, transverse shear strength ... =', e12.4/,
     $ 5x,'kf, bulk modulus of failed material=', e12.4/,
     $ 5x,' **********************************************'/)
  430 format(
     & 5x,'number of points in curves ....... =', e12.4/,
     & 5x,'load curve # for radius vs. time . =', e12.4/,
     & 5x,'load curve # defining profile .... =', e12.4/,
     & 5x,'x-coordinate of spot center ...... =', e12.4/,
     & 5x,'y-coordinate of spot center ...... =', e12.4/,
     & 5x,'z-coordinate of spot center ...... =', e12.4/,
     & 5x,'material axes option ............. =', e12.4)
  440 format(
     1 5x,'node1 (option = 0.0) ............. =', e12.4/,
     2 5x,'node2 (option = 0.0) ............. =', e12.4/,
     3 5x,'node3 (option = 0.0) ............. =', e12.4/,
     4 5x,'xc    (option = 1.0) ............. =', e12.4/,
     5 5x,'yc    (option = 1.0) ............. =', e12.4/,
     6 5x,'zc    (option = 1.0) ............. =', e12.4/,
     7 5x,'l1    (option = 2.0 & 3.0) ....... =', e12.4/,
     8 5x,'l2    (option = 2.0 & 3.0) ....... =', e12.4/,
     9 5x,'l3    (option = 2.0 & 3.0) ....... =', e12.4/,
     $ 5x,'angle (option = 3.0) ............. =', e13.4/,
     $ 5x,'m1    (option = 2.0) ............. =', e12.4/,
     $ 5x,'m2    (option = 2.0) ............. =', e12.4/,
     $ 5x,'m3    (option = 2.0) ............. =', e12.4///)
  450 format(
     $ 5x,'xp,a1,v1 (option = 1,2,3) ........ =', e12.4/,
     $ 5x,'yp,a2,v2 (option = 1,2,3) ........ =', e12.4/,
     $ 5x,'zp,a3,v3 (option = 1,2,3) ........ =', e12.4/,
     $ 5x,'d1       (option =   2  ) ........ =', e12.4/,
     $ 5x,'d2       (option =   2  ) ........ =', e12.4/,
     $ 5x,'d3       (option =   2  ) ........ =', e12.4)
  460 format(
     1(5x,'material angles .................. =',3e11.2))
  470 format(///)
  480 format(
     1 5x,'e ................................ =', e12.4/,
     2 5x,'vnu .............................. =', e12.4/,
     3 5x,'yield ............................ =', e12.4/,
     4 5x,'e (harden) ....................... =', e12.4/,
     5 5x,'hardening parmeter ............... =', e12.4///)
  490 format(
     1 5x,'temp ............................. =',8(e9.2,1x),/,
     2 5x,'e ................................ =',8(e9.2,1x),/,
     3 5x,'vnu .............................. =',8(e9.2,1x),/,
     4 5x,'alpha ............................ =',8(e9.2,1x),/,
     5 5x,'yield ............................ =',8(e9.2,1x),/,
     6 5x,'e (harden) ....................... =',8(e9.2,1x),///)
  500 format(
     1 5x,'shear ............................ =', e12.4/,
     2 5x,'bulk ............................. =', e12.4/,
     3 5x,'a0 ............................... =', e12.4/,
     4 5x,'a1 ............................... =', e12.4/,
     5 5x,'a2 ............................... =', e12.4/,
     6 5x,'pressure cutoff .................. =', e12.4/,
     9 5x,'ln(v/v0) ......................... =',/9(e8.1,1x),/,
     a 5x,'pressure ......................... =',/9(e8.1,1x),///)
  505 format(
     1 5x,'shear ............................ =', e12.4/,
     2 5x,'bulk ............................. =', e12.4/,
     3 5x,'a0 ............................... =', e12.4/,
     4 5x,'a1 ............................... =', e12.4/,
     5 5x,'a2 ............................... =', e12.4/,
     7 5x,'failure flag ..................... =', e12.4/,
     7 5x,'    =0 pressure failure criterion'/,
     7 5x,'    =1 max prin stress failure criterion'/,
     6 5x,'pressure cutoff .................. =', e12.4/,
     6 5x,'max principal stress at failure .. =', e12.4/,
     9 5x,'ln(v/v0) ......................... =',/9(e8.1,1x),/,
     a 5x,'pressure ......................... =',/9(e8.1,1x),///)
  510 format(' standard dyna3d viscoelastic model',/
     1 5x,'bulk ............................. =', e12.4/,
     2 5x,'short time shear modulus ......... =', e12.4/,
     3 5x,'long time shear modulus .......... =', e12.4/,
     4 5x,'decay constant ................... =', e12.4///)
  512 format(' kelvin-voigt viscoelastic model ',/
     1 5x,'                                    ',/
     1 5x,'bulk ............................. =', e12.4/,
     2 5x,'short time shear modulus ......... =', e12.4/,
     3 5x,'long time shear modulus .......... =', e12.4/,
     4 5x,'decay constant ................... =', e12.4///)
  520 format(
     1 5x,'g ................................ =', e12.4/,
     2 5x,'pr ............................... =', e12.4///)
  530 format(
     1 5x,'detonation velocity .............. =', e12.4/,
     2 5x,'chapman - jouget pressure ........ =', e12.4/,
     3 5x,'beta burn flag ................... =', e12.4/,
     4 10x,'eq.0.0: programmed burn ',/
     5 10x,'eq.1.0: beta burn  ',///)
  540 format(
     1 5x,'pressure cutoff .................. =', e12.4/,
     2 5x,'viscosity coefficient ............ =', e12.4 )
  550 format(
     1 5x,'g ................................ =', e12.4/,
     2 5x,'yield ............................ =', e12.4/,
     3 5x,'plastic hardening modulus ........ =', e12.4/,
     4 5x,'pressure cutoff .................. =', e12.4/,
     5 5x,'pressure hardening coefficient a1  =', e12.4/,
     6 5x,'pressure hardening coefficient a2  =', e12.4/,
     7 5x,'spall type ....................... =', e12.4/,
     8 5x,'effective plastic strain ......... =',8(e8.1,1x),/,
     9 5x,'effective plastic strain ......... =',8(e8.1,1x),/,
     $ 5x,'effective stress ................. =',8(e8.1,1x),/,
     $ 5x,'effective stress ................. =',8(e8.1,1x),///)
  560 format(
     1 5x,'g ................................ =', e12.4/,
     2 5x,'y0 ............................... =', e12.4/,
     3 5x,'beta ............................. =', e12.4/,
     4 5x,'n ................................ =', e12.4/,
     5 5x,'gammai ........................... =', e12.4/,
     6 5x,'ywm .............................. =', e12.4/,
     7 5x,'b ................................ =', e12.4/,
     8 5x,'bp ............................... =', e12.4/,
     9 5x,'h ................................ =', e12.4/,
     $ 5x,'f ................................ =', e12.4)
  570 format(
     1 5x,'a ................................ =', e12.4/,
     2 5x,'tm0 .............................. =', e12.4/,
     3 5x,'gamma0 ........................... =', e12.4/,
     4 5x,'sa  .............................. =', e12.4/,
     5 5x,'pcoff ............................ =', e12.4/,
     6 5x,'spall type ....................... =', e12.4/,
     7 5x,'rp ............................... =', e12.4 )
  580 format(
     1 5x,'ec0 .............................. =', e12.4/,
     2 5x,'ec1 .............................. =', e12.4/,
     3 5x,'ec2 .............................. =', e12.4/,
     4 5x,'ec3 .............................. =', e12.4/,
     5 5x,'ec4 .............................. =', e12.4/,
     6 5x,'ec5 .............................. =', e12.4/,
     7 5x,'ec6 .............................. =', e12.4/,
     8 5x,'ec7 .............................. =', e12.4/,
     9 5x,'ec8 .............................. =', e12.4/,
     $ 5x,'ec9 .............................. =', e12.4//)
  590 format(
     1 5x,'a ................................ =', e12.4/,
     2 5x,'b ................................ =', e12.4/,
     3 5x,'xp1 .............................. =', e12.4/,
     4 5x,'xp2 .............................. =', e12.4/,
     5 5x,'frer ............................. =', e12.4/,
     6 5x,'g ................................ =', e12.4/,
     7 5x,'r1 ............................... =', e12.4/,
     8 5x,'r2 ............................... =', e12.4/,
     9 5x,'r3 ............................... =', e12.4/,
     $ 5x,'r5 ............................... =', e12.4/,
     $ 5x,'r6 ............................... =', e12.4/,
     $ 5x,'fcrit ............................ =', e12.4 )
  600 format(
     1 5x,'freq ............................. =', e12.4/,
     2 5x,'grow ............................. =', e12.4/,
     3 5x,'em ............................... =', e12.4/,
     4 5x,'ar ............................... =', e12.4/,
     5 5x,'es ............................... =', e12.4/,
     6 5x,'cpv .............................. =', e12.4/,
     7 5x,'cvr .............................. =', e12.4/,
     8 5x,'eeta2 ............................ =', e12.4/,
     9 5x,'qcrit ............................ =', e12.4/,
     $ 5x,'enq .............................. =', e12.4/,
     $ 5x,'temp0 ............................ =', e12.4/,
     $ 5x,'shear ............................ =', e12.4/,
     $ 5x,'yield ............................ =', e12.4////)
  610 format(
     1 5x,'g ................................ =', e12.4/
     2 5x,'a ................................ =', e12.4/
     3 5x,'b ................................ =', e12.4/
     4 5x,'n ................................ =', e12.4/
     5 5x,'c ................................ =', e12.4/
     6 5x,'m ................................ =', e12.4/
     7 5x,'melt temperature ................. =', e12.4/
     8 5x,'room temperature ................. =', e12.4/
     9 5x,'eps0 ............................. =', e12.4/
     $ 5x,'specific heat .................... =', e12.4/
     $ 5x,'pressure cutoff .................. =', e12.4/
     $ 5x,'spall type ....................... =', e12.4/
     $ 5x,'iteration option ................. =', e12.4)
  620 format(
     1 5x,'d1 ............................... =', e12.4/,
     2 5x,'d2 ............................... =', e12.4/,
     3 5x,'d3 ............................... =', e12.4/,
     4 5x,'d4 ............................... =', e12.4/,
     5 5x,'d5 ............................... =', e12.4/,
     6 5x,'e (shells only)................... =', e12.4/,
     8 5x,'vnu (shells only)................. =', e12.4/,
     9 5x,'time step size for element deletion=',e12.4///)
  630 format(
     1 5x,'bulk ............................. =', e12.4/,
     2 5x,'shear ............................ =', e12.4/,
     3 5x,'alpha ............................ =', e12.4/,
     4 5x,'theta ............................ =', e12.4/,
     5 5x,'gama ............................. =', e12.4/,
     6 5x,'beta ............................. =', e12.4/,
     7 5x,'r ................................ =', e12.4/,
     8 5x,'d ................................ =', e12.4/,
     9 5x,'w ................................ =', e12.4/,
     $ 5x,'xint ............................. =', e12.4/,
     $ 5x,'nplot ............................ =', e12.4/,
     $ 5x,'ltype ............................ =', e12.4/,
     $ 5x,'tcut ............................. =', e12.4/,
     $ 5x,'fcut ............................. =', e12.4/,
     $ 5x,'elint ............................ =', e12.4/,
     $ 5x,'ivec (=0 vectorized) ............. =', e12.4/,
     $ 5x,'cbar ............................. =', e12.4/,
     $ 5x,'N (failfac) ...................... =', e12.4///)
  640 format(
     1 5x,'e ................................ =', e12.4/,
     2 5x,'vnu .............................. =', e12.4/,
     3 5x,'yield ............................ =', e12.4/,
     4 5x,'curve # for sigx versus relvol ... =', e12.4/,
     5 5x,'curve # for sigy versus relvol ... =', e12.4/,
     6 5x,'curve # for sigz versus relvol ... =', e12.4/,
     7 5x,'curve # for tau  versus relvol ... =', e12.4/,
     8 5x,'fully compacted relative volume .. =', e12.4/,
     9 5x,'ex0 .............................. =', e12.4/,
     $ 5x,'ey0 .............................. =', e12.4/,
     $ 5x,'ez0 .............................. =', e12.4/,
     $ 5x,'gxy0 ............................. =', e12.4/,
     $ 5x,'gyz0 ............................. =', e12.4/,
     $ 5x,'gzx0 ............................. =', e12.4///)
  644 format(
     1 5x,'a ................................ =', e12.4/,
     2 5x,'b ................................ =', e12.4/,
     3 5x,'pr ............................... =', e12.4///)
  645 format(
     1 5x,'e ................................ =', e12.4/,
     2 5x,'vnu .............................. =', e12.4/,
     3 5x,'moment values for force vs. u .... =',8(e9.2,1x),/,
     4 5x,'force vs. moment curve numbers ... =',8(e9.2,1x),///)
  650 format(///,1x,12a6,//)
  660 format(
     1 5x,'c0 ............................... =', e12.4/,
     2 5x,'c1 ............................... =', e12.4/,
     3 5x,'c2 ............................... =', e12.4/,
     4 5x,'c3 ............................... =', e12.4/,
     5 5x,'c4 ............................... =', e12.4/,
     6 5x,'c5 ............................... =', e12.4/,
     7 5x,'c6 ............................... =', e12.4/,
     8 5x,'e0 ............................... =', e12.4/,
     9 5x,'initial relative volume .......... =', e12.4///)
  670 format(
     1 5x,'a ................................ =', e12.4/,
     2 5x,'b ................................ =', e12.4/,
     3 5x,'r1 ............................... =', e12.4/,
     4 5x,'r2 ............................... =', e12.4/,
     5 5x,'omega ............................ =', e12.4/,
     6 5x,'initial energy/volume ............ =', e12.4/,
     7 5x,'initial relative volume .......... =', e12.4///)
  680 format(
     1 5x,'a1 ............................... =', e12.4/,
     2 5x,'a2 ............................... =', e12.4/,
     3 5x,'a3 ............................... =', e12.4/,
     4 5x,'b1 ............................... =', e12.4/,
     5 5x,'b2 ............................... =', e12.4/,
     6 5x,'initial energy/volume ............ =', e12.4/,
     7 5x,'initial relative volume .......... =', e12.4///)
  690 format(
     1 5x,'c  ............................... =', e12.4/,
     2 5x,'s1 ............................... =', e12.4/,
     3 5x,'s2 ............................... =', e12.4/,
     4 5x,'s3 ............................... =', e12.4/,
     5 5x,'g0 ............................... =', e12.4/,
     6 5x,'a  ............................... =', e12.4/,
     7 5x,'e0 ............................... =', e12.4/,
     8 5x,'initial relative volume .......... =', e12.4///)
  700 format(
     1 5x,'a10 .............................. =', e12.4/,
     2 5x,'a11 .............................. =', e12.4/,
     3 5x,'a12 .............................. =', e12.4/,
     4 5x,'a13 .............................. =', e12.4/,
     5 5x,'a20 .............................. =', e12.4/,
     6 5x,'a21 .............................. =', e12.4/,
     7 5x,'a22 .............................. =', e12.4/,
     8 5x,'a23 .............................. =', e12.4/,
     9 5x,'a30 .............................. =', e12.4/,
     $ 5x,'a31 .............................. =', e12.4/,
     $ 5x,'a32 .............................. =', e12.4/,
     $ 5x,'a33 .............................. =', e12.4 )
  710 format(
     1 5x,'a40 .............................. =', e12.4/,
     2 5x,'a41 .............................. =', e12.4/,
     3 5x,'a42 .............................. =', e12.4/,
     4 5x,'a43 .............................. =', e12.4/,
     5 5x,'a50 .............................. =', e12.4/,
     6 5x,'a51 .............................. =', e12.4/,
     7 5x,'a52 .............................. =', e12.4/,
     8 5x,'a53 .............................. =', e12.4 )
  720 format(
     1 5x,'a60 .............................. =', e12.4/,
     2 5x,'a61 .............................. =', e12.4/,
     3 5x,'a62 .............................. =', e12.4/,
     4 5x,'a63 .............................. =', e12.4/,
     5 5x,'a70 .............................. =', e12.4/,
     6 5x,'a71 .............................. =', e12.4/,
     7 5x,'a72 .............................. =', e12.4/,
     8 5x,'a73 .............................. =', e12.4/,
     9 5x,'alfa ............................. =', e12.4/,
     $ 5x,'a12beta .......................... =', e12.4/,
     $ 5x,'a14 .............................. =', e12.4/,
     $ 5x,'a24 .............................. =', e12.4/,
     $ 5x,'e0 ............................... =', e12.4/,
     $ 5x,'initial relative volume .......... =', e12.4///)
  730 format(
     1 5x,'c0 ............................... =', e12.4/,
     2 5x,'c1 ............................... =', e12.4/,
     3 5x,'c2 ............................... =', e12.4/,
     4 5x,'c3 ............................... =', e12.4/,
     5 5x,'c4 ............................... =', e12.4/,
     6 5x,'c5 ............................... =', e12.4/,
     7 5x,'c6 ............................... =', e12.4/,
     8 5x,'e0 ............................... =', e12.4/,
     9 5x,'initial relative volume .......... =', e12.4/,
     $ 5x,'load curve for energy generation . =', e12.4///)
  740 format(
     1 5x,'volumetric strain ................ =',5(e13.4,1x),/,
     2 5x,'volumetric strain ................ =',5(e13.4,1x),/,
     3 5x,'pressure with e=0 ................ =',5(e13.4,1x),/,
     4 5x,'pressure with e=0 ................ =',5(e13.4,1x),/,
     5 5x,'multiplier of gamma*e ............ =',5(e13.4,1x),/,
     6 5x,'multiplier of gamma*e ............ =',5(e13.4,1x),/,
     7 5x,'unloading bulk modulus ........... =',5(e13.4,1x),/,
     8 5x,'unloading bulk modulus ........... =',5(e13.4,1x),/,
     9 5x,'gamma ............................ =', e12.4/,
     $ 5x,'e0 ............................... =', e12.4/,
     $ 5x,'initial relative volume .......... =', e12.4///)
  750 format(
     1 5x,'volumetric strain ................ =',5(e13.4,1x),/,
     2 5x,'volumetric strain ................ =',5(e13.4,1x),/,
     3 5x,'pressure with e=0 ................ =',5(e13.4,1x),/,
     4 5x,'pressure with e=0 ................ =',5(e13.4,1x),/,
     5 5x,'multiplier of gamma*e ............ =',5(e13.4,1x),/,
     6 5x,'multiplier of gamma*e ............ =',5(e13.4,1x),/,
     7 5x,'gamma ............................ =', e12.4/,
     8 5x,'e0 ............................... =', e12.4/,
     9 5x,'initial relative volume .......... =', e12.4///)
  760 format(
     1 5x,'g ................................ =', e12.4/,
     2 5x,'yield ............................ =', e12.4/,
     3 5x,'e (harden) ....................... =', e12.4/,
     4 5x,'k  ............................... =', e12.4///)
  770 format(
     1 5x,'g ................................ =', e12.4/,
     2 5x,'yield ............................ =', e12.4/,
     3 5x,'e (harden) ....................... =', e12.4/,
     4 5x,'failure strain ................... =', e12.4/,
     5 5x,'failure pressure ................. =', e12.4/,
     6 5x,'k  ............................... =', e12.4///)
  780 format(
     1 5x,'shear area factor ................ =', e12.4/
     2 5x,'cross-section integration rule ... =', e12.4/
     3 5x,'     lt.0.0:absolute value is specified rule #  '/
     4 5x,'     eq.1.0:1 x 1 gauss (truss)'/
     5 5x,'     eq.2.0:2 x 2 gauss   (4  point circle)'/
     6 5x,'     eq.3.0:3 x 3 gauss   (9  point circle)'/
     7 5x,'     eq.4.0:3 x 3 lobatto (9  point circle)'/
     8 5x,'     eq.5.0:4 x 4 gauss   (16 point circle)'//
     9 5x,'cross section type ............... =', e12.4/
     $ 5x,'     eq.0.0: rectangular'/5x,'     eq.1.0: (tubular)'/
     $ 5x,'     eq.2.0: arbitrary',//)
  790 format(
     $ 5x,'beam  formulation ..................... =',i5/
     $ 5x,'     eq. 1: hughes-liu                       '/
     $ 5x,'     eq. 2: belytschko-schwer                '/
     $ 5x,'     eq. 3: simple truss                     '//
     1 5x,'y-fiber lengths or area: node 1 ....... =', e12.4/
     2 5x,'(outer diameter) or iyy: node 2 ....... =', e12.4//
     3 5x,'z-fiber lengths  or izz: node 1 ....... =', e12.4/
     4 5x,'(inner diameter) or ixx: node 2 ....... =', e12.4//
     5 5x,'y-ref. surface or sarea: node 1 ....... =', e12.4/
     6 5x,'     eq. 1.0:top         node 2 ....... =', e12.4/
     7 5x,'     eq. 0.0:middle    '/5x,'     eq.-1.0:bottom'//
     8 5x,'z-ref. surface:          node 1 ....... =', e12.4/
     9 5x,'     eq. 1.0:top         node 2 ....... =', e12.4/
     $ 5x,'     eq. 0.0:middle    '/5x,'     eq.-1.0:bottom'//)
  800 format(
     1 5x,'shear area factor ................ =', e12.4/
     2 5x,'thickness integration rule ....... =', e12.4/
     3 5x,'     eq.1.0:1 point  (membrane)    '/
     4 5x,'     eq.2.0:2 points               '/
     5 5x,'     eq.3.0:3 points               '/
     6 5x,'     eq.4.0:4 points               '/
     7 5x,'     eq.5.0:5 points               '/
     8 5x,'     gt.5.0:# pts. in trapezoidal rule  '//
     9 5x,'print out option ................. =', e12.4/
     $ 5x,'     eq.1.0:average resultants & fiber lengths       '/
     $ 5x,'     eq.2.0:resultants at plan points & fiber lengths'/
     $ 5x,'     eq.3.0:resultants,stresses all points & fiber lengths'//
     $ 5x,'integration rule ................. =', e12.4/
     $ 5x,'     lt.0.0:absolute value is specified rule #  '/
     $ 5x,'     eq.0.0:gauss                          '/
     $ 5x,'     eq.1.0:trapezoidal rule          '///)
  810 format(
     $ 5x,'shell formulation ..................... =',i5/
     $ 5x,'     eq. 1: hughes-liu                       '/
     $ 5x,'     eq. 2: belytschko-tsay                  '/
     $ 5x,'     eq. 3: bciz                             '/
     $ 5x,'     eq. 4: c0-triangular element            '/
     $ 5x,'     eq. 5: membrane element                 '/
     $ 5x,'     eq. 6: yase                            '//
     1 5x,'fiber lengths:           node 1 ....... =', e12.4/
     2 5x,'                         node 2 ....... =', e12.4/
     3 5x,'                         node 3 ....... =', e12.4/
     4 5x,'                         node 4 ....... =', e12.4//
     5 5x,'reference surface:       node 1 ....... =', e12.4/
     6 5x,'     eq. 1.0:top         node 2 ....... =', e12.4/
     7 5x,'     eq. 0.0:middle      node 3 ....... =', e12.4/
     8 5x,'     eq.-1.0:bottom      node 4 ....... =', e12.4//)
  820 format(
     1 5x,'e ................................ =', e12.4/,
     2 5x,'vnu .............................. =', e12.4/,
     3 5x,'yield ............................ =', e12.4/,
     4 5x,'e (harden) ....................... =', e12.4/,
     5 5x,'fracture strength ................ =', e12.4///)
  830 format(
     1 5x,'shear area factor ................ =', e12.4/
     2 5x,'thickness integration rule ....... =', e12.4/
     3 5x,'     eq.1.0:1 pt. gauss (membrane)  '/
     4 5x,'     eq.2.0:2 pt. gauss        '/
     5 5x,'     eq.3.0:3 pt. gauss        '/
     6 5x,'     eq.4.0:4 pt. gauss        '/
     7 5x,'     eq.5.0:5 pt. gauss        '//)
  840 format(
     1 5x,'e ................................ =', e12.4/
     2 5x,'vnu .............................. =', e12.4/
     3 5x,'k ................................ =', e12.4/
     4 5x,'m ................................ =', e12.4///)
  850 format(
     1 5x,'e ................................ =', e12.4/
     2 5x,'vnu .............................. =', e12.4/
     3 5x,'initial yield by load curve ...... =', e12.4/
     4 5x,'tangent modulus .................. =', e12.4/
     5 5x,'e by optional load curve ......... =', e12.4/
     6 5x,'tangent modulus by optional curve  =', e12.4/
     7 5x,'effective stress at failure curve  =', e12.4/
     8 5x,'time step size for element deletion=',e12.4///)
  860 format(
     1(5x,'e(a) ............................. =', 3e11.2))
  870 format(
     1(5x,'e(b) ............................. =', 3e11.2))
  880 format(
     1(5x,'e(c) ............................. =', 3e11.2))
  890 format(
     1(5x,'vnu(ba) .......................... =', 3e11.2))
  900 format(
     1(5x,'vnu(ca) .......................... =', 3e11.2))
  910 format(
     1(5x,'vnu(cb) .......................... =', 3e11.2))
  920 format(
     1(5x,'alpha(a) ......................... =', 3e11.2))
  930 format(
     1(5x,'alpha(b) ......................... =', 3e11.2))
  940 format(
     1(5x,'alpha(c) ......................... =', 3e11.2))
  950 format(
     1(5x,'g(ab) ............................ =', 3e11.2))
  960 format(
     1(5x,'g(bc) ............................ =', 3e11.2))
  970 format(
     1(5x,'g(ca) ............................ =', 3e11.2))
  980 format(
     1(5x,'temps ............................ =', 3e11.2))
  990 format(
     1 5x,'e ................................ =', e12.4/
     2 5x,'vnu .............................. =', e12.4/
     3 5x,'yield ............................ =', e12.4/
     4 5x,'e (harden) ....................... =', e12.4/
     5 5x,'plastic strain at failure ........ =', e12.4/
     6 5x,'effective plastic strain ......... =',8(e9.2,1x)/
     7 5x,'effective stress ................. =',8(e9.2,1x)/
     8 5x,'curve # for strainrate effects ... =', e12.4/
     9 5x,'time step size for element deletion=',e12.4)
  995 format(
     1 5x,'e ................................ =', e12.4/
     2 5x,'vnu .............................. =', e12.4/
     3 5x,'g ................................ =', e12.4/
     4 5x,'r ................................ =', e12.4/
     4 5x,'p ................................ =', e12.4/
     4 5x,'qxy .............................. =', e12.4/
     4 5x,'qyz .............................. =', e12.4/
     4 5x,'qzx .............................. =', e12.4/
     5 5x,'yield stress ..................... =', e12.4/
     4 5x,'beta ............................. =', e12.4/
     5 5x,'hardening modulus ................ =', e12.4)
  996 format(
     1 5x,'e ................................ =', e12.4/
     2 5x,'vnu .............................. =', e12.4/
     3 5x,'yield stress ..................... =', e12.4/
     4 5x,'hardening modulus ................ =', e12.4/
     5 5x,'anisotropy parameter (r) ......... =', e12.4)
  997 format(
     1 5x,'e ................................ =', e12.4/,
     2 5x,'vnu .............................. =', e12.4/,
     3 5x,'yield ............................ =', e12.4/,
     4 5x,'e (harden) ....................... =', e12.4/,
     5 5x,'hardening parmeter ............... =', e12.4/,
     1 5x,'efvt ............................. =', e12.4/,
     2 5x,'efpt ............................. =', e12.4/,
     3 5x,'efbt ............................. =', e12.4/,
     4 5x,'efvc ............................. =', e12.4/,
     5 5x,'scldev ........................... =', e12.4///)
 1000 format(
     1 5x,'e ................................ =', e12.4/
     2 5x,'vnu .............................. =', e12.4/
     3 5x,'rigid body constraint option ..... =', e12.4/
     4 5x,'translational constraint ......... =', e12.4/
     5 5x,'rotational constraint ............ =', e12.4///)
 1010 format(
     1 5x,'coeff c001 ....................... =', e12.4/,
     2 5x,'coeff c010 ....................... =', e12.4/,
     3 5x,'coeff c020 ....................... =', e12.4/,
     4 5x,'coeff c100 ....................... =', e12.4/,
     5 5x,'coeff c101 ....................... =', e12.4/,
     6 5x,'coeff c110 ....................... =', e12.4/,
     7 5x,'coeff c200 ....................... =', e12.4/,
     8 5x,'coeff c210 ....................... =', e12.4/,
     9 5x,'coeff c300 ....................... =', e12.4/,
     $ 5x,'coeff c400   ....................... =', e12.4///)
 1020 format(
     1 5x,'exit or continue option ..........  ', e12.4/,
     2 5x,'maximum strain limit ............. =', e12.4/,
     3 5x,'minimum strain limit ............. =', e12.4///)
 1022 format(
     1 5x,'reference shear strain (gamma-y) . =', e12.4/,
     2 5x,'reference shear stress (tau-y) ... =', e12.4/,
     3 5x,'stress coefficient (alpha) ....... =', e12.4/,
     4 5x,'stress exponent (r) .............. =', e12.4/,
     5 5x,'elastic bulk modulus (k) ......... =', e14.4///)
      end