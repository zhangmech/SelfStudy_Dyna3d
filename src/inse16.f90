      subroutine inse16(rvl,eosp,vol,sigf)
c     implicit double precision (a-h,o-z)                                    dp
c
      common/auxstr/sig(7),aux(93)
c
c     epx1=sig(7)= effective plastic strain
c     epx2=aux(1)= internal energy
c     epx3=aux(2)= bulk viscosity
c     epx4=aux(3)= current volume
c     epx5=aux(4)= tensile cutoff (max. prin. stress)
c     epx6=aux(5)= fracture relaxation factor
c                  (1 = not failed; 0 = completely failed)
c     epx7=aux(6)= accumulated damage
c     epx8=aux(7)= largest compressive volumetric strain
c
      aux(1)=eosp*vol
      aux(2)=0.
      aux(3)=rvl*vol
      aux(4)=sigf
      aux(5)=1.0
      aux(6)=0.0
      return
      end