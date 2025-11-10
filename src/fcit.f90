      subroutine fcit(capan,xj1tr,xj2dtr,t,alpha,gama,beta,
     1                  theta,w,d,r,bulk,shear,xj1,capa,sig1,
     2                  sig2,sig3,sig4,sig5,sig6,iter,nocon)
      parameter (tol=1.0e-8,maxit=100)
c     implicit double precision (a-h,o-z)                               vax75
c
      unit=1.0
      iter=1
      nocon=1
      capa=capan
      xj1=xj1tr
      xj2d=xj2dtr
      s1=sig1-xj1tr/3.
      s2=sig2-xj1tr/3.
      s3=sig3-xj1tr/3.
      s4=sig4
      s5=sig5
      s6=sig6
   10 continue
      xk=capa+r*(alpha-gama*exp(-beta*capa)+theta*capa)
      dhdk=w*d*exp(-d*xk)*(1.+r*(theta+gama*beta*exp(-beta*capa)))
      if(capa.ge.0.0) then
      dfdk=-2.*(abs(xj1-capa)/r**2 + (alpha-gama*exp(-beta*capa)
     1    +theta*capa)*(theta+gama*beta*exp(-beta*capa)))
      else
      dfdk=-2.*xk*(1.+r*(theta+gama*beta*exp(-beta*capa)))/r**2
      endif
      elcap=max(capa,0.0*unit)
      omega=min(-2.*abs(xj1-elcap)/r**2,-1.e-15*unit)
      dcd=4.*shear*xj2d**2 + 9.*bulk*(2.*(xj1-elcap)/r**2)**2
      f=xj2d**2 + (xj1-elcap)**2/r**2 - (xk-elcap)**2/r**2
      delcap=-f/(dfdk+(dcd*dhdk)/(3.*omega))
      delam=-dhdk*delcap/(3.*omega)
      capa=capa+delcap
      xk=capa+r*(alpha-gama*exp(-beta*capa)+theta*capa)
c     elcap=max(capa,0.0*unit)
      fac1=2.*shear
      fac2=6.*bulk*abs(xj1-elcap)/r**2
      sig1=sig1-delam*(fac1*s1+fac2)
      sig2=sig2-delam*(fac1*s2+fac2)
      sig3=sig3-delam*(fac1*s3+fac2)
      sig4=sig4-delam*fac1*s4
      sig5=sig5-delam*fac1*s5
      sig6=sig6-delam*fac1*s6
      xj1=sig1+sig2+sig3
      s1=sig1-xj1/3.
      s2=sig2-xj1/3.
      s3=sig3-xj1/3.
      s4=sig4
      s5=sig5
      s6=sig6
      xj2d= sqrt(.5*(s1**2+s2**2+s3**2)+s4**2+s5**2+s6**2)
      f=xj2d**2 + (xj1-elcap)**2/r**2 - (xk-elcap)**2/r**2
      if(abs(f).le.tol) then
      if(xj1.lt.elcap) then
      xj1=elcap+abs(xj1-elcap)
      sig1=s1+xj1/3.
      sig2=s2+xj1/3.
      sig3=s3+xj1/3.
      endif
      return
      endif
      if( iter.lt.maxit ) then
      iter=iter+1
      go to 10
      else
      write(13,1000) iter,f
      write( *,1000) iter,f
 1000 format(/5x,'cap model cap mode iterations unconverged',
     1       /10x,'iterations: ',i5,5x,'fe:  ',e14.4)
      stop 'fcit1'
      endif
      end