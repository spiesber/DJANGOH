C
C%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
C...Dummy routine for the HepMC3 output
C...Compile and link this file when HepMC3 is not available, and
C   djangoh_hepmc3.cxx when it is
C
      SUBROUTINE DJHEPM(ICALL,X,Y,Q2)
      IMPLICIT DOUBLE PRECISION (A-H,M,O-Z)
      CHARACTER DJVERS*8
      COMMON /HSHEPM/ IHEPMC,IHEPDR,DJVERS
      IF (ICALL.EQ.1.AND.IHEPMC.NE.0) THEN
        WRITE(6,*) ' *** HEPMC3 output requested, but DJANGOH was'
        WRITE(6,*) '     built without HepMC3'
        WRITE(6,*) ' *** EXECUTION STOPPED ***'
        STOP 1
      ENDIF
      RETURN
      END
