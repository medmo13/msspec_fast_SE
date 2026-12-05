C
C=======================================================================
C
C  Grouped accumulation of the path operator TAU (msspec_ML, 2026-10).
C
C  For Rehr-Albers order NO=1 the contribution of a path (JORDP >= 2) to
C  TAU(LJ,MJ ; LF,MF ; last atom) factorises into
C     - an emitter-side part, which depends on the first segment only,
C     - the chain matrix H (product of the scattering matrices F),
C     - a detector-side part, which depends on the LAST SEGMENT
C       (previous atom -> last atom) only.
C  PATHACC therefore adds, for every path, the small (rows x 3) matrix
C     COEF * R1(row,MU1) * H(MUJ,MU1)
C  to a buffer indexed by the last segment, and PATHFAST_FLUSH applies the
C  expensive detector-side expansion (rotation matrices, Hankel factors,
C  all LJ,MJ) ONCE per last segment instead of once per path.
C  Rehr-Albers orders NO=2,3 (2026-11): the same factorisation holds in
C  the lambda=(mu,nu) basis (|mu|+2nu<=NO, NLAM=(NO+1)(NO+2)/2 terms).
C  R1 then carries the emitter-side lambda index (mu1,nu1), the chain
C  matrix H(lambdaJ,lambda1) is used in full, the buffer is indexed by
C  lambdaJ=LBD(muJ,nuJ) and the flush applies the general detector-side
C  sums of PATHOP (RLMIJ(muJ,MJ,LJ)*HLMIJ(nuJ,LJ)).  NO=1 keeps its own
C  (mu-only, index -1:1) code path unchanged: it lives in PATHACC1 and
C  PATHFAST_FLUSH1 (the original routines); PATHACC and PATHFAST_FLUSH only
C  dispatch on NO (NO=1 to the originals, NO=2,3 to PATHACC_G and
C  PATHFAST_FLUSH_G).  I_NO>0 stays OFF.
C  The result is the same sum as in PATHOP (up to the order of the
C  additions); PATHOP itself is untouched and still used when the
C  conditions in PATHFAST_INIT are not met.
C
      MODULE PATHFAST_MOD
        IMPLICIT NONE
        LOGICAL :: PF_ON = .FALSE.
        LOGICAL :: PF_EDGEDP = .FALSE.
        LOGICAL :: PF_ORD_ON = .FALSE.
        INTEGER :: PF_NROW = 0
        INTEGER :: PF_NO = 1
        INTEGER :: PF_NLAM = 3
        INTEGER :: PF_NAT = 0
        INTEGER :: PF_NTHREADS = 1
        INTEGER :: PF_ORD_MAX = 0
        INTEGER :: PF_ROWOFF(0:20)
        CHARACTER(LEN=512) :: PF_ORD_FILE = ''
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: PF_Q
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: PF_TAU_ORD
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: PF_R1
        COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: PF_RHO
        REAL, ALLOCATABLE, DIMENSION(:,:) :: PF_TH, PF_PH
        INTEGER, ALLOCATABLE, DIMENSION(:,:) :: PF_JT
        LOGICAL, ALLOCATABLE, DIMENSION(:,:) :: PF_USED
        INTEGER, ALLOCATABLE, DIMENSION(:) :: PF_FIRST_T
      END MODULE PATHFAST_MOD
C
C=======================================================================
C
      SUBROUTINE PATHFAST_INIT(NAT,NPATHP_,I_REN_,I_CP_,NO_,IJ_,NPROT_)
C
      USE DIM_MOD
      USE APPROX_MOD, ONLY : NDIF
      USE INIT_L_MOD
      USE RA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
C
      INTEGER NAT,NPATHP_,I_REN_,I_CP_,NO_,IJ_,NPROT_,NTHREAD
      INTEGER LF,JT,NR,TREAD,NSLOT,ENVL,ENVST,ORDLEN,ORDSTAT
      CHARACTER*8 SETTING,ENVS
      CHARACTER*512 ORDENV
      INTEGER SLEN,SSTAT
      CHARACTER*64 PF_MSG
C
      PF_MSG='PATHFAST regrouping: OFF (env)'
      PF_ON=.FALSE.
      PF_ORD_ON=.FALSE.
      PF_ORD_MAX=0
      PF_ORD_FILE=''
      SETTING='1'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_PATHFAST',SETTING,SLEN,
     &SSTAT)
      IF(SSTAT.EQ.0.AND.SLEN.GT.0) THEN
        IF(SETTING(1:1).EQ.'0') THEN
          PF_MSG='PATHFAST regrouping: OFF MSSPEC_PATHFAST=0'
          GOTO 999
        ENDIF
      ENDIF
      IF(NPATHP_.NE.0) THEN
        WRITE(PF_MSG,9001) NPATHP_
        GOTO 999
      ENDIF
      IF(I_CP_.NE.0) THEN
        PF_MSG='PATHFAST regrouping: OFF I_CP!=0'
        GOTO 999
      ENDIF
C  RA48 2026-11-30: gate raised from NO<=3 to NO<=8 (the lambda-basis
C  code below is general in NO; 8 is the MsSpec limit of RA_cutoff).
      IF((NO_.LT.1).OR.(NO_.GT.8)) THEN
        PF_MSG='PATHFAST regrouping: OFF RA truncation NO<1 or NO>8'
        GOTO 999
      ENDIF
      IF(I_NO.NE.0) THEN
        PF_MSG='PATHFAST regrouping: OFF RA damping I_NO!=0'
        GOTO 999
      ENDIF
      IF(IJ_.NE.1) THEN
        PF_MSG='PATHFAST regrouping: OFF IJ!=1'
        GOTO 999
      ENDIF
      DO JT=1,NPROT_
        IF(N_RA(JT).NE.NO_) THEN
          WRITE(PF_MSG,9002) JT,N_RA(JT)
          GOTO 999
        ENDIF
      ENDDO
      NR=0
      DO LF=0,20
        PF_ROWOFF(LF)=0
      ENDDO
      DO LF=LF1,LF2,ISTEP_LF
        PF_ROWOFF(LF)=NR
        NR=NR+2*LF+1
      ENDDO
      PF_NROW=NR
      PF_NAT=NAT
      NTHREAD = OMP_GET_MAX_THREADS()
C  With the edge recursion only slot 0 of PF_Q is written: one slot
C  (PATHFAST_GROW restores one per thread if path enumeration runs).
      NSLOT = NTHREAD
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP',ENVS,ENVL,ENVST)
      IF(ENVST.EQ.0.AND.ENVL.GE.1) THEN
        IF(ENVS(1:1).EQ.'1') NSLOT = 1
      ENDIF
      PF_NTHREADS = NSLOT
      IF(ALLOCATED(PF_Q)) DEALLOCATE(PF_Q)
      IF(ALLOCATED(PF_R1)) DEALLOCATE(PF_R1)
      IF(ALLOCATED(PF_RHO)) DEALLOCATE(PF_RHO)
      IF(ALLOCATED(PF_TH)) DEALLOCATE(PF_TH)
      IF(ALLOCATED(PF_PH)) DEALLOCATE(PF_PH)
      IF(ALLOCATED(PF_JT)) DEALLOCATE(PF_JT)
      IF(ALLOCATED(PF_USED)) DEALLOCATE(PF_USED)
      IF(ALLOCATED(PF_FIRST_T)) DEALLOCATE(PF_FIRST_T)
      PF_NO=NO_
      PF_NLAM=(NO_+1)*(NO_+2)/2
      IF(NO_.EQ.1) THEN
        ALLOCATE(PF_Q(NR,-1:1,NAT,NAT,0:NSLOT-1))
        ALLOCATE(PF_R1(NR,-1:1,0:NTHREAD-1))
      ELSE
        ALLOCATE(PF_Q(NR,1:PF_NLAM,NAT,NAT,0:NSLOT-1))
        ALLOCATE(PF_R1(NR,1:PF_NLAM,0:NTHREAD-1))
      ENDIF
      ALLOCATE(PF_FIRST_T(0:NTHREAD-1))
      ALLOCATE(PF_RHO(NAT,NAT))
      ALLOCATE(PF_TH(NAT,NAT))
      ALLOCATE(PF_PH(NAT,NAT))
      ALLOCATE(PF_JT(NAT,NAT))
      ALLOCATE(PF_USED(NAT,NAT))
      PF_Q=(0.,0.)
      PF_R1=(0.,0.)
      PF_USED=.FALSE.
      PF_FIRST_T=0
      PF_ON=.TRUE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_ORDER_AMP',ORDENV,
     &ORDLEN,ORDSTAT)
      IF(ALLOCATED(PF_TAU_ORD)) DEALLOCATE(PF_TAU_ORD)
      IF(ORDSTAT.EQ.0.AND.ORDLEN.GE.1) THEN
        ALLOCATE(PF_TAU_ORD(LINMAX,LINFMAX,NAT,1:NDIF))
        PF_TAU_ORD=(0.,0.)
        PF_ORD_MAX=NDIF
        PF_ORD_FILE=TRIM(ORDENV)
        PF_ORD_ON=.TRUE.
      ENDIF
      PF_MSG='PATHFAST regrouping: ON'
      PRINT '(A,I3,A,I3,A,I3,A,I4,A,F10.2,A)','PATHFAST buffers: NO=',
     &NO_,' NLAM=',PF_NLAM,' NROW=',NR,' atoms=',NAT,' PF_Q MB total ',
     &8.*FLOAT(NR)*FLOAT(PF_NLAM)*FLOAT(NAT)*FLOAT(NAT)*FLOAT(NSLOT)
     &/1.E6,' '
      GOTO 999
C
  999   CONTINUE
      PRINT '(A)', PF_MSG
      RETURN
 9001 FORMAT('PATHFAST regrouping: OFF NPATHP=',I8)
 9002 FORMAT('PATHFAST regrouping: OFF RA!=NO atom',I4,' N_RA=',I4)
      END
C
C=======================================================================
C
      SUBROUTINE PATHACC(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
C
C  Dispatch: NO=1 -> original PATHACC1, NO=2,3 -> PATHACC_G
C
      USE DIM_MOD
      USE PATHFAST_MOD
      INTEGER JPOS(NDIF_M,3)
      INTEGER JORDP,JE
      COMPLEX RHO01,RHOIJ
      REAL PHI01,THIJ,PHIIJ
      IF(PF_NO.EQ.1) THEN
        CALL PATHACC1(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
      ELSE
        CALL PATHACC_G(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHACC_G(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
C
      USE DIM_MOD
C
      USE APPROX_MOD
      USE C_RENORM_MOD
      USE EXPFAC_MOD
      USE EXTREM_MOD
      USE INIT_L_MOD
      USE INIT_J_MOD
      USE LBD_MOD
      USE LINLBD_MOD
      USE OUTUNITS_MOD
      USE PATH_MOD
      USE PRINTP_MOD
      USE RA_MOD
      USE RENORM_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TESTS_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
C
      INTEGER JPOS(NDIF_M,3)
      INTEGER JORDP,JE,TID
      INTEGER NU1,MU1G,NU1MX,MU1MX,NUJ,MUJ2,LAMJ,LAM1
      COMPLEX RHO01,RHOIJ
      REAL PHI01,THIJ,PHIIJ
C
      COMPLEX H(NLAMBDA_M,NLAMBDA_M)
      COMPLEX G(NLAMBDA_M,NLAMBDA_M)
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX SUM_1,COEF,OVK,EXP_F,CFM
      COMPLEX ACCG
      COMPLEX ONEC,ZEROC
C
      ZEROC=(0.,0.)
      ONEC=(1.,0.)
      KAT=JPOS(JORDP-1,3)
      JAT=JPOS(JORDP,3)
      JTYP=JPOS(JORDP,1)
      IFIRST=JPOS(1,3)
C
C  Emitter-side matrix R1(row,MU1), cached for the current first segment
C
      TID=OMP_GET_THREAD_NUM()
      IF(IFIRST.NE.PF_FIRST_T(TID)) THEN
C  General Rehr-Albers order: R1(row,lambda1), lambda1=LBD(mu1,nu1) with
C  nu1<=MIN(LF,NO/2), |mu1|<=MIN(LF-nu1,NO-2*nu1) (as in PATHOP)
        NN=NO
        IF(NO.GT.LF2) NN=LF2
        CALL POLHAN(ISPHER,NN,LF2,RHO01,HLM01)
        EXP_F=CEXP((0.,1.)*PHI01)
        DO LF=LF1,LF2,ISTEP_LF
          NU1MX=MIN(LF,NO/2)
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            IF(MFS.GE.0) THEN
              CFM=ONEC
              DO IM=1,MFS
                CFM=CFM*EXP_F
              ENDDO
            ELSE
              CFM=ONEC
              DO IM=1,-MFS
                CFM=CFM*CONJG(EXP_F)
              ENDDO
            ENDIF
            DO LAM1=1,PF_NLAM
              PF_R1(IROW,LAM1,TID)=ZEROC
            ENDDO
            DO NU1=0,NU1MX
              MU1MX=MIN(LF-NU1,NO-NU1-NU1)
              DO MU1G=-MU1MX,MU1MX
                LAM1=LBD(MU1G,NU1)
                IF(ISPEED.EQ.1) THEN
                  PF_R1(IROW,LAM1,TID)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1G)
     &+NU1,LF)*RLM01(MU1G,MFS,LF)
                ELSE
                  PF_R1(IROW,LAM1,TID)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1G
     &)+NU1,LF)*RLM01(MU1G,MFS,LF)
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        PF_FIRST_T(TID)=IFIRST
      ENDIF
C
C  Attenuation along the path
C
      OVK=(1.,0.)/VK(JE)
      COEF=CEX(1)*OVK
      DO JSC=2,JORDP
        COEF=COEF*CEXDW(JSC)
      ENDDO
      IF(I_REN.GE.1) COEF=COEF*C_REN(JORDP)
C
C  L-independent part H of the chain (same construction as in PATHOP)
C
      LBD1M1=LBDM(1,1)
      LBD1M2=LBDM(2,1)
      IF(JORDP.GE.3) THEN
        DO JPAT=2,JORDP-1
          LBD2M=LBDM(1,JPAT)
          LBD3M=LBDM(2,JPAT)
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA3=1,LBD3M
              SUM_1=ZEROC
              DO LAMBDA2=1,LBD2M
                IF(JPAT.GT.2) THEN
                  SUM_1=SUM_1+H(LAMBDA2,LAMBDA1)*F(1,LAMBDA3,LAMBDA2,JPA
     &T)
                ELSE
                  SUM_1=SUM_1+F(1,LAMBDA2,LAMBDA1,1)*F(1,LAMBDA3,LAMBDA2
     &,2)
                ENDIF
              ENDDO
              G(LAMBDA3,LAMBDA1)=SUM_1
            ENDDO
          ENDDO
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA2=1,LBD3M
              H(LAMBDA2,LAMBDA1)=G(LAMBDA2,LAMBDA1)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO LAMBDA1=1,LBD1M1
          DO LAMBDA2=1,LBD1M2
            H(LAMBDA2,LAMBDA1)=F(1,LAMBDA2,LAMBDA1,1)
          ENDDO
        ENDDO
      ENDIF
C
C  General order: Q(row,lambdaJ) += COEF*SUM_lambda1 R1(row,lambda1)*
C  H(lambdaJ,lambda1) (lambda1 restricted to the valid set of this LF)
        IF(.NOT.PF_USED(KAT,JAT)) THEN
C$OMP CRITICAL(PFUSED)
          IF(.NOT.PF_USED(KAT,JAT)) THEN
            PF_RHO(KAT,JAT)=RHOIJ
            PF_TH(KAT,JAT)=THIJ
            PF_PH(KAT,JAT)=PHIIJ
            PF_JT(KAT,JAT)=JTYP
            PF_USED(KAT,JAT)=.TRUE.
          ENDIF
C$OMP END CRITICAL(PFUSED)
        ENDIF
        DO LF=LF1,LF2,ISTEP_LF
          NU1MX=MIN(LF,NO/2)
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            DO LAMJ=1,PF_NLAM
              ACCG=ZEROC
              DO NU1=0,NU1MX
                MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                DO MU1G=-MU1MX,MU1MX
                  LAM1=LBD(MU1G,NU1)
                  ACCG=ACCG+PF_R1(IROW,LAM1,TID)*H(LAMJ,LAM1)
                ENDDO
              ENDDO
              PF_Q(IROW,LAMJ,KAT,JAT,TID)=PF_Q(IROW,LAMJ,KAT,JAT,TID)+
     &COEF*ACCG
            ENDDO
          ENDDO
        ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHACC1(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
C
      USE DIM_MOD
C
      USE APPROX_MOD
      USE C_RENORM_MOD
      USE EXPFAC_MOD
      USE EXTREM_MOD
      USE INIT_L_MOD
      USE INIT_J_MOD
      USE LBD_MOD
      USE LINLBD_MOD
      USE OUTUNITS_MOD
      USE PATH_MOD
      USE PRINTP_MOD
      USE RA_MOD
      USE RENORM_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TESTS_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
C
      INTEGER JPOS(NDIF_M,3)
      INTEGER JORDP,JE,TID
      COMPLEX RHO01,RHOIJ
      REAL PHI01,THIJ,PHIIJ
C
      COMPLEX H(NLAMBDA_M,NLAMBDA_M)
      COMPLEX G(NLAMBDA_M,NLAMBDA_M)
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX SUM_1,COEF,OVK,EXP_F,CFM,XM(-1:1,-1:1),ACC
      COMPLEX ONEC,ZEROC
C
      ZEROC=(0.,0.)
      ONEC=(1.,0.)
      KAT=JPOS(JORDP-1,3)
      JAT=JPOS(JORDP,3)
      JTYP=JPOS(JORDP,1)
      IFIRST=JPOS(1,3)
C
C  Emitter-side matrix R1(row,MU1), cached for the current first segment
C
      TID=OMP_GET_THREAD_NUM()
      IF(IFIRST.NE.PF_FIRST_T(TID)) THEN
        NN=NO
        IF(NO.GT.LF2) NN=LF2
        CALL POLHAN(ISPHER,NN,LF2,RHO01,HLM01)
        EXP_F=CEXP((0.,1.)*PHI01)
        DO LF=LF1,LF2,ISTEP_LF
          MU1MAX=MIN(LF,1)
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            IF(MFS.GE.0) THEN
              CFM=ONEC
              DO IM=1,MFS
                CFM=CFM*EXP_F
              ENDDO
            ELSE
              CFM=ONEC
              DO IM=1,-MFS
                CFM=CFM*CONJG(EXP_F)
              ENDDO
            ENDIF
            DO MU1=-1,1
              IF(ABS(MU1).LE.MU1MAX) THEN
                IF(ISPEED.EQ.1) THEN
                  PF_R1(IROW,MU1,TID)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1),
     &LF)*RLM01(MU1,MFS,LF)
                ELSE
                  PF_R1(IROW,MU1,TID)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1),
     &LF)*RLM01(MU1,MFS,LF)
                ENDIF
              ELSE
                PF_R1(IROW,MU1,TID)=ZEROC
              ENDIF
            ENDDO
          ENDDO
        ENDDO
        PF_FIRST_T(TID)=IFIRST
      ENDIF
C
C  Attenuation along the path
C
      OVK=(1.,0.)/VK(JE)
      COEF=CEX(1)*OVK
      DO JSC=2,JORDP
        COEF=COEF*CEXDW(JSC)
      ENDDO
      IF(I_REN.GE.1) COEF=COEF*C_REN(JORDP)
C
C  L-independent part H of the chain (same construction as in PATHOP)
C
      LBD1M1=LBDM(1,1)
      LBD1M2=LBDM(2,1)
      IF(JORDP.GE.3) THEN
        DO JPAT=2,JORDP-1
          LBD2M=LBDM(1,JPAT)
          LBD3M=LBDM(2,JPAT)
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA3=1,LBD3M
              SUM_1=ZEROC
              DO LAMBDA2=1,LBD2M
                IF(JPAT.GT.2) THEN
                  SUM_1=SUM_1+H(LAMBDA2,LAMBDA1)*F(1,LAMBDA3,LAMBDA2,JPA
     &T)
                ELSE
                  SUM_1=SUM_1+F(1,LAMBDA2,LAMBDA1,1)*F(1,LAMBDA3,LAMBDA2
     &,2)
                ENDIF
              ENDDO
              G(LAMBDA3,LAMBDA1)=SUM_1
            ENDDO
          ENDDO
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA2=1,LBD3M
              H(LAMBDA2,LAMBDA1)=G(LAMBDA2,LAMBDA1)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO LAMBDA1=1,LBD1M1
          DO LAMBDA2=1,LBD1M2
            H(LAMBDA2,LAMBDA1)=F(1,LAMBDA2,LAMBDA1,1)
          ENDDO
        ENDDO
      ENDIF
C
C  Chain matrix restricted to MU1,MUJ in -1..1 (LMAX of the last atom
C  limits MUJ)
C
      LMJ=LMAX(JTYP,JE)
      MUJM=MIN(LMJ,1)
      DO MUJ=-MUJM,MUJM
        DO MU1=-1,1
          XM(MU1,MUJ)=ZEROC
        ENDDO
      ENDDO
      DO MUJ=-MUJM,MUJM
        LAMBDAJ=LBD(MUJ,0)
        DO MU1=-1,1
          XM(MU1,MUJ)=H(LAMBDAJ,LBD(MU1,0))
        ENDDO
      ENDDO
C
C  Accumulation into the last-segment buffer
C
      IF(.NOT.PF_USED(KAT,JAT)) THEN
C$OMP CRITICAL(PFUSED)
        IF(.NOT.PF_USED(KAT,JAT)) THEN
          PF_RHO(KAT,JAT)=RHOIJ
          PF_TH(KAT,JAT)=THIJ
          PF_PH(KAT,JAT)=PHIIJ
          PF_JT(KAT,JAT)=JTYP
          PF_USED(KAT,JAT)=.TRUE.
        ENDIF
C$OMP END CRITICAL(PFUSED)
      ENDIF
      DO LF=LF1,LF2,ISTEP_LF
        MU1MAX=MIN(LF,1)
        DO MFS=-LF,LF
          IROW=PF_ROWOFF(LF)+MFS+LF+1
          DO MUJ=-MUJM,MUJM
            ACC=ZEROC
            DO MU1=-MU1MAX,MU1MAX
              ACC=ACC+PF_R1(IROW,MU1,TID)*XM(MU1,MUJ)
            ENDDO
            PF_Q(IROW,MUJ,KAT,JAT,TID)=PF_Q(IROW,MUJ,KAT,JAT,TID)+
     &COEF*ACC
          ENDDO
        ENDDO
      ENDDO
C
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH1(TAU,JE)
C
      USE DIM_MOD
C
      USE APPROX_MOD
      USE INIT_L_MOD
      USE ROT_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE DJCACHE_MOD
      USE OMP_LIB
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
      INTEGER IT,TMAX,NTF
C
      REAL RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX HLMIJ(0:NO_ST_M,0:NL_M-1)
      COMPLEX RHOIJ,EXP_J,EJ(-NL_M:NL_M),TLJ,SUMQ,ONEC
C
      DATA PI /3.141593/
C
      IF(.NOT.PF_ON) RETURN
      ONEC=(1.,0.)
      TMAX=PF_NTHREADS-1
C  Parallel over the last atom JAT (as PATHFAST_FLUSH_G)
      NTF=OMP_GET_MAX_THREADS()
      IF(DJCACHE_ON.EQ.1) THEN
        IF(ALLOCATED(DJCACHE_HIT)) NTF=MIN(NTF,SIZE(DJCACHE_HIT))
      ENDIF
C$OMP PARALLEL DO NUM_THREADS(NTF) DEFAULT(SHARED) SCHEDULE(DYNAMIC)
C$OMP& PRIVATE(JAT,KAT,JTYP,LMJ,RHOIJ,THIJ,PHIIJ,EXP_J,EJ,MJ,RLMIJ)
C$OMP& PRIVATE(HLMIJ,LF,ILF,MFS,IROW,INDF,LJ,ILJ,TLJ,MUJM,MJS,SUMQ)
C$OMP& PRIVATE(MUJ,IT)
      DO JAT=1,PF_NAT
        DO KAT=1,PF_NAT
          IF(PF_USED(KAT,JAT)) THEN
            JTYP=PF_JT(KAT,JAT)
            LMJ=LMAX(JTYP,JE)
            RHOIJ=PF_RHO(KAT,JAT)
            THIJ=PF_TH(KAT,JAT)
            PHIIJ=PF_PH(KAT,JAT)
            EXP_J=CEXP((0.,-1.)*(PHIIJ-PI))
            EJ(0)=ONEC
            DO MJ=1,LMJ
              EJ(MJ)=EJ(MJ-1)*EXP_J
              EJ(-MJ)=CONJG(EJ(MJ))
            ENDDO
            CALL DJMN2(-THIJ,RLMIJ,LMJ,1)
            CALL POLHAN(ISPHER,NO,LMJ,RHOIJ,HLMIJ)
            DO LF=LF1,LF2,ISTEP_LF
              ILF=LF*LF+LF+1
              DO MFS=-LF,LF
                IROW=PF_ROWOFF(LF)+MFS+LF+1
                INDF=ILF+MFS
                DO LJ=0,LMJ
                  ILJ=LJ*LJ+LJ+1
                  IF(ISPEED.EQ.1) THEN
                    TLJ=TL(LJ,1,JTYP,JE)*HLMIJ(0,LJ)
                  ELSE
                    TLJ=TLT(LJ,1,JTYP,JE)*HLMIJ(0,LJ)
                  ENDIF
                  MUJM=MIN(LJ,1)
                  DO MJS=-LJ,LJ
                    SUMQ=(0.,0.)
                    DO MUJ=-MUJM,MUJM
                      DO IT=0,TMAX
                        SUMQ=SUMQ+PF_Q(IROW,MUJ,KAT,JAT,IT)*
     &RLMIJ(MUJ,MJS,LJ)
                      ENDDO
                    ENDDO
                    TAU(ILJ+MJS,INDF,JAT)=TAU(ILJ+MJS,INDF,JAT)+TLJ*EJ(M
     &JS)*SUMQ
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
      PF_ON=.FALSE.
C
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_GROW()
C  One PF_Q slot per thread (path enumeration after an edge recursion
C  that did not run); slot 0 is kept.
      USE PATHFAST_MOD
      USE OMP_LIB
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: QN
      INTEGER NT
      IF(.NOT.ALLOCATED(PF_Q)) RETURN
      NT=OMP_GET_MAX_THREADS()
      IF(PF_NTHREADS.GE.NT) RETURN
      ALLOCATE(QN(SIZE(PF_Q,1),LBOUND(PF_Q,2):UBOUND(PF_Q,2),
     &SIZE(PF_Q,3),SIZE(PF_Q,4),0:NT-1))
      QN=(0.,0.)
      QN(:,:,:,:,0)=PF_Q(:,:,:,:,0)
      CALL MOVE_ALLOC(QN,PF_Q)
      PF_NTHREADS=NT
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH(TAU,JE)
C
C  Dispatch: NO=1 -> original PATHFAST_FLUSH1, NO=2,3 -> PATHFAST_FLUSH_G
C
      USE DIM_MOD
      USE PATHFAST_MOD
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
      IF(.NOT.PF_ON) RETURN
      IF(PF_NO.EQ.1) THEN
        CALL PATHFAST_FLUSH1(TAU,JE)
      ELSE
        CALL PATHFAST_FLUSH_G(TAU,JE)
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH_G(TAU,JE)
C
      USE DIM_MOD
C
      USE APPROX_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE ROT_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE DJCACHE_MOD
      USE OMP_LIB
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
      INTEGER IT,TMAX,NTF
      INTEGER NUJ,MUJ2,NUJMX,MUJMX,LAMJ,LAM1
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: QS
      COMPLEX SUMN
C
      REAL RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX HLMIJ(0:NO_ST_M,0:NL_M-1)
      COMPLEX RHOIJ,EXP_J,EJ(-NL_M:NL_M),TLJ,SUMQ,ONEC
C
      DATA PI /3.141593/
C
      IF(.NOT.PF_ON) RETURN
      ONEC=(1.,0.)
      TMAX=PF_NTHREADS-1
      IF(PF_NO.GT.1) THEN
C  Parallel over the last atom JAT (each thread writes its own
C  TAU(:,:,JAT)); at most as many threads as the DJMN2 cache has slots.
        NTF=OMP_GET_MAX_THREADS()
        IF(DJCACHE_ON.EQ.1) THEN
          IF(ALLOCATED(DJCACHE_HIT)) NTF=MIN(NTF,SIZE(DJCACHE_HIT))
        ENDIF
C$OMP PARALLEL NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(JAT,KAT,JTYP,LMJ,RHOIJ,THIJ,PHIIJ,EXP_J,EJ,MJ,RLMIJ)
C$OMP& PRIVATE(HLMIJ,LAMJ,IROW,IT,LF,ILF,MFS,INDF,LJ,ILJ,TLJ,NUJMX)
C$OMP& PRIVATE(MJS,SUMQ,NUJ,MUJMX,SUMN,MUJ2,QS)
        ALLOCATE(QS(PF_NROW,PF_NLAM))
C$OMP DO SCHEDULE(DYNAMIC)
        DO JAT=1,PF_NAT
          DO KAT=1,PF_NAT
            IF(PF_USED(KAT,JAT)) THEN
              JTYP=PF_JT(KAT,JAT)
              LMJ=LMAX(JTYP,JE)
              RHOIJ=PF_RHO(KAT,JAT)
              THIJ=PF_TH(KAT,JAT)
              PHIIJ=PF_PH(KAT,JAT)
              EXP_J=CEXP((0.,-1.)*(PHIIJ-PI))
              EJ(0)=ONEC
              DO MJ=1,LMJ
                EJ(MJ)=EJ(MJ-1)*EXP_J
                EJ(-MJ)=CONJG(EJ(MJ))
              ENDDO
              CALL DJMN2(-THIJ,RLMIJ,LMJ,1)
              CALL POLHAN(ISPHER,NO,LMJ,RHOIJ,HLMIJ)
C  sum over the thread buffers once per last segment
              DO LAMJ=1,PF_NLAM
                DO IROW=1,PF_NROW
                  QS(IROW,LAMJ)=PF_Q(IROW,LAMJ,KAT,JAT,0)
                ENDDO
                DO IT=1,TMAX
                  DO IROW=1,PF_NROW
                    QS(IROW,LAMJ)=QS(IROW,LAMJ)+PF_Q(IROW,LAMJ,KAT,JAT,
     &IT)
                  ENDDO
                ENDDO
              ENDDO
              DO LF=LF1,LF2,ISTEP_LF
                ILF=LF*LF+LF+1
                DO MFS=-LF,LF
                  IROW=PF_ROWOFF(LF)+MFS+LF+1
                  INDF=ILF+MFS
                  DO LJ=0,LMJ
                    ILJ=LJ*LJ+LJ+1
                    IF(ISPEED.EQ.1) THEN
                      TLJ=TL(LJ,1,JTYP,JE)
                    ELSE
                      TLJ=TLT(LJ,1,JTYP,JE)
                    ENDIF
                    NUJMX=MIN(LJ,NO/2)
                    DO MJS=-LJ,LJ
                      SUMQ=(0.,0.)
                      DO NUJ=0,NUJMX
                        MUJMX=MIN(LJ,NO-NUJ-NUJ)
                        SUMN=(0.,0.)
                        DO MUJ2=-MUJMX,MUJMX
                          LAMJ=LBD(MUJ2,NUJ)
                          SUMN=SUMN+QS(IROW,LAMJ)*RLMIJ(MUJ2,MJS,LJ)
                        ENDDO
                        SUMQ=SUMQ+SUMN*HLMIJ(NUJ,LJ)
                      ENDDO
                      TAU(ILJ+MJS,INDF,JAT)=TAU(ILJ+MJS,INDF,JAT)+TLJ*EJ
     &(MJS)*SUMQ
                    ENDDO
                  ENDDO
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END DO
        DEALLOCATE(QS)
C$OMP END PARALLEL
        PF_ON=.FALSE.
        RETURN
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE DJMN1(RBETA,R,LMAX)
C
C  Same as DJMN but only the elements R(M2,M1,L) with |M1|,|M2| <= 1 are
C  produced (all that MATDIF reads when the Rehr-Albers order is 1).
C  Messiah convention, stored as R(M2,M1,L). The L=1 block is the one
C  of DJMN, higher L follow from the three-term recurrence in L.
C
      USE DIM_MOD
C
      DIMENSION R(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      DIMENSION DPREV(-1:1,-1:1),DCUR(-1:1,-1:1),DNEXT(-1:1,-1:1)
C
      DATA SMALL,SQR2 /0.001,1.4142136/
C
      C=COS(RBETA)*0.5
      S=SIN(RBETA)*0.5
      IF(ABS(S).LT.SMALL) THEN
        CALL DJMN(RBETA,R,LMAX)
        RETURN
      ENDIF
      CB=C+C
      S1=S*SQR2
      C1=0.5+C
      R(0,0,0)=1.0
      IF(LMAX.EQ.0) RETURN
      R(-1,-1,1)=C1
      R(0,-1,1)=S1
      R(1,-1,1)=1.-C1
      R(-1,0,1)=-S1
      R(0,0,1)=CB
      R(1,0,1)=S1
      R(-1,1,1)=1.-C1
      R(0,1,1)=-S1
      R(1,1,1)=C1
      IF(LMAX.EQ.1) RETURN
      DO M1=-1,1
        DO M2=-1,1
          DPREV(M2,M1)=0.
          DCUR(M2,M1)=R(M2,M1,1)
        ENDDO
      ENDDO
      DPREV(0,0)=1.
      DO L=1,LMAX-1
        XJ=FLOAT(L)
        XL1=XJ+1.
        DO M1=-1,1
          DO M2=-1,1
            XM2=FLOAT(M2)
            XM1=FLOAT(M1)
            A1=XL1*(2.*XJ+1.)/SQRT((XL1*XL1-XM2*XM2)*(XL1*XL1-XM1*XM1))
            A2=CB-XM2*XM1/(XJ*XL1)
            A3=SQRT((XJ*XJ-XM2*XM2)*(XJ*XJ-XM1*XM1))/(XJ*(2.*XJ+1.))
            DNEXT(M2,M1)=A1*(A2*DCUR(M2,M1)-A3*DPREV(M2,M1))
          ENDDO
        ENDDO
        DO M1=-1,1
          DO M2=-1,1
            R(M2,M1,L+1)=DNEXT(M2,M1)
            DPREV(M2,M1)=DCUR(M2,M1)
            DCUR(M2,M1)=DNEXT(M2,M1)
          ENDDO
        ENDDO
      ENDDO
C
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH_ORD(SBUF,KORD,JE)
C
C  Flush single-order edge buffer SBUF(:,:,KAT,JAT) into
C  PF_TAU_ORD(:,:,JAT,KORD) using the general LBD(MUJ2,NUJ) layout.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE ROT_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE DJCACHE_MOD
      USE OMP_LIB
C
      INTEGER KORD,JE
      COMPLEX SBUF(PF_NROW,PF_NLAM,PF_NAT,PF_NAT)
      INTEGER NTF,JAT,KAT,JTYP,LMJ,LF,ILF,MFS,IROW,INDF,LJ,ILJ
      INTEGER NUJMX,MJS,NUJ,MUJMX,MUJ2,LAMJ
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: HLMIJ
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: RLMIJ
      COMPLEX RHOIJ,EXP_J,EJ(-NL_M:NL_M),TLJ,SUMQ,SUMN,ONEC
      REAL THIJ,PHIIJ,PI
      DATA PI /3.141593/
C
      IF(.NOT.PF_ORD_ON) RETURN
      IF((KORD.LT.2).OR.(KORD.GT.PF_ORD_MAX)) RETURN
      ONEC=(1.,0.)
      NTF=OMP_GET_MAX_THREADS()
      IF(DJCACHE_ON.EQ.1) THEN
        IF(ALLOCATED(DJCACHE_HIT)) NTF=MIN(NTF,SIZE(DJCACHE_HIT))
      ENDIF
C$OMP PARALLEL NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(JAT,KAT,JTYP,LMJ,RHOIJ,THIJ,PHIIJ,EXP_J,EJ,MUJ2)
C$OMP& PRIVATE(RLMIJ,HLMIJ,LAMJ,IROW,LF,ILF,MFS,INDF,LJ,ILJ,TLJ)
C$OMP& PRIVATE(NUJMX,MJS,SUMQ,NUJ,MUJMX,SUMN)
      ALLOCATE(RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
      ALLOCATE(HLMIJ(0:NO_ST_M,0:NL_M-1))
C$OMP DO SCHEDULE(DYNAMIC)
      DO JAT=1,PF_NAT
        DO KAT=1,PF_NAT
          IF(.NOT.PF_USED(KAT,JAT)) CYCLE
          IF(ALL(SBUF(:,:,KAT,JAT).EQ.(0.,0.))) CYCLE
          JTYP=PF_JT(KAT,JAT)
          LMJ=LMAX(JTYP,JE)
          RHOIJ=PF_RHO(KAT,JAT)
          THIJ=PF_TH(KAT,JAT)
          PHIIJ=PF_PH(KAT,JAT)
          EXP_J=CEXP((0.,-1.)*(PHIIJ-PI))
          EJ(0)=ONEC
          DO MJS=1,LMJ
            EJ(MJS)=EJ(MJS-1)*EXP_J
            EJ(-MJS)=CONJG(EJ(MJS))
          ENDDO
          CALL DJMN2(-THIJ,RLMIJ,LMJ,1)
          CALL POLHAN(ISPHER,NO,LMJ,RHOIJ,HLMIJ)
          DO LF=LF1,LF2,ISTEP_LF
            ILF=LF*LF+LF+1
            DO MFS=-LF,LF
              IROW=PF_ROWOFF(LF)+MFS+LF+1
              INDF=ILF+MFS
              DO LJ=0,LMJ
                ILJ=LJ*LJ+LJ+1
                IF(ISPEED.EQ.1) THEN
                  TLJ=TL(LJ,1,JTYP,JE)
                ELSE
                  TLJ=TLT(LJ,1,JTYP,JE)
                ENDIF
                NUJMX=MIN(LJ,NO/2)
                DO MJS=-LJ,LJ
                  SUMQ=(0.,0.)
                  DO NUJ=0,NUJMX
                    MUJMX=MIN(LJ,NO-NUJ-NUJ)
                    SUMN=(0.,0.)
                    DO MUJ2=-MUJMX,MUJMX
                      LAMJ=LBD(MUJ2,NUJ)
                      SUMN=SUMN+SBUF(IROW,LAMJ,KAT,JAT)*
     &RLMIJ(MUJ2,MJS,LJ)
                    ENDDO
                    SUMQ=SUMQ+SUMN*HLMIJ(NUJ,LJ)
                  ENDDO
                  PF_TAU_ORD(ILJ+MJS,INDF,JAT,KORD)=
     &PF_TAU_ORD(ILJ+MJS,INDF,JAT,KORD)+TLJ*EJ(MJS)*SUMQ
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C$OMP END DO
      DEALLOCATE(RLMIJ,HLMIJ)
C$OMP END PARALLEL
      RETURN
      END
