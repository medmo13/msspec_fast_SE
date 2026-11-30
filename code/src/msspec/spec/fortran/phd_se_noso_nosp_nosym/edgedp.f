C
C=======================================================================
C
C  EDGEDP : edge-state dynamic programming for the grouped path sum
C           (PROTOTYPE, 2026-11-20, off unless MSSPEC_EDGEDP=1).
C
C  The path rule of FINDPATHS is: first atom /= emitter, and every next
C  atom /= the current atom (returns i->j->i and to the emitter ARE
C  allowed).  The scattering matrix of a step depends on the TRIPLE
C  (previous atom, current atom, next atom) only, so a state made of the
C  last EDGE (previous atom, current atom) carries all the memory the
C  rest of the path needs.  PATHACC accumulates
C       Q(row,MUJ,KAT,JAT) = sum over paths ending with edge (KAT,JAT) of
C                            COEF * (F_(M-1) ... F_1 R1)(MUJ)
C  and this routine obtains the same Q by the recurrence
C       S_(k+1)(j,l) = sum_i  Fp(i,j,l) * S_k(i,j)       (l /= j)
C  with Fp = F * exp(i rho_jl)/R_jl * DW(i,j,l).  Cost per order is
C  N**3 small products instead of N**order paths.
C  PATHFAST_FLUSH is not changed.  First-order paths still use PATHOP.
C
C  Rehr-Albers orders NO=2,3 (2026-11): EDGEDP_RUN_G / EDGEDP_FPJ_G at the
C  end of this file (lambda=(mu,nu) basis, NLAM=6,10); NO=1 uses
C  EDGEDP_RUN / EDGEDP_FPJ unchanged.
C
C  Used only when PF_ON and IPW=0, ILENGTH=0, I_NO=0 and NDIF >= 2
C  (no filter that depends on the whole path).
C
C  Forward/backward-scattering filter (IFWD=1).  FINDPATHS counts, along
C  a path, the scatterers a_k (k=1..m-1, i.e. every atom that has both an
C  incoming and an outgoing bond; NOT the emitter, NOT the last atom)
C  whose angle between incoming and outgoing bond is outside the cones:
C    IBWD(type)=0 : count if cos < cos(RTHFWD)
C    IBWD(type)=1 : count if (cos > cos(RTHBWD) and cos < -SMALL) or
C                            (cos < cos(RTHFWD) and cos >= 0)
C  with type = type of the scatterer a_k, SMALL=1e-4, and prunes the path
C  when the count exceeds NTHOUT.  The count is a sum of triple-local
C  0/1 terms, so the DP state is (edge i->j, count c), c=0..CM with
C  CM=min(NTHOUT,NDIF-1):  S(j->l,c+off(i,j,l)) += Fp(i,j,l) S(i->j,c),
C  dropped if c+off > CM.  First edges (emitter->a_1) start at c=0.
C  The result added to PF_Q is the sum over c.  IFWD=0 gives CM=0, off=0.
C
      SUBROUTINE EDGEDP_CHECK(ND0,OK)
C
      USE APPROX_MOD
      USE RA_MOD
      USE PATHFAST_MOD
C
      INTEGER ND0
      LOGICAL OK
      CHARACTER*8 SETTING
      INTEGER SLEN,SSTAT
C
      OK=.FALSE.
      PF_EDGEDP=.FALSE.
      SETTING='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP',SETTING,SLEN,SSTAT)
      IF(.NOT.(SSTAT.EQ.0.AND.SLEN.GT.0.AND.SETTING(1:1).EQ.'1')) THEN
        PRINT '(A)','EDGEDP: OFF (MSSPEC_EDGEDP not 1)'
        RETURN
      ENDIF
      IF(.NOT.PF_ON) THEN
        PRINT '(A)','EDGEDP: OFF (PATHFAST regrouping is off)'
        RETURN
      ENDIF
C  RA48 2026-11-30: gate raised from NO<=3 to NO<=8 (EDGEDP_RUN_G is
C  general in NLAM=(NO+1)(NO+2)/2).
      IF((PF_NO.LT.1).OR.(PF_NO.GT.8)) THEN
        PRINT '(A,I3,A)','EDGEDP: OFF (RA order NO =',PF_NO,
     &' not in 1..8)'
        RETURN
      ENDIF
      IF(ND0.NE.0) THEN
        PRINT '(A)','EDGEDP: OFF (ND0 /= 0)'
        RETURN
      ENDIF
      IF((IPW.NE.0).OR.(ILENGTH.NE.0)) THEN
        PRINT '(A)','EDGEDP: OFF (path filter active)'
        RETURN
      ENDIF
      IF(I_NO.NE.0) THEN
        PRINT '(A)','EDGEDP: OFF (I_NO /= 0)'
        RETURN
      ENDIF
      IF(NDIF.LT.2) THEN
        PRINT '(A)','EDGEDP: OFF (NDIF < 2)'
        RETURN
      ENDIF
      OK=.TRUE.
      PRINT '(A,I2)','EDGEDP: checks passed, RA order NO =',PF_NO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_RUN(IATL,JE,ZSURF,NTOMP)
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
C
      INTEGER NA,NL,KTYP,KNUM,KATL,I,J,L,K,IA,IB,IR,IM,MU1,MU,MUI,MUO
      INTEGER LF,MFS,IROW,MU1MAX,NN,KORD,JTYPJ,KTYPL,LAMI,LAMO,NR,JTYPL
      INTEGER, ALLOCATABLE, DIMENSION(:) :: LIST,ATY
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SX,SY,SZ,SR,STH,SPH
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SRHO
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: SOLD,SNEW
      LOGICAL, ALLOCATABLE, DIMENSION(:,:,:) :: REACH,RNEW
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: CNT,CNEW
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFT
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:) :: OFFJ
      REAL, ALLOCATABLE, DIMENSION(:) :: COSF,COSB
      INTEGER CM,C,CN,OF,EDGEDP_OFF,KT
      COMPLEX TSUM
      LOGICAL ANYR
      DOUBLE PRECISION TOT,EXPCT,DNL
      DOUBLE PRECISION BYTES
      LOGICAL STREAM
      CHARACTER*8 STRENV
      INTEGER STRLEN,STRSTAT
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: FPJ
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR
C  Slab cache for streaming mode (STREAMFIX 2026-11-21)
      DOUBLE PRECISION BUDG,SLB,EDGEDP_BUDGET
      INTEGER NKEEP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FPC
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFC
C
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,CEXL,RHO01L
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX RHOIJ,RHOJK,COMPL1
      REAL R1X,R1Y,R1Z,CT,THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,TH01L,PHI01L
      REAL SMALL
      COMPLEX FSC
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: R1A
C
      DATA SMALL /0.0001/
C
C  NO=2,3: separate code path (EDGEDP_RUN_G); this routine is NO=1 only.
C
      IF(PF_NO.GT.1) THEN
        CALL EDGEDP_RUN_G(IATL,JE,ZSURF,NTOMP)
        RETURN
      ENDIF
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      NA=PF_NAT
      NR=PF_NROW
      PF_EDGEDP=.FALSE.
      CALL SYSTEM_CLOCK(TC0,TCR)
C
C  Atom list (global atom indices, with their types)
C
      ALLOCATE(LIST(NA),ATY(NA))
      CM=0
      IF(IFWD.EQ.1) CM=MAX(0,MIN(NTHOUT,NDIF-1))
      ALLOCATE(COSF(N_PROT),COSB(N_PROT))
      COSF=1.
      COSB=-1.
      IF(IFWD.EQ.1) THEN
        DO KT=1,N_PROT
          COSF(KT)=COS(RTHFWD(KT))
          IF(IBWD(KT).EQ.1) COSB(KT)=COS(RTHBWD(KT))
        ENDDO
        PRINT '(A,I3)','EDGEDP: forward filter, off-cone limit CM =',CM
      ENDIF
      ATY=0
      NL=0
      DO KTYP=1,N_PROT
        DO KNUM=1,NATYP(KTYP)
          KATL=NCORR(KNUM,KTYP)
          IF(KATL.GE.1.AND.KATL.LE.NA) THEN
            NL=NL+1
            LIST(NL)=KATL
            ATY(KATL)=KTYP
          ENDIF
        ENDDO
      ENDDO
      BUDG=EDGEDP_BUDGET()
      BYTES=73.D0*DBLE(NA)**3
      STREAM=BYTES.GT.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STREAM=.TRUE.
      ENDIF
      NKEEP=0
      IF(STREAM) THEN
        BYTES=16.D0*DBLE(NR)*3.D0*DBLE(NA)**2*DBLE(CM+1)+73.D0*
     &DBLE(NA)**2*DBLE(NTOMP)
        IF(BYTES.GT.2.D0*BUDG) THEN
          PRINT '(A,F8.1,A)','EDGEDP: OFF (state arrays would need ',
     &BYTES/1.D6,' MB)'
          DEALLOCATE(LIST,ATY,COSF,COSB)
          RETURN
        ENDIF
C  Keep as many j-slabs as fit in the budget left after the state
        SLB=73.D0*DBLE(NA)**2
        NKEEP=INT(MAX(0.D0,BUDG-BYTES)/SLB)
        NKEEP=MIN(NKEEP,NL)
        PRINT '(A,I5,A,I5,A,F8.2,A)','EDGEDP: streaming mode, slabs '
     &//'cached ',NKEEP,' of ',NL,' (budget ',BUDG/1.D9,' GB)'
      ENDIF
C
C  Segment geometry for every ordered pair
C
      ALLOCATE(SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA))
      ALLOCATE(STH(NA,NA),SPH(NA,NA),SRHO(NA,NA))
      SX=0.
      SY=0.
      SZ=0.
      SR=1.
      STH=0.
      SPH=0.
      SRHO=ZEROC
      DO IA=1,NL
        I=LIST(IA)
        DO IB=1,NL
          J=LIST(IB)
          IF(I.NE.J) THEN
            SX(I,J)=SYM_AT(1,J)-SYM_AT(1,I)
            SY(I,J)=SYM_AT(2,J)-SYM_AT(2,I)
            SZ(I,J)=SYM_AT(3,J)-SYM_AT(3,I)
            SR(I,J)=SQRT(SX(I,J)*SX(I,J)+SY(I,J)*SY(I,J)+SZ(I,J)*SZ(I,J))
            SRHO(I,J)=VK(JE)*SR(I,J)
            CTROIS1=SZ(I,J)/SR(I,J)
            IF(CTROIS1.GT.1.) THEN
              CTROIS1=1.
            ELSEIF(CTROIS1.LT.-1.) THEN
              CTROIS1=-1.
            ENDIF
            STH(I,J)=ACOS(CTROIS1)
            COMPL1=SX(I,J)+IC*SY(I,J)
            CALL ARCSIN(COMPL1,CTROIS1,PHIJK)
            SPH(I,J)=PHIJK
          ENDIF
        ENDDO
      ENDDO
      CALL SYSTEM_CLOCK(TC1)
C
C  Triple table Fp(MUo,MUi ; l ; i ; j)  (scalar factors included)
C
      IF(.NOT.STREAM) THEN
      ALLOCATE(FP(3,3,NA,NA,NA),OFFT(NA,NA,NA))
      FP=ZEROC
      OFFT=0
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,JTYPJ,IA,I,IB,L,KTYPL,THIJ,PHIIJ,THJK,PHIJK,RHOIJ,
C$OMP& RHOJK,CTROIS1,COSTHIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,AIJK,BIJK,
C$OMP& CIJK,FSC,MUI,LAMI,MUO,LAMO)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
C$OMP DO SCHEDULE(DYNAMIC)
      DO KATL=1,NL
        J=LIST(KATL)
        JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFT(L,I,J)=EDGEDP_OFF(COSTHIJK,
     &COSF(JTYPJ),COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO MUI=-1,1
                  LAMI=LBD(MUI,0)
                  DO MUO=-1,1
                    LAMO=LBD(MUO,0)
                    FP(MUO+2,MUI+2,L,I,J)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDDO
C$OMP END DO
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
C
C  First state S_1(IATL,a1) = CEX(1)/k * R1(row,MU1)
C
      ALLOCATE(SOLD(NR,3,NA,NA,0:CM),SNEW(NR,3,NA,NA,0:CM))
      ALLOCATE(REACH(NA,NA,0:CM),RNEW(NA,NA,0:CM),CNT(NA,NA,0:CM),
     &CNEW(NA,NA,0:CM))
      ALLOCATE(R1A(NR,-1:1))
      SOLD=ZEROC
      REACH=.FALSE.
      CNT=0.D0
      OVK=ONEC/VK(JE)
      DO IB=1,NL
        J=LIST(IB)
        IF(J.NE.IATL) THEN
          RHO01L=SRHO(IATL,J)
          TH01L=STH(IATL,J)
          PHI01L=SPH(IATL,J)
          CALL DJMN2(TH01L,RLM01,LF2,2)
          NN=NO
          IF(NO.GT.LF2) NN=LF2
          CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01)
          EXP_F=CEXP(IC*PHI01L)
          COEF1=CEXP(IC*RHO01L)/SR(IATL,J)*OVK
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
                    R1A(IROW,MU1)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1),LF)*RL
     &M01(MU1,MFS,LF)
                  ELSE
                    R1A(IROW,MU1)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1),LF)*R
     &LM01(MU1,MFS,LF)
                  ENDIF
                ELSE
                  R1A(IROW,MU1)=ZEROC
                ENDIF
                SOLD(IROW,MU1+2,IATL,J,0)=COEF1*R1A(IROW,MU1)
              ENDDO
            ENDDO
          ENDDO
          REACH(IATL,J,0)=.TRUE.
          CNT(IATL,J,0)=1.D0
        ENDIF
      ENDDO
      CALL SYSTEM_CLOCK(TC3)
C
C  Recurrence over the order
C
      DNL=DBLE(NL-1)
      IF(NKEEP.GT.0) ALLOCATE(FPC(3,3,NA,NA,NKEEP),OFFC(NA,NA,NKEEP))
      DO KORD=2,NDIF
        SNEW=ZEROC
        RNEW=.FALSE.
        CNEW=0.D0
        IF(STREAM) THEN
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,IA,I,IB,L,MUI,MUO,IROW,FSC,FPJ,OFFJ,C,CN,OF)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
      ALLOCATE(FPJ(3,3,NA,NA),OFFJ(NA,NA))
C$OMP DO SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
C  Slab KATL<=NKEEP: built once (order 2), then copied from the cache
          IF(KATL.LE.NKEEP.AND.KORD.GT.2) THEN
            FPJ=FPC(:,:,:,:,KATL)
            OFFJ=OFFC(:,:,KATL)
          ELSE
            CALL EDGEDP_FPJ(J,NA,NL,LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,
     &JE,ZSURF,FPJ,OFFJ,COSF,COSB,N_PROT)
            IF(KATL.LE.NKEEP) THEN
              FPC(:,:,:,:,KATL)=FPJ
              OFFC(:,:,KATL)=OFFJ
            ENDIF
          ENDIF
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFJ(L,I)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO MUI=1,3
                    DO MUO=1,3
                      FSC=FPJ(MUO,MUI,L,I)
                      DO IROW=1,NR
                        SNEW(IROW,MUO,J,L,CN)=SNEW(IROW,MUO,J,L,CN)+FSC*
     &SOLD(IROW,MUI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END DO
      DEALLOCATE(FPJ,OFFJ)
C$OMP END PARALLEL
        ELSE
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(KATL,J,IA,I,IB,L,MUI,MUO,IROW,FSC,C,CN,OF)
C$OMP& SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFT(L,I,J)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO MUI=1,3
                    DO MUO=1,3
                      FSC=FP(MUO,MUI,L,I,J)
                      DO IROW=1,NR
                        SNEW(IROW,MUO,J,L,CN)=SNEW(IROW,MUO,J,L,CN)+FSC*
     &SOLD(IROW,MUI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END PARALLEL DO
        ENDIF
        TOT=0.D0
        DO IA=1,NL
          DO IB=1,NL
            DO C=0,CM
              TOT=TOT+CNEW(LIST(IA),LIST(IB),C)
            ENDDO
          ENDDO
        ENDDO
        EXPCT=DNL**KORD
        IF(CM.EQ.0.AND.IFWD.EQ.0) THEN
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
        ELSE
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' (unfiltered ',EXPCT
        ENDIF
C
C  Add the order KORD contribution to the PATHFAST buffer (thread slot 0)
C
        DO IA=1,NL
          J=LIST(IA)
          DO IB=1,NL
            L=LIST(IB)
            ANYR=.FALSE.
            DO C=0,CM
              IF(RNEW(J,L,C)) ANYR=.TRUE.
            ENDDO
            IF(ANYR) THEN
              IF(.NOT.PF_USED(J,L)) THEN
                PF_USED(J,L)=.TRUE.
                PF_RHO(J,L)=SRHO(J,L)
                PF_TH(J,L)=STH(J,L)
                PF_PH(J,L)=SPH(J,L)
                PF_JT(J,L)=ATY(L)
              ENDIF
              DO MU=-1,1
                DO IROW=1,NR
                  TSUM=SNEW(IROW,MU+2,J,L,0)
                  DO C=1,CM
                    TSUM=TSUM+SNEW(IROW,MU+2,J,L,C)
                  ENDDO
                  PF_Q(IROW,MU,J,L,0)=PF_Q(IROW,MU,J,L,0)+TSUM
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
        SOLD=SNEW
        REACH=RNEW
        CNT=CNEW
      ENDDO
      CALL SYSTEM_CLOCK(TC4)
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,FP,S1,recur ',
     &DBLE(TC1-TC0)/TCR,DBLE(TC2-TC1)/TCR,DBLE(TC3-TC2)/TCR,
     &DBLE(TC4-TC3)/TCR
      PF_EDGEDP=.TRUE.
      PRINT '(A,I5,A,I3)','EDGEDP: ON, atoms ',NL,' NDIF ',NDIF
      DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,SOLD,SNEW,COSF,COSB)
      IF(ALLOCATED(FPC)) DEALLOCATE(FPC)
      IF(ALLOCATED(OFFC)) DEALLOCATE(OFFC)
      IF(ALLOCATED(FP)) DEALLOCATE(FP)
      IF(ALLOCATED(OFFT)) DEALLOCATE(OFFT)
      DEALLOCATE(REACH,RNEW,CNT,CNEW,R1A)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_FPJ(J,NA,NL,LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,
     &JE,ZSURF,FPJ,OFFJ,COSF,COSB,NPROT)
C  Triple table slab Fp(MUo,MUi ; l ; i) for one middle atom J.
C  Must be called from a thread prepared by OMP_SE_THREAD_INIT.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      INTEGER J,NA,NL,JE
      INTEGER LIST(NA),ATY(NA)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA),STH(NA,NA)
      REAL SPH(NA,NA),ZSURF
      COMPLEX SRHO(NA,NA)
      COMPLEX FPJ(3,3,NA,NA)
      INTEGER*1 OFFJ(NA,NA)
      INTEGER NPROT,EDGEDP_OFF
      REAL COSF(NPROT),COSB(NPROT)
      INTEGER IA,I,IB,L,JTYPJ,KTYPL,MUI,MUO,LAMI,LAMO
      COMPLEX IC,ZEROC,RHOIJ,RHOJK,FSC
      REAL THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV
      REAL SMALL
      DATA SMALL /0.0001/
      IC=(0.,1.)
      ZEROC=(0.,0.)
      FPJ=ZEROC
      OFFJ=0
      JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFJ(L,I)=EDGEDP_OFF(COSTHIJK,COSF(JTYPJ),
     &COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO MUI=-1,1
                  LAMI=LBD(MUI,0)
                  DO MUO=-1,1
                    LAMO=LBD(MUO,0)
                    FPJ(MUO+2,MUI+2,L,I)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      RETURN
      END
C
C=======================================================================
C
      INTEGER FUNCTION EDGEDP_OFF(COSV,COSF,COSB,IB)
C  0/1 off-cone test of one scattering triple, identical to the tests in
C  FINDPATHS (IFWD=1).  COSF=cos(RTHFWD), COSB=cos(RTHBWD) of the type
C  of the scatterer, IB=IBWD of that type.
      REAL COSV,COSF,COSB,SMALL
      INTEGER IB
      DATA SMALL /0.0001/
      EDGEDP_OFF=0
      IF(IB.EQ.0) THEN
        IF(COSV.LT.COSF) EDGEDP_OFF=1
      ELSE
        IF((COSV.GT.COSB).AND.(COSV.LT.-SMALL)) EDGEDP_OFF=1
        IF((COSV.LT.COSF).AND.(COSV.GE.0.)) EDGEDP_OFF=1
      ENDIF
      RETURN
      END
C
C=======================================================================
C
C  EDGEDP_RUN_G : Rehr-Albers orders NO=2,3 (NLAM=(NO+1)(NO+2)/2 terms).
C
C  Separate code path (dispatched from EDGEDP_RUN on PF_NO); the NO=1
C  routines EDGEDP_RUN and EDGEDP_FPJ are not touched.  Same recurrence as
C  for NO=1 with the three mu-components replaced by the NLAM lambda=(mu,nu)
C  components, lambda=LBD(mu,nu):
C     FP_G(lamO,lamI,l,i,j) = F(1,lamO,lamI,1) exp(i rho_jl)/R_jl DW(i,j,l)
C     S_1(row,lam1)   = CEX(1)/k R1(row,lam1)      (same R1 as PATHACC_G:
C                       nu1<=MIN(LF,NO/2), |mu1|<=MIN(LF-nu1,NO-2nu1),
C                       zero elsewhere)
C     S_(k+1)(lamO,j,l) = sum_(lamI,i) FP_G(lamO,lamI,l,i,j) S_k(lamI,i,j)
C  and the result summed over the off-cone count c is added to
C  PF_Q(row,lamJ,j,l,0), exactly the quantity PATHACC_G accumulates.
C  MATDIF is called as in the enumeration (I_ABS=0 is set by FINDPATHS
C  before its inner loop), F is used as a full NLAM x NLAM block.
C
C  OpenMP: parallel over the middle atom j.  Every shared array is written
C  only at index j: FP_G(:,:,:,:,j) (build), SNEW(:,:,j,:,:), RNEW(j,:,:),
C  CNEW(j,:,:) (recurrence); the streaming slabs FPJ/OFFJ are private.
C  SOLD/REACH/CNT are read-only inside the parallel region.
C
C  Memory (bytes), NA atoms, NR rows, NLAM, CM+1 counts, NTOMP threads:
C   full table : (8 NLAM^2+1) NA^3 + 2*8 NR NLAM NA^2 (CM+1) + 24 NA^2 (CM+1)
C   streaming  : 2*8 NR NLAM NA^2 (CM+1) + 24 NA^2 (CM+1)
C                + (8 NLAM^2+1) NA^2 NTOMP
C  Streaming is chosen if the full-table FP part exceeds 1.5e9 bytes (or
C  MSSPEC_EDGEDP_STREAM=1); OFF if the chosen total exceeds 3.0e9 bytes.
C
      SUBROUTINE EDGEDP_RUN_G(IATL,JE,ZSURF,NTOMP)
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
C
      INTEGER NA,NL,KTYP,KNUM,KATL,I,J,L,K,IA,IB,IR,IM,MU1,MU,LAMI,LAMO
      INTEGER LF,MFS,IROW,NN,KORD,JTYPJ,KTYPL,NR,NLAM,NU1,NU1MX,MU1MX
      INTEGER MU1G,LAM1,LAMJ
      INTEGER, ALLOCATABLE, DIMENSION(:) :: LIST,ATY
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SX,SY,SZ,SR,STH,SPH
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SRHO
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FPG
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: SOLD,SNEW
      LOGICAL, ALLOCATABLE, DIMENSION(:,:,:) :: REACH,RNEW
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: CNT,CNEW
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFT
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:) :: OFFJ
      REAL, ALLOCATABLE, DIMENSION(:) :: COSF,COSB
      INTEGER CM,C,CN,OF,EDGEDP_OFF,KT
      COMPLEX TSUM
      LOGICAL ANYR
      DOUBLE PRECISION TOT,EXPCT,DNL
      DOUBLE PRECISION BFP,BST,BYTES
      LOGICAL STREAM
      CHARACTER*8 STRENV
      INTEGER STRLEN,STRSTAT
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: FPJ
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR
C  Slab cache for streaming mode (STREAMFIX 2026-11-21)
      DOUBLE PRECISION BUDG,SLB,EDGEDP_BUDGET
      INTEGER NKEEP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FPC
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFC
C
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,RHO01L
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX RHOIJ,RHOJK,COMPL1
      REAL R1X,R1Y,R1Z,CT,THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,TH01L,PHI01L
      REAL SMALL
      COMPLEX FSC
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: R1A
C
      DATA SMALL /0.0001/
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      NA=PF_NAT
      NR=PF_NROW
      NLAM=PF_NLAM
      PF_EDGEDP=.FALSE.
      CALL SYSTEM_CLOCK(TC0,TCR)
C
C  Atom list (global atom indices, with their types)
C
      ALLOCATE(LIST(NA),ATY(NA))
      CM=0
      IF(IFWD.EQ.1) CM=MAX(0,MIN(NTHOUT,NDIF-1))
      ALLOCATE(COSF(N_PROT),COSB(N_PROT))
      COSF=1.
      COSB=-1.
      IF(IFWD.EQ.1) THEN
        DO KT=1,N_PROT
          COSF(KT)=COS(RTHFWD(KT))
          IF(IBWD(KT).EQ.1) COSB(KT)=COS(RTHBWD(KT))
        ENDDO
        PRINT '(A,I3)','EDGEDP: forward filter, off-cone limit CM =',CM
      ENDIF
      ATY=0
      NL=0
      DO KTYP=1,N_PROT
        DO KNUM=1,NATYP(KTYP)
          KATL=NCORR(KNUM,KTYP)
          IF(KATL.GE.1.AND.KATL.LE.NA) THEN
            NL=NL+1
            LIST(NL)=KATL
            ATY(KATL)=KTYP
          ENDIF
        ENDDO
      ENDDO
C
C  Memory estimate and mode (formulas in the header comment)
C
      BFP=(8.D0*DBLE(NLAM)**2+1.D0)*DBLE(NA)**3
      BYTES=BFP+2.D0*8.D0*DBLE(NR)*DBLE(NLAM)*DBLE(NA)**2*DBLE(CM+1)+
     &24.D0*DBLE(NA)**2*DBLE(CM+1)
      BUDG=EDGEDP_BUDGET()
      STREAM=BFP.GT.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STREAM=.TRUE.
      ENDIF
      NKEEP=0
      IF(STREAM) THEN
        BYTES=2.D0*8.D0*DBLE(NR)*DBLE(NLAM)*DBLE(NA)**2*DBLE(CM+1)+
     &24.D0*DBLE(NA)**2*DBLE(CM+1)+(8.D0*DBLE(NLAM)**2+1.D0)*
     &DBLE(NA)**2*DBLE(NTOMP)
C  Keep as many j-slabs as fit in the budget left after the state
        SLB=(8.D0*DBLE(NLAM)**2+1.D0)*DBLE(NA)**2
        NKEEP=INT(MAX(0.D0,BUDG-BYTES)/SLB)
        NKEEP=MIN(NKEEP,NL)
        BYTES=BYTES+SLB*DBLE(NKEEP)
      ENDIF
      PRINT '(A,I2,A,I3,A,A,A,F10.1,A)','EDGEDP: RA order NO=',PF_NO,
     &' NLAM=',NLAM,' mode ',TRIM(MERGE('streaming ','full table',
     &STREAM)),' estimated memory ',BYTES/1.D6,' MB'
      IF(STREAM) PRINT '(A,I5,A,I5,A,F8.2,A)','EDGEDP: streaming, '
     &//'slabs cached ',NKEEP,' of ',NL,' (budget ',BUDG/1.D9,' GB)'
      IF(BYTES.GT.2.D0*BUDG) THEN
        PRINT '(A,F8.1,A)','EDGEDP: OFF (state arrays would need ',
     &BYTES/1.D6,' MB)'
        DEALLOCATE(LIST,ATY,COSF,COSB)
        RETURN
      ENDIF
C
C  Segment geometry for every ordered pair
C
      ALLOCATE(SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA))
      ALLOCATE(STH(NA,NA),SPH(NA,NA),SRHO(NA,NA))
      SX=0.
      SY=0.
      SZ=0.
      SR=1.
      STH=0.
      SPH=0.
      SRHO=ZEROC
      DO IA=1,NL
        I=LIST(IA)
        DO IB=1,NL
          J=LIST(IB)
          IF(I.NE.J) THEN
            SX(I,J)=SYM_AT(1,J)-SYM_AT(1,I)
            SY(I,J)=SYM_AT(2,J)-SYM_AT(2,I)
            SZ(I,J)=SYM_AT(3,J)-SYM_AT(3,I)
            SR(I,J)=SQRT(SX(I,J)*SX(I,J)+SY(I,J)*SY(I,J)+SZ(I,J)*SZ(I,J))
            SRHO(I,J)=VK(JE)*SR(I,J)
            CTROIS1=SZ(I,J)/SR(I,J)
            IF(CTROIS1.GT.1.) THEN
              CTROIS1=1.
            ELSEIF(CTROIS1.LT.-1.) THEN
              CTROIS1=-1.
            ENDIF
            STH(I,J)=ACOS(CTROIS1)
            COMPL1=SX(I,J)+IC*SY(I,J)
            CALL ARCSIN(COMPL1,CTROIS1,PHIJK)
            SPH(I,J)=PHIJK
          ENDIF
        ENDDO
      ENDDO
      CALL SYSTEM_CLOCK(TC1)
C
C  Triple table FP_G(lamO,lamI ; l ; i ; j)  (scalar factors included)
C
      IF(.NOT.STREAM) THEN
      ALLOCATE(FPG(NLAM,NLAM,NA,NA,NA),OFFT(NA,NA,NA))
      FPG=ZEROC
      OFFT=0
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,JTYPJ,IA,I,IB,L,KTYPL,THIJ,PHIIJ,THJK,PHIJK,RHOIJ,
C$OMP& RHOJK,CTROIS1,COSTHIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,AIJK,BIJK,
C$OMP& CIJK,FSC,LAMI,LAMO)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
C$OMP DO SCHEDULE(DYNAMIC)
      DO KATL=1,NL
        J=LIST(KATL)
        JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFT(L,I,J)=EDGEDP_OFF(COSTHIJK,
     &COSF(JTYPJ),COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO LAMI=1,NLAM
                  DO LAMO=1,NLAM
                    FPG(LAMO,LAMI,L,I,J)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDDO
C$OMP END DO
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
C
C  First state S_1(IATL,a1) = CEX(1)/k * R1(row,lam1)  (as PATHACC_G)
C
      ALLOCATE(SOLD(NR,NLAM,NA,NA,0:CM),SNEW(NR,NLAM,NA,NA,0:CM))
      ALLOCATE(REACH(NA,NA,0:CM),RNEW(NA,NA,0:CM),CNT(NA,NA,0:CM),
     &CNEW(NA,NA,0:CM))
      ALLOCATE(R1A(NR,NLAM))
      SOLD=ZEROC
      REACH=.FALSE.
      CNT=0.D0
      OVK=ONEC/VK(JE)
      DO IB=1,NL
        J=LIST(IB)
        IF(J.NE.IATL) THEN
          RHO01L=SRHO(IATL,J)
          TH01L=STH(IATL,J)
          PHI01L=SPH(IATL,J)
          CALL DJMN2(TH01L,RLM01,LF2,2)
          NN=NO
          IF(NO.GT.LF2) NN=LF2
          CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01)
          EXP_F=CEXP(IC*PHI01L)
          COEF1=CEXP(IC*RHO01L)/SR(IATL,J)*OVK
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
              DO LAM1=1,NLAM
                R1A(IROW,LAM1)=ZEROC
              ENDDO
              DO NU1=0,NU1MX
                MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                DO MU1G=-MU1MX,MU1MX
                  LAM1=LBD(MU1G,NU1)
                  IF(ISPEED.EQ.1) THEN
                    R1A(IROW,LAM1)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1G)+NU1,
     &LF)*RLM01(MU1G,MFS,LF)
                  ELSE
                    R1A(IROW,LAM1)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1G)+NU1
     &,LF)*RLM01(MU1G,MFS,LF)
                  ENDIF
                ENDDO
              ENDDO
              DO LAM1=1,NLAM
                SOLD(IROW,LAM1,IATL,J,0)=COEF1*R1A(IROW,LAM1)
              ENDDO
            ENDDO
          ENDDO
          REACH(IATL,J,0)=.TRUE.
          CNT(IATL,J,0)=1.D0
        ENDIF
      ENDDO
      CALL SYSTEM_CLOCK(TC3)
C
C  Recurrence over the order
C
      DNL=DBLE(NL-1)
      IF(NKEEP.GT.0) ALLOCATE(FPC(NLAM,NLAM,NA,NA,NKEEP),
     &OFFC(NA,NA,NKEEP))
      DO KORD=2,NDIF
        SNEW=ZEROC
        RNEW=.FALSE.
        CNEW=0.D0
        IF(STREAM) THEN
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,IA,I,IB,L,LAMI,LAMO,IROW,FSC,FPJ,OFFJ,C,CN,OF)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
      ALLOCATE(FPJ(NLAM,NLAM,NA,NA),OFFJ(NA,NA))
C$OMP DO SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
C  Slab KATL<=NKEEP: built once (order 2), then copied from the cache
          IF(KATL.LE.NKEEP.AND.KORD.GT.2) THEN
            FPJ=FPC(:,:,:,:,KATL)
            OFFJ=OFFC(:,:,KATL)
          ELSE
            CALL EDGEDP_FPJ_G(J,NA,NL,NLAM,LIST,ATY,SX,SY,SZ,SR,STH,
     &SPH,SRHO,JE,ZSURF,FPJ,OFFJ,COSF,COSB,N_PROT)
            IF(KATL.LE.NKEEP) THEN
              FPC(:,:,:,:,KATL)=FPJ
              OFFC(:,:,KATL)=OFFJ
            ENDIF
          ENDIF
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFJ(L,I)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO LAMI=1,NLAM
                    DO LAMO=1,NLAM
                      FSC=FPJ(LAMO,LAMI,L,I)
                      DO IROW=1,NR
                        SNEW(IROW,LAMO,J,L,CN)=SNEW(IROW,LAMO,J,L,CN)+FSC
     &*SOLD(IROW,LAMI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END DO
      DEALLOCATE(FPJ,OFFJ)
C$OMP END PARALLEL
        ELSE
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(KATL,J,IA,I,IB,L,LAMI,LAMO,IROW,FSC,C,CN,OF)
C$OMP& SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFT(L,I,J)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO LAMI=1,NLAM
                    DO LAMO=1,NLAM
                      FSC=FPG(LAMO,LAMI,L,I,J)
                      DO IROW=1,NR
                        SNEW(IROW,LAMO,J,L,CN)=SNEW(IROW,LAMO,J,L,CN)+FSC
     &*SOLD(IROW,LAMI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END PARALLEL DO
        ENDIF
        TOT=0.D0
        DO IA=1,NL
          DO IB=1,NL
            DO C=0,CM
              TOT=TOT+CNEW(LIST(IA),LIST(IB),C)
            ENDDO
          ENDDO
        ENDDO
        EXPCT=DNL**KORD
        IF(CM.EQ.0.AND.IFWD.EQ.0) THEN
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
        ELSE
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' (unfiltered ',EXPCT
        ENDIF
C
C  Add the order KORD contribution to the PATHFAST buffer (thread slot 0)
C
        DO IA=1,NL
          J=LIST(IA)
          DO IB=1,NL
            L=LIST(IB)
            ANYR=.FALSE.
            DO C=0,CM
              IF(RNEW(J,L,C)) ANYR=.TRUE.
            ENDDO
            IF(ANYR) THEN
              IF(.NOT.PF_USED(J,L)) THEN
                PF_USED(J,L)=.TRUE.
                PF_RHO(J,L)=SRHO(J,L)
                PF_TH(J,L)=STH(J,L)
                PF_PH(J,L)=SPH(J,L)
                PF_JT(J,L)=ATY(L)
              ENDIF
              DO LAMJ=1,NLAM
                DO IROW=1,NR
                  TSUM=SNEW(IROW,LAMJ,J,L,0)
                  DO C=1,CM
                    TSUM=TSUM+SNEW(IROW,LAMJ,J,L,C)
                  ENDDO
                  PF_Q(IROW,LAMJ,J,L,0)=PF_Q(IROW,LAMJ,J,L,0)+TSUM
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
        SOLD=SNEW
        REACH=RNEW
        CNT=CNEW
      ENDDO
      CALL SYSTEM_CLOCK(TC4)
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,FP,S1,recur ',
     &DBLE(TC1-TC0)/TCR,DBLE(TC2-TC1)/TCR,DBLE(TC3-TC2)/TCR,
     &DBLE(TC4-TC3)/TCR
      PF_EDGEDP=.TRUE.
      PRINT '(A,I5,A,I3,A,I2,A,I3)','EDGEDP: ON, atoms ',NL,' NDIF ',
     &NDIF,' NO ',PF_NO,' NLAM ',NLAM
      DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,SOLD,SNEW,COSF,COSB)
      IF(ALLOCATED(FPC)) DEALLOCATE(FPC)
      IF(ALLOCATED(OFFC)) DEALLOCATE(OFFC)
      IF(ALLOCATED(FPG)) DEALLOCATE(FPG)
      IF(ALLOCATED(OFFT)) DEALLOCATE(OFFT)
      DEALLOCATE(REACH,RNEW,CNT,CNEW,R1A)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_FPJ_G(J,NA,NL,NLAM,LIST,ATY,SX,SY,SZ,SR,STH,SPH,
     &SRHO,JE,ZSURF,FPJ,OFFJ,COSF,COSB,NPROT)
C  Triple table slab FP_G(lamO,lamI ; l ; i) for one middle atom J.
C  Must be called from a thread prepared by OMP_SE_THREAD_INIT.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      INTEGER J,NA,NL,NLAM,JE
      INTEGER LIST(NA),ATY(NA)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA),STH(NA,NA)
      REAL SPH(NA,NA),ZSURF
      COMPLEX SRHO(NA,NA)
      COMPLEX FPJ(NLAM,NLAM,NA,NA)
      INTEGER*1 OFFJ(NA,NA)
      INTEGER NPROT,EDGEDP_OFF
      REAL COSF(NPROT),COSB(NPROT)
      INTEGER IA,I,IB,L,JTYPJ,KTYPL,LAMI,LAMO
      COMPLEX IC,ZEROC,RHOIJ,RHOJK,FSC
      REAL THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV
      REAL SMALL
      DATA SMALL /0.0001/
      IC=(0.,1.)
      ZEROC=(0.,0.)
      FPJ=ZEROC
      OFFJ=0
      JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFJ(L,I)=EDGEDP_OFF(COSTHIJK,COSF(JTYPJ),
     &COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO LAMI=1,NLAM
                  DO LAMO=1,NLAM
                    FPJ(LAMO,LAMI,L,I)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      RETURN
      END
C
C=======================================================================
C
      DOUBLE PRECISION FUNCTION EDGEDP_BUDGET()
C  Memory budget in bytes for the edge-DP triple table (STREAMFIX
C  2026-11-21).  Env MSSPEC_EDGEDP_MAXGB (GB, default 1.5).  Full
C  table if it fits; else streaming with as many cached j-slabs as fit.
      CHARACTER*32 GBENV
      INTEGER GBLEN,GBSTAT,IOS
      DOUBLE PRECISION GB
      GB=1.5D0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_MAXGB',GBENV,
     &GBLEN,GBSTAT)
      IF(GBSTAT.EQ.0.AND.GBLEN.GE.1) THEN
        READ(GBENV(1:GBLEN),*,IOSTAT=IOS) GB
        IF(IOS.NE.0.OR.GB.LE.0.D0) GB=1.5D0
      ENDIF
      EDGEDP_BUDGET=GB*1.D9
      RETURN
      END
