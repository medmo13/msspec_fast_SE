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
C  Lazy order 2 (2026-11-30): for NDIF=2 only the triples (emitter,j,l)
C  are needed, since S_1 is zero outside the edges leaving the emitter.
C  They are built per middle atom j in the slab loop (N**2 triples, no
C  N**3 table).  MSSPEC_EDGEDP_LAZY2=0 switches it off.
C
C  Table cache (2026-11-30): see EDGEDP_CACHE_MOD.
C
C=======================================================================
C
      MODULE EDGEDP_CACHE_MOD
C  The triple table Fp(i,j,l) depends on the cluster, the energy and the
C  t-matrices, not on the emitter and not on the detector direction.  It
C  is kept between calls of EDGEDP_RUN / EDGEDP_RUN_G in one process and
C  reused when every input it was built from is exactly equal.
C  MSSPEC_EDGEDP_CACHE=0 switches the cache off.
        IMPLICIT NONE
        LOGICAL :: EC_VALID = .FALSE.
        INTEGER :: EC_NA=0,EC_NL=0,EC_NLAM=0,EC_JE=0,EC_LF2=0
        INTEGER :: EC_IFWD=0,EC_NPROT=0,EC_ISPH=0
        COMPLEX :: EC_VK=(0.,0.)
        REAL :: EC_VK2=0.,EC_ZSURF=0.,EC_RSJ=0.
        INTEGER, ALLOCATABLE :: EC_LIST(:),EC_ATY(:),EC_LMX(:),EC_IBW(:)
        REAL, ALLOCATABLE :: EC_POS(:,:),EC_UJ2(:),EC_CF(:),EC_CB(:)
        COMPLEX, ALLOCATABLE :: EC_TL(:,:)
        COMPLEX, ALLOCATABLE :: EC_FP(:,:,:,:,:)
        INTEGER*1, ALLOCATABLE :: EC_OFF(:,:,:)
      CONTAINS
C
        LOGICAL FUNCTION EC_MATCH(NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT,
     &LIST,ATY,IBW,ZSURF,COSF,COSB)
          USE COOR_MOD
          USE TRANS_MOD
          USE DEBWAL_MOD
          INTEGER NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT
          INTEGER LIST(NA),ATY(NA),IBW(NPROT)
          REAL ZSURF,COSF(NPROT),COSB(NPROT)
          INTEGER K,KT,LL
          EC_MATCH=.FALSE.
          IF(.NOT.EC_VALID) RETURN
          IF(.NOT.ALLOCATED(EC_FP)) RETURN
          IF(EC_NA.NE.NA.OR.EC_NL.NE.NL.OR.EC_NLAM.NE.NLAM) RETURN
          IF(EC_JE.NE.JE.OR.EC_LF2.NE.LF2.OR.EC_IFWD.NE.IFWD) RETURN
          IF(EC_ISPH.NE.ISPH.OR.EC_NPROT.NE.NPROT) RETURN
          IF(EC_VK.NE.VK(JE).OR.EC_VK2.NE.VK2(JE)) RETURN
          IF(EC_ZSURF.NE.ZSURF.OR.EC_RSJ.NE.RSJ) RETURN
          DO K=1,NL
            IF(EC_LIST(K).NE.LIST(K)) RETURN
          ENDDO
          DO K=1,NA
            IF(EC_ATY(K).NE.ATY(K)) RETURN
          ENDDO
          DO K=1,NL
            DO KT=1,3
              IF(EC_POS(KT,K).NE.SYM_AT(KT,LIST(K))) RETURN
            ENDDO
          ENDDO
          DO KT=1,NPROT
            IF(EC_LMX(KT).NE.LMAX(KT,JE)) RETURN
            IF(EC_IBW(KT).NE.IBW(KT)) RETURN
            IF(EC_UJ2(KT).NE.UJ2(KT)) RETURN
            IF(EC_CF(KT).NE.COSF(KT).OR.EC_CB(KT).NE.COSB(KT)) RETURN
            DO LL=0,LMAX(KT,JE)
              IF(EC_TL(LL,KT).NE.TL(LL,1,KT,JE)) RETURN
            ENDDO
          ENDDO
          EC_MATCH=.TRUE.
        END FUNCTION EC_MATCH
C
        SUBROUTINE EC_STORE(NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT,
     &LIST,ATY,IBW,ZSURF,COSF,COSB)
C  Record the key of the table now held in EC_FP / EC_OFF.
          USE COOR_MOD
          USE TRANS_MOD
          USE DEBWAL_MOD
          INTEGER NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT
          INTEGER LIST(NA),ATY(NA),IBW(NPROT)
          REAL ZSURF,COSF(NPROT),COSB(NPROT)
          INTEGER K,KT,LL,LMX
          IF(ALLOCATED(EC_LIST)) DEALLOCATE(EC_LIST,EC_ATY,EC_LMX,
     &EC_IBW,EC_POS,EC_UJ2,EC_CF,EC_CB,EC_TL)
          LMX=0
          DO KT=1,NPROT
            LMX=MAX(LMX,LMAX(KT,JE))
          ENDDO
          ALLOCATE(EC_LIST(NA),EC_ATY(NA),EC_LMX(NPROT),EC_IBW(NPROT))
          ALLOCATE(EC_POS(3,NL),EC_UJ2(NPROT),EC_CF(NPROT),EC_CB(NPROT))
          ALLOCATE(EC_TL(0:LMX,NPROT))
          EC_NA=NA
          EC_NL=NL
          EC_NLAM=NLAM
          EC_JE=JE
          EC_LF2=LF2
          EC_IFWD=IFWD
          EC_ISPH=ISPH
          EC_NPROT=NPROT
          EC_VK=VK(JE)
          EC_VK2=VK2(JE)
          EC_ZSURF=ZSURF
          EC_RSJ=RSJ
          EC_LIST=LIST
          EC_ATY=ATY
          DO K=1,NL
            DO KT=1,3
              EC_POS(KT,K)=SYM_AT(KT,LIST(K))
            ENDDO
          ENDDO
          EC_TL=(0.,0.)
          DO KT=1,NPROT
            EC_LMX(KT)=LMAX(KT,JE)
            EC_IBW(KT)=IBW(KT)
            EC_UJ2(KT)=UJ2(KT)
            EC_CF(KT)=COSF(KT)
            EC_CB(KT)=COSB(KT)
            DO LL=0,LMAX(KT,JE)
              EC_TL(LL,KT)=TL(LL,1,KT,JE)
            ENDDO
          ENDDO
          EC_VALID=.TRUE.
        END SUBROUTINE EC_STORE
C
        SUBROUTINE EC_DROP()
          IF(ALLOCATED(EC_FP)) DEALLOCATE(EC_FP)
          IF(ALLOCATED(EC_OFF)) DEALLOCATE(EC_OFF)
          EC_VALID=.FALSE.
        END SUBROUTINE EC_DROP
C
        SUBROUTINE EC_SWITCHES(NDIF,ISPEED,IDCM,LAZY2,USEC)
C  Read MSSPEC_EDGEDP_LAZY2 and MSSPEC_EDGEDP_CACHE (default on, '0'
C  switches off).  The cache needs ISPEED=1 and IDCM=0: otherwise the
C  table build writes global Debye-Waller arrays that a hit would skip.
          INTEGER NDIF,ISPEED,IDCM
          LOGICAL LAZY2,USEC
          CHARACTER*8 S
          INTEGER SL,SS
          LAZY2=NDIF.EQ.2
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_LAZY2',S,SL,SS)
          IF(SS.EQ.0.AND.SL.GE.1) THEN
            IF(S(1:1).EQ.'0') LAZY2=.FALSE.
          ENDIF
          USEC=(ISPEED.EQ.1).AND.(IDCM.EQ.0)
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_CACHE',S,SL,SS)
          IF(SS.EQ.0.AND.SL.GE.1) THEN
            IF(S(1:1).EQ.'0') USEC=.FALSE.
          ENDIF
        END SUBROUTINE EC_SWITCHES
      END MODULE EDGEDP_CACHE_MOD
C
C=======================================================================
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
      USE C_RENORM_MOD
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
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      USE EDGEDP_CACHE_MOD
C
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
      LOGICAL LAZY2,USEC,HIT
      INTEGER IONLY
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
      LOGICAL FDONE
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
C  Factorised recursion (MSSPEC_EDGEDP_FACT=1), no triple table
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_FACT',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') THEN
          CALL EDGEDP_RUN_F(IATL,JE,ZSURF,NTOMP,FDONE)
          IF(FDONE) RETURN
        ENDIF
      ENDIF
      IF(I_REN.GE.1) THEN
        PF_EDGEDP=.FALSE.
        RETURN
      ENDIF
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
C  Lazy order 2 and table cache (header comment)
      CALL EC_SWITCHES(NDIF,ISPEED,IDCM,LAZY2,USEC)
      HIT=.FALSE.
      IF(USEC) HIT=EC_MATCH(NA,NL,3,JE,LF2,IFWD,ISPHER,N_PROT,LIST,ATY,
     &IBWD,ZSURF,COSF,COSB)
      IF(.NOT.HIT) CALL EC_DROP()
      IF(HIT) THEN
        STREAM=.FALSE.
        LAZY2=.FALSE.
        PRINT '(A)','EDGEDP: table cache HIT (triple table reused)'
      ELSE
        IF(USEC) PRINT '(A)','EDGEDP: table cache MISS'
        IF(LAZY2) THEN
          STREAM=.TRUE.
          PRINT '(A)','EDGEDP: lazy order 2, triples (emitter,j,l) only'
        ENDIF
      ENDIF
      IONLY=0
      IF(LAZY2) IONLY=IATL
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
        IF(LAZY2) NKEEP=0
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
      IF(HIT) THEN
        CALL MOVE_ALLOC(EC_FP,FP)
        CALL MOVE_ALLOC(EC_OFF,OFFT)
      ENDIF
      IF(.NOT.STREAM.AND..NOT.HIT) THEN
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
     &JE,ZSURF,FPJ,OFFJ,COSF,COSB,N_PROT,IONLY)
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
C  Keep the full table for the next call (cache)
      IF(USEC.AND.ALLOCATED(FP)) THEN
        CALL MOVE_ALLOC(FP,EC_FP)
        CALL MOVE_ALLOC(OFFT,EC_OFF)
        IF(.NOT.HIT) CALL EC_STORE(NA,NL,3,JE,LF2,IFWD,ISPHER,N_PROT,
     &LIST,ATY,IBWD,ZSURF,COSF,COSB)
      ENDIF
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
     &JE,ZSURF,FPJ,OFFJ,COSF,COSB,NPROT,IONLY)
C  Triple table slab Fp(MUo,MUi ; l ; i) for one middle atom J.
C  IONLY>0: only the triples with first atom I=IONLY (lazy order 2).
C  Must be called from a thread prepared by OMP_SE_THREAD_INIT.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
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
      USE RENORM_MOD, ONLY : I_REN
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
      INTEGER NPROT,EDGEDP_OFF,IONLY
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
          IF(I.NE.J.AND.(IONLY.EQ.0.OR.I.EQ.IONLY)) THEN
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
      USE C_RENORM_MOD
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
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
      USE EDGEDP_CACHE_MOD
C
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
      LOGICAL LAZY2,USEC,HIT
      INTEGER IONLY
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
C  Lazy order 2 and table cache (header comment)
      CALL EC_SWITCHES(NDIF,ISPEED,IDCM,LAZY2,USEC)
      HIT=.FALSE.
      IF(USEC) HIT=EC_MATCH(NA,NL,NLAM,JE,LF2,IFWD,ISPHER,N_PROT,LIST,
     &ATY,IBWD,ZSURF,COSF,COSB)
      IF(.NOT.HIT) CALL EC_DROP()
      IF(HIT) THEN
        STREAM=.FALSE.
        LAZY2=.FALSE.
        PRINT '(A)','EDGEDP: table cache HIT (triple table reused)'
      ELSE
        IF(USEC) PRINT '(A)','EDGEDP: table cache MISS'
        IF(LAZY2) THEN
          STREAM=.TRUE.
          PRINT '(A)','EDGEDP: lazy order 2, triples (emitter,j,l) only'
        ENDIF
      ENDIF
      IONLY=0
      IF(LAZY2) IONLY=IATL
      NKEEP=0
      IF(STREAM) THEN
        BYTES=2.D0*8.D0*DBLE(NR)*DBLE(NLAM)*DBLE(NA)**2*DBLE(CM+1)+
     &24.D0*DBLE(NA)**2*DBLE(CM+1)+(8.D0*DBLE(NLAM)**2+1.D0)*
     &DBLE(NA)**2*DBLE(NTOMP)
C  Keep as many j-slabs as fit in the budget left after the state
        SLB=(8.D0*DBLE(NLAM)**2+1.D0)*DBLE(NA)**2
        NKEEP=INT(MAX(0.D0,BUDG-BYTES)/SLB)
        NKEEP=MIN(NKEEP,NL)
        IF(LAZY2) NKEEP=0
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
      IF(HIT) THEN
        CALL MOVE_ALLOC(EC_FP,FPG)
        CALL MOVE_ALLOC(EC_OFF,OFFT)
      ENDIF
      IF(.NOT.STREAM.AND..NOT.HIT) THEN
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
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_FTEST',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1.AND.ALLOCATED(FPG)) THEN
        IF(STRENV(1:1).EQ.'1') CALL EDGEDP_FTEST(NA,NL,NLAM,LIST,ATY,
     &STH,SPH,SRHO,SR,FPG,JE)
      ENDIF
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
     &SPH,SRHO,JE,ZSURF,FPJ,OFFJ,COSF,COSB,N_PROT,IONLY)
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
C  Keep the full table for the next call (cache)
      IF(USEC.AND.ALLOCATED(FPG)) THEN
        CALL MOVE_ALLOC(FPG,EC_FP)
        CALL MOVE_ALLOC(OFFT,EC_OFF)
        IF(.NOT.HIT) CALL EC_STORE(NA,NL,NLAM,JE,LF2,IFWD,ISPHER,N_PROT,
     &LIST,ATY,IBWD,ZSURF,COSF,COSB)
      ENDIF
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
     &SRHO,JE,ZSURF,FPJ,OFFJ,COSF,COSB,NPROT,IONLY)
C  Triple table slab FP_G(lamO,lamI ; l ; i) for one middle atom J.
C  Must be called from a thread prepared by OMP_SE_THREAD_INIT.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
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
      USE RENORM_MOD, ONLY : I_REN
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
      INTEGER NPROT,EDGEDP_OFF,IONLY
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
          IF(I.NE.J.AND.(IONLY.EQ.0.OR.I.EQ.IONLY)) THEN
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
C
C=======================================================================
C
C  FACTORISED EDGE RECURSION (2026-12-04, MSSPEC_EDGEDP_FACT=1)
C
C  MATDIF gives, for the triple i->j->l (general branch),
C    F(lam2,lam1) = 1/k sum_l (2l+1) t_l(j) H_jl(|mu2|+nu2,l) H_ij(nu1,l)
C                   EXPF(|mu1|,l)/EXPF(|mu2|,l) G_l(mu2,mu1)
C  with G_l the rotation factor of EULER(out,in) (EDGEDP_GROT).  If G_l
C  splits through a fixed reference direction into a factor of the
C  outgoing bond and a factor of the incoming bond, F is a sum over (l,m)
C  of OUT(j->l) x IN(i->j) and the recursion needs no triple table.
C
      SUBROUTINE EDGEDP_GROT(TH1,PH1,TH2,PH2,LMJ,G)
C  Rotation factor of MATDIF for EULER(TH1,PH1,TH2,PH2,.,1), for all
C  signed (p,q) in -l..l; p is the index of lambda2, q of lambda1.
      USE DIM_MOD
      REAL TH1,PH1,TH2,PH2
      INTEGER LMJ
      COMPLEX G(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL RLM(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL A,B,C,SP,SQ
      INTEGER L,P,Q,AP,AQ
      COMPLEX IC
      IC=(0.,1.)
      CALL EULER(TH1,PH1,TH2,PH2,A,B,C,1)
      CALL DJMN(B,RLM,LMJ)
      DO L=0,LMJ
        DO P=-L,L
          AP=ABS(P)
          SP=1.
          IF(MOD(AP,2).EQ.1) SP=-1.
          DO Q=-L,L
            AQ=ABS(Q)
            SQ=1.
            IF(MOD(AQ,2).EQ.1) SQ=-1.
            IF(P.EQ.0.AND.Q.EQ.0) THEN
              G(P,Q,L)=RLM(0,0,L)
            ELSEIF(Q.EQ.0) THEN
              IF(P.GT.0) THEN
                G(P,Q,L)=RLM(AP,0,L)*CEXP(-IC*FLOAT(AP)*A)
              ELSE
                G(P,Q,L)=RLM(AP,0,L)*SP*CEXP(IC*FLOAT(AP)*A)
              ENDIF
            ELSEIF(P.EQ.0) THEN
              IF(Q.GT.0) THEN
                G(P,Q,L)=RLM(0,AQ,L)*SQ*CEXP(-IC*FLOAT(AQ)*C)
              ELSE
                G(P,Q,L)=RLM(0,AQ,L)*CEXP(IC*FLOAT(AQ)*C)
              ENDIF
            ELSEIF(P.GT.0.AND.Q.GT.0) THEN
              G(P,Q,L)=RLM(AP,AQ,L)*SQ*CEXP(-IC*(FLOAT(AQ)*C+FLOAT(AP)*A))
            ELSEIF(P.LT.0.AND.Q.GT.0) THEN
              G(P,Q,L)=RLM(AP,-AQ,L)*SP*CEXP(IC*(FLOAT(AP)*A-FLOAT(AQ)*C))
            ELSEIF(P.GT.0.AND.Q.LT.0) THEN
              G(P,Q,L)=RLM(AP,-AQ,L)*SQ*CEXP(IC*(FLOAT(AQ)*C-FLOAT(AP)*A))
            ELSE
              G(P,Q,L)=RLM(AP,AQ,L)*SP*CEXP(IC*(FLOAT(AQ)*C+FLOAT(AP)*A))
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_FTEST(NA,NL,NLAM,LIST,ATY,STH,SPH,SRHO,SR,FPG,
     &JE)
C  Test (MSSPEC_EDGEDP_FTEST=1): rebuild every triple matrix of the table
C  (a) from EDGEDP_GROT(out,in) directly, (b) through the reference
C  direction with G(out,in)=G(ref,in)G(out,ref), (c) with
C  G(out,in)=G(out,ref)G(ref,in); print the largest differences.
      USE DIM_MOD
      USE APPROX_MOD
      USE EXPFAC_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE TRANS_MOD
      USE INIT_L_MOD
      IMPLICIT NONE
      INTEGER NA,NL,NLAM,JE,LIST(NA),ATY(NA)
      REAL STH(NA,NA),SPH(NA,NA),SR(NA,NA)
      COMPLEX SRHO(NA,NA),FPG(NLAM,NLAM,NA,NA,NA)
      COMPLEX G0(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GA(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GB(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GC(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GD(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX H1(0:NO_ST_M,0:NL_M-1),H2(0:NO_ST_M,0:NL_M-1)
      COMPLEX FA,FB,FC,FD,SA,SB,SC,SD,PRE,FSC,IC
      REAL THR,PHR,EA,EB,EC,ED,FMX,E1,E2,E3,E4,COSB,XA,XB,XC,WM
      INTEGER IA,IB,KA,I,J,L,LL,M,NO1,NO2,NU1,NU2,MU1,MU2,L1,L2,LMJ,JT
      INTEGER LMIN,NT,NBAD
      DATA THR,PHR /1.2345,0.5678/
      IC=(0.,1.)
      EA=0.
      EB=0.
      EC=0.
      ED=0.
      FMX=0.
      NT=0
      NBAD=0
      DO KA=1,NL
        J=LIST(KA)
        JT=ATY(J)
        LMJ=LMAX(JT,JE)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.EQ.J) CYCLE
          CALL POLHAN(ISPHER,MIN(NO,NO_ST_M),LMJ,SRHO(I,J),H1)
          CALL EDGEDP_GROT(THR,PHR,STH(I,J),SPH(I,J),LMJ,GA)
          CALL EDGEDP_GROT(STH(I,J),SPH(I,J),THR,PHR,LMJ,GD)
          DO IB=1,NL
            L=LIST(IB)
            IF(L.EQ.J) CYCLE
            NT=NT+1
            CALL POLHAN(ISPHER,MIN(NO,NO_ST_M),LMJ,SRHO(J,L),H2)
            CALL EDGEDP_GROT(STH(J,L),SPH(J,L),STH(I,J),SPH(I,J),LMJ,G0)
            CALL EDGEDP_GROT(STH(J,L),SPH(J,L),THR,PHR,LMJ,GB)
            CALL EDGEDP_GROT(THR,PHR,STH(J,L),SPH(J,L),LMJ,GC)
            FSC=CEXP(IC*SRHO(J,L))/SR(J,L)
            NO1=N_RA(JT)
            NO2=N_RA(ATY(L))
            COSB=0.
            E1=0.
            E2=0.
            E3=0.
            E4=0.
            DO NU1=0,NO1/2
              DO MU1=-(NO1-2*NU1),NO1-2*NU1
                L1=LBD(MU1,NU1)
                DO NU2=0,NO2/2
                  DO MU2=-(NO2-2*NU2),NO2-2*NU2
                    L2=LBD(MU2,NU2)
                    FA=(0.,0.)
                    FB=(0.,0.)
                    FC=(0.,0.)
                    FD=(0.,0.)
                    LMIN=MAX(NU1,ABS(MU1),ABS(MU2)+NU2)
                    DO LL=LMIN,LMJ
                      PRE=FLOAT(2*LL+1)*TL(LL,1,JT,JE)*H1(NU1,LL)*
     &H2(ABS(MU2)+NU2,LL)*EXPF(ABS(MU1),LL)/EXPF(ABS(MU2),LL)
                      SB=(0.,0.)
                      SC=(0.,0.)
                      SD=(0.,0.)
                      DO M=-LL,LL
                        WM=1.
                        IF(MOD(ABS(M),2).EQ.1) WM=-1.
                        SB=SB+GA(MU2,M,LL)*GB(M,MU1,LL)*WM
                        SC=SC+GC(MU2,M,LL)*GD(M,MU1,LL)*WM
                        SD=SD+GB(MU2,M,LL)*GA(M,MU1,LL)*WM
                      ENDDO
                      FA=FA+PRE*G0(MU2,MU1,LL)
                      FB=FB+PRE*SB
                      FC=FC+PRE*SC
                      FD=FD+PRE*SD
                    ENDDO
                    FA=FA*FSC/VK(JE)
                    FB=FB*FSC/VK(JE)
                    FC=FC*FSC/VK(JE)
                    FD=FD*FSC/VK(JE)
                    IF(NT.LE.40.AND.ABS(FA-FPG(L2,L1,L,I,J)).GT.1.E-4) PRINT '(A,3I4,2I3,2I3,4E12.4)',
     &'FDBG ijl mu1 nu1 mu2 nu2 FA FPG ',I,J,L,MU1,NU1,MU2,NU2,FA,
     &FPG(L2,L1,L,I,J)
                    FMX=MAX(FMX,ABS(FPG(L2,L1,L,I,J)))
                    E1=MAX(E1,ABS(FA-FPG(L2,L1,L,I,J)))
                    E2=MAX(E2,ABS(FB-FPG(L2,L1,L,I,J)))
                    E3=MAX(E3,ABS(FC-FPG(L2,L1,L,I,J)))
                    E4=MAX(E4,ABS(FD-FPG(L2,L1,L,I,J)))
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
            EA=MAX(EA,E1)
            EB=MAX(EB,E2)
            EC=MAX(EC,E3)
            ED=MAX(ED,E4)
            IF(NBAD.LT.8.AND.E1.GT.1.E-4) THEN
              NBAD=NBAD+1
              PRINT '(A,3I5,3E12.4)','FTEST bad triple i,j,l, errA,B,C ',
     &I,J,L,E1,E3,E4
              CALL EULER(STH(J,L),SPH(J,L),STH(I,J),SPH(I,J),XA,XB,XC,1)
              PRINT '(A,3F12.7,E12.4,4F10.6)','FTEST   A,B,C, pi-B, thjl phjl thij phij',
     &XA,XB,XC,3.141593-ABS(XB),STH(J,L),SPH(J,L),STH(I,J),SPH(I,J)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      PRINT '(A,I9,A,E12.4)','FTEST triples ',NT,' max|F| ',FMX
      PRINT '(A,4E12.4)','FTEST max rel err (a) G(out,in) (b) G(ref,in)G(
     &out,ref) (c) G(ref,out)G(in,ref) (d) G(out,ref)G(ref,in): ',
     &EA/FMX,EB/FMX,EC/FMX,ED/FMX
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_GROTQ(TH1,PH1,TH2,PH2,LMJ,NQ,MODE,G)
C  Same matrix as EDGEDP_GROT, but only the entries that the factorised
C  recursion needs: MODE=1: all p, |q|<=NQ (factor of an incoming bond);
C  MODE=2: |p|<=NQ, all q (factor of an outgoing bond).
      USE DIM_MOD
      IMPLICIT NONE
      REAL TH1,PH1,TH2,PH2
      INTEGER LMJ,NQ,MODE
      COMPLEX G(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL RLM(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX EA(1-NL_M:NL_M-1),EC(1-NL_M:NL_M-1),IC
      REAL A,B,C,SP,SQ,R
      INTEGER L,P,Q,AP,AQ,P1,P2,Q1,Q2
      IC=(0.,1.)
      CALL EULER(TH1,PH1,TH2,PH2,A,B,C,1)
      CALL DJMN(B,RLM,LMJ)
      DO P=-LMJ,LMJ
        EA(P)=CEXP(-IC*FLOAT(P)*A)
        EC(P)=CEXP(-IC*FLOAT(P)*C)
      ENDDO
      DO L=0,LMJ
        IF(MODE.EQ.1) THEN
          P1=-L
          P2=L
          Q1=-MIN(L,NQ)
          Q2=MIN(L,NQ)
        ELSE
          P1=-MIN(L,NQ)
          P2=MIN(L,NQ)
          Q1=-L
          Q2=L
        ENDIF
        DO P=P1,P2
          AP=ABS(P)
          SP=1.
          IF(MOD(AP,2).EQ.1) SP=-1.
          DO Q=Q1,Q2
            AQ=ABS(Q)
            SQ=1.
            IF(MOD(AQ,2).EQ.1) SQ=-1.
C  G(p,q)=e^{-ipA} e^{-iqC} r(p,q), r as in EDGEDP_GROT
            IF(P.GE.0.AND.Q.GE.0) THEN
              R=RLM(AP,AQ,L)*SQ
            ELSEIF(P.LT.0.AND.Q.LT.0) THEN
              R=RLM(AP,AQ,L)*SP
            ELSEIF(P.LT.0) THEN
              R=RLM(AP,-AQ,L)*SP
            ELSEIF(P.EQ.0) THEN
              R=RLM(0,AQ,L)
            ELSE
              R=RLM(AP,-AQ,L)*SQ
            ENDIF
            G(P,Q,L)=R*EA(P)*EC(Q)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_BOND(MODE,TH,PH,RHO,RR,LMJ,NOB,NLAM,KM,
     &THR,PHR,FB)
C  Bond factor of the factorised recursion, for the bond with direction
C  (TH,PH), RHO=k R, length RR; LMJ = lmax of the middle atom, NOB = RA
C  order of the lambda index of this bond (type of the scatterer for an
C  incoming bond, of the next atom for an outgoing bond).
C  MODE=1 (incoming i->j):  FB(lam1,k) = EXPF(|mu1|,l) H(nu1,l) G(ref,in)(m,mu1)
C  MODE=2 (outgoing j->l):  FB(lam2,k) = H(|mu2|+nu2,l)/EXPF(|mu2|,l)
C                                        G(out,ref)(mu2,m) (-1)^m e^{i rho}/R
C  k = l*l+l+m+1.  Entries outside the Rehr-Albers range are zero.
      USE DIM_MOD
      USE APPROX_MOD
      USE EXPFAC_MOD
      USE LINLBD_MOD
      IMPLICIT NONE
      INTEGER MODE,LMJ,NOB,NLAM,KM
      REAL TH,PH,RR,THR,PHR,WM
      COMPLEX RHO,FB(NLAM,KM)
      COMPLEX G(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX H(0:NO_ST_M,0:NL_M-1),FSC,IC
      INTEGER L,M,K,NU,MU,LAM,NH
      IC=(0.,1.)
      FB=(0.,0.)
      NH=MIN(NOB,NO_ST_M,LMJ)
      CALL POLHAN(ISPHER,NH,LMJ,RHO,H)
      IF(MODE.EQ.1) THEN
        CALL EDGEDP_GROTQ(THR,PHR,TH,PH,LMJ,NOB,1,G)
        DO NU=0,NOB/2
          DO MU=-(NOB-2*NU),NOB-2*NU
            LAM=LBD(MU,NU)
            DO L=MAX(NU,ABS(MU)),LMJ
              DO M=-L,L
                K=L*L+L+M+1
                FB(LAM,K)=EXPF(ABS(MU),L)*H(NU,L)*G(M,MU,L)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ELSE
        CALL EDGEDP_GROTQ(TH,PH,THR,PHR,LMJ,NOB,2,G)
        FSC=CEXP(IC*RHO)/RR
        DO NU=0,NOB/2
          DO MU=-(NOB-2*NU),NOB-2*NU
            LAM=LBD(MU,NU)
            DO L=ABS(MU)+NU,LMJ
              DO M=-L,L
                K=L*L+L+M+1
                WM=1.
                IF(MOD(ABS(M),2).EQ.1) WM=-1.
                FB(LAM,K)=H(ABS(MU)+NU,L)/EXPF(ABS(MU),L)*G(MU,M,L)*WM*
     &FSC
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_RUN_F(IATL,JE,ZSURF,NTOMP,DONE)
C  Factorised edge recursion (header comment above EDGEDP_GROT):
C     W_n(j)  = sum_(i/=j) IN(i->j) S_n(i,j)            (K x NR per j)
C     S_(n+1)(j,l) = OUT(j->l) D(j) W_n(j),  D(j) = (2l+1) t_l(j)/k
C  Cost per order 2 N^2 K NLAM NR, K=(lmax+1)^2; memory: the states, and
C  the bond factors 2*8 K NLAM N^2 bytes if they fit in the budget (else
C  they are rebuilt at every order, per middle atom, 2*8 K NLAM N bytes
C  per thread).  No triple table.  DONE=.FALSE. if a setting couples the
C  incoming and the outgoing bond (filters, Debye-Waller factor of the
C  triple); the caller then runs the triple-table recursion.
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      IMPLICIT NONE
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
      LOGICAL DONE
C
      INTEGER NA,NL,NR,NLAM,KM,LMXA,KT,KTYP,KNUM,KATL,IA,IB,I,J,L,K,LL
      INTEGER M,JT,LMJ,KORD,LF,MFS,IROW,NN,IM,NU1,NU1MX,MU1MX,MU1G,LAM1
      INTEGER LAMJ,MU,KJ,NUI,NUO,IU
      INTEGER, ALLOCATABLE, DIMENSION(:) :: LIST,ATY
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IDI,IDO,REPI,REPO
      INTEGER, ALLOCATABLE, DIMENSION(:) :: KLM,KRA
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: FINU,FOUTU
      LOGICAL USEBLAS,DIRECT
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SX,SY,SZ,SR,STH,SPH
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SRHO
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: SOLD,SNEW,STMP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: FIN,FOUT
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: S2,WT,T2,DK,R1A
      LOGICAL, ALLOCATABLE, DIMENSION(:,:) :: REACH,RNEW
      LOGICAL, ALLOCATABLE, DIMENSION(:) :: RJ
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: CJ
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: CNT,CNEW
      DOUBLE PRECISION TOT,EXPCT,DNL,BUDG,BTAB,EDGEDP_BUDGET
      LOGICAL STORE,OK
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,RHO01L,COMPL1,WREN
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      REAL RLM01(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL CTROIS1,PHIJK,TH01L,PHI01L,WM,THR,PHR,CMAX
      CHARACTER*8 STRENV
      INTEGER STRLEN,STRSTAT
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      DONE=.FALSE.
      NA=PF_NAT
      NR=PF_NROW
      NLAM=PF_NLAM
C  Conditions: no filter, no triple-dependent Debye-Waller factor
      OK=(IFWD.EQ.0).AND.(IPW.EQ.0).AND.(ILENGTH.EQ.0).AND.(I_NO.EQ.0)
     &.AND.(ISPEED.EQ.1)
      IF(IDWSPH.NE.1) THEN
        IF(IDCM.EQ.1) OK=.FALSE.
        DO KT=1,N_PROT
          IF(UJ2(KT).GT.1.E-15) OK=.FALSE.
        ENDDO
      ENDIF
      IF(.NOT.OK) THEN
        PRINT '(A)','EDGEDP: factorised recursion not applicable '//
     &'(filter, ISPEED or Debye-Waller factor); triple table used'
        RETURN
      ENDIF
      CALL SYSTEM_CLOCK(TC0,TCR)
      ALLOCATE(LIST(NA),ATY(NA))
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
      LMXA=0
      DO KT=1,N_PROT
        LMXA=MAX(LMXA,LMAX(KT,JE))
      ENDDO
      KM=(LMXA+1)**2
C  MATMUL by default; MSSPEC_EDGEDP_BLAS=1 uses CGEMM (then set
C  OPENBLAS_NUM_THREADS=1: it is called inside the OpenMP loop)
      USEBLAS=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_BLAS',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') USEBLAS=.TRUE.
      ENDIF
      DIRECT=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_DIRECT',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') DIRECT=.TRUE.
      ENDIF
C
C  Segment geometry for every ordered pair (as EDGEDP_RUN_G)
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
      CALL EDGEDP_REFDIR(NA,NL,LIST,SX,SY,SZ,SR,THR,PHR,CMAX)
C  Middle-atom factor D(k,type) = (2l+1) t_l / k (-1)^m is in OUT; here
C  only (2l+1) t_l / k, per type
      ALLOCATE(DK(KM,N_PROT))
      DK=ZEROC
      DO KT=1,N_PROT
        DO LL=0,LMAX(KT,JE)
          DO M=-LL,LL
            DK(LL*LL+LL+M+1,KT)=FLOAT(2*LL+1)*TL(LL,1,KT,JE)/VK(JE)
          ENDDO
        ENDDO
      ENDDO
C
C  Distinct bonds.  IN(i->j) depends only on the bond vector R_j-R_i,
C  lmax of j and the RA order of j; OUT(j->l) without D only on R_l-R_j,
C  lmax of j and the RA order of l.  The t-matrix enters only through D,
C  applied per middle atom.  In a crystal cluster most pairs share a bond
C  vector, so the factors are stored once per distinct (vector, lmax, RA
C  order): IDI(i,j), IDO(j,l) point to them.  Vectors are compared after
C  rounding to 1E-4.
C
      ALLOCATE(IDI(NA,NA),IDO(NA,NA),REPI(2,NL*NL),REPO(2,NL*NL))
      ALLOCATE(KLM(NA),KRA(NA))
      KLM=0
      KRA=0
      DO IA=1,NL
        I=LIST(IA)
        KLM(I)=LMAX(ATY(I),JE)
        KRA(I)=N_RA(ATY(I))
      ENDDO
      CALL EDGEDP_UNIQ(NA,NL,LIST,KLM,KRA,SX,SY,SZ,1,IDI,NUI,REPI)
      CALL EDGEDP_UNIQ(NA,NL,LIST,KLM,KRA,SX,SY,SZ,2,IDO,NUO,REPO)
      DEALLOCATE(KLM,KRA)
      BTAB=8.D0*DBLE(KM)*DBLE(NLAM)*DBLE(NUI+NUO)
      BUDG=EDGEDP_BUDGET()
      STORE=BTAB.LE.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STORE=.FALSE.
      ENDIF
      PRINT '(A,I2,A,I3,A,I4,A,I9,A,2I8,A,A,A,F10.1,A,L2,A,L2)',
     &'EDGEDP: FACTORISED, NO=',PF_NO,' NLAM=',NLAM,' K=',KM,
     &' pairs ',NL*(NL-1),' distinct bonds in/out ',NUI,NUO,
     &' bond factors ',TRIM(MERGE('stored  ','rebuilt ',STORE)),' (',
     &BTAB/1.D6,' MB if stored) BLAS',USEBLAS,' DIRECT',DIRECT
      PRINT '(A,2F8.4,A,F8.5)','EDGEDP: refdir th,ph ',THR,PHR,
     &' max|u.r| ',CMAX
      CALL SYSTEM_CLOCK(TC1)
C
C  Bond factors, stored once per distinct bond: FINU(k,lam,u), FOUTU(k,lam,u)
C
      IF(STORE) THEN
        ALLOCATE(FINU(KM,NLAM,NUI),FOUTU(KM,NLAM,NUO))
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IU,I,J,L,JT,LMJ,K,FIN)
        ALLOCATE(FIN(NLAM,KM,1))
C$OMP DO SCHEDULE(DYNAMIC)
        DO IU=1,NUI
          I=REPI(1,IU)
          J=REPI(2,IU)
          JT=ATY(J)
          LMJ=LMAX(JT,JE)
          CALL EDGEDP_BOND(1,STH(I,J),SPH(I,J),SRHO(I,J),SR(I,J),LMJ,
     &N_RA(JT),NLAM,KM,THR,PHR,FIN(:,:,1))
          FINU(:,:,IU)=TRANSPOSE(FIN(:,:,1))
        ENDDO
C$OMP END DO
C$OMP DO SCHEDULE(DYNAMIC)
        DO IU=1,NUO
          J=REPO(1,IU)
          L=REPO(2,IU)
          JT=ATY(J)
          LMJ=LMAX(JT,JE)
          CALL EDGEDP_BOND(2,STH(J,L),SPH(J,L),SRHO(J,L),SR(J,L),LMJ,
     &N_RA(ATY(L)),NLAM,KM,THR,PHR,FIN(:,:,1))
          DO K=1,KM
            FOUTU(K,:,IU)=FIN(:,K,1)
          ENDDO
        ENDDO
C$OMP END DO
        DEALLOCATE(FIN)
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
C
C  First state S_1(IATL,a1) = CEX(1)/k * R1(row,lam1)  (as EDGEDP_RUN_G)
C
      ALLOCATE(SOLD(NR,NLAM,NA,NA),SNEW(NR,NLAM,NA,NA))
      ALLOCATE(REACH(NA,NA),RNEW(NA,NA),CNT(NA,NA),CNEW(NA,NA))
      ALLOCATE(RJ(NA),CJ(NA),R1A(NR,NLAM))
      SOLD=ZEROC
      SNEW=ZEROC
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
                  R1A(IROW,LAM1)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1G)+NU1,
     &LF)*RLM01(MU1G,MFS,LF)
                ENDDO
              ENDDO
              DO LAM1=1,NLAM
                SOLD(IROW,LAM1,IATL,J)=COEF1*R1A(IROW,LAM1)
              ENDDO
            ENDDO
          ENDDO
          REACH(IATL,J)=.TRUE.
          CNT(IATL,J)=1.D0
        ENDIF
      ENDDO
      CALL SYSTEM_CLOCK(TC3)
C
C  Recurrence over the order: one parallel loop over the middle atom j;
C  it reads the edges into j (SOLD(:,:,:,j)) and writes the edges out of
C  j (SNEW(:,:,j,:)), so threads never write the same element.
C
      DNL=DBLE(NL-1)
      DO KORD=2,NDIF
        WREN=ONEC
        IF(I_REN.GE.1) WREN=C_REN(KORD)
C  Reach and path count (an edge i->j continues to every l /= j)
        RJ=.FALSE.
        CJ=0.D0
        DO IA=1,NL
          I=LIST(IA)
          DO IB=1,NL
            J=LIST(IB)
            IF(REACH(I,J)) RJ(J)=.TRUE.
            CJ(J)=CJ(J)+CNT(I,J)
          ENDDO
        ENDDO
        RNEW=.FALSE.
        CNEW=0.D0
        TOT=0.D0
        DO IA=1,NL
          J=LIST(IA)
          DO IB=1,NL
            L=LIST(IB)
            IF(L.NE.J) THEN
              RNEW(J,L)=RJ(J)
              CNEW(J,L)=CJ(J)
              TOT=TOT+CJ(J)
            ENDIF
          ENDDO
        ENDDO
        EXPCT=DNL**KORD
        PRINT '(A,I3,A,ES14.6,A,ES14.6)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
C  One parallel loop over the middle atom J: new states of the edges out
C  of J, and their sum into PF_Q(:,:,J,:,0) (no two threads share a J)
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,JT,LMJ,IA,I,IB,L,K,FIN,FOUT,S2,WT,T2,MU,LAMJ,IROW)
        ALLOCATE(WT(NR,KM),T2(NR,NLAM*NA))
        IF(.NOT.USEBLAS) ALLOCATE(S2(NR,NLAM*NA))
        ALLOCATE(FIN(NLAM,NA,KM),FOUT(KM,NLAM,NA))
        FIN=ZEROC
        FOUT=ZEROC
C$OMP DO SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
          JT=ATY(J)
          LMJ=LMAX(JT,JE)
          SNEW(:,:,J,:)=ZEROC
          IF(.NOT.RJ(J)) CYCLE
          IF(STORE.AND.DIRECT) THEN
            CALL EDGEDP_STEPJ(NR,NLAM,KM,NA,NL,LIST,J,SOLD(1,1,1,J),
     &IDI(1,J),FINU,NUI,IDO,FOUTU,NUO,DK(1,JT),WT,SNEW)
          ELSE
            IF(STORE.AND.KORD.EQ.2) THEN
C  Order 2: only the edge from the emitter enters J
              WT=MATMUL(SOLD(:,:,IATL,J),TRANSPOSE(FINU(:,:,IDI(IATL,J))))
            ELSEIF(STORE) THEN
C  Gather the slabs of J from the distinct-bond factors
              DO K=1,KM
                DO IA=1,NL
                  I=LIST(IA)
                  IF(I.NE.J) THEN
                    FIN(:,I,K)=FINU(K,:,IDI(I,J))
                  ELSE
                    FIN(:,I,K)=ZEROC
                  ENDIF
                ENDDO
              ENDDO
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  FOUT(:,:,L)=FOUTU(:,:,IDO(J,L))
                ELSE
                  FOUT(:,:,L)=ZEROC
                ENDIF
              ENDDO
            ELSE
              CALL EDGEDP_SLABS(J,JT,LMJ,JE,NA,NL,NLAM,KM,LIST,ATY,STH,SPH,
     &SRHO,SR,DK(:,JT),THR,PHR,FIN,FOUT)
            ENDIF
            IF(.NOT.(STORE.AND.KORD.EQ.2)) THEN
              IF(USEBLAS) THEN
                CALL CGEMM('N','N',NR,KM,NLAM*NA,ONEC,SOLD(1,1,1,J),NR,FIN,
     &NLAM*NA,ZEROC,WT,NR)
              ELSE
                S2=RESHAPE(SOLD(:,:,:,J),(/NR,NLAM*NA/))
                WT=MATMUL(S2,RESHAPE(FIN,(/NLAM*NA,KM/)))
              ENDIF
            ELSE
C  the FOUT slab of J (gathered in the ELSEIF branch above for KORD>2)
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  FOUT(:,:,L)=FOUTU(:,:,IDO(J,L))
                ELSE
                  FOUT(:,:,L)=ZEROC
                ENDIF
              ENDDO
            ENDIF
C  Middle-atom factor D(k) of J (the stored OUT factors do not hold it)
            IF(STORE) THEN
              DO K=1,KM
                WT(:,K)=WT(:,K)*DK(K,JT)
              ENDDO
            ENDIF
            IF(USEBLAS) THEN
              CALL CGEMM('N','N',NR,NLAM*NA,KM,ONEC,WT,NR,FOUT,KM,ZEROC,T2,
     &NR)
            ELSE
              T2=MATMUL(WT,RESHAPE(FOUT,(/KM,NLAM*NA/)))
            ENDIF
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) SNEW(:,:,J,L)=T2(:,(L-1)*NLAM+1:L*NLAM)
            ENDDO
          ENDIF
C  Add the order KORD contribution to the PATHFAST buffer (slot 0)
          DO IB=1,NL
            L=LIST(IB)
            IF(RNEW(J,L)) THEN
              IF(.NOT.PF_USED(J,L)) THEN
                PF_USED(J,L)=.TRUE.
                PF_RHO(J,L)=SRHO(J,L)
                PF_TH(J,L)=STH(J,L)
                PF_PH(J,L)=SPH(J,L)
                PF_JT(J,L)=ATY(L)
              ENDIF
              IF(PF_NO.EQ.1) THEN
                DO MU=-1,1
                  LAMJ=LBD(MU,0)
                  DO IROW=1,NR
                    PF_Q(IROW,MU,J,L,0)=PF_Q(IROW,MU,J,L,0)+
     &WREN*SNEW(IROW,LAMJ,J,L)
                  ENDDO
                ENDDO
              ELSE
                DO LAMJ=1,NLAM
                  DO IROW=1,NR
                    PF_Q(IROW,LAMJ,J,L,0)=PF_Q(IROW,LAMJ,J,L,0)+
     &WREN*SNEW(IROW,LAMJ,J,L)
                  ENDDO
                ENDDO
              ENDIF
            ENDIF
          ENDDO
        ENDDO
C$OMP END DO
        DEALLOCATE(WT,T2,FIN,FOUT)
        IF(ALLOCATED(S2)) DEALLOCATE(S2)
C$OMP END PARALLEL
        IF(PF_ORD_ON) CALL PATHFAST_FLUSH_ORD(SNEW,KORD,JE)
C  Swap the state arrays (no copy)
        CALL MOVE_ALLOC(SOLD,STMP)
        CALL MOVE_ALLOC(SNEW,SOLD)
        CALL MOVE_ALLOC(STMP,SNEW)
        REACH=RNEW
        CNT=CNEW
      ENDDO
      CALL SYSTEM_CLOCK(TC4)
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,bond factors,S1,recur ',
     &DBLE(TC1-TC0)/TCR,DBLE(TC2-TC1)/TCR,DBLE(TC3-TC2)/TCR,
     &DBLE(TC4-TC3)/TCR
      PF_EDGEDP=.TRUE.
      DONE=.TRUE.
      PRINT '(A,I5,A,I3,A,I2,A,I3)','EDGEDP: ON (factorised), atoms ',
     &NL,' NDIF ',NDIF,' NO ',PF_NO,' NLAM ',NLAM
      DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,SOLD,SNEW,DK)
      DEALLOCATE(REACH,RNEW,CNT,CNEW,RJ,CJ,R1A)
      DEALLOCATE(IDI,IDO,REPI,REPO)
      IF(ALLOCATED(FINU)) DEALLOCATE(FINU)
      IF(ALLOCATED(FOUTU)) DEALLOCATE(FOUTU)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_UNIQ(NA,NL,LIST,KLM,KRA,SX,SY,SZ,MODE,ID,NU,REP)
C  Distinct bonds of the factorised recursion.  For every ordered pair
C  (a,b) of listed atoms, a/=b, the key is the bond vector (SX,SY,SZ)(a,b)
C  rounded to 1E-4, lmax KLM and RA order KRA: MODE=1 (incoming bond
C  a->b of middle atom b): KLM(b),KRA(b); MODE=2 (outgoing bond a->b of
C  middle atom a): KLM(a),KRA(b).  ID(a,b) = number of the distinct bond, NU = how
C  many, REP(:,u) = one pair (a,b) of bond u.  Open-addressing hash table.
      IMPLICIT NONE
      INTEGER NA,NL,LIST(NA),KLM(NA),KRA(NA),MODE,ID(NA,NA),NU
      INTEGER REP(2,NL*NL)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA)
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: KEY
      INTEGER, ALLOCATABLE, DIMENSION(:) :: VAL
      INTEGER*8 TS,H
      INTEGER IA,IB,A,B,KX,KY,KZ,T1,T2
      TS=1
      DO WHILE(TS.LT.2_8*INT(NL,8)*INT(NL,8))
        TS=TS*2
      ENDDO
      ALLOCATE(KEY(5,0:TS-1),VAL(0:TS-1))
      VAL=0
      ID=0
      NU=0
      DO IA=1,NL
        A=LIST(IA)
        DO IB=1,NL
          B=LIST(IB)
          IF(A.EQ.B) CYCLE
          KX=NINT(SX(A,B)*1.E4)
          KY=NINT(SY(A,B)*1.E4)
          KZ=NINT(SZ(A,B)*1.E4)
          IF(MODE.EQ.1) THEN
            T1=KLM(B)
            T2=KRA(B)
          ELSE
            T1=KLM(A)
            T2=KRA(B)
          ENDIF
          H=MODULO(INT(KX,8)*73856093_8+INT(KY,8)*19349663_8+
     &INT(KZ,8)*83492791_8+INT(T1,8)*1000003_8+INT(T2,8)*7919_8,TS)
          DO
            IF(VAL(H).EQ.0) THEN
              NU=NU+1
              VAL(H)=NU
              KEY(1,H)=KX
              KEY(2,H)=KY
              KEY(3,H)=KZ
              KEY(4,H)=T1
              KEY(5,H)=T2
              REP(1,NU)=A
              REP(2,NU)=B
              ID(A,B)=NU
              EXIT
            ELSEIF(KEY(1,H).EQ.KX.AND.KEY(2,H).EQ.KY.AND.KEY(3,H).EQ.KZ
     &.AND.KEY(4,H).EQ.T1.AND.KEY(5,H).EQ.T2) THEN
              ID(A,B)=VAL(H)
              EXIT
            ENDIF
            H=MODULO(H+1_8,TS)
          ENDDO
        ENDDO
      ENDDO
      DEALLOCATE(KEY,VAL)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_SLABS(J,JT,LMJ,JE,NA,NL,NLAM,KM,LIST,ATY,STH,
     &SPH,SRHO,SR,DKJ,THR,PHR,FIN,FOUT)
C  Bond factors of one middle atom J, rebuilt (factorised recursion
C  without stored factors): FIN(lam,i,k) for i->J, FOUT(k,lam,l) for J->l.
      USE RA_MOD
      IMPLICIT NONE
      INTEGER J,JT,LMJ,JE,NA,NL,NLAM,KM,LIST(NA),ATY(NA)
      REAL STH(NA,NA),SPH(NA,NA),SR(NA,NA),THR,PHR
      COMPLEX SRHO(NA,NA),DKJ(KM),FIN(NLAM,NA,KM),FOUT(KM,NLAM,NA)
      COMPLEX FB(NLAM,KM)
      INTEGER IA,I,K
      FIN=(0.,0.)
      FOUT=(0.,0.)
      DO IA=1,NL
        I=LIST(IA)
        IF(I.NE.J) THEN
          CALL EDGEDP_BOND(1,STH(I,J),SPH(I,J),SRHO(I,J),SR(I,J),LMJ,
     &N_RA(JT),NLAM,KM,THR,PHR,FB)
          DO K=1,KM
            FIN(:,I,K)=FB(:,K)
          ENDDO
          CALL EDGEDP_BOND(2,STH(J,I),SPH(J,I),SRHO(J,I),SR(J,I),LMJ,
     &N_RA(ATY(I)),NLAM,KM,THR,PHR,FB)
          DO K=1,KM
            FOUT(K,:,I)=FB(:,K)*DKJ(K)
          ENDDO
        ENDIF
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_STEPJ(NR,NLAM,KM,NA,NL,LIST,J,SJ,IDIJ,FINU,NUI,
     &IDO,FOUTU,NUO,DKJ,WTT,SNEW)
C  One step of the factorised recursion for the middle atom J, read
C  directly from the distinct-bond factors (no gathered slabs):
C     WTT(k,r) = D(k) sum_(i/=J) sum_lam S(r,lam,i,J) FINU(k,lam,IDI(i,J))
C     SNEW(r,lam,J,l) = sum_k WTT(k,r) FOUTU(k,lam,IDO(J,l))
C  Zero entries of S are skipped (at order 2 only the edges from the
C  emitter are non-zero).
      IMPLICIT NONE
      INTEGER NR,NLAM,KM,NA,NL,LIST(NA),J,NUI,NUO,IDIJ(NA),IDO(NA,NA)
      COMPLEX SJ(NR,NLAM,NA),FINU(KM,NLAM,NUI),FOUTU(KM,NLAM,NUO)
      COMPLEX DKJ(KM),WTT(KM,NR),SNEW(NR,NLAM,NA,NA),C
      INTEGER IA,I,L,LAM,R,U,K
      WTT=(0.,0.)
      DO IA=1,NL
        I=LIST(IA)
        IF(I.EQ.J) CYCLE
        U=IDIJ(I)
        DO LAM=1,NLAM
          DO R=1,NR
            C=SJ(R,LAM,I)
            IF(C.EQ.(0.,0.)) CYCLE
            DO K=1,KM
              WTT(K,R)=WTT(K,R)+C*FINU(K,LAM,U)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      DO R=1,NR
        DO K=1,KM
          WTT(K,R)=WTT(K,R)*DKJ(K)
        ENDDO
      ENDDO
      DO IA=1,NL
        L=LIST(IA)
        IF(L.EQ.J) CYCLE
        U=IDO(J,L)
        DO LAM=1,NLAM
          DO R=1,NR
            C=(0.,0.)
            DO K=1,KM
              C=C+WTT(K,R)*FOUTU(K,LAM,U)
            ENDDO
            SNEW(R,LAM,J,L)=C
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_REFDIR(NA,NL,LIST,SX,SY,SZ,SR,THR,PHR,CMAX)
C  Pick a deterministic reference direction (THR,PHR) minimizing
C  max |u . r_hat| across all bonds in the cluster so that no Euler
C  rotation is near 0 or pi for any crystal orientation.
      IMPLICIT NONE
      INTEGER NA,NL,LIST(NA)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA),THR,PHR,CMAX
      INTEGER KC,IA,IB,I,J
      REAL THC,PHC,ZC,UX,UY,UZ,CM,D,BEST
      THR=1.2345
      PHR=0.5678
      CMAX=0.
      IF(NL.LE.1) RETURN
      BEST=2.
      DO KC=1,16
        IF(KC.EQ.1) THEN
          THC=1.2345
          PHC=0.5678
        ELSE
          ZC=1.0-(FLOAT(KC-1)-0.5)/16.0
          THC=ACOS(ZC)
          PHC=MOD(FLOAT(KC-1)*2.3999632,6.2831853)
        ENDIF
        UX=SIN(THC)*COS(PHC)
        UY=SIN(THC)*SIN(PHC)
        UZ=COS(THC)
        CM=0.
        DO IA=1,NL
          I=LIST(IA)
          DO IB=1,NL
            J=LIST(IB)
            IF(I.NE.J.AND.SR(I,J).GT.1.E-6) THEN
              D=ABS((SX(I,J)*UX+SY(I,J)*UY+SZ(I,J)*UZ)/SR(I,J))
              IF(D.GT.CM) CM=D
            ENDIF
          ENDDO
        ENDDO
        IF(CM.LT.BEST) THEN
          BEST=CM
          THR=THC
          PHR=PHC
        ENDIF
      ENDDO
      CMAX=BEST
      RETURN
      END
