!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: hcox_gfed_mod.F90
!
! !DESCRIPTION: Module HCOX\_GFED\_MOD contains routines to calculate
! GFED4 biomass burning emissions in HEMCO.
!
! !INTERFACE:
!
MODULE HCOX_GFED_MOD
!
! !USES:
!
  USE HCO_ERROR_MOD
  USE HCO_DIAGN_MOD
  USE HCOX_TOOLS_MOD
  USE HCOX_GFED_SCALING_MOD, ONLY : CONFIGURE_GFED_CO_RATIOS
  USE HCO_STATE_MOD,  ONLY : HCO_State
  USE HCOX_State_MOD, ONLY : Ext_State

  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC :: HCOX_GFED_Init
  PUBLIC :: HCOX_GFED_Run
  PUBLIC :: HCOX_GFED_Final
!
! !REMARKS:
!  Monthly emissions of DM are read from disk,
!  multiplied by daily and 3hourly fractions (if necessary), and then
!  multiplied by the appropriate emission factors to produce biomass
!  burning emissions.
!
! All species to be used must be listed in the settings section of the HEMCO
! configuration file. For every listed species, individual scale factors as
! well as masks can be defined. For example, to scale FINN CO emissions by a
! factor of 1.05 and restrict them to North America, as well as to scale NO
! emissions by a factor of 1.5:
!
!111     GFED              : on  NO/CO/ALK4/ACET/MEK/ALD2/PRPE/C3H8/CH2O/C2H6/SO2/NH3/BC/OC/GLYC/MGLY/BENZ/TOLU/XYLE/C2H4/C2H2/GLYC/CO2/CH4/HCOOH/DMS/ISOP/LIMO/MOH/EOH/ACTA/GLYX/HAC
!    --> GFED4             :       true
!    --> GFED_daily        :       false
!    --> GFED_3hourly      :       false
!    --> hydrophilic BC    :       0.2
!    --> hydrophilic OC    :       0.5
!    --> Mask_CO           :       NAMASK
!    --> Scaling_CO        :       1.05
!    --> Scaling_NO        :       1.5
!
! Field NAMASK must be defined in section mask of the HEMCO configuration file.
!
! For SOA_SVPOA mechanism:
! * If tracers POG1 and POG2 are specified, emissions are calculated from OC,
!   multiplied by a POG scale factor (Scaling_POG1, Scaling_POG2) that must be
!   specified in the HEMCO configuration file.
! * If tracer NAP is specified, emissions are calculated from CO, multiplied
!   by a NAP scale factor (Scaling_NAP) that must be specified in the HEMCO
!   configuration file.
!
!  References:
!  ============================================================================
!  (1 ) Original GFED3 database from Guido van der Werf
!        http://www.falw.vu/~gwerf/GFED/GFED3/emissions/
!  (2 ) Giglio, L., Randerson, J. T., van der Werf, G. R., Kasibhatla, P. S.,
!       Collatz, G. J., Morton, D. C., and DeFries, R. S.: Assessing
!       variability and long-term trends in burned area by merging multiple
!       satellite fire products, Biogeosciences, 7, 1171-1186,
!       doi:10.5194/bg-7-1171-2010, 2010.
!  (3 ) van der Werf, G. R., Randerson, J. T., Giglio, L., Collatz, G. J.,
!       Mu, M., Kasibhatla, P. S., Morton, D. C., DeFries, R. S., Jin, Y.,
!       and van Leeuwen, T. T.: Global fire emissions and the contribution of
!       deforestation, savanna, forest, agricultural, and peat fires
!       (1997�~@~S2009), Atmos. Chem. Phys., 10, 11707-11735,
!       doi:10.5194/acp-10-11707-2010, 2010.
!
! !REVISION HISTORY:
!  07 Sep 2011 - P. Kasibhatla - Initial version, based on GFED2
!  06 Aug 2026 - M. Harvey - Make SOAP/FSOAP ratios inherit CO scaling
!  06 Aug 2026 - M. Harvey - Add runtime GFED vertical-injection controls
!  21 Jul 2026 - M. Harvey - Gate BrC GFED partitioning on GEOS-Chem setting
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!
! !DEFINED PARAMETERS:
!
  !=================================================================
  ! MODULE PARAMETERS
  !
  ! N_EMFAC : Number of emission factors per species
  ! N_SPEC  : Max. number of species
  !=================================================================
  INTEGER,           PARAMETER :: N_EMFAC = 6
  INTEGER,           PARAMETER :: N_SPEC  = 45
!
! !PRIVATE TYPES:
!
  TYPE :: MyInst
   !=================================================================
   ! HEMCO VARIABLES
   !
   ! ExtNr   : Extension number
   ! DoDay   : TRUE if dialy scale factors are used
   ! Do3Hr   : TRUE if 3-hourly scale factors are used
   !=================================================================
   INTEGER                       :: Instance
   INTEGER                       :: ExtNr
   LOGICAL                       :: DoDay
   LOGICAL                       :: Do3Hr
   LOGICAL                       :: IsGFED4

   !=================================================================
   ! SPECIES VARIABLES
   !
   ! nSpc     : Number of GFED species (specified in config. file)
   ! SpcNames : Names of all used GFED species
   ! HcoIDs   : HEMCO species IDs of all used GFED species
   ! gfedIDs  : Index of used GFED species in scale factor table
   ! SpcScal  : Additional scaling factors assigned to species through
   !            the HEMCO configuration file (e.g. Scaling_CO).
   !=================================================================
   INTEGER                    :: nSpc
   CHARACTER(LEN=31), POINTER :: SpcNames(:) => NULL()
   CHARACTER(LEN=61), POINTER :: SpcScalFldNme(:) => NULL()
   INTEGER,           POINTER :: HcoIDs(:) => NULL()
   INTEGER,           POINTER :: GfedIDs(:) => NULL()
   REAL(sp),          POINTER :: SpcScal(:) => NULL()

   !=================================================================
   ! SCALE FACTORS
   !
   ! GFED_EMFAC:  emission scale factors for each species and
   !              emission factor type. The filename of the emissions
   !              emissions factor table is specified in the HEMCO
   !              configuration file. All scale factors in kg/kgDM.
   ! OCPIfrac   : Fraction of OC that converts into hydrophilic OC.
   !              Can be set in HEMCO configuration file (default=0.5)
   ! BCPIfrac   : Fraction of BC that converts into hydrophilic BC.
   !              Can be set in HEMCO configuration file (default=0.2)
   ! POG1frac   : Fraction of SVOC that is assigned to POG1.
   !              Can be set in HEMCO configuration file (default=0.49)
   !=================================================================
   REAL(hp), POINTER              :: GFED4_EMFAC(:,:) => NULL()
   REAL(hp), POINTER              :: GFED_EMFAC (:,:) => NULL()
   REAL(sp)                       :: OCPIfrac
   REAL(sp)                       :: BCPIfrac
   REAL(sp)                       :: POG1frac
   REAL(sp)                       :: SOAPfrac
   REAL(sp)                       :: FSOAPfrac ! BrC: CO to FSOAP (mch 25/02/26)
   REAL(sp)                       :: DBRCPOAfrac ! BrC: BC to DBRCPOA scale factor (mch 19/03/26)
   REAL(sp)                       :: NPBRCPOAfrac ! BrC: OC to NPBRCPOA (mch 25/02/26)
   REAL(sp)                       :: PBRCPOAfrac ! BrC: persistent fraction of NPBRCPOA
   LOGICAL                        :: UseBrC

   !=================================================================
   ! VERTICAL-INJECTION VARIABLES
   !
   ! VerticalInjectFrac   : fraction emitted above the PBL
   ! VerticalInjectLevels : number of model levels above PBL for it
   !=================================================================
   REAL(hp)                       :: VerticalInjectFrac
   INTEGER                        :: VerticalInjectLevels
   LOGICAL                        :: UseGFASProfile = .FALSE.
   REAL(hp), ALLOCATABLE          :: GFASWeights(:,:,:)
   REAL(hp), POINTER              :: SpcArr3D(:,:,:) => NULL()

   !=================================================================
   ! DATA ARRAY POINTERS
   !
   ! These are the pointers to the 6 input data specified in the
   ! the configuration file
   !=================================================================
   REAL(hp), POINTER           :: GFED_SAVA(:,:) => NULL()
   REAL(hp), POINTER           :: GFED_BORF(:,:) => NULL()
   REAL(hp), POINTER           :: GFED_TEMP(:,:) => NULL()
   REAL(hp), POINTER           :: GFED_DEFO(:,:) => NULL()
   REAL(hp), POINTER           :: GFED_PEAT(:,:) => NULL()
   REAL(hp), POINTER           :: GFED_AGRI(:,:) => NULL()
   REAL(hp), POINTER           :: DAYSCAL (:,:) => NULL()
   REAL(hp), POINTER           :: HRSCAL  (:,:) => NULL()

   TYPE(MyInst), POINTER       :: NextInst => NULL()
  END TYPE MyInst

  ! Pointer to instances
  TYPE(MyInst), POINTER        :: AllInst => NULL()

CONTAINS
!EOC
!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: HCOX_GFED_Run
!
! !DESCRIPTION: Subroutine HcoX\_GFED\_Run is the driver run routine to
! calculate seasalt emissions in HEMCO.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE HCOX_GFED_Run( ExtState, HcoState, RC )
!
! !USES:
!
    USE HCO_Calc_Mod,     ONLY : HCO_EvalFld
    USE HCO_EmisList_Mod, ONLY : HCO_GetPtr
    USE HCO_FluxArr_MOD,  ONLY : HCO_EmisAdd
    USE HCOX_FIRE_INJECTION_MOD, ONLY : HCOX_FireInject_Apply
    USE HCOX_FINN_PROFILE_KERNEL_MOD, ONLY : FINN_Normalize, FINN_Allocate
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER        :: HcoState   ! Output obj
    TYPE(Ext_State), POINTER        :: ExtState  ! Module options
    INTEGER,         INTENT(INOUT)  :: RC         ! Success or failure?
!
! !REVISION HISTORY:
!  07 Sep 2011 - P. Kasibhatla - Initial version, based on GFED2
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    LOGICAL, SAVE       :: FIRST = .TRUE.
    INTEGER             :: N, M, I, J, ProfileStatus
    REAL(hp)            :: ReferenceColumn(HcoState%NZ)
    REAL(hp), POINTER   :: TmpPtr(:,:)
    CHARACTER(LEN=63)   :: MSG
    CHARACTER(LEN=255)  :: LOC

    REAL(hp), TARGET    :: SpcArr(HcoState%NX,HcoState%NY)
    REAL(hp), TARGET    :: TypArr(HcoState%NX,HcoState%NY)

    TYPE(MyInst), POINTER :: Inst

    !=================================================================
    ! HCOX_GFED_Run begins here!
    !=================================================================
    LOC = 'HCOX_GFED_Run (HCOX_GFED_MOD.F90)'

    ! Return if extension disabled
    IF ( ExtState%GFED <= 0 ) RETURN

    ! Enter
    CALL HCO_ENTER( HcoState%Config%Err, LOC, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 0', RC, THISLOC=LOC )
        RETURN
    ENDIF

    ! Get instance
    Inst => NULL()
    CALL InstGet ( ExtState%GFED, Inst, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
       WRITE(MSG,*) 'Cannot find GFED instance Nr. ', ExtState%GFED
       CALL HCO_ERROR(MSG,RC)
       RETURN
    ENDIF

    !-----------------------------------------------------------------
    ! Get pointers to data arrays
    !-----------------------------------------------------------------
    !IF ( FIRST ) THEN

    IF ( Inst%IsGFED4 ) THEN
          CALL HCO_EvalFld ( HcoState, 'GFED_SAVA', Inst%GFED_SAVA, RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 1', RC, THISLOC=LOC )
              RETURN
          ENDIF
          CALL HCO_EvalFld ( HcoState, 'GFED_BORF', Inst%GFED_BORF, RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 2', RC, THISLOC=LOC )
              RETURN
          ENDIF
          CALL HCO_EvalFld ( HcoState, 'GFED_TEMP', Inst%GFED_TEMP, RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 3', RC, THISLOC=LOC )
              RETURN
          ENDIF
          CALL HCO_EvalFld ( HcoState, 'GFED_DEFO', Inst%GFED_DEFO, RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 4', RC, THISLOC=LOC )
              RETURN
          ENDIF
          CALL HCO_EvalFld ( HcoState, 'GFED_PEAT', Inst%GFED_PEAT, RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 5', RC, THISLOC=LOC )
              RETURN
          ENDIF
          CALL HCO_EvalFld ( HcoState, 'GFED_AGRI', Inst%GFED_AGRI, RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 6', RC, THISLOC=LOC )
              RETURN
          ENDIF
       ENDIF

       ! Also point to scale factors if needed
       IF ( Inst%DoDay ) THEN
          CALL HCO_EvalFld ( HcoState, 'GFED_FRAC_DAY', &
                             Inst%DAYSCAL,   RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 7', RC, THISLOC=LOC )
              RETURN
          ENDIF
       ENDIF
       IF ( Inst%Do3Hr ) THEN
          CALL HCO_EvalFld ( HcoState, 'GFED_FRAC_3HOUR', &
                             Inst%HRSCAL,    RC )
          IF ( RC /= HCO_SUCCESS ) THEN
              CALL HCO_ERROR( 'ERROR 8', RC, THISLOC=LOC )
              RETURN
          ENDIF
       ENDIF

       FIRST = .FALSE.
    !ENDIF

    !-----------------------------------------------------------------
    ! Calculate emissions for defined species
    !-----------------------------------------------------------------
    IF ( Inst%UseGFASProfile ) THEN
       IF ( ExtState%GFAS > 0 .OR. ExtState%FINNv25 > 0 ) THEN
          CALL HCO_ERROR( 'GFED auxiliary GFAS profiles require GFED as the only fire extension', RC, THISLOC=LOC )
          RETURN
       ENDIF
       Inst%GFASWeights = 0.0_hp
       CALL HCO_EvalFld( HcoState, 'GFED_GFAS_REFERENCE', Inst%GFASWeights, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
       DO J = 1, HcoState%NY
          DO I = 1, HcoState%NX
             ReferenceColumn = Inst%GFASWeights(I,J,:)
             CALL FINN_Normalize( ReferenceColumn, Inst%GFASWeights(I,J,:), ProfileStatus )
             SELECT CASE ( ProfileStatus )
             CASE ( 0 )
                ! The prepared GFAS column supplies shape only.
             CASE ( 1 )
                ! A valid zero-support column uses the GFED surface allocation.
                Inst%GFASWeights(I,J,1) = 1.0_hp
             CASE DEFAULT
                CALL HCO_ERROR( 'Invalid GFED auxiliary GFAS profile', RC, THISLOC=LOC )
                RETURN
             END SELECT
          ENDDO
       ENDDO
    ENDIF
    DO N = 1, Inst%nSpc

       ! Continue if species not defined
       IF ( Inst%HcoIDs(N)  < 0 ) CYCLE
       IF ( Inst%GfedIDs(N) < 0 ) CYCLE

       ! Skip branch-specific BrC emissions when disabled.  OCPI and OCPO
       ! retain their main-branch GFED partitioning in the SELECT CASE below.
       IF ( .NOT. Inst%UseBrC ) THEN
          SELECT CASE ( Inst%SpcNames(N) )
             CASE ( 'FSOAP', 'DBRCPOA', 'NPBRCPOA', 'PBRCPOA', 'FOCPI', 'FOCPO' )
                CYCLE
          END SELECT
       ENDIF

       ! BrC modes replace residual OC with source-tagged FOC, never add it.
       IF ( Inst%UseBrC ) THEN
          IF ( Inst%SpcNames(N) == 'OCPI' .OR. Inst%SpcNames(N) == 'OCPO' ) CYCLE
          ! Preserve ordinary SOAP only when no FSOAP replacement was requested.
          IF ( Inst%SpcNames(N) == 'SOAP' .AND. Inst%FSOAPfrac > 0.0_sp ) CYCLE
       ENDIF

       ! SpcArr are the total biomass burning emissions for this
       ! species. TypArr are the emissions from a given source type.
       SpcArr   = 0.0_hp
       Inst%SpcArr3D = 0.0_hp
       ! Calculate emissions for all source types
       DO M = 1, N_EMFAC

          ! Point to the emission factor array for each source type
          SELECT CASE ( M )
             CASE( 1 )
                TMPPTR => Inst%GFED_SAVA
             CASE( 2 )
                TMPPTR => Inst%GFED_BORF
             CASE( 3 )
                TMPPTR => Inst%GFED_TEMP
             CASE( 4 )
                TMPPTR => Inst%GFED_DEFO
             CASE( 5 )
                TMPPTR => Inst%GFED_PEAT
             CASE( 6 )
                TMPPTR => Inst%GFED_AGRI
             CASE DEFAULT
                CALL HCO_ERROR ( 'Undefined emission factor', RC )
                RETURN
          END SELECT

          ! Calculate emissions for this type. The emission factors
          ! per type are in kgDM/m2/s, and the GFED_EMFAC scale factors
          ! are in kg/kgDM. This gives us TypArr in kg/m2/s.
          ! Use woodland emission factors for 'deforestation' outside
          ! humid tropical forest.
          ! Deforestation emissions now use the weighted sum of
          ! deforestation and woodland scale factors, based on the value
          ! of the humid tropical forest mask. This makes the calculation
          ! less dependent on model resolution. (ckeller, 4/3/15)
          TypArr = TmpPtr * Inst%GFED_EMFAC(Inst%GfedIDs(N),M)

          ! Eventually add daily / 3-hourly scale factors. These scale
          ! factors are unitless.
          IF ( Inst%DoDay ) THEN
             !IF ( ASSOCIATED(DAYSCAL) ) THEN
                TypArr = TypArr * Inst%DAYSCAL
             !ENDIF
          ENDIF
          IF ( Inst%Do3Hr ) THEN
             !IF ( ASSOCIATED(HRSCAL) ) THEN
                TypArr = TypArr * Inst%HRSCAL
             !ENDIF
          ENDIF

          ! Add to output array
          SpcArr = SpcArr + TypArr

          ! Nullify pointer
          TmpPtr  => NULL()

       ENDDO !M

       ! Apply species specific scale factors
       SpcArr = SpcArr * Inst%SpcScal(N)

       SELECT CASE ( Inst%SpcNames(N) )
          CASE ( 'OCPI', 'FOCPI' )
             SpcArr = SpcArr * Inst%OCPIfrac
             IF ( Inst%UseBrC ) THEN
                SpcArr = SpcArr * (1.0_sp - Inst%NPBRCPOAfrac)
             ENDIF
          CASE ( 'OCPO', 'FOCPO' )
             SpcArr = SpcArr * (1.0_sp - Inst%OCPIfrac)
             IF ( Inst%UseBrC ) THEN
                SpcArr = SpcArr * (1.0_sp - Inst%NPBRCPOAfrac)
             ENDIF
          CASE ( 'BCPI' )
             SpcArr = SpcArr * Inst%BCPIfrac
          CASE ( 'BCPO' )
             SpcArr = SpcArr * (1.0_sp - Inst%BCPIfrac)
          CASE ( 'POG1' )
             SpcArr = SpcArr * Inst%POG1frac
          CASE ( 'POG2' )
             SpcArr = SpcArr * (1.0_sp - Inst%POG1frac)
          CASE ( 'SOAP' )
             SpcArr = SpcArr * Inst%SOAPfrac
          CASE ( 'FSOAP' )                               ! BrC (mch)
             SpcArr = SpcArr * Inst%FSOAPfrac
          CASE ( 'DBRCPOA' )                             ! BrC (mch)
             SpcArr = SpcArr * Inst%DBRCPOAfrac
          CASE ( 'NPBRCPOA')                             ! BrC (mch)
             SpcArr = SpcArr * Inst%NPBRCPOAfrac         &
                             * (1.0_sp - Inst%PBRCPOAfrac)
          CASE ( 'PBRCPOA')                              ! BrC (mch)
             SpcArr = SpcArr * Inst%NPBRCPOAfrac         &
                             * Inst%PBRCPOAfrac
!==============================================================================
! This code is required for partitioning NOx emissions directly to PAN and HNO3.
! We will keep it here as an option for users focusing on North American fires.
! (mps, 5/12/17)
!          ! Put 40% of NOx Biomass emissions into PAN
!          ! and 20% into HNO3 (evf, 9/9/11, 9/15/11)
!          ! Sensitivity study with Hudman 2007 recommendation
!          ! of 80% of NOX as PAN. (evf, 4/25/12)
!          CASE ( 'NO' )
!             SpcArr = SpcArr * 0.40_sp
!          CASE ( 'PAN' )
!             SpcArr = SpcArr * 0.40_sp
!          CASE ( 'HNO3' )
!             SpcArr = SpcArr * 0.20_sp
!==============================================================================
       END SELECT

       ! Check for masking
       CALL HCOX_SCALE( HcoState, SpcArr, TRIM(Inst%SpcScalFldNme(N)), RC )
       IF ( RC /= HCO_SUCCESS ) THEN
           CALL HCO_ERROR( 'ERROR 9', RC, THISLOC=LOC )
           RETURN
       ENDIF

       ! Always supply a 3-D array: HEMCO does not populate 3-D diagnostics
       ! from its 2-D emission interface. The explicit 0/0 control places
       ! the entire column in level 1 without accessing PBL fields.
       IF ( Inst%UseGFASProfile ) THEN
          DO J = 1, HcoState%NY
             DO I = 1, HcoState%NX
                CALL FINN_Allocate( SpcArr(I,J), Inst%GFASWeights(I,J,:), &
                                    Inst%SpcArr3D(I,J,:), ProfileStatus )
                IF ( ProfileStatus /= 0 ) THEN
                   CALL HCO_ERROR( 'Cannot allocate GFED flux to GFAS profile', RC, THISLOC=LOC )
                   RETURN
                ENDIF
             ENDDO
          ENDDO
       ELSE
          CALL HCOX_FireInject_Apply( HcoState, ExtState, SpcArr,           &
                                     Inst%VerticalInjectFrac,               &
                                     Inst%VerticalInjectLevels,             &
                                     Inst%SpcArr3D, 'GFED', RC )
          IF ( RC /= HCO_SUCCESS ) RETURN
       ENDIF

       CALL HCO_EmisAdd( HcoState, Inst%SpcArr3D, Inst%HcoIDs(N),        &
                         RC, ExtNr=Inst%ExtNr )
       IF ( RC /= HCO_SUCCESS ) THEN
          MSG = 'HCO_EmisAdd error: ' // TRIM(HcoState%Spc(Inst%HcoIDs(N))%SpcName)
          CALL HCO_ERROR(MSG, RC )
          RETURN
       ENDIF

    ENDDO !N

    ! Nullify pointers for safety's sake
    TmpPtr  => NULL()
    Inst    => NULL()

    ! Leave w/ success
    CALL HCO_LEAVE( HcoState%Config%Err,RC )

  END SUBROUTINE HCOX_GFED_Run
!EOC
!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: HCOX_GFED_Init
!
! !DESCRIPTION: Subroutine HcoX\_GFED\_Init initializes all
!  extension variables.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE HCOX_GFED_Init ( HcoState, ExtName, ExtState, RC )
!
! !USES:
!
    USE HCO_STATE_MOD,          ONLY : HCO_GetHcoID
    USE HCO_STATE_MOD,          ONLY : HCO_GetExtHcoID
    USE HCO_ExtList_Mod,        ONLY : GetExtNr, GetExtOpt
    USE HCO_ExtList_Mod,        ONLY : GetExtSpcVal
    USE HCOX_FIRE_INJECTION_MOD, ONLY : HCOX_FireInject_Validate
!
! !INPUT/OUTPUT PARAMETERS:
!
    CHARACTER(LEN=*), INTENT(IN   )  :: ExtName     ! Extension name
    TYPE(Ext_State),  POINTER        :: ExtState    ! Options object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State),  POINTER        :: HcoState    ! HEMCO state object
    INTEGER,          INTENT(INOUT)  :: RC          ! Return status
!
! !REVISION HISTORY:
!  07 Sep 2011 - P. Kasibhatla - Initial version, based on GFED2
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    CHARACTER(LEN=255) :: MSG, ScalFile, LOC
    INTEGER            :: ExtNr, tmpNr, AS, IU_FILE, IOS
    INTEGER            :: nSpc, N, M, NDUM, NCHAR
    CHARACTER(LEN=31)  :: tmpName
    CHARACTER(LEN=31)  :: SpcName
    LOGICAL            :: FOUND, Matched
    REAL(sp)           :: ValSp
    TYPE(MyInst), POINTER :: Inst

    CHARACTER(LEN=255), POINTER :: GFED_SPEC_NAME (:) => NULL()
    CHARACTER(LEN=255), TARGET  :: GFED4_SPEC_NAME(N_SPEC)

    CHARACTER(LEN=31), ALLOCATABLE :: SpcNames(:)
    CHARACTER(LEN=61), ALLOCATABLE :: SpcScalFldNme(:)
    INTEGER,           ALLOCATABLE :: HcoIDs(:)
    REAL(sp),          ALLOCATABLE :: SpcScal(:)

   !=================================================================

    !=================================================================
    ! HCOX_GFED_Init begins here!
    !=================================================================
    LOC = 'HCOX_GFED_Init (HCOX_GFED_MOD.F90)'

    ! Extension Nr.
    ExtNr = GetExtNr( HcoState%Config%ExtList, TRIM(ExtName) )
    IF ( ExtNr <= 0 ) RETURN

    ! Enter
    CALL HCO_ENTER( HcoState%Config%Err, LOC, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 10', RC, THISLOC=LOC )
        RETURN
    ENDIF

    ! Create local instance for this simulation
    Inst => NULL()
    CALL InstCreate ( ExtNr, ExtState%GFED, Inst, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
       CALL HCO_ERROR ( 'Cannot create GFED instance', RC )
       RETURN
    ENDIF

    ! Check if this is GFED4
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'GFED4', &
                     OptValBool=Inst%IsGFED4, FOUND=FOUND, RC=RC )
    IF ( .NOT. FOUND ) THEN
       Inst%IsGFED4 = .FALSE.
    ENDIF

    ! Error checks
    IF ( .NOT. Inst%IsGFED4  ) THEN
       MSG = 'GFED is enabled but no GFED version is selected. ' // &
             'Please set GFED4 in HEMCO configuration file.'
       CALL HCO_ERROR(MSG, RC )
       RETURN
    ENDIF

    ! GEOS-Chem injects this option from aerosols%carbon%brown_carbon.
    ! Default to false so standalone HEMCO keeps its pre-BrC behavior.
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'GEOSCHEM_BROWN_CARBON', &
                     OptValBool=Inst%UseBrC, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
       CALL HCO_ERROR( 'ERROR 10b', RC, THISLOC=LOC )
       RETURN
    ENDIF
    IF ( .NOT. FOUND ) Inst%UseBrC = .FALSE.

    ! ----------------------------------------------------------------------
    ! Get settings
    ! The speciation of carbon aerosols into hydrophilic and hydrophobic
    ! fractions can be specified in the configuration file, e.g.:
    ! 100     GFED           : on    NO/CO/OCPI/OCPO/BCPI/BCPO
    !    --> hydrophilic BC  :       0.2
    !    --> hydrophilic OC  :       0.5
    !
    ! Setting these values is optional and default values are applied if
    ! they are not specified. The values only take effect if the
    ! corresponding species (CO, BCPI/BCPO, OCPI/OCPO) are listed as species
    ! to be used.
    ! ----------------------------------------------------------------------

    ! Try to read hydrophilic fractions of BC. Defaults to 0.2.
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'hydrophilic BC', &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 11', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%BCPIfrac = 0.2
    ELSE
       Inst%BCPIfrac = ValSp
    ENDIF

    ! Try to read hydrophilic fractions of OC. Defaults to 0.5.
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'hydrophilic OC', &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 12', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%OCPIfrac = 0.5
    ELSE
       Inst%OCPIfrac = ValSp
    ENDIF

    ! Try to read POG1 fraction of SVOC. Defaults to 0.49.
    CALL GetExtOpt ( HcoState%Config, ExtNr, 'fraction POG1', &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 13', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%POG1frac = 0.49
    ELSE
       Inst%POG1frac = ValSp
    ENDIF

    CALL GetExtOpt( HcoState%Config, ExtNr, 'CO to SOAP', &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 14', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%SOAPfrac = 0.0
    ELSE
       Inst%SOAPfrac = ValSp
    ENDIF


    ! Try to read CO to FSOAP fraction. Defaults to 0.0 (mch)
    CALL GetExtOpt( HcoState%Config, ExtNr, 'CO to FSOAP', &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 14b', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%FSOAPfrac = 0.0
    ELSE
       Inst%FSOAPfrac = ValSp
    ENDIF

    ! Try to read BC to DBRCPOA scaling factor. Defaults to 0.0 (mch)
    ! DBRCPOA emissions = DBRCPOAfrac * BB BC carbon mass
    ! Set to 4.0 in HEMCO config for 4x BC scaling
    CALL GetExtOpt( HcoState%Config, ExtNr, 'BC to DBRCPOA',                &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 14c', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%DBRCPOAfrac = 0.0
    ELSE
       Inst%DBRCPOAfrac = ValSp
    ENDIF

    ! Try to read OC to NPBRCPOA fraction. Defaults to 0.0 (mch)
    CALL GetExtOpt( HcoState%Config, ExtNr, 'OC to NPBRCPOA',                &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 14c', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%NPBRCPOAfrac = 0.0
    ELSE
       Inst%NPBRCPOAfrac = ValSp
    ENDIF

    ! Try to read persistent NPBRCPOA fraction. Defaults to 0.25.
    CALL GetExtOpt( HcoState%Config, ExtNr,                              &
                    'NPBRCPOA persistent fraction',                       &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 14d', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%PBRCPOAfrac = 0.25
    ELSE
       Inst%PBRCPOAfrac = ValSp
    ENDIF


    ! Error check: OCPIfrac, BCPIfrac, and POG1frac must be between 0 and 1
    ! Note: DBRCPOAfrac is a scaling factor (e.g. 4.0), not a fraction,
    ! so only its lower bound is checked.
    IF ( Inst%OCPIfrac < 0.0_sp .OR. Inst%OCPIfrac > 1.0_sp .OR. &
         Inst%BCPIfrac < 0.0_sp .OR. Inst%BCPIfrac > 1.0_sp .OR. &
         Inst%SOAPfrac < 0.0_sp .OR. Inst%SOAPfrac > 1.0_sp .OR. &
         Inst%FSOAPfrac   < 0.0_sp .OR. Inst%FSOAPfrac   > 1.0_sp .OR. &
         Inst%NPBRCPOAfrac < 0.0_sp .OR. Inst%NPBRCPOAfrac > 1.0_sp .OR. &
         Inst%PBRCPOAfrac < 0.0_sp .OR. Inst%PBRCPOAfrac > 1.0_sp .OR. &
         Inst%DBRCPOAfrac < 0.0_sp .OR.                                   &
         Inst%POG1frac < 0.0_sp .OR. Inst%POG1frac > 1.0_sp     ) THEN
       WRITE(MSG,*) 'fractions must be between 0-1: ', &
          Inst%OCPIfrac, Inst%BCPIfrac, Inst%POG1frac, Inst%SOAPfrac,    &
          Inst%FSOAPfrac, Inst%DBRCPOAfrac, Inst%NPBRCPOAfrac,           &
          Inst%PBRCPOAfrac
       CALL HCO_ERROR(MSG, RC )
       RETURN
    ENDIF

    ! Use daily scale factors?
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'GFED_daily', &
                     OptValBool=Inst%DoDay, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 15', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%DoDay = .FALSE.
    ENDIF

    ! Use 3-hourly scale factors?
    CALL GetExtOpt( HcoState%Config, ExtNr, 'GFED_3hourly', &
                     OptValBool=Inst%Do3Hr, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 16', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( .NOT. FOUND ) THEN
       Inst%Do3Hr = .FALSE.
    ENDIF

    ! Optional elevated allocation. A zero fraction preserves surface-only
    ! GFED emissions, represented in 3-D so profile diagnostics remain valid.
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr,                         &
                    'GFED_vertical_injection_fraction',                 &
                    OptValHp=Inst%VerticalInjectFrac, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
       CALL HCO_ERROR( 'ERROR 16a', RC, THISLOC=LOC )
       RETURN
    ENDIF
    IF ( .NOT. FOUND ) Inst%VerticalInjectFrac = 0.0_hp

    CALL GetExtOpt( HcoState%Config, Inst%ExtNr,                         &
                    'GFED_vertical_injection_levels',                   &
                    OptValInt=Inst%VerticalInjectLevels, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) THEN
       CALL HCO_ERROR( 'ERROR 16b', RC, THISLOC=LOC )
       RETURN
    ENDIF
    IF ( .NOT. FOUND ) Inst%VerticalInjectLevels = 0

    CALL HCOX_FireInject_Validate( Inst%VerticalInjectFrac,              &
                                  Inst%VerticalInjectLevels, 'GFED', RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'GFED_GFAS_PROFILE', &
                    OptValBool=Inst%UseGFASProfile, FOUND=FOUND, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. FOUND ) Inst%UseGFASProfile = .FALSE.
    IF ( Inst%UseGFASProfile ) THEN
       IF ( Inst%VerticalInjectFrac > 0.0_hp .OR. Inst%VerticalInjectLevels > 0 ) THEN
          CALL HCO_ERROR( 'GFED_GFAS_PROFILE requires fixed injection controls to be zero', RC )
          RETURN
       ENDIF
       ALLOCATE( Inst%GFASWeights(HcoState%NX,HcoState%NY,HcoState%NZ), STAT=AS )
       IF ( AS /= 0 ) THEN
          CALL HCO_ERROR( 'Cannot allocate GFED auxiliary GFAS weights', RC )
          RETURN
       ENDIF
       IF ( HcoState%amIRoot ) THEN
          CALL HCO_MSG( 'GFED auxiliary GFAS profile enabled; empty columns use surface emissions', &
                        LUN=HcoState%Config%hcoLogLUN )
       ENDIF
    ENDIF

    ALLOCATE( Inst%SpcArr3D(HcoState%NX,HcoState%NY,HcoState%NZ), STAT=AS )
    IF ( AS /= 0 ) THEN
       CALL HCO_ERROR( 'Cannot allocate GFED vertical emission array', RC )
       RETURN
    ENDIF
    Inst%SpcArr3D = 0.0_hp

    !-----------------------------------------------------------------------
    ! Initialize GFED scale factors
    !-----------------------------------------------------------------------

    ! Allocate scale factors table
    ALLOCATE ( Inst%GFED4_EMFAC ( N_SPEC, N_EMFAC ), STAT=AS )
    IF ( AS/=0 ) THEN
       CALL HCO_ERROR( 'Cannot allocate GFED_EMFAC', RC )
       RETURN
    ENDIF
    Inst%GFED4_EMFAC = 0.0_hp

    ALLOCATE( Inst%GFED_SAVA(HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%GFED_BORF(HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%GFED_TEMP(HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%GFED_DEFO(HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%GFED_PEAT(HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%GFED_AGRI(HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%DAYSCAL (HcoState%NX,HcoState%NY) )
    ALLOCATE( Inst%HRSCAL  (HcoState%NX,HcoState%NY) )

    ! Now get definitions for GFED_EMFAC and GFED_SPEC_NAME from an include
    ! file.  This avoids ASCII file reads in the ESMF environment.  To update
    ! the emission factors, one just needs to modify the include file.
    ! This can be done with the script HEMCO/Extensions/Preprocess/gfed.pl,
    ! (bmy, 8/14/14)
#include "hcox_gfed_include_gfed4.H"

    ! Set working pointers
    IF ( Inst%IsGFED4 ) THEN
       Inst%GFED_EMFAC => Inst%GFED4_EMFAC
       GFED_SPEC_NAME  => GFED4_SPEC_NAME
    ENDIF

    !-----------------------------------------------------------------------
    ! Match specified species with GFED species
    ! The species to be used are specified in the HEMCO configuration file.
    ! Match these species with the ones found in the scale factors table.
    !-----------------------------------------------------------------------

    ! Prompt to log file
    IF ( HcoState%amIRoot ) THEN

       ! Write the name of the extension regardless of the verbose setting
       msg = 'Using HEMCO extension: GFED (biomass burning)'
       CALL HCO_Msg( msg, sep1='-', LUN=HcoState%Config%hcoLogLUN ) ! with separator

       ! Write all other messages as debug printout only
       WRITE(MSG,*) '   - Use GFED-4              : ', Inst%IsGFED4
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Use daily scale factors : ', Inst%DoDay
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Use hourly scale factors: ', Inst%Do3Hr
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Vertical injection frac  : ', Inst%VerticalInjectFrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Vertical injection levels: ', Inst%VerticalInjectLevels
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Hydrophilic OC fraction : ', Inst%OCPIfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Hydrophilic BC fraction : ', Inst%BCPIfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - POG1 fraction           : ', Inst%POG1frac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - SOAP fraction           : ', Inst%SOAPfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - FSOAP fraction          : ', Inst%FSOAPfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - DBRCPOA BC scale factor : ', Inst%DBRCPOAfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - NPBRCPOA fraction        : ', Inst%NPBRCPOAfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - PBRCPOA persistent frac  : ', Inst%PBRCPOAfrac
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
       WRITE(MSG,*) '   - Brown carbon enabled     : ', Inst%UseBrC
       CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )

    ENDIF


    ! Get HEMCO species IDs of all species specified in configuration file
    CALL HCO_GetExtHcoID( HcoState, Inst%ExtNr, HcoIDs, SpcNames, Inst%nSpc, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 17', RC, THISLOC=LOC )
        RETURN
    ENDIF
    IF ( Inst%nSpc == 0 ) THEN
       MSG = 'No GFED species specified'
       CALL HCO_ERROR(MSG, RC )
       RETURN
    ENDIF
    ALLOCATE(Inst%HcoIDs(Inst%nSpc),Inst%SpcNames(Inst%nSpc))
    Inst%HcoIDs   = HcoIDs
    Inst%SpcNames = SpcNames
    DEALLOCATE(HcoIDs,SpcNames)

    IF ( Inst%UseBrC ) THEN
       IF ( .NOT. ANY(Inst%SpcNames == 'FOCPI' .AND. Inst%HcoIDs > 0) .OR. &
            .NOT. ANY(Inst%SpcNames == 'FOCPO' .AND. Inst%HcoIDs > 0) ) THEN
          CALL HCO_ERROR( 'GFED BrC routing requires FOCPI/FOCPO extension species', RC )
          RETURN
       ENDIF
       IF ( Inst%FSOAPfrac > 0.0_sp ) THEN
          IF ( .NOT. ANY(Inst%SpcNames == 'FSOAP' .AND. Inst%HcoIDs > 0) ) THEN
             CALL HCO_ERROR( 'GFED SOAP replacement requires active FSOAP extension species', RC )
             RETURN
          ENDIF
       ENDIF
    ENDIF


    ! Get species scale factors
    CALL GetExtSpcVal( HcoState%Config, Inst%ExtNr, Inst%nSpc, &
                       Inst%SpcNames, 'Scaling', 1.0_sp, SpcScal, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 18', RC, THISLOC=LOC )
        RETURN
    ENDIF

    ! Get species mask fields
    CALL GetExtSpcVal( HcoState%Config, Inst%ExtNr, Inst%nSpc, &
                       Inst%SpcNames, 'ScaleField', HCOX_NOSCALE, SpcScalFldNme, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
        CALL HCO_ERROR( 'ERROR 19', RC, THISLOC=LOC )
        RETURN
    ENDIF

    ! Pass to instance
    nSpc = Inst%nSpc
    ALLOCATE(Inst%SpcScal(nSpc),Inst%SpcScalFldNme(nSpc))
    Inst%SpcScal       = SpcScal
    Inst%SpcScalFldNme = SpcScalFldNme
    DEALLOCATE(SpcScal,SpcScalFldNme)

    ! Residual fire tags replace OC, so inherit its inventory scaling and mask.
    ! Reject independent conflicting tag options instead of silently changing mass.
    IF ( Inst%UseBrC ) THEN
       DO N = 1, Inst%nSpc
          IF ( Inst%SpcNames(N) /= 'FOCPI' .AND. Inst%SpcNames(N) /= 'FOCPO' ) CYCLE
          tmpName = Inst%SpcNames(N)(2:)
          Matched = .FALSE.
          DO M = 1, Inst%nSpc
             IF ( Inst%SpcNames(M) /= tmpName ) CYCLE
             Matched = .TRUE.
             IF ( ( Inst%SpcScal(N) /= 1.0_sp .AND. &
                    Inst%SpcScal(N) /= Inst%SpcScal(M) ) .OR. &
                  ( Inst%SpcScalFldNme(N) /= HCOX_NOSCALE .AND. &
                    Inst%SpcScalFldNme(N) /= Inst%SpcScalFldNme(M) ) ) THEN
                CALL HCO_ERROR( 'GFED FOC scaling must inherit corresponding OC options', RC )
                RETURN
             ENDIF
             Inst%SpcScal(N) = Inst%SpcScal(M)
             Inst%SpcScalFldNme(N) = Inst%SpcScalFldNme(M)
          ENDDO
          IF ( .NOT. Matched ) THEN
             CALL HCO_ERROR( 'GFED FOC routing requires corresponding legacy OC extension species', RC )
             RETURN
          ENDIF
       ENDDO
    ENDIF

    ! SOAP and FSOAP are specified as final emitted ratios to GFED CO.
    ! Inherit CO scaling once, before any source-species remapping, so NAP and
    ! species-list ordering cannot modify either ratio.
    CALL CONFIGURE_GFED_CO_RATIOS( Inst%SpcNames, Inst%SOAPfrac,            &
                                   Inst%FSOAPfrac, Inst%SpcScal,            &
                                   Inst%SpcScalFldNme, HCOX_NOSCALE, MSG )
    IF ( LEN_TRIM(MSG) > 0 ) THEN
       CALL HCO_ERROR( TRIM(MSG), RC )
       RETURN
    ENDIF

    ! Error trap: in previous versions, CO, POA and NAP scale factor were given as
    ! 'CO scale factor', etc. Make sure those attributes do not exist any more!
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'CO scale factor', &
                     OptValSp=ValSp, FOUND=FOUND, RC=RC )
    IF ( .NOT. FOUND ) THEN
       CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'POA scale factor', &
                        OptValSp=ValSp, FOUND=FOUND, RC=RC )
    ENDIF
    IF ( .NOT. FOUND ) THEN
       CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'NAP scale factor', &
                        OptValSp=ValSp, FOUND=FOUND, RC=RC )
    ENDIF
    IF ( FOUND ) THEN
       MSG = 'Found old definition of CO, POA and/or NAP scale factor! '  // &
             'This version of HEMCO expects species scale factors to be ' // &
             'set as `Scaling_XX` instead of `XX scale factor`. '         // &
             'Please update the GFED settings section accordingly.'
       CALL HCO_ERROR(MSG, RC )
       RETURN
    ENDIF

    ! GFEDIDS are the matching indeces of the HEMCO species in GFED_EMFAC.
    ALLOCATE ( Inst%GfedIDs(Inst%nSpc), STAT=AS )
    IF ( AS/=0 ) THEN
       CALL HCO_ERROR( 'Cannot allocate GfedIDs', RC )
       RETURN
    ENDIF
    Inst%GfedIDs = -1

    ! Find matching GFED index for each specified species
    DO N = 1, Inst%nSpc
       IF ( Inst%HcoIDs(N) < 0 ) CYCLE

       ! SpcName is the GFED species name to be searched. Adjust
       ! if necessary.
       SpcName = Inst%SpcNames(N)
       NCHAR   = LEN(SpcName)
       IF ( NCHAR > 3 ) THEN
          IF ( SpcName(1:3) == 'CO2' ) THEN
             SpcName = 'CO2'
          ELSEIF ( SpcName(1:3) == 'CH4' ) THEN
             SpcName = 'CH4'
          ELSEIF ( SpcName(1:3) == 'CO_' ) THEN
             SpcName = 'CO'
          ELSEIF ( SpcName(1:2) == 'BC' .or. SpcName(1:4) == 'bc_a' ) THEN
             SpcName = 'BC'
          ELSEIF ( SpcName(1:2) == 'OC' .or. SpcName(1:5) == 'pom_a' ) THEN
             SpcName = 'OC'
          ! CAM-chem species conversion to HEMCO (GEOS-Chem) species list, hplin, 5/17/21
          ELSEIF ( SpcName(1:6) == 'BIGALK' ) THEN
             SpcName = 'ALK4'
          ELSEIF ( SpcName(1:8) == 'CH3COCH3' ) THEN
             SpcName = 'ACET'
          ELSEIF ( SpcName(1:6) == 'CH3CHO' ) THEN
             SpcName = 'ALD2'
          ELSEIF ( SpcName(1:4) == 'C3H6' ) THEN
             SpcName = 'PRPE'
          ELSEIF ( SpcName(1:5) == 'MTERP' ) THEN
             SpcName = 'MTPA'
          ELSEIF ( SpcName(1:7) == 'BENZENE' ) THEN
             SpcName = 'BENZ'
          ELSEIF ( SpcName(1:7) == 'TOLUENE' ) THEN
             SpcName = 'TOLU'
          ELSEIF ( SpcName(1:7) == 'XYLENES' ) THEN
             SpcName = 'XYLE'
          ELSEIF ( SpcName(1:6) == 'C2H5OH' ) THEN
             SpcName = 'EOH'
          ELSEIF ( SpcName(1:5) == 'CH3OH' ) THEN
             SpcName = 'MOH'
          ENDIF
       ENDIF
       IF ( TRIM(SpcName) == 'FOCPI' ) SpcName = 'OC'
       IF ( TRIM(SpcName) == 'FOCPO' ) SpcName = 'OC'
       IF ( TRIM(SpcName) == 'POG1' ) SpcName = 'OC'
       IF ( TRIM(SpcName) == 'POG2' ) SpcName = 'OC'
       IF ( TRIM(SpcName) == 'NAP'  ) SpcName = 'CO'
       IF ( TRIM(SpcName) == 'SOAP' ) SpcName = 'CO'
       IF ( TRIM(SpcName) == 'FSOAP'   ) SpcName = 'CO'   ! BrC (mch)
       IF ( TRIM(SpcName) == 'DBRCPOA' ) SpcName = 'BC'   ! BrC: scale from BC (mch)
       IF ( TRIM(SpcName) == 'NPBRCPOA' ) SpcName = 'OC'   ! BrC (mch)
       IF ( TRIM(SpcName) == 'PBRCPOA'  ) SpcName = 'OC'   ! BrC (mch)

!==============================================================================
! This code is required for partitioning NOx emissions directly to PAN and HNO3.
! We will keep it here as an option for users focusing on North American fires.
! (mps, 5/12/17)
!       IF ( TRIM(SpcName) == 'PAN'  ) SpcName = 'NO'
!       IF ( TRIM(SpcName) == 'HNO3' ) SpcName = 'NO'
!==============================================================================

       ! Search for matching GFED species by name
       Matched = .FALSE.
       DO M = 1, N_SPEC

          IF ( TRIM(SpcName) == TRIM(GFED_SPEC_NAME(M)) ) THEN
             Inst%GfedIDs(N) = M
             Matched    = .TRUE.

             ! Verbose
             IF ( HcoState%amIRoot ) THEN
                MSG = '   - Emit GFED species ' // TRIM(GFED_SPEC_NAME(M)) // &
                      '     as model species ' // TRIM(Inst%SpcNames(N))
                CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
                WRITE(MSG,*) '     --> Will use scale factor: ', Inst%SpcScal(N)
                CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
                WRITE(MSG,*) '     --> Will use scale field : ', TRIM(Inst%SpcScalFldNme(N))
                CALL HCO_MSG(MSG, LUN=HcoState%Config%hcoLogLUN )
             ENDIF
             EXIT ! go to next species
          ENDIF
       ENDDO
       IF ( .NOT. Matched ) THEN
          MSG = 'Species '// TRIM(SpcName) //' not found in GFED'
          CALL HCO_ERROR(MSG, RC )
          RETURN
       ENDIF
    ENDDO !N

    !=======================================================================
    ! Activate this module and the fields of ExtState that it uses
    !=======================================================================

    IF ( Inst%VerticalInjectFrac > 0.0_hp ) THEN
       ExtState%FRAC_OF_PBL%DoUse = .TRUE.
    ENDIF

    ! Enable module
    !ExtState%GFED = .TRUE.

    ! Cleanup
    GFED_SPEC_NAME => NULL()
    Inst           => NULL()

    ! Return w/ success
    CALL HCO_LEAVE( HcoState%Config%Err,RC )

  END SUBROUTINE HCOX_GFED_Init
!EOC
!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: HCOX_GFED_Final
!
! !DESCRIPTION: Subroutine HcoX\_GFED\_Final deallocates
!  all module arrays.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE HCOX_GFED_Final ( ExtState )
!
! !INPUT PARAMETERS:
!
    TYPE(Ext_State),  POINTER       :: ExtState   ! Module options
!
! !REVISION HISTORY:
!  07 Sep 2011 - P. Kasibhatla - Initial version, based on GFED2
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
    !=================================================================
    ! HCOX_GFED_Final begins here!
    !=================================================================

    CALL InstRemove ( ExtState%GFED )

  END SUBROUTINE HCOX_GFED_Final
!EOC
!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: InstGet
!
! !DESCRIPTION: Subroutine InstGet returns a poiner to the desired instance.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE InstGet ( Instance, Inst, RC, PrevInst )
!
! !INPUT PARAMETERS:
!
    INTEGER                             :: Instance
    TYPE(MyInst),     POINTER           :: Inst
    INTEGER                             :: RC
    TYPE(MyInst),     POINTER, OPTIONAL :: PrevInst
!
! !REVISION HISTORY:
!  18 Feb 2016 - C. Keller   - Initial version
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst),     POINTER    :: PrvInst

    !=================================================================
    ! InstGet begins here!
    !=================================================================

    ! Get instance. Also archive previous instance.
    PrvInst => NULL()
    Inst    => AllInst
    DO WHILE ( ASSOCIATED(Inst) )
       IF ( Inst%Instance == Instance ) EXIT
       PrvInst => Inst
       Inst    => Inst%NextInst
    END DO
    IF ( .NOT. ASSOCIATED( Inst ) ) THEN
       RC = HCO_FAIL
       RETURN
    ENDIF

    ! Pass output arguments
    IF ( PRESENT(PrevInst) ) PrevInst => PrvInst

    ! Cleanup & Return
    PrvInst => NULL()
    RC = HCO_SUCCESS

  END SUBROUTINE InstGet
!EOC
!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: InstCreate
!
! !DESCRIPTION: Subroutine InstCreate creates a new instance.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE InstCreate ( ExtNr, Instance, Inst, RC )
!
! !INPUT PARAMETERS:
!
    INTEGER,       INTENT(IN)       :: ExtNr
!
! !OUTPUT PARAMETERS:
!
    INTEGER,       INTENT(  OUT)    :: Instance
    TYPE(MyInst),  POINTER          :: Inst
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER,       INTENT(INOUT)    :: RC
!
! !REVISION HISTORY:
!  18 Feb 2016 - C. Keller   - Initial version
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst), POINTER          :: TmpInst
    INTEGER                        :: nnInst

    !=================================================================
    ! InstCreate begins here!
    !=================================================================

    ! ----------------------------------------------------------------
    ! Generic instance initialization
    ! ----------------------------------------------------------------

    ! Initialize
    Inst => NULL()

    ! Get number of already existing instances
    TmpInst => AllInst
    nnInst = 0
    DO WHILE ( ASSOCIATED(TmpInst) )
       nnInst  =  nnInst + 1
       TmpInst => TmpInst%NextInst
    END DO

    ! Create new instance
    ALLOCATE(Inst)
    Inst%Instance = nnInst + 1
    Inst%ExtNr    = ExtNr

    ! Attach to instance list
    Inst%NextInst => AllInst
    AllInst       => Inst

    ! Update output instance
    Instance = Inst%Instance

    ! ----------------------------------------------------------------
    ! Type specific initialization statements follow below
    ! ----------------------------------------------------------------

    ! Return w/ success
    RC = HCO_SUCCESS

  END SUBROUTINE InstCreate
!EOC
!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!BOP
!
! !IROUTINE: InstRemove
!
! !DESCRIPTION: Subroutine InstRemove creates a new instance.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE InstRemove ( Instance )
!
! !INPUT PARAMETERS:
!
    INTEGER                         :: Instance
!
! !REVISION HISTORY:
!  18 Feb 2016 - C. Keller   - Initial version
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER                     :: RC
    TYPE(MyInst), POINTER       :: PrevInst
    TYPE(MyInst), POINTER       :: Inst

    !=================================================================
    ! InstRemove begins here!
    !=================================================================

    ! Init
    PrevInst => NULL()
    Inst     => NULL()

    !=================================================================
    ! Finalize all instances
    !=================================================================

    ! Get instance. Also archive previous instance.
    CALL InstGet ( Instance, Inst, RC, PrevInst=PrevInst )

    ! Instance-specific deallocation
    IF ( ASSOCIATED( Inst ) ) THEN

       !---------------------------------------------------------------------
       ! Deallocate fields of Inst before popping Inst off the list
       ! in order to avoid memory leaks (Bob Yantosca, 17 Aug 2020)
       !---------------------------------------------------------------------
       IF ( ASSOCIATED( Inst%GFED_SAVA ) ) THEN
          DEALLOCATE( Inst%GFED_SAVA )
       ENDIF
       Inst%GFED_SAVA => NULL()

       IF ( ASSOCIATED( Inst%GFED_BORF ) ) THEN
          DEALLOCATE( Inst%GFED_BORF )
       ENDIF
       Inst%GFED_BORF => NULL()

       IF ( ASSOCIATED( Inst%GFED_TEMP ) ) THEN
          DEALLOCATE( Inst%GFED_TEMP )
       ENDIF
       Inst%GFED_TEMP => NULL()

       IF ( ASSOCIATED( Inst%GFED_DEFO ) ) THEN
          DEALLOCATE( Inst%GFED_DEFO )
       ENDIF
       Inst%GFED_DEFO => NULL()

       IF ( ASSOCIATED( Inst%GFED_PEAT ) ) THEN
          DEALLOCATE( Inst%GFED_PEAT )
       ENDIF
       Inst%GFED_PEAT => NULL()

       IF ( ASSOCIATED( Inst%GFED_AGRI ) ) THEN
          DEALLOCATE( Inst%GFED_AGRI )
       ENDIF
       Inst%GFED_AGRI => NULL()

       IF ( ASSOCIATED( Inst%DAYSCAL ) ) THEN
          DEALLOCATE( Inst%DAYSCAL )
       ENDIF
       Inst%DAYSCAL => NULL()

       IF ( ASSOCIATED( Inst%HRSCAL ) ) THEN
          DEALLOCATE( Inst%HRSCAL )
       ENDIF
       Inst%HRSCAL => NULL()

       IF ( ASSOCIATED( Inst%SpcArr3D ) ) THEN
          DEALLOCATE( Inst%SpcArr3D )
       ENDIF
       Inst%SpcArr3D => NULL()

       IF ( ASSOCIATED( Inst%GFED4_EMFAC ) ) THEN
          DEALLOCATE( Inst%GFED4_EMFAC )
       ENDIF
       Inst%GFED4_EMFAC => NULL()
       Inst%GFED_EMFAC  => NULL()   ! Points to GFED4_EMFAC

       IF ( ASSOCIATED( Inst%GfedIDs ) ) THEN
          DEALLOCATE( Inst%GfedIDs )
       ENDIF
       Inst%GfedIDs => NULL()

       IF ( ASSOCIATED( Inst%HcoIDs ) ) THEN
          DEALLOCATE( Inst%HcoIDs )
       ENDIF
       Inst%HcoIDs => NULL()

       IF ( ASSOCIATED( Inst%SpcNames ) ) THEN
          DEALLOCATE( Inst%SpcNames )
       ENDIF
       Inst%SpcNames => NULL()

       IF ( ASSOCIATED( Inst%SpcScal ) ) THEN
          DEALLOCATE( Inst%SpcScal )
       ENDIF
       Inst%SpcScal => NULL()

       IF ( ASSOCIATED( Inst%SpcScalFldNme ) ) THEN
          DEALLOCATE( Inst%SpcScalFldNme )
       ENDIF
       Inst%SpcScalFldNme => NULL()

       !---------------------------------------------------------------------
       ! Pop off instance from list
       !---------------------------------------------------------------------
       IF ( ASSOCIATED( PrevInst ) ) THEN
           PrevInst%NextInst => Inst%NextInst
       ELSE
          AllInst => Inst%NextInst
       ENDIF
       DEALLOCATE( Inst )
    ENDIF

    ! Free pointers before exiting
    PrevInst => NULL()
    Inst     => NULL()

  END SUBROUTINE InstRemove
!EOC
END MODULE HCOX_GFED_MOD
