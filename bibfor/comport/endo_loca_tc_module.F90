! --------------------------------------------------------------------
! Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
! This file is part of code_aster.
!
! code_aster is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! code_aster is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
! --------------------------------------------------------------------

module endo_loca_tc_module

    use scalar_newton_module, only: &
        newton_state, &
        utnewt

    use tenseur_dime_module, only: &
        kron, proten, identity, voigt

    use eigmax_reg_module, only: &
        EIGMAX_REG

    use endo_rigi_unil_module, only: &
        UNILATERAL, &
        UNIL_MAT => MATERIAL, &
        InitUnilateral => Init, &
        ComputeStress, &
        ComputeStress_eig, &
        ComputeStiffness, &
        ComputeEnergy

    implicit none
    private
    public:: ENDO_LOCA_TC

#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/rcvalb.h"
#include "asterfort/utmess.h"
#include "asterc/r8gaem.h"
#include "asterc/r8pi.h"
#include "asterc/r8prem.h"
#include "asterc/r8vide.h"

! --------------------------------------------------------------------------------------------------

    ! Variables internes
    integer(kind=8), parameter:: ENDO = 1
    integer(kind=8), parameter:: ENDOTRAC = 2
    integer(kind=8), parameter:: HISTTRAC = 3
    integer(kind=8), parameter:: ENERTRAC = 4
    integer(kind=8), parameter:: ENDOCOMP = 5
    integer(kind=8), parameter:: HISTCOMP = 6
    integer(kind=8), parameter:: ENERCOMP = 7
    integer(kind=8), parameter:: SIGMVISC = 8
    integer(kind=8), parameter:: ENDOTOT = 9
    integer(kind=8), parameter:: SIV_CMP = 10
    integer(kind=8), parameter:: VISCELAS = 16
    integer(kind=8), parameter:: VISCDISS = 17

    ! Damage states
    integer(kind=8), parameter:: ELASTIC = 0
    integer(kind=8), parameter:: DAMAGED = 1
    integer(kind=8), parameter:: SATURATED = 2

    ! Material parameters
    type MATERIAL
        real(kind=8)   :: lambda
        real(kind=8)   :: deuxmu
        real(kind=8)   :: omega_bar
        real(kind=8)   :: m0
        real(kind=8)   :: d1
        real(kind=8)   :: r
        real(kind=8)   :: c1
        real(kind=8)   :: cr
        real(kind=8)   :: ft
        real(kind=8)   :: sig0
        real(kind=8)   :: fc
        real(kind=8)   :: xi_0
        real(kind=8)   :: beta
        real(kind=8)   :: crit_p
        real(kind=8)   :: coef_v
        real(kind=8)   :: tau_ve = 0.d0
        real(kind=8)   :: k_ve = 0.d0
        type(UNIL_MAT) :: unil
    end type MATERIAL

    ! Required precision and impact on the different quantities
    type PRECISION
        real(kind=8):: cvuser
        real(kind=8):: cvsig
        real(kind=8):: cveps
        real(kind=8):: cvdam
    end type PRECISION

    type CORR_POISSON
        real(kind=8):: chi1
        real(kind=8):: dtreps_chi1
    end type CORR_POISSON

    ! Shared attibutes through the global variable self
    type ENDO_LOCA_TC
        aster_logical     :: elas, rigi, vari, pilo, pred, visc
        aster_logical     :: corr_poisson = ASTER_TRUE
        aster_logical     :: visc_elas = ASTER_FALSE
        integer(kind=8)   :: ndimsi, itemax
        real(kind=8)      :: deltat
        type(PRECISION)   :: prec
        type(MATERIAL)    :: mat
        type(UNILATERAL)  :: unil
        type(EIGMAX_REG)  :: critTens, critComp
        type(CORR_POISSON):: critPoisson

    contains
        procedure, pass, public:: Init
        procedure, pass, public:: Integrate
        procedure, pass, public:: Modify_Poisson
        procedure, pass, private:: ViscoElasticity
    end type ENDO_LOCA_TC

    ! Post-treatment results
    type POST_TREATMENT
        real(kind=8)  :: tens_stf
        real(kind=8)  :: comp_stf
        real(kind=8)  :: wpos
        real(kind=8)  :: wneg
        real(kind=8)  :: deq
        real(kind=8)  :: sigmvisc
    end type POST_TREATMENT

contains

! ==================================================================================================
!  OBJECT CREATION AND INITIALISATION
! ==================================================================================================

    subroutine Init(self, ndimsi, option, fami, kpg, ksp, imate, deltat, itemax, precvg)

        implicit none
        integer(kind=8), intent(in)             :: kpg, ksp, imate, itemax, ndimsi
        real(kind=8), intent(in)                :: deltat, precvg
        character(len=16), intent(in)           :: option
        character(len=*), intent(in)            :: fami
        class(ENDO_LOCA_TC), intent(out)    :: self
! --------------------------------------------------------------------------------------------------
! ndimsi    symmetric tensor dimension (2*ndim)
! option    computation option
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! deltat    time increment
! itemax    max number of iterations for the solver
! precvg    required accuracy (with respect to stress level))
! --------------------------------------------------------------------------------------------------

        self%rigi = option .eq. 'RIGI_MECA_TANG' .or. option .eq. 'RIGI_MECA_ELAS' &
                    .or. option .eq. 'FULL_MECA' .or. option .eq. 'FULL_MECA_ELAS'
        self%vari = option .eq. 'FULL_MECA_ELAS' .or. option .eq. 'FULL_MECA' &
                    .or. option .eq. 'RAPH_MECA'
        self%pilo = option .eq. 'PILO_PRED_ELAS'
        self%elas = option .eq. 'RIGI_MECA_ELAS' .or. option .eq. 'FULL_MECA_ELAS'
        self%pred = .not. (self%vari .or. self%pilo)

        ASSERT(merge(1, 0, self%pred)+merge(1, 0, self%vari)+merge(1, 0, self%pilo) .eq. 1)
        ASSERT(.not. self%pred .or. self%rigi)

        self%ndimsi = ndimsi
        self%deltat = deltat
        self%itemax = itemax
        self%mat = GetMaterial(self, fami, kpg, ksp, imate, precvg)

        ! Expected accuracy for the stress, the strain and the damage
        self%prec%cvuser = precvg
        self%prec%cvsig = self%mat%ft*precvg
        self%prec%cveps = self%prec%cvsig/(self%mat%unil%lambda+self%mat%unil%deuxmu)
        self%prec%cvdam = precvg

    end subroutine Init

    ! Permet de modifier le coefficient de Poisson dans une classe qui hérite de ENDO_LOCA_TC
    subroutine Modify_Poisson(self, nu)
        class(ENDO_LOCA_TC), intent(in):: self
        real(kind=8), intent(inout):: nu
    end subroutine

! ==================================================================================================
!  INTEGRATION OF ENDO_LOCA_TC (MAIN ROUTINE)
! ==================================================================================================

    function Integrate(self, eps, deps, vim, sig, vip, dsde) result(codret)

        implicit none

        class(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)    :: eps(:), deps(:), vim(:)
        real(kind=8), intent(out)    :: sig(:), vip(:), dsde(:, :)
        integer(kind=8):: codret
! ----------------------------------------------------------------------
! eps   current strain
! deps  strain increment (for viscoelasticity)
! vim   internal variables at the beginning of the time step
! sig   stress at the end of the time step
! vip   internal variables at the end of the time step
! dsde  tangent matrix (ndimsi,ndimsi)
! --------------------------------------------------------------------------------------------------
        real(kind=8)        :: am, cmaxm, a, cmax
        real(kind=8):: sivm(self%ndimsi), sivp(self%ndimsi), enerElas, incrEnerDiss, enerDiss_m
        type(POST_TREATMENT):: post
! --------------------------------------------------------------------------------------------------

! Initialisation
        codret = 0

! unpack internal variables
        am = vim(HISTTRAC)
        cmaxm = vim(HISTCOMP)

! Strain split tension/compression and strain measures in tension and compression
        call ComputeStrainQuantities(self, eps)

! damage behaviour integration
        codret = ComputeLaw(self, am, cmaxm, a, cmax, sig, dsde)
        if (codret .ne. 0) goto 999

! Post-treatments
        if (self%vari) then
            codret = PostTreatment(self, a, cmax, post)
            if (codret .ne. 0) goto 999
        end if

! pack internal variables
        if (self%vari) then
            vip(ENDO) = merge(post%deq, vim(1), post%deq .ne. r8vide())
            vip(ENDOTRAC) = min(1.d0, max(0.d0, 1.d0-post%tens_stf))
            vip(HISTTRAC) = a
            vip(ENERTRAC) = post%wpos
            vip(ENDOCOMP) = min(1.d0, max(0.d0, 1.d0-post%comp_stf))
            vip(HISTCOMP) = cmax
            vip(ENERCOMP) = post%wneg
            vip(SIGMVISC) = post%sigmvisc
            vip(ENDOTOT) = min(1.d0, max(0.d0, 1.d0-post%tens_stf*post%comp_stf))
        end if

!       Viscoelastic regularisation
        if (self%visc_elas) then
            sivm = vim(SIV_CMP:SIV_CMP+self%ndimsi-1)*voigt(self%ndimsi)
            enerDiss_m = vim(VISCDISS)

            call self%ViscoElasticity(deps, sivm, sig, dsde, sivp, enerElas, incrEnerDiss)

            if (self%vari) then
                vip(SIV_CMP:SIV_CMP+5) = 0
                vip(SIV_CMP:SIV_CMP+self%ndimsi-1) = sivp/voigt(self%ndimsi)
                vip(VISCELAS) = enerElas
                vip(VISCDISS) = enerDiss_m+incrEnerDiss
            end if
        end if

999     continue
    end function Integrate

! ==================================================================================================
!  MATERIAL CHARACTERISTICS
! ==================================================================================================

    function GetMaterial(self, fami, kpg, ksp, imate, precvg) result(mat)

        implicit none

        class(ENDO_LOCA_TC), intent(inout):: self
        integer(kind=8), intent(in)                   :: kpg, ksp, imate
        character(len=*), intent(in)          :: fami
        real(kind=8), intent(in)              :: precvg
        type(MATERIAL)                       :: mat
! --------------------------------------------------------------------------------------------------
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! precvg    required precision
! --------------------------------------------------------------------------------------------------
        integer(kind=8), parameter:: nbel = 2, nben = 5, nbrg = 1, nbve = 2
! --------------------------------------------------------------------------------------------------
        integer(kind=8) :: iokel(nbel), ioken(nben), iokrg(nbrg), iokve(nbve)
        real(kind=8) :: valel(nbel), valen(nben), valrg(nbrg), valve(nbve)
        character(len=16) :: nomel(nbel), nomen(nben), nomrg(nbrg), nomve(nbve)
        real(kind=8):: pi
        real(kind=8):: cvsig, coef_trac, coef_comp
! --------------------------------------------------------------------------------------------------
        data nomel/'E', 'NU'/
        data nomen/'ENER_TRAC_RUPT_N', 'COEF_ECRO_TRAC', 'FT', 'SIGM_COMP_SEUIL', 'FC'/
        data nomrg/'TAU_VISC_ENDO'/
        data nomve/'TAU_VISC_ELAS', 'RIGI_VISC_ELAS'/
! --------------------------------------------------------------------------------------------------

        pi = r8pi()

!  Elasticity
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ELAS', 0, ' ', [0.d0], &
                    nbel, nomel, valel, iokel, 2)

!   Damage parameters
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_LOCA_TC', 0, ' ', [0.d0], &
                    nben, nomen, valen, ioken, 2)

!   Viscous damage Regularisation parameters
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_LOCA_TC', 0, ' ', [0.d0], &
                    nbrg, nomrg, valrg, iokrg, 2)

!   Viscous damage Regularisation parameters
        call rcvalb(fami, kpg, ksp, '+', imate, ' ', 'ENDO_LOCA_TC', 0, ' ', [0.d0], &
                    nbve, nomve, valve, iokve, 0)

! Potentielle modification du coefficient de Poisson (dans une classe héritée)
        call self%Modify_Poisson(valel(2))

        mat%lambda = valel(1)*valel(2)/((1+valel(2))*(1-2*valel(2)))
        mat%deuxmu = valel(1)/(1+valel(2))

        mat%omega_bar = valen(1)
        mat%m0 = 1.5d0*pi*(valen(2)+2)**(-1.5d0)
        mat%d1 = 0.75d0*pi*sqrt(1+valen(2))
        mat%r = (2*(mat%d1-1)-mat%m0)/(2-mat%m0)

        mat%c1 = 0.5d0*mat%omega_bar*mat%m0-1
        mat%cr = 0.5d0*mat%omega_bar*(mat%d1-mat%m0)

        mat%ft = valen(3)
        mat%sig0 = valen(4)
        mat%fc = valen(5)
        mat%beta = mat%fc/mat%sig0

        ! Correction de Poisson
        mat%xi_0 = merge(1.d0, 0.d0, self%corr_poisson)

        mat%coef_v = 0.d0
        self%visc = valrg(1) .gt. 0.d0
        if (self%visc) then
            if (self%deltat < valrg(1)*r8prem()) then
                call utmess('F', 'COMPOR1_96', sr=self%deltat/valrg(1))
            end if
            mat%coef_v = valrg(1)/self%deltat
        end if

        ! Visco-elasticity
        self%visc_elas = iokve(1) .eq. 0
        if (self%visc_elas) then
            mat%tau_ve = valve(1)
            mat%k_ve = valve(2)
        end if

        mat%unil%lambda = mat%lambda
        mat%unil%deuxmu = mat%deuxmu

        ! Admissibilite du jeu de parametres
        if (mat%omega_bar*mat%m0 .le. 2) call utmess('F', 'COMPOR1_98', sr=mat%m0)
        ASSERT(mat%ft .gt. 0.d0)
        ASSERT(mat%omega_bar .gt. 0.d0)
        ASSERT(mat%m0 .gt. 0.d0)
        ASSERT(mat%m0 .lt. 2.d0)
        ASSERT(mat%d1 .gt. mat%m0)
        ASSERT(mat%r .gt. 1.d0)
        ASSERT(mat%sig0 .gt. 2*mat%ft)
        ASSERT(mat%beta .gt. 1.d0)
        ASSERT(mat%coef_v .ge. 0.d0)

        ! Calcul des parametres de regularisation en fonction de la precision souhaitee
        cvsig = mat%ft*precvg
        mat%unil%regbet = cvsig/(mat%lambda+mat%deuxmu)
        coef_trac = (mat%m0*mat%omega_bar-2)/(mat%m0*mat%omega_bar)*(cvsig/mat%ft)
        coef_comp = cvsig/mat%fc
        mat%crit_p = log(3.d0)*max((1+coef_trac)/coef_trac, (1+coef_comp)/coef_comp)

    end function GetMaterial

! ==================================================================================================
!  COMPUTE STRAIN QUANTITIES (STRAIN SPLIT AND STRAIN MEASURES)
! ==================================================================================================

    subroutine ComputeStrainQuantities(self, eps)

        implicit none

        type(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)         :: eps(:)

! --------------------------------------------------------------------------------------------------
! self  -> Compute self.unil (unilateral object), self.critTens and self.critComp (strain measures)
! eps   strain at the end of the time step
! --------------------------------------------------------------------------------------------------
        real(kind=8), dimension(self%ndimsi):: kr
        real(kind=8), dimension(self%ndimsi):: sigpos, signeg, tnsTens, tnsComp
! --------------------------------------------------------------------------------------------------

        ! Initialiation
        kr = kron(self%ndimsi)

        ! Split tension / compression
        self%unil = InitUnilateral(self%mat%unil, eps, self%prec%cveps)
        call ComputeStress(self%unil, sigpos, signeg)

        ! tensile damage measure
        tnsTens = (self%mat%lambda*sum(eps(1:3))*kr+self%mat%deuxmu*eps)/self%mat%ft
        call self%critTens%Init(self%mat%crit_p, tnsTens, self%prec%cvuser)

        ! Compressive strain measure
        tnsComp = -signeg/self%mat%sig0
        call self%critComp%Init(self%mat%crit_p, tnsComp, self%prec%cvuser)

        ! Poisson correction
        self%critPoisson%chi1 = self%mat%lambda/self%mat%ft*self%unil%unitr
        self%critPoisson%dtreps_chi1 = self%mat%xi_0*self%mat%lambda/self%mat%ft*self%unil%dertr

    end subroutine ComputeStrainQuantities

! ==================================================================================================
!  DAMAGE AND STRESS COMPUTATION AND TANGENT OPERATOR (ACCORDING TO RIGI AND RESI)
! ==================================================================================================

    function ComputeLaw(self, am, cmaxm, a, cmax, sig, dsde) result(codret)

        implicit none

        type(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)              :: am, cmaxm
        real(kind=8), intent(out)             :: a, cmax
        real(kind=8), intent(out)             :: sig(:), dsde(:, :)
        integer:: codret
! --------------------------------------------------------------------------------------------------
! a     damage at the beginning (in) of the time-step then its end (out)
! cmax  maximal compressive driving variable
! sig   stress at the end of the time step
! dsde  tangent matrix (ndimsi,ndimsi)
! --------------------------------------------------------------------------------------------------
        integer(kind=8)     :: tens_state, comp_state
        real(kind=8), dimension(self%ndimsi):: kr, sigpos, signeg, deps_a, deps_cmax
        real(kind=8), dimension(self%ndimsi, self%ndimsi):: deps_sigpos, deps_signeg
        real(kind=8):: tens_stf, comp_stf, a_pert
! --------------------------------------------------------------------------------------------------

        ! Initialiation
        kr = kron(self%ndimsi)
        codret = 0

! --------------------------------------------------------------------------------------------------
!  Damage computation
! --------------------------------------------------------------------------------------------------

        ! Tensile damage
        codret = ComputeTensileDamage(self, am, a, tens_state)
        if (codret .ne. 0) goto 999

        ! Compressive damage
        call ComputeCompressionDamage(self, cmaxm, cmax, comp_state)

! --------------------------------------------------------------------------------------------------
!  Stress computation
! --------------------------------------------------------------------------------------------------

        call ComputeStress(self%unil, sigpos, signeg)
        tens_stf = FA(self, a)
        comp_stf = FC(self, cmax)
        sig = comp_stf*(tens_stf*sigpos+signeg)

! --------------------------------------------------------------------------------------------------
!  Tangent matrix computation
! --------------------------------------------------------------------------------------------------

        if (self%rigi) then

            ! Contribution elastique (non lineaire) a endommagement fixe
            call ComputeStiffness(self%unil, deps_sigpos, deps_signeg)
            dsde = comp_stf*(tens_stf*deps_sigpos+deps_signeg)

            ! Actualisation des regimes en phase de prediction (si valeurs proches des seuils)
            if (self%pred .and. .not. self%elas) then
                a_pert = max(0.d0, a-self%prec%cvdam)
                if (tens_state .eq. ELASTIC) then
            if (self%critTens%chi .ge. Fe(self, a_pert)*Fvisc(self, a_pert-am)) tens_state = DAMAGED
                end if
     comp_state = merge(DAMAGED, ELASTIC, self%critComp%chi .gt. max(1.d0, (cmaxm-self%prec%cvdam)))
            end if

            ! Contribution liee a la variation d'endommagement de traction
            if ((.not. self%elas) .and. (tens_state .eq. DAMAGED)) then
                deps_a = DerivativeTensileDamage(self, am, a)
                dsde = dsde+comp_stf*Da_FA(self, a)*proten(sigpos, deps_a)
            end if

            ! Contribution liee a la variation d'endommagement de compression
            if ((.not. self%elas) .and. (comp_state .eq. DAMAGED)) then
                deps_cmax = DerivativeCompressiveDamage(self, deps_signeg, cmax)
                dsde = dsde+proten(tens_stf*sigpos+signeg, Dcmax_FC(self, cmax)*deps_cmax)
            end if

        end if

999     continue
    end function ComputeLaw

! ==================================================================================================
!  TENSILE DAMAGE COMPUTATION AND DERIVATIVE
! ==================================================================================================

    function ComputeTensileDamage(self, am, a, tens_state) result(codret)

        implicit none

        type(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)              :: am
        real(kind=8), intent(out)             :: a
        integer(kind=8), intent(out)          :: tens_state
        integer(kind=8):: codret
! --------------------------------------------------------------------------------------------------
! self
! am   tensile damage at the beginning of the time step
! a    tensile damage at the end of the time step
! tens_state  state of damage (ELASTIC, DAMAGED or SATURATED)
! --------------------------------------------------------------------------------------------------
        aster_logical:: small_chi
        integer(kind=8)     :: iter
        real(kind=8), dimension(self%ndimsi):: sigpos, signeg
        real(kind=8):: chi0, chi1, chim, chi, equ, da_equ, e_a, e_am, visc, xi_max
        real(kind=8):: amin, equmin, amax, equmax, signrm, dsig, damax, acpt, equcpt
        type(newton_state):: mem
! --------------------------------------------------------------------------------------------------

        ! initialisation
        codret = 0
        xi_max = 0

        ! Already saturated point
        if (am .ge. 1.d0) then
            tens_state = SATURATED
            a = 1.d0
            goto 999
        end if

        ! Nonlinear elastic stresses and tangent (or secant) matrices
        call ComputeStress(self%unil, sigpos, signeg)

        ! Strain measure
        chi0 = self%critTens%chi
        small_chi = self%critPoisson%chi1 .ge. -1.d0/r8gaem()
        chi1 = merge(0.d0, self%critPoisson%chi1, small_chi)

        ! Elastic regime
        amin = am
        e_am = Fe(self, am)
        chim = chi0+Fxi(self, am)*chi1
        equmin = e_am-chim
        if (equmin .ge. 0.d0) then
            tens_state = ELASTIC
            a = am
            goto 999
        end if

        ! Upper bound
        amax = 1.d0

        if (self%visc) then
            if (self%mat%coef_v*(1-am) .ge. 1) then
                amax = min(amax, am+(1-(e_am/chim)**2)/self%mat%coef_v)
            end if
        end if

        if (self%corr_poisson .and. .not. small_chi) then
            amax = min(amax, 1-e_am/(1-(chi0-e_am)/chi1))
            xi_max = Fe(self, 1.d0)/e_am*(chi0-e_am)/(-chi1)
        end if

        ! Saturated point
        equmax = Fe(self, amax)*Fvisc(self, amax-am)-(chi0+Fxi(self, amax, xi_max)*chi1)
        if (equmax .le. 0.d0) then
            tens_state = SATURATED
            a = 1.d0
            goto 999
        end if

        ! Damage regime
        tens_state = DAMAGED
        signrm = sqrt(dot_product(sigpos, sigpos))

        ! Secant estimation
        a = (amin*equmax-amax*equmin)/(equmax-equmin)

        do iter = 1, self%itemax
            e_a = Fe(self, a)
            visc = Fvisc(self, a-am)
            chi = chi0+Fxi(self, a, xi_max)*chi1
            equ = e_a*visc-chi

            ! Convergence check: interval smaller than the accuracy with change of equation sign

            ! Required accuracy
            dsig = abs(Da_FA(self, a))*signrm
            if (self%prec%cvdam*dsig .le. self%prec%cvsig) then
                damax = self%prec%cvdam
            else
                damax = self%prec%cvsig/dsig
            end if

            ! Search interval
            acpt = merge(min(amax, a+damax), max(amin, a-damax), equ .le. 0.d0)
            equcpt = Fe(self, acpt)*Fvisc(self, acpt-am)-(chi0+Fxi(self, acpt, xi_max)*chi1)

            ! Sign change
            if (equ*equcpt .le. 0.d0) exit

            ! New iterate
            da_equ = Da_Fe(self, a)*visc+e_a*Da_Fvisc(self, a-am)-chi1*Da_Fxi(self, a, xi_max)
            a = utnewt(a, equ, da_equ, iter, mem, xmin=amin, xmax=amax)
        end do
        if (iter .gt. self%itemax) then
            codret = 1
            goto 999
        end if

999     continue
    end function ComputeTensileDamage
! --------------------------------------------------------------------------------------------------

    function DerivativeTensileDamage(self, am, a) result(deps_a)

        implicit none

        type(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)              :: am, a
        real(kind=8), dimension(self%ndimsi)  :: deps_a
! --------------------------------------------------------------------------------------------------
! Assumption: tens_state = DAMAGED (active damage)
! am   tensile damage at the beginning of the time step
! a    tensile damage at the end of the time step
! --------------------------------------------------------------------------------------------------
        real(kind=8), dimension(self%ndimsi):: kr, dtns_chi0, deps_chi0, deps_chi1
        real(kind=8):: da_ev, chi1
! --------------------------------------------------------------------------------------------------

        kr = kron(self%ndimsi)

        dtns_chi0 = self%critTens%Derivative()
        deps_chi0 = (self%mat%lambda*sum(dtns_chi0(1:3))*kr+self%mat%deuxmu*dtns_chi0)/self%mat%ft
        deps_chi1 = self%critPoisson%dtreps_chi1*kr

        da_ev = Da_Fe(self, a)*Fvisc(self, a-am)+Fe(self, a)*Da_Fvisc(self, a-am)
        deps_a = (deps_chi0+Fxi(self, a)*deps_chi1)/(da_ev-self%critPoisson%chi1*Da_Fxi(self, a))

    end function DerivativeTensileDamage

! ==================================================================================================
!  COMPRESSION DAMAGE COMPUTATION AND DERIVATIVE
! ==================================================================================================

    subroutine ComputeCompressionDamage(self, cmaxm, cmax, comp_state)

        implicit none

        type(ENDO_LOCA_TC), intent(inout) :: self
        real(kind=8), intent(in)              :: cmaxm
        real(kind=8), intent(out)             :: cmax
        integer(kind=8), intent(out)          :: comp_state
! --------------------------------------------------------------------------------------------------
! self
! cmaxm   compressive damage at the beginning of the time step
! cmax    compressive damage at the end of the time step
! comp_state  state of damage (ELASTIC or DAMAGED)
! --------------------------------------------------------------------------------------------------

        comp_state = merge(1, 0, self%critComp%chi .gt. max(1.d0, cmaxm))
        cmax = max(cmaxm, self%critComp%chi)

    end subroutine ComputeCompressionDamage
! --------------------------------------------------------------------------------------------------

    function DerivativeCompressiveDamage(self, deps_signeg, cmax) result(deps_cmax)

        implicit none

        type(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)              :: deps_signeg(1:self%ndimsi, 1:self%ndimsi), cmax
        real(kind=8), dimension(self%ndimsi)  :: deps_cmax
! --------------------------------------------------------------------------------------------------
! Assumption: comp_state = DAMAGED (active damage)
! deps_signeg   derivative of negative part of the elastic stress with respect to the strain
! cmax    compressive damage at the end of the time step
! --------------------------------------------------------------------------------------------------
        real(kind=8), dimension(self%ndimsi):: dtns_chic
! --------------------------------------------------------------------------------------------------

        dtns_chic = self%critComp%Derivative()
        deps_cmax = -matmul(deps_signeg, dtns_chic)/self%mat%sig0

    end function DerivativeCompressiveDamage

! ==================================================================================================
!  POST-TREATMENTS
! ==================================================================================================

    function PostTreatment(self, a, cmax, post) result(codret)

        implicit none
        type(ENDO_LOCA_TC)    :: self
        real(kind=8), intent(in)  :: a
        real(kind=8), intent(in)  :: cmax
        type(POST_TREATMENT), intent(out):: post
        integer(kind=8):: codret
! --------------------------------------------------------------------------------------------------
! a    damage at the end of the time-step
! cmax  maximal compressive driving variable
! post  post-treatment result
! --------------------------------------------------------------------------------------------------
        integer(kind=8):: state_free
        real(kind=8):: we, a_free, tens_stf_free, sigpos_eig(3), signeg_eig(3)
! --------------------------------------------------------------------------------------------------

        ! initialisation
        codret = 0

        ! stiffness damage
        post%tens_stf = FA(self, a)
        post%comp_stf = FC(self, cmax)

        ! elastic energy
        call ComputeEnergy(self%unil, post%wpos, post%wneg)

        ! Directional damage
        we = post%wpos+post%wneg
        if (we .le. 0.d0) then
            post%deq = r8vide()
        else
            post%deq = 1.d0-post%comp_stf*(post%tens_stf*post%wpos+post%wneg)/we
            post%deq = max(0.d0, min(1.d0, post%deq))
        end if

        ! Viscous stress
        post%sigmvisc = 0
        if (self%visc) then
            self%visc = .FALSE.
            call ComputeStress_eig(self%unil, sigpos_eig, signeg_eig)
            codret = ComputeTensileDamage(self, a, a_free, state_free)
            if (codret .ne. 0) goto 999
            tens_stf_free = FA(self, a_free)
            post%sigmvisc = post%comp_stf*(post%tens_stf-tens_stf_free)*sigpos_eig(1)
            self%visc = .TRUE.
        end if

999     continue
    end function PostTreatment

! ==================================================================================================
!  Intermediate function e(a)
! ==================================================================================================

    function Fe(self, a) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: a
! ---------------------------------------------------------------------
        res = 1+self%mat%c1*a+self%mat%cr*a**self%mat%r

    end function Fe
! --------------------------------------------------------------------------------------------------

    function Da_Fe(self, a) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: a
! --------------------------------------------------------------------------------------------------
        res = self%mat%c1+self%mat%cr*self%mat%r*a**(self%mat%r-1)

    end function Da_Fe

! ==================================================================================================
!  Stiffness function FA(a)
! ==================================================================================================

    function FA(self, a) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: a
! --------------------------------------------------------------------------------------------------
        res = (1-a)/Fe(self, a)
    end function FA
! --------------------------------------------------------------------------------------------------

    function Da_FA(self, a) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: a
! --------------------------------------------------------------------------------------------------
        real(kind=8):: e_a, da_e
! --------------------------------------------------------------------------------------------------
        e_a = Fe(self, a)
        da_e = Da_Fe(self, a)
        res = -(e_a+(1-a)*da_e)/e_a**2

    end function Da_FA

! ==================================================================================================
!  Poisson correction function Xi(a)
! ==================================================================================================

    function Fxi(self, a, xi_max) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: a, f_A
        real(kind=8), optional:: xi_max
! --------------------------------------------------------------------------------------------------
        if (self%corr_poisson) then
            if (1.d0-a .le. 0.d0) then
                ASSERT(present(xi_max))
                res = xi_max
            else
                f_A = FA(self, a)
                ASSERT(f_A .gt. 0.d0)
                res = 1/f_A-1
            end if
        else
            res = 0
        end if

    end function Fxi
! --------------------------------------------------------------------------------------------------

    function Da_Fxi(self, a, xi_max) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: a, f_A
        real(kind=8), optional:: xi_max
! --------------------------------------------------------------------------------------------------
        if (self%corr_poisson) then
            if (1.d0-a .le. 0.d0) then
                ASSERT(present(xi_max))
                res = 0.d0
            else
                f_A = FA(self, a)
                ASSERT(f_A .gt. 0.d0)
                res = -Da_FA(self, a)/f_A**2
            end if
        else
            res = 0
        end if

    end function Da_Fxi

! ==================================================================================================
!  Viscous function Fvisc(delta_a)
! ==================================================================================================

    function Fvisc(self, delta_a) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: delta_a
! --------------------------------------------------------------------------------------------------
        real(kind=8):: x
! --------------------------------------------------------------------------------------------------
        res = 1
        if (self%visc) then
            x = 1-self%mat%coef_v*delta_a
            ASSERT(x .ge. 0)
            res = 1/sqrt(x)
        end if

    end function Fvisc
! --------------------------------------------------------------------------------------------------

    function Da_Fvisc(self, delta_a) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8):: res
        real(kind=8):: delta_a
! --------------------------------------------------------------------------------------------------
        real(kind=8):: x
! --------------------------------------------------------------------------------------------------
        res = 0
        if (self%visc) then
            x = 1-self%mat%coef_v*delta_a
            ASSERT(x .ge. 0)
            res = 0.5d0*self%mat%coef_v*x**(-1.5d0)
        end if

    end function Da_Fvisc
! --------------------------------------------------------------------------------------------------

! ==================================================================================================
!  Compression function C(cmax)
! ==================================================================================================

    function FC(self, cmax) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8), intent(in):: cmax
        real(kind=8):: res
! --------------------------------------------------------------------------------------------------
        if (cmax .le. 1.d0) then
            res = 1.d0
        else
            res = (1.d0+(self%mat%beta-1.d0)*tanh((cmax-1.d0)/(self%mat%beta-1.d0)))/cmax
        end if

    end function FC
! --------------------------------------------------------------------------------------------------

    function Dcmax_FC(self, cmax) result(res)

        implicit none
        type(ENDO_LOCA_TC), intent(in):: self
        real(kind=8), intent(in):: cmax
        real(kind=8):: res
! --------------------------------------------------------------------------------------------------
        real(kind=8):: th, num, dcmax_num
! --------------------------------------------------------------------------------------------------

        if (cmax .le. 1.d0) then
            res = 0.d0
        else
            th = tanh((cmax-1.d0)/(self%mat%beta-1.d0))
            num = 1.d0+(self%mat%beta-1.d0)*th
            dcmax_num = 1-th**2
            res = (dcmax_num*cmax-num)/cmax**2
        end if

    end function Dcmax_FC
! --------------------------------------------------------------------------------------------------

! ==================================================================================================
!  Viscoelastic regularisation
! ==================================================================================================

    subroutine ViscoElasticity(self, deps, sivm, sig, dsde, sivp, enerElas, incrEnerDiss)

        implicit none
        class(ENDO_LOCA_TC), intent(inout):: self
        real(kind=8), intent(in)    :: deps(:), sivm(:)
        real(kind=8), intent(inout) :: sig(:), dsde(:, :)
        real(kind=8), intent(out)   :: sivp(:), enerElas, incrEnerDiss
        ! ------------------------------------------------------------------------------------------
        ! deps          strain increment
        ! sivm          viscoelastic stress at the beginning of the time-step
        ! sig           updated stress at the end of the time step
        ! dsde          updated tangent matrix (ndimsi,ndimsi)
        ! sivp          viscoelastic stress at the end of the time-step
        ! enerElas      viscoelastic strain energy
        ! incrEnerDiss  viscoelastic dissipated energy during the time-step
        ! ------------------------------------------------------------------------------------------
        real(kind=8):: a, b, sivi(self%ndimsi)
        ! ------------------------------------------------------------------------------------------

        ! Integration scheme parameters
        a = exp(-self%deltat/self%mat%tau_ve)
        b = self%mat%k_ve*self%mat%tau_ve/self%deltat*(1-a)

        ! Viscous stress update
        sivp = a*sivm+b*deps

        ! Post-treatment
        sivi = 0.5d0*(sivm+sivp)
        enerElas = dot_product(sivp, sivp)/(2*self%mat%k_ve)
        incrEnerDiss = dot_product(sivi, sivi)/(self%mat%k_ve*self%mat%tau_ve)*self%deltat

        ! Stress update
        sig = sig+sivp

        ! Tangent matrix update
        dsde = dsde+b*identity(self%ndimsi)

    end subroutine ViscoElasticity

end module endo_loca_tc_module
