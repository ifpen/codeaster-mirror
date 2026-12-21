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

module endo_fiss_tc_module

    use endo_fiss_tc_material_module, only: MATERIAL
    use scalar_newton_module, only: newton_state, utnewt
    use tenseur_dime_module, only: kron, proten, identity, voigt
    use eigmax_reg_module, only: EIGMAX_REG
    use endo_rigi_unil_module, only: &
        UNILATERAL, &
        InitUnilateral => Init, &
        ComputeStress, &
        ComputeStress_eig, &
        ComputeStiffness, &
        ComputeEnergy

    implicit none
    private
    public:: ENDO_FISS_TC

#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/utmess.h"
#include "asterc/r8gaem.h"
#include "asterc/r8prem.h"
#include "asterc/r8vide.h"

! --------------------------------------------------------------------------------------------------

    ! DEBUG
    aster_logical, parameter:: DBG = ASTER_FALSE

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

    ! Behaviour states
    integer(kind=8), parameter:: ELASTIC_STATE = 0
    integer(kind=8), parameter:: DAMAGE_STATE = 1
    integer(kind=8), parameter:: BROKEN_STATE = 2

    ! Required precision and impact on the different quantities
    type PRECISION
        real(kind=8):: cvuser
        real(kind=8):: cvsig
        real(kind=8):: cveps
        real(kind=8):: cvdam
    end type PRECISION

    ! Tensile driving force
    type CRIT_TENS
        aster_logical            :: corr_poisson
        real(kind=8)             :: chi0, chi1
        real(kind=8), allocatable:: dtns_chi0(:)
        real(kind=8)             :: dtreps_chi1
    end type CRIT_TENS

    ! Post-treatment results
    type POST_TREATMENT
        real(kind=8)  :: tens_stf
        real(kind=8)  :: comp_stf
        real(kind=8)  :: wpos
        real(kind=8)  :: wneg
        real(kind=8)  :: deq
        real(kind=8)  :: sigmvisc
    end type POST_TREATMENT

    ! Main constitutive law
    type ENDO_FISS_TC
        aster_logical   :: elas, rigi, vari, pilo, pred
        integer(kind=8) :: ndimsi, itemax
        real(kind=8)    :: deltat
        real(kind=8)    :: coef_v = 0.d0
        real(kind=8)    :: phi
        real(kind=8)    :: am
        real(kind=8)    :: cmaxm
        type(PRECISION) :: prec
        type(MATERIAL)  :: mat
        type(UNILATERAL):: unil
        type(CRIT_TENS) :: critTens
        type(EIGMAX_REG):: critComp
        real(kind=8)    :: trunc_zero
    contains
        procedure, pass:: Init
        procedure, pass:: Integrate
        procedure, pass:: ComputeStrainQuantities
        procedure, pass:: ComputeLaw
        procedure, pass:: ComputeTensileDamage, DerivativeTensileDamage
        procedure, pass:: AccuracyTensileDamage
        procedure, pass:: ComputeCompressiveDamage, DerivativeCompressiveDamage
        procedure, pass:: PostTreatment
        procedure, pass:: ViscoElasticity
        procedure, pass:: FA, Da_FA, Ca_FA
        procedure, pass:: Fxi, Da_Fxi
        procedure, pass:: FQ, Da_FQ, Deps_FQ
        procedure, pass:: FG, Da_FG, Deps_FG, Dphi_FG
        procedure, pass:: FS, Da_FS
        procedure, pass:: FV, Da_FV, ViscInverse, IsViscAdmissible
        procedure, pass:: FC, Dcmax_FC
    end type ENDO_FISS_TC

contains

! ==================================================================================================
!  OBJECT CREATION AND INITIALISATION
! ==================================================================================================

    subroutine Init(self, ndimsi, option, fami, kpg, ksp, imate, deltat, lag, apg, itemax, precvg)

        implicit none
        class(ENDO_FISS_TC), intent(out):: self
        integer(kind=8), intent(in)     :: kpg, ksp, imate, itemax, ndimsi
        real(kind=8), intent(in)        :: deltat, precvg
        real(kind=8), intent(in)        :: lag, apg
        character(len=16), intent(in)   :: option
        character(len=*), intent(in)    :: fami
! --------------------------------------------------------------------------------------------------
! ndimsi    symmetric tensor dimension (2*ndim)
! option    computation option
! fami      Gauss point set
! kpg       Gauss point number
! ksp       Layer number (for structure elements)
! imate     material pointer
! deltat    time increment
! lag       nonlocal Lagrange multiplier
! apg       nonlocal damage variable interpolated from nodal vector
! itemax    max number of iterations for the solver
! precvg    required accuracy (with respect to stress level))
! --------------------------------------------------------------------------------------------------

        ! Small real for controlling truncation error
        self%trunc_zero = 10.d0*r8prem()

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
        call self%mat%Init(fami, kpg, ksp, imate, precvg)

        ! Viscous regularisation
        if (self%mat%IsViscEndo()) then
            if (self%deltat .lt. 2.d0*self%mat%tau_v*self%trunc_zero) then
                call utmess('F', 'COMPOR1_96', sr=self%deltat/self%mat%tau_v)
            end if
            self%coef_v = self%mat%tau_v/self%deltat
        end if

        ! Expected accuracy for the stress, the strain and the damage
        self%prec%cvuser = precvg
        self%prec%cvsig = self%mat%ft*precvg
        self%prec%cveps = self%prec%cvsig/(self%mat%unil%lambda+self%mat%unil%deuxmu)
        self%prec%cvdam = precvg*min(1.d0, self%mat%gf/(2*self%mat%dc*self%mat%r))

        ! Non local contribution
        self%phi = lag+self%mat%r*apg

    end subroutine Init

! ==================================================================================================
!  INTEGRATION (MAIN ROUTINE)
! ==================================================================================================

    function Integrate(self, eps, deps, vim, sig, vip, deps_sig, vinl, dphi_sig, deps_vi, dphi_vi) &
        result(codret)

        implicit none
        class(ENDO_FISS_TC), intent(inout):: self
        real(kind=8), intent(in)          :: eps(:), deps(:), vim(:)
        real(kind=8), intent(out)         :: sig(:), vip(:), deps_sig(:, :)
        real(kind=8), intent(out)         :: vinl, dphi_sig(:), deps_vi(:), dphi_vi
        integer(kind=8)                   :: codret
! --------------------------------------------------------------------------------------------------
! eps       strain at the end of the time step
! deps      strain increment (for viscoelasticity)
! vim       internal variables at the beginning of the time step
! sig       stress at the end of the time step
! vip       internal variables at the end of the time step
! deps_sig  derivee dsig / deps
! vinl      nonlocal internal variable (=vi(1)) (grad_vari)
! dphi_sig  derivee dsig / dphi   (grad_vari)
! deps_vi   derivee dka  / deps  (grad_vari)
! dphi_vi   derivee dka  / dphi  (grad_vari)
! codret    0 if ok, 1 else
! --------------------------------------------------------------------------------------------------
        real(kind=8):: a, cmax
        real(kind=8):: sivm(self%ndimsi), sivp(self%ndimsi), enerElas, incrEnerDiss, enerDiss_m
        type(POST_TREATMENT):: post
! --------------------------------------------------------------------------------------------------

        ! Initialisation
        codret = 0

        ! unpack true internal variables
        self%am = vim(HISTTRAC)
        self%cmaxm = vim(HISTCOMP)

        ! Strain split tension/compression and strain measures in tension and compression
        call self%ComputeStrainQuantities(eps)

        ! damage behaviour integration
        codret = self%ComputeLaw(a, cmax, sig, deps_sig, dphi_sig, deps_vi, dphi_vi)
        if (codret .ne. 0) goto 999
        vinl = a

        ! Post-treatments
        if (self%vari) then
            codret = self%PostTreatment(a, cmax, post)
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

        ! Viscoelastic regularisation
        if (self%mat%IsViscElas()) then
            sivm = vim(SIV_CMP:SIV_CMP+self%ndimsi-1)*voigt(self%ndimsi)
            enerDiss_m = vim(VISCDISS)

            call self%ViscoElasticity(deps, sivm, sig, deps_sig, sivp, enerElas, incrEnerDiss)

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
!  COMPUTE STRAIN QUANTITIES (STRAIN SPLIT AND STRAIN MEASURES)
! ==================================================================================================

    subroutine ComputeStrainQuantities(self, eps)

        implicit none

        class(ENDO_FISS_TC), intent(inout):: self
        real(kind=8), intent(in)          :: eps(:)
! --------------------------------------------------------------------------------------------------
! self  -> Compute self.unil (unilateral object), self.critTens and self.critComp (strain measures)
! eps   strain at the end of the time step
! --------------------------------------------------------------------------------------------------
        real(kind=8), dimension(self%ndimsi):: kr, sigpos, signeg, tnsTens, tnsComp
        real(kind=8):: chi1
        TYPE(EIGMAX_REG):: tens
! --------------------------------------------------------------------------------------------------

        ! Initialiation
        kr = kron(self%ndimsi)

        ! Split tension / compression
        self%unil = InitUnilateral(self%mat%unil, eps, self%prec%cveps)
        call ComputeStress(self%unil, sigpos, signeg)

        ! Compressive strain measure
        tnsComp = -signeg/self%mat%sig0
        call self%critComp%Init(self%mat%crit_p, tnsComp, self%prec%cvuser)

        ! tensile damage measure
        tnsTens = (self%mat%lambda*sum(eps(1:3))*kr+self%mat%deuxmu*eps)/self%mat%ft
        call tens%Init(self%mat%crit_p, tnsTens, self%prec%cvuser)
        self%critTens%chi0 = tens%chi
        self%critTens%dtns_chi0 = tens%Derivative()
        chi1 = self%mat%xi_0*self%mat%lambda/self%mat%ft*self%unil%unitr
        self%critTens%corr_poisson = chi1 .lt. -1.d0/r8gaem()
        if (self%critTens%corr_poisson) then
            self%critTens%chi1 = chi1
            self%critTens%dtreps_chi1 = self%mat%xi_0*self%mat%lambda/self%mat%ft*self%unil%dertr
        else
            self%critTens%chi1 = 0.d0
            self%critTens%dtreps_chi1 = 0.d0
        end if

    end subroutine ComputeStrainQuantities

! ==================================================================================================
!  DAMAGE AND STRESS COMPUTATION AND TANGENT OPERATOR (ACCORDING TO RIGI AND RESI)
! ==================================================================================================

    function ComputeLaw(self, a, cmax, sig, deps_sig, dphi_sig, deps_vi, dphi_vi) result(codret)

        implicit none

        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(out)      :: a, cmax, sig(:)
        real(kind=8), intent(out)      :: deps_sig(:, :), dphi_sig(:), deps_vi(:), dphi_vi
        integer(kind=8):: codret
! --------------------------------------------------------------------------------------------------
! a         damage at the end of the time-step
! cmax      maximal compressive driving variable
! sig       stress at the end of the time step
! deps_sig  tangent matrix
! --------------------------------------------------------------------------------------------------
        integer(kind=8)     :: tens_state, comp_state
        real(kind=8), dimension(self%ndimsi):: kr, sigpos, signeg
        real(kind=8), dimension(self%ndimsi, self%ndimsi):: deps_sigpos, deps_signeg
        real(kind=8):: tens_stf, comp_stf, a_pert
        real(kind=8):: deps_a(self%ndimsi), da_A
        real(kind=8):: deps_C(self%ndimsi), deps_cmax(self%ndimsi)
        real(kind=8):: dphi_a
! --------------------------------------------------------------------------------------------------

        ! Initialiation
        kr = kron(self%ndimsi)

        ! Tensile damage
        codret = self%ComputeTensileDamage(a, tens_state)
        if (codret .ne. 0) goto 999

        ! Compressive damage
        call self%ComputeCompressiveDamage(cmax, comp_state)

        ! Stress computation
        call ComputeStress(self%unil, sigpos, signeg)
        tens_stf = self%FA(a)
        comp_stf = self%FC(cmax)
        sig = comp_stf*(tens_stf*sigpos+signeg)

        ! Tangent matrix computation
        if (self%rigi) then

            ! Contribution elastique (non lineaire) a endommagement fixe
            call ComputeStiffness(self%unil, deps_sigpos, deps_signeg)
            deps_sig = comp_stf*(tens_stf*deps_sigpos+deps_signeg)
            deps_vi = 0
            dphi_sig = 0
            dphi_vi = 0

            ! Actualisation des regimes en phase de prediction (si valeurs proches des seuils)
            if (self%pred .and. .not. self%elas) then
                if (tens_state .eq. ELASTIC_STATE) then
                    a_pert = max(0.d0, a-self%prec%cvdam)
                    if (self%FS(a_pert)-self%FG(a_pert) .le. 0) tens_state = DAMAGE_STATE
                end if
                comp_state = merge(DAMAGE_STATE, ELASTIC_STATE, &
                                   self%critComp%chi .gt. max(1.d0, (self%cmaxm-self%prec%cvuser)))
            end if

            ! Contribution liee a la variation d'endommagement de traction
            if ((.not. self%elas) .and. (tens_state .eq. DAMAGE_STATE)) then
                call self%DerivativeTensileDamage(a, deps_a, dphi_a)
                da_A = self%Da_FA(a)
                deps_sig = deps_sig+comp_stf*proten(sigpos, deps_a*da_A)
                dphi_sig = dphi_sig+comp_stf*sigpos*dphi_a*da_A
                dphi_vi = dphi_vi+dphi_a
                deps_vi = deps_vi+deps_a
            end if

            ! Contribution liee a la variation d'endommagement de compression
            if ((.not. self%elas) .and. (comp_state .eq. DAMAGE_STATE)) then
                deps_cmax = self%DerivativeCompressiveDamage(deps_signeg, cmax)
                deps_C = self%Dcmax_FC(cmax)*deps_cmax
                deps_sig = deps_sig+proten(tens_stf*sigpos+signeg, deps_C)
            end if
        end if

999     continue
    end function ComputeLaw

! ==================================================================================================
!  TENSILE DAMAGE COMPUTATION
! ==================================================================================================

    function ComputeTensileDamage(self, a, tens_state) result(codret)

        implicit none

        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(out)      :: a
        integer(kind=8), intent(out)   :: tens_state
        integer(kind=8)                :: codret
! --------------------------------------------------------------------------------------------------
! a    tensile damage at the end of the time step
! tens_state  state of damage (ELASTIC_STATE, DAMAGE_STATE or BROKEN_STATE)
! --------------------------------------------------------------------------------------------------
        real(kind=8), parameter:: a_ult = 1.d0
! --------------------------------------------------------------------------------------------------
        integer(kind=8):: iter
        real(kind=8)   :: g_am, s_am, da_max
        real(kind=8)   :: equ, da_equ, a_cpt, equ_cpt, a_min, equ_min, a_max, equ_max, equ_ult
        type(newton_state):: mem
! --------------------------------------------------------------------------------------------------

        ! Initialisation
        codret = 0

        ! Already saturated point
        if (self%am .ge. a_ult) then
            tens_state = BROKEN_STATE
            a = a_ult
            goto 999
        end if

        ! Elastic regime
        a_min = self%am
        s_am = self%FS(self%am)
        g_am = self%FG(self%am)
        equ_min = s_am-g_am
        if (equ_min .ge. 0) then
            tens_state = ELASTIC_STATE
            a = self%am
            goto 999
        end if

        ! Saturated regime (if viscosity allows for it)
        if (self%IsViscAdmissible(a_ult-self%am)) then
            equ_ult = self%FS(a_ult)-self%FG(a_ult)
            if (equ_ult .le. 0) then
                tens_state = BROKEN_STATE
                a = a_ult
                goto 999
            end if
        end if

        ! Damage regime
        tens_state = DAMAGE_STATE

        ! Non singular Upper bound in case of viscosity
        if (self%mat%IsViscEndo()) then
            da_max = self%ViscInverse(g_am/s_am)
            a_max = min(a_ult, self%am+da_max)

            ! In case of truncation error
            if (da_max .le. 0.5d0*self%trunc_zero) then
                if (DBG) then
                    write (6, *) 'a_min  = ', a_min
                    write (6, *) 'g_am   = ', g_am
                    write (6, *) 's_am   = ', s_am
                    write (6, *) 'da_max = ', da_max
                    write (6, *) 'a_max  = ', a_max
                    write (6, *) 'da_app = ', a_max-a_min
                end if
                da_max = (1+self%coef_v*self%trunc_zero)/(2.d0*self%coef_v)
                a_max = min(a_ult, a_min+da_max)
                if (DBG) then
                    write (6, *) 'da_max = ', da_max
                    write (6, *) 'a_max  = ', a_max
                    write (6, *) 'da_app = ', a_max-a_min
                end if
                ASSERT(self%IsViscAdmissible(a_max-self%am))
            end if
        else
            a_max = a_ult
        end if
        equ_max = self%FS(a_max)-self%FG(a_max)

        ! Secant estimation
        ASSERT(a_min .lt. a_max)
        ASSERT(equ_min .lt. 0)
        ASSERT(equ_max .ge. 0)
        a = a_min-equ_min/(equ_max-equ_min)*(a_max-a_min)
        a = min(max(a_min, a), a_max)

        do iter = 1, self%itemax
            equ = self%FS(a)-self%FG(a)

            ! Search interval
            da_max = self%AccuracyTensileDamage(a)
            a_cpt = merge(min(a_max, a+da_max), max(a_min, a-da_max), equ .le. 0.d0)
            equ_cpt = self%FS(a_cpt)-self%FG(a_cpt)

            ! Sign change -> convergence
            if (equ*equ_cpt .le. 0.d0) exit

            ! New iterate
            da_equ = self%Da_FS(a)-self%Da_FG(a)
            a = utnewt(a, equ, da_equ, iter, mem, xmin=a_min, xmax=a_max)
        end do
        if (iter .gt. self%itemax) then
            codret = 1
            goto 999
        end if

999     continue
    end function ComputeTensileDamage
! --------------------------------------------------------------------------------------------------

    function AccuracyTensileDamage(self, a) result(da)

        implicit none

        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: da
! --------------------------------------------------------------------------------------------------
! Accuracy in terms of licit damage variation
! --------------------------------------------------------------------------------------------------
! a    tensile damage
! --------------------------------------------------------------------------------------------------
        real(kind=8), dimension(self%ndimsi):: sigpos, signeg
        real(kind=8):: signrm, dsig
! --------------------------------------------------------------------------------------------------

        ! Nonlinear elastic stresses
        call ComputeStress(self%unil, sigpos, signeg)
        signrm = sqrt(dot_product(sigpos, sigpos))

        ! Required accuracy
        dsig = abs(self%Da_FA(a))*signrm
        if (self%prec%cvdam*dsig .le. self%prec%cvsig) then
            da = self%prec%cvdam
        else
            da = self%prec%cvsig/dsig
        end if

    end function AccuracyTensileDamage

! --------------------------------------------------------------------------------------------------

    subroutine DerivativeTensileDamage(self, a, deps_a, dphi_a)

        implicit none

        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8), intent(out)      :: deps_a(self%ndimsi)
        real(kind=8), intent(out)      :: dphi_a
! --------------------------------------------------------------------------------------------------
! Assumption: tens_state = DAMAGE_STATE (active damage)
! a    tensile damage at the end of the time step
! --------------------------------------------------------------------------------------------------
        real(kind=8):: da_equ, dphi_equ
        real(kind=8):: deps_equ(self%ndimsi)
! --------------------------------------------------------------------------------------------------
        da_equ = self%Da_FS(a)-self%da_FG(a)
        deps_equ = -self%Deps_FG(a)
        deps_a = -deps_equ/da_equ
        dphi_equ = -self%Dphi_FG(a)
        dphi_a = -dphi_equ/da_equ

    end subroutine DerivativeTensileDamage

! ==================================================================================================
!  COMPRESSIVE DAMAGE COMPUTATION
! ==================================================================================================

    subroutine ComputeCompressiveDamage(self, cmax, comp_state)

        implicit none

        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(out)      :: cmax
        integer(kind=8), intent(out)   :: comp_state
! --------------------------------------------------------------------------------------------------
! cmax          compressive damage at the end of the time step
! comp_state    state of damage (ELASTIC_STATE or DAMAGE_STATE)
! --------------------------------------------------------------------------------------------------

        comp_state = merge(DAMAGE_STATE, ELASTIC_STATE, &
                           self%critComp%chi .gt. max(1.d0, self%cmaxm))
        cmax = max(self%cmaxm, self%critComp%chi)

    end subroutine ComputeCompressiveDamage
! --------------------------------------------------------------------------------------------------

    function DerivativeCompressiveDamage(self, deps_signeg, cmax) result(deps_cmax)

        implicit none

        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: deps_signeg(1:self%ndimsi, 1:self%ndimsi), cmax
        real(kind=8)                   :: deps_cmax(self%ndimsi)
! --------------------------------------------------------------------------------------------------
! Assumption: comp_state = DAMAGE_STATE (active damage)
! deps_signeg   derivative of negative part of the elastic stress with respect to the strain
! cmax          compressive damage at the end of the time step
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
        class(ENDO_FISS_TC), intent(inout) :: self
        real(kind=8), intent(in)           :: a
        real(kind=8), intent(in)           :: cmax
        type(POST_TREATMENT), intent(out)  :: post
        integer(kind=8):: codret
! --------------------------------------------------------------------------------------------------
! a     damage at the end of the time-step
! cmax  maximal compressive driving variable
! post  post-treatment result
! --------------------------------------------------------------------------------------------------
        integer(kind=8):: state_wv
        real(kind=8)   :: we, tau_v_save, a_wv, tens_stf_wv, sigpos_eig(3), signeg_eig(3)
! --------------------------------------------------------------------------------------------------

        ! Initialisation
        codret = 0

        ! stiffness damage
        post%tens_stf = self%FA(a)
        post%comp_stf = self%FC(cmax)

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
        if (self%mat%IsViscEndo()) then
            tau_v_save = self%mat%tau_v
            self%mat%tau_v = 0.d0
            self%coef_v = 0.d0

            call ComputeStress_eig(self%unil, sigpos_eig, signeg_eig)
            codret = self%ComputeTensileDamage(a_wv, state_wv)
            if (codret .ne. 0) goto 999
            tens_stf_wv = self%FA(a_wv)
            post%sigmvisc = post%comp_stf*(post%tens_stf-tens_stf_wv)*sigpos_eig(1)

            self%mat%tau_v = tau_v_save
            self%coef_v = tau_v_save/self%deltat
        else
            post%sigmvisc = 0
        end if

999     continue
    end function PostTreatment

! ==================================================================================================
!  Stiffness function FA(a)
! ==================================================================================================

    function FA(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)        :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        real(kind=8)::u, n, d
! --------------------------------------------------------------------------------------------------
        u = exp((self%mat%q*a)**2)
        n = (1-a)**2
        d = 1+(self%mat%m-2)*a+a*a+self%mat%p*self%mat%m*a*a*u
        res = n/d

    end function FA
! --------------------------------------------------------------------------------------------------

    function Da_FA(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)        :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        real(kind=8)::u, n, d, du, dn, dd
! --------------------------------------------------------------------------------------------------
        u = exp((self%mat%q*a)**2)
        n = (1-a)**2
        d = 1+(self%mat%m-2)*a+a*a+self%mat%p*self%mat%m*a*a*u

        du = 2*self%mat%q**2*a*exp((self%mat%q*a)**2)
        dn = -2*(1-a)
        dd = self%mat%m-2+2*a+self%mat%p*self%mat%m*a*(2*u+a*du)

        res = (dn*d-dd*n)/d**2

    end function Da_FA
! --------------------------------------------------------------------------------------------------

    function Ca_FA(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)        :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        real(kind=8)::u, n, d, du, dn, dd, d2u, d2n, d2d
! --------------------------------------------------------------------------------------------------
        u = exp((self%mat%q*a)**2)
        n = (1-a)**2
        d = 1+(self%mat%m-2)*a+a*a+self%mat%p*self%mat%m*a*a*u

        du = 2*self%mat%q**2*a*exp((self%mat%q*a)**2)
        dn = -2*(1-a)
        dd = self%mat%m-2+2*a+self%mat%p*self%mat%m*a*(2*u+a*du)

        d2u = (2*self%mat%q**2+(2*self%mat%q**2*a)**2)*exp((self%mat%q*a)**2)
        d2n = 2
        d2d = 2+self%mat%p*self%mat%m*(2*u+4*a*du+a*a*d2u)

        res = ((d2n*d-n*d2d)*d+2*dd*(n*dd-dn*d))/d**3

    end function Ca_FA

! ==================================================================================================
!  Poisson correction function Xi(a)
! ==================================================================================================

    function Fxi(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)        :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        real(kind=8):: f_A, xi_max
! --------------------------------------------------------------------------------------------------
        if (self%critTens%corr_poisson) then
            xi_max = -self%critTens%chi0/self%critTens%chi1
            f_A = self%FA(a)
            if (f_A .ge. 1.d0/(1.d0+xi_max)) then
                res = 1.d0/f_A-1
            else
                res = xi_max
            end if
        else
            res = 0
        end if

    end function Fxi
! --------------------------------------------------------------------------------------------------

    function Da_Fxi(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)        :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        real(kind=8):: f_A, xi_max
! --------------------------------------------------------------------------------------------------
        if (self%critTens%corr_poisson) then
            xi_max = -self%critTens%chi0/self%critTens%chi1
            f_A = self%FA(a)
            if (f_A .ge. 1.d0/(1.d0+xi_max)) then
                res = -self%Da_FA(a)/f_A**2
            else
                res = 0.d0
            end if
        else
            res = 0
        end if

    end function Da_Fxi

! ==================================================================================================
!  Quadratic tensile strain measure Q(eps,a)
! ==================================================================================================

    function FQ(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        res = (max(0.d0, self%critTens%chi0+self%Fxi(a)*self%critTens%chi1))**2

    end function FQ
! --------------------------------------------------------------------------------------------------

    function Da_FQ(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        res = 2*sqrt(self%FQ(a))*self%Da_Fxi(a)*self%critTens%chi1

    end function Da_FQ
! --------------------------------------------------------------------------------------------------

    function Deps_FQ(self, a) result(deps_quad)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: deps_quad(self%ndimsi)
! --------------------------------------------------------------------------------------------------
        real(kind=8), dimension(self%ndimsi):: kr, dtns_chi0, deps_chi0, deps_chi1
! --------------------------------------------------------------------------------------------------
        kr = kron(self%ndimsi)

        dtns_chi0 = self%critTens%dtns_chi0
        deps_chi0 = (self%mat%lambda*sum(dtns_chi0(1:3))*kr+self%mat%deuxmu*dtns_chi0) &
                    /self%mat%ft
        deps_chi1 = self%critTens%dtreps_chi1*kr
        deps_quad = 2*sqrt(self%FQ(a))*(deps_chi0+self%Fxi(a)*deps_chi1)

    end function Deps_FQ

! ==================================================================================================
!  Tensile driving force G(eps,a)
! ==================================================================================================

    function FG(self, a) result(g)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: g
! --------------------------------------------------------------------------------------------------
        g = -self%mat%wc*self%Da_FA(a)*self%FQ(a)-self%mat%r*a+self%phi

    end function FG
! --------------------------------------------------------------------------------------------------

    function Da_FG(self, a) result(dg)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: dg
! --------------------------------------------------------------------------------------------------
        dg = -self%mat%wc*(self%Ca_FA(a)*self%FQ(a)+self%Da_FA(a)*self%Da_FQ(a))-self%mat%r

    end function Da_FG
! --------------------------------------------------------------------------------------------------

    function Deps_FG(self, a) result(dg)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: dg(self%ndimsi)
! --------------------------------------------------------------------------------------------------
        dg = -self%mat%wc*self%Da_FA(a)*self%Deps_FQ(a)

    end function Deps_FG
! --------------------------------------------------------------------------------------------------

    function Dphi_FG(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        res = 1.d0

    end function Dphi_FG

! ==================================================================================================
!  Threshold function S(a)
! ==================================================================================================

    function FS(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        res = self%mat%k*self%FV(a-self%am)
    end function FS
! --------------------------------------------------------------------------------------------------

    function Da_FS(self, a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: a
        real(kind=8)                   :: res
! --------------------------------------------------------------------------------------------------
        res = self%mat%k*self%Da_FV(a-self%am)

    end function Da_FS

! ==================================================================================================
!  Viscous FV(delta_a)
! ==================================================================================================

    function FV(self, delta_a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: delta_a
        real(kind=8)                   :: res
        ! ------------------------------------------------------------------------------------------
        if (self%mat%IsViscEndo()) then
            ASSERT(1.d0-self%coef_v*delta_a .ge. 1.d0/r8gaem())
            res = 1.d0/(1.d0-self%coef_v*delta_a)
        else
            res = 1.d0
        end if
    end function FV

    ! ----------------------------------------------------------------------------------------------
    function Da_FV(self, delta_a) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: delta_a
        real(kind=8)                   :: res
        ! ------------------------------------------------------------------------------------------
        if (self%mat%IsViscEndo()) then
            ASSERT((1.d0-self%coef_v*delta_a)**2 .ge. 1.d0/r8gaem())
            res = self%coef_v/(1-self%coef_v*delta_a)**2
        else
            res = 0.d0
        end if
    end function Da_FV

    ! ----------------------------------------------------------------------------------------------
    ! Find delta_a so that V(delta_a)=v
    ! ----------------------------------------------------------------------------------------------
    function ViscInverse(self, v) result(delta_a)
        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: v
        real(kind=8)                   :: delta_a
        ! ------------------------------------------------------------------------------------------
        ASSERT(self%mat%IsViscEndo())
        ASSERT(v .ge. 1.d0)
        delta_a = (v-1.d0)/(self%coef_v*v)
        ASSERT(delta_a .ge. 0)
    end function ViscInverse

    ! ----------------------------------------------------------------------------------------------
    ! True iff V(delta_a) > 0
    ! ----------------------------------------------------------------------------------------------
    function IsViscAdmissible(self, delta_a) result(ok)
        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: delta_a
        aster_logical                  :: ok
        ! ------------------------------------------------------------------------------------------
        if (self%mat%IsViscEndo()) then
            ok = 1.d0-self%coef_v*delta_a .gt. 1.d0/r8gaem()
        else
            ok = ASTER_TRUE
        end if
    end function IsViscAdmissible

! ==================================================================================================
!  Compression function C(cmax)
! ==================================================================================================

    function FC(self, cmax) result(res)

        implicit none
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: cmax
        real(kind=8)                   :: res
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
        class(ENDO_FISS_TC), intent(in):: self
        real(kind=8), intent(in)       :: cmax
        real(kind=8)                   :: res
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

    subroutine ViscoElasticity(self, deps, sivm, sig, deps_sig, sivp, enerElas, incrEnerDiss)

        implicit none
        class(ENDO_FISS_TC), intent(inout):: self
        real(kind=8), intent(in)    :: deps(:), sivm(:)
        real(kind=8), intent(inout) :: sig(:), deps_sig(:, :)
        real(kind=8), intent(out)   :: sivp(:), enerElas, incrEnerDiss
        ! ------------------------------------------------------------------------------------------
        ! deps          strain increment
        ! sivm          viscoelastic stress at the beginning of the time-step
        ! sig           updated stress at the end of the time step
        ! deps_sig      updated tangent matrix (ndimsi,ndimsi)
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
        deps_sig = deps_sig+b*identity(self%ndimsi)

    end subroutine ViscoElasticity

end module endo_fiss_tc_module
