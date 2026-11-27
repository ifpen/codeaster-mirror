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
!
subroutine accel0(model, numeDof, listFuncActi, listLoad, &
                  ds_contact, solver, &
                  sddyna, nlDynaDamping, &
                  ds_measure, ds_system, &
                  hat_meelem, hat_measse, &
                  hat_veelem, hat_veasse, &
                  hat_incr, hat_algo)
!
    use NonLin_Datastructure_type
    use NonLinearDyna_type
    implicit none
!
#include "asterfort/copisd.h"
#include "asterfort/detlsp.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/infdbg.h"
#include "asterfort/lspini.h"
#include "asterfort/nmassi.h"
#include "asterfort/nmchex.h"
#include "asterfort/nmdebg.h"
#include "asterfort/nmprac.h"
#include "asterfort/nmreso.h"
#include "asterfort/nonlinLoadDirichletCompute.h"
#include "asterfort/utmess.h"
#include "asterfort/vtzero.h"
!
    character(len=19), intent(in) :: solver, listLoad
    character(len=19), intent(in) :: sddyna
    type(NLDYNA_DAMPING), intent(in) :: nlDynaDamping
    type(NL_DS_Measure), intent(inout) :: ds_measure
    character(len=24), intent(in) :: numeDof, model
    type(NL_DS_Contact), intent(in) :: ds_contact
    character(len=19), intent(in) :: hat_meelem(*), hat_measse(*)
    character(len=19), intent(in) :: hat_veasse(*), hat_veelem(*)
    character(len=19), intent(in) :: hat_algo(*), hat_incr(*)
    integer(kind=8), intent(in) :: listFuncActi(*)
    type(NL_DS_System), intent(in) :: ds_system
!
! --------------------------------------------------------------------------------------------------
!
! ROUTINE MECA_NON_LINE (DYNAMIQUE)
!
! CALCUL DE L'ACCELERATION INITIALE
!
! --------------------------------------------------------------------------------------------------
!
!     ==> ON SUPPOSE QUE LA VITESSE INITIALE EST NULLE
!                    QUE LES DEPLACEMENTS IMPOSES SONT NULS
!     ==> ON NE PREND EN COMPTE QUE LES CHARGES DYNAMIQUES, CAR LES
!         CHARGES STATIQUES SONT EQUILIBREES PAR LES FORCES INTERNES
!
! In  ds_contact       : datastructure for contact management
! IO  ds_measure       : datastructure for measure and statistics management
! In  ds_system        : datastructure for non-linear system management
! In  sddyna           : name of datastructure for dynamic parameters
! In  nlDynaDamping    : damping parameters
!
! --------------------------------------------------------------------------------------------------
!
    character(len=19), parameter :: matrPrec = '&&ACCEL0.MATRPREC'
    integer(kind=8) :: ifm, niv
    integer(kind=8) :: faccvg, rescvg
    character(len=19) :: depso1, depso2, cncine, matrAsse
    character(len=19), parameter :: cndonn = '&&CNCHAR.DONN'
    character(len=19), parameter :: cncinx = '&&CNCHAR.CINE'
    character(len=19), parameter :: cnpilo = " "
    character(len=19) :: dispPrev, accePrev
!
! --------------------------------------------------------------------------------------------------
!
    call infdbg('MECANONLINE', ifm, niv)
    if (niv .ge. 2) then
        call utmess('I', 'MECANONLINE11_26')
    end if
    call utmess('I', 'MECANONLINE_24')

! - DECOMPACTION VARIABLES CHAPEAUX
    matrAsse = "&&ACCEL0.MATRASS"
    call nmchex(hat_incr, 'VALINC', 'DEPMOI', dispPrev)
    call nmchex(hat_incr, 'VALINC', 'ACCMOI', accePrev)
    call nmchex(hat_veasse, 'VEASSE', 'CNCINE', cncine)
    call nmchex(hat_algo, 'SOLALG', 'DEPSO1', depso1)
    call nmchex(hat_algo, 'SOLALG', 'DEPSO2', depso2)

! - ASSEMBLAGE ET FACTORISATION DE LA MATRICE
    call nmprac(listFuncActi, listLoad, numeDof, solver, &
                sddyna, nlDynaDamping, &
                ds_measure, ds_contact, &
                hat_meelem, hat_measse, &
                matrPrec, matrAsse, faccvg)
    if (faccvg .eq. 1) then
        call utmess('A', 'MECANONLINE_78')
    end if
    if (faccvg .eq. 2) then
        call vtzero(accePrev)
        call utmess('A', 'MECANONLINE_69')
        goto 999
    end if

! - Compute values of Dirichlet conditions
    call nonlinLoadDirichletCompute(listLoad, model, numeDof, &
                                    ds_measure, matrAsse, dispPrev, &
                                    hat_veelem, hat_veasse)

! - Evaluate second member for initial acceleration
    call nmassi(listFuncActi, sddyna, nlDynaDamping, ds_system, hat_incr, hat_veasse, cndonn)

! - POUR LE CALCUL DE DDEPLA, IL FAUT METTRE CNCINE A ZERO
    call copisd('CHAMP_GD', 'V', cncine, cncinx)
    call vtzero(cncinx)

! - RESOLUTION DIRECTE
    call nmreso(listFuncActi, cndonn, cnpilo, cncinx, solver, &
                matrPrec, matrAsse, depso1, depso2, rescvg)

! - Get result when converge
    if (rescvg .eq. 1) then
        call vtzero(accePrev)
        call utmess('A', 'MECANONLINE_70')
    else
! ----- Initialization of LDLT_SP/LDLT_DP preconditionning
        call lspini(solver)

! ----- Copy solution
        call copisd('CHAMP_GD', 'V', depso1, accePrev)
    end if
!
999 continue
!
    if (niv .ge. 2) then
        write (ifm, *) '<MECANONLINE> ...... ACCMOI : '
        call nmdebg('VECT', accePrev, ifm)
    end if
! - MENAGE
! - EN PREMIER DE L'EVENTUELLE INSTANCE MUMPS (SI PRE_COND 'LDLT_SP')
    call detlsp(matrAsse, solver)
! - EN SECOND DE LA MATRICE ASSEMBLEE
    call detrsd('MATR_ASSE', matrAsse)
!
end subroutine
