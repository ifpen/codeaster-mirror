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
subroutine calc_coor_elga(modelZ, ligrel, chgeom, chgaus, &
                          caraElemZ_, jvBase_, l_subp_)
!
    use coorSyst_module, only: setOrieFields
    implicit none
!
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/calcul.h"
#include "asterfort/cesvar.h"
#include "asterfort/setStructFields.h"
#include "asterfort/dismoi.h"
#include "asterfort/xajcin.h"
!
    character(len=*), intent(in) :: modelZ
    character(len=19), intent(in) :: ligrel
    character(len=19), intent(in) :: chgeom, chgaus
    character(len=*), optional, intent(in) :: caraElemZ_
    character(len=1), optional, intent(in) :: jvBase_
    aster_logical, optional, intent(in) :: l_subp_
!
! --------------------------------------------------------------------------------------------------
!
! Compute <CARTE> with informations on Gauss points
!
! --------------------------------------------------------------------------------------------------
!
! In  model      : model
! In  ligrel     : list of elements where computing
! In  chgeom     : name of <CARTE> for geometry
! In  chgaus     : name of <CARTE> with informations on Gauss points
! In  caraElem   : elementary characteristics (orientation)
! In  jvBase     : JEVEUX base of chgaus (default: 'V')
! In  l_subp     : positions of the sub-points given by caraElem (default: no)
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8), parameter :: nbFieldOut = 1, nbFieldInMax = 100
    character(len=8) :: lpaout(nbFieldOut), lpain(nbFieldInMax)
    character(len=19) :: lchout(nbFieldOut), lchin(nbFieldInMax)
    integer(kind=8) :: nbFieldIn
    character(len=16), parameter :: option = 'COOR_ELGA'
    integer(kind=8) :: nfiss
    character(len=1) :: jvBase
    aster_logical :: l_subp
!
! --------------------------------------------------------------------------------------------------
!
! - Initializations
    call dismoi('NB_FISS_XFEM', modelZ, 'MODELE', repi=nfiss)
    lpain = " "
    lpaout = " "
    lchin = " "
    lchout = " "

! - Add input fields
    lpain(1) = 'PGEOMER'
    lchin(1) = chgeom
    nbFieldIn = 1

! - Add fields for orientation
    if (present(caraElemZ_)) then
        call setOrieFields(nbFieldInMax, lpain, lchin, &
                           nbFieldIn, caraElemZ_)
    end if

! - Add fields for XFEM
    if (nfiss .gt. 0) then
        call xajcin(modelZ, option, nbFieldInMax, lchin, lpain, nbFieldIn)
    end if

! - Add fields for structural elements and extend the output field to their sub-points
    l_subp = ASTER_FALSE
    if (present(l_subp_)) then
        l_subp = l_subp_
    end if
    if (l_subp) then
        ASSERT(present(caraElemZ_))
        call setStructFields(caraElemZ_, nbFieldInMax, lchin, lpain, nbFieldIn)
        call cesvar(caraElemZ_, ' ', ligrel, chgaus)
    end if

! - Add output field and compute
    jvBase = 'V'
    if (present(jvBase_)) then
        jvBase = jvBase_
    end if
    lpaout(1) = 'PCOORPG'
    lchout(1) = chgaus
    call calcul('S', option, ligrel, &
                nbFieldIn, lchin, lpain, &
                nbFieldOut, lchout, lpaout, &
                jvBase, 'OUI')
!
end subroutine
