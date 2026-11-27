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
! ==================================================================================================
!
! Module for management of linear solvers
!
! ==================================================================================================
!
module solverMngt_module
! ==================================================================================================
! ==================================================================================================
    implicit none
! ==================================================================================================
    public :: getSolvProp, setSolvProp, isSolvDirect, getPrecond, initPrecond
! ==================================================================================================
    private
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/jeveuo.h"
#include "asterfort/solverMngt_type.h"
#include "asterfort/utmess.h"
! ==================================================================================================
contains
! --------------------------------------------------------------------------------------------------
!
! getSolvProp
!
! Get property of solver
!
! In  solver           : name of JEVEUX datastructure for solver
! In  propType         : type of property
! Out propValeI        : property (integer)
!
! --------------------------------------------------------------------------------------------------
    subroutine getSolvProp(solverZ, propType, propValeI_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: solverZ
        integer(kind=8), intent(in) :: propType
        integer(kind=8), optional, intent(out) :: propValeI_
! ----- Local
        character(len=19) :: solver
        integer(kind=8) :: propValeI
        integer(kind=8), pointer :: solverSlvi(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        solver = solverZ
        propValeI = 0
        call jeveuo(solver(1:19)//'.SLVI', 'E', vi=solverSlvi)

        select case (propType)
        case (SOLV_NPREC)
            propValeI = solverSlvi(SOLV_NPREC)
        case (SOLV_PCPIV)
            propValeI = solverSlvi(SOLV_PCPIV)
        case (SOLV_STOPSINGU)
            propValeI = solverSlvi(SOLV_STOPSINGU)
        case default
            WRITE (6, *) "propType: ", propType
            ASSERT(ASTER_FALSE)
        end select

        if (present(propValeI_)) then
            propValeI_ = propValeI
        end if
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! isSolvDirect
!
! In  solver           : name of JEVEUX datastructure for solver
!
! --------------------------------------------------------------------------------------------------
    function isSolvDirect(solverZ) result(isDirect)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: solverZ
        aster_logical :: isDirect
! ----- Local
        character(len=19) :: solver
        character(len=24) :: productName
        character(len=24), pointer :: solverSlvk(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        solver = solverZ
        call jeveuo(solver(1:19)//'.SLVK', 'E', vk24=solverSlvk)
        productName = solverSlvk(SOLV_PRODUCT)
        isDirect = (productName .eq. 'MUMPS') .or. &
                   (productName(1:4) .eq. 'LDLT') .or. &
                   (productName .eq. 'MULT_FRONT')
!
!   ------------------------------------------------------------------------------------------------
    end function
! --------------------------------------------------------------------------------------------------
!
! setSolvProp
!
! Set property of solver
!
! In  solver           : name of JEVEUX datastructure for solver
! In  propType         : type of property
! In  propValeI        : property (integer)
!
! --------------------------------------------------------------------------------------------------
    subroutine setSolvProp(solverZ, propType, propValeI_)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: solverZ
        integer(kind=8), intent(in) :: propType
        integer(kind=8), optional, intent(in) :: propValeI_
! ----- Local
        character(len=19) :: solver
        integer(kind=8) :: propValeI
        integer(kind=8), pointer :: solverSlvi(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        solver = solverZ
        if (present(propValeI_)) then
            propValeI = propValeI_
        end if
        call jeveuo(solver(1:19)//'.SLVI', 'E', vi=solverSlvi)
        select case (propType)
        case (SOLV_NPREC)
            solverSlvi(SOLV_NPREC) = propValeI
        case (SOLV_PCPIV)
            solverSlvi(SOLV_PCPIV) = propValeI
        case (SOLV_STOPSINGU)
            solverSlvi(SOLV_STOPSINGU) = propValeI
        case default
            WRITE (6, *) "propType: ", propType
            ASSERT(ASTER_FALSE)
        end select
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! getPrecond
!
! Get type of preconditionning (for iterative solver)
!
! In  solver           : name of JEVEUX datastructure for solver
! Out precondType      : type of preconditionning
!
! --------------------------------------------------------------------------------------------------
    subroutine getPrecond(solverZ, precondType)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: solverZ
        character(len=24), intent(out) :: precondType
! ----- Local
        character(len=19) :: solver
        character(len=24), pointer :: solverSlvk(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        solver = solverZ
        call jeveuo(solver(1:19)//'.SLVK', 'L', vk24=solverSlvk)
        precondType = solverSlvk(SOLV_PRECOND)
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
! --------------------------------------------------------------------------------------------------
!
! initPrecond
!
! Initialization of preconditionning (for iterative solver)
!
! In  solver           : name of JEVEUX datastructure for solver
!
! --------------------------------------------------------------------------------------------------
    subroutine initPrecond(solverZ)
!   ------------------------------------------------------------------------------------------------
! ----- Parameters
        character(len=*), intent(in) :: solverZ
! ----- Local
        character(len=19) :: solver
        integer(kind=8), pointer :: solverSlvi(:) => null()
!   ------------------------------------------------------------------------------------------------
!
        solver = solverZ
        call jeveuo(solver(1:19)//'.SLVI', 'E', vi=solverSlvi)
        solverSlvi(SOLV_NBITER_PRECOND) = 0
!
!   ------------------------------------------------------------------------------------------------
    end subroutine
!
end module
