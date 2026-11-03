! --------------------------------------------------------------------
! Copyright (C) 2016 - 2026 - EDF - www.code-aster.org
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
! aslint: disable=W1403
module aster_petsc_module
!
    use, intrinsic :: iso_c_binding
!
#include "asterf_petsc.h"
#ifdef ASTER_HAVE_PETSC
    use petsc

    implicit none

    interface
        subroutine PetscViewerAndFormatCreate(viewer, format, vf, ierr)
            use petscsysdef
            PetscViewer:: viewer
            PetscViewerFormat :: format
            PetscViewerAndFormat :: vf
            PetscErrorCode, intent(out) :: ierr
        end subroutine PetscViewerAndFormatCreate
    end interface
    interface
        subroutine PetscOptionsGetString(opt, char1, char2, char3, flg, ierr)
            use petscsysdef
            PetscOptions:: opt
            character(*) :: char1, char2, char3
            PetscBool ::  flg
            PetscErrorCode, intent(out) :: ierr
        end subroutine PetscOptionsGetString
    end interface

#endif
end module aster_petsc_module
