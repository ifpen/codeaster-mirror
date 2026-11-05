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

subroutine te0394(nomopt, nomte)
!
    use HHO_Dirichlet_module
    use HHO_GV_module
    use HHO_init_module, only: hhoInfoInitCellAndFace
    use HHO_size_module
    use HHO_type
!
    implicit none
!
#include "jeveux.h"
#include "asterf_types.h"
#include "MeshTypes_type.h"
#include "asterfort/assert.h"
#include "asterfort/elrefe_info.h"
#include "asterfort/HHO_size_module.h"
#include "asterfort/jevech.h"
#include "asterfort/lteatt.h"
#include "asterfort/writeVector.h"
!
! --------------------------------------------------------------------------------------------------
!  HHO - Mechanics
!  Option: AFFE_CHAR_CINE_F
! --------------------------------------------------------------------------------------------------
!
    character(len=16) :: nomte, nomopt
!
! -- Local variables

    type(HHO_Data) :: hhoDataMk, hhoDataGv
    type(HHO_Cell) :: hhoCell
    real(kind=8) :: rhs_meca(MSIZE_TDOFS_VEC), rhs(MSIZE_TDOFS_MIX)
    real(kind=8) :: rhs_vari(MSIZE_TDOFS_SCAL), rhs_lagv(MSIZE_CELL_SCAL)
    real(kind=8), dimension(3*MT_NNOMAX3D) :: vale_meca
    real(kind=8), dimension(MT_NNOMAX3D) :: vale_vari, vale_lagv
    integer(kind=8) :: mk_cbs, mk_fbs, mk_total_dofs
    integer(kind=8) :: gv_cbs, gv_fbs, gv_total_dofs, total_dofs
    integer(kind=8) :: nbnodes, ino, idim, ind
    integer(kind=8) :: mapMeca(MSIZE_TDOFS_VEC), mapVari(MSIZE_TDOFS_SCAL)
    integer(kind=8) :: mapLagv(MSIZE_CELL_SCAL)
    real(kind=8), pointer :: r_vale(:) => null()
!
! --- Retrieve HHO informations
!
    ASSERT(lteatt('TYPMOD2', 'HHO_GRAD'))
    call hhoInfoInitCellAndFace(hhoCell, hhoDataMk)
    call hhoDataGVinit(hhoDataGv)
!
    call elrefe_info(fami='RIGI', nno=nbnodes)
!
! - Number of dofs
    call hhoMecaDofs(hhoCell, hhoDataMk, mk_cbs, mk_fbs, mk_total_dofs)
    call hhoTherDofs(hhoCell, hhoDataGv, gv_cbs, gv_fbs, gv_total_dofs)
    total_dofs = mk_total_dofs+gv_total_dofs+gv_cbs
!
    if (nomopt .eq. 'HHO_CINE_F_MECA') then
! --- For the moment only projection of DX, DY and DZ
        ASSERT(ASTER_FALSE)
    elseif (nomopt .eq. 'HHO_CINE_R_MECA') then
!
! --- Read Name of field
!
        call jevech('PCMPVALE', 'L', vr=r_vale)
!
        vale_meca = 0.d0
        vale_vari = 0.d0
        vale_lagv = 0.d0
!
        ind = 1
        do ino = 1, nbnodes
            do idim = 1, hhoCell%ndim
                vale_meca((ino-1)*hhoCell%ndim+idim) = r_vale(ind)
                ind = ind+1
            end do
            vale_vari(ino) = r_vale(ind)
            ind = ind+1
            vale_lagv(ino) = r_vale(ind)
            ind = ind+1
        end do
!
! --- Projection of the boundary conditions
!
        call hhoDiriMecaProjReal(hhoCell, hhoDataMk, vale_meca, rhs_meca)
        call hhoDiriTherProjReal(hhoCell, hhoDataGv, vale_vari, rhs_vari)
        call hhoDiriTherCellProjReal(hhoCell, hhoDataGv, vale_lagv, rhs_lagv)
    else
        ASSERT(ASTER_FALSE)
    end if
!
! -- Save
!
    call numGVMap(hhoCell, hhoDataMk, hhoDataGv, mapMeca, mapVari, mapLagv)
    call hhoAssGVRhs(hhoCell, hhoDataMk, hhoDataGv, mapMeca, mapVari, mapLagv, &
                     rhs_meca, rhs_vari, rhs_lagv, rhs)

    call writeVector('PCINE', total_dofs, rhs)
!
end subroutine
