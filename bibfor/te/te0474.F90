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

subroutine te0474(nomopt, nomte)
!
    use HHO_gradrec_module
    use HHO_init_module
    use HHO_matrix_module
    use HHO_Meca_module
    use HHO_quadrature_module
    use HHO_size_module
    use HHO_stabilization_module
    use HHO_type
    use HHO_utils_module
!
    implicit none
!
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/elrefe_info.h"
#include "asterfort/HHO_size_module.h"
#include "asterfort/jevech.h"
#include "asterfort/rccoma.h"
#include "asterfort/rcvalb.h"
#include "jeveux.h"
!
! --------------------------------------------------------------------------------------------------
!  HHO
!  Mechanics - MASS_MECA
!
! In  option           : name of option to compute
! In  nomte            : type of finite element
! --------------------------------------------------------------------------------------------------
    character(len=16) :: nomte, nomopt
!
! --- Local variables
!
    type(HHO_Data) :: hhoData
    type(HHO_Cell) :: hhoCell
    type(HHO_Quadrature) :: hhoQuadCellMass
    integer(kind=8) :: cbs, fbs, total_dofs, npg
    integer(kind=8) :: jmate, icodre(1)
    character(len=8), parameter :: fami = 'MASS'
    character(len=16) :: phenom
    real(kind=8) :: rho(1)
    type(HHO_matrix) :: mass, stab
!
! --- Get HHO informations
!
    call hhoInfoInitCell(hhoCell, hhoData)
!
! --- Get element parameters
!
    call elrefe_info(fami=fami, npg=npg)
!
! --- Number of dofs
    call hhoMecaDofs(hhoCell, hhoData, cbs, fbs, total_dofs)
    ASSERT(cbs <= MSIZE_CELL_VEC)
    ASSERT(fbs <= MSIZE_FACE_VEC)
    ASSERT(total_dofs <= MSIZE_TDOFS_VEC)
!
! --- Initialize quadrature for the rigidity
!
    call hhoQuadCellMass%initCell(hhoCell, npg)
!
! --- Compute local contribution
!
    call hhoLocalMassMeca(hhoCell, hhoData, hhoQuadCellMass, fami, mass)
!
    if (nomopt .eq. 'MASS_MECA_EXPLI' .or. &
        nomopt .eq. 'MASS_MECA_DIAG') then

        call hhoInitFacesOfCell(hhoCell)
!
        call jevech('PMATERC', 'L', jmate)
        call rccoma(zi(jmate), 'ELAS', 1, phenom, icodre(1))

        call rcvalb("FPG1", 1, 1, '+', zi(jmate), &
                    ' ', phenom, 0, ' ', [0.d0], &
                    1, 'RHO', rho, icodre(1), 1)
!
        call dgStabVec(hhoCell, hhoData, stab)
        ! in the stabilisation, the scaling is hF^-1
        ! so we add += rho*hT * (hT/hF)*(uT-uF, vT-vF)_F
        call mass%add(stab, rho(1)*hhoCell%diameter*hhoCell%diameter)
        call stab%free()
!
    end if
!
! --- Save matrix
!
    call mass%write('PMATUUR', ASTER_TRUE)
    call mass%free()
!
end subroutine
