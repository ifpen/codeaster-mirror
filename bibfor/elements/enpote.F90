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
subroutine enpote(materPara, &
                  nno, ndim, nbsig, npg, &
                  jvGaussWeight, jvBaseFunc, jvDBaseFunc, &
                  nodeCoor, nodeDisp, &
                  time, nharm, &
                  enerPote)
!
    use BehaviourStrain_type
    use MaterialPara_module
    use MaterialPara_type
    implicit none
!
#include "asterfort/assert.h"
#include "asterfort/bmatmc.h"
#include "asterfort/dmatmc.h"
#include "asterfort/epstmc.h"
#include "asterfort/Behaviour_type.h"
#include "FE_module.h"
#include "MeshTypes_type.h"
!
    type(Material_Para), intent(inout) :: materPara
    integer(kind=8), intent(in) :: nno, ndim, nbsig, npg
    integer(kind=8), intent(in) :: jvGaussWeight, jvBaseFunc, jvDBaseFunc
    real(kind=8), intent(in) :: nodeCoor(ndim*nno), nodeDisp(ndim*nno)
    real(kind=8), intent(in) :: time, nharm
    real(kind=8), intent(out) :: enerPote
!
! --------------------------------------------------------------------------------------------------
!
! Elementary computation
!
! Potential energy for iso-parametric elements: 1/2 (EPSI-EPSI_THER)^T.D.(EPSI-EPSI_THER)
!
! --------------------------------------------------------------------------------------------------
!
! IO  materPara        : parameters of material
! In  nno              : number of nodes
! In  ndim             : dimension of space
! In  nbsig            : number of components of stresses
! In  npg              : number of integration points
! In  jvGaussWeight    : JEVEUX address for weight of integration points
! In  jvBaseFunc       : JEVEUX address for shape functions
! In  jvDBaseFunc      : JEVEUX address for derivative of shape functions
! In  nodeCoor         : coordinates of nodes
! In  nodeDisp         : displacements of nodes
! In  time             : current time
! In  nharm            : Fourier mode
! Out enerPote         : potential energy
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8), parameter :: ksp = 1
    integer(kind=8) :: kpg, iDof, iSigm, jSigm
    real(kind=8) :: b(6*MAX_BV_CG), d(36), jacob, enerKpg
    real(kind=8) :: epsi(6), epsiTher(6)
    type(All_Varc_Strain) :: allVarcStrain
!
! --------------------------------------------------------------------------------------------------
!
    ASSERT(nbsig .le. 6)
    ASSERT(nno .le. MT_NNOMAX)
    enerPote = 0.d0
!
    do kpg = 1, npg
        call initParaPoin(kpg, ksp, materPara)
        call bmatmc(kpg, nbsig, nodeCoor, &
                    jvGaussWeight, jvBaseFunc, jvDBaseFunc, &
                    nno, nharm, jacob, b)
        call dmatmc(materPara, '+', time, &
                    nbsig, d)

! ----- Elastic strains (shear components are doubled)
        call epstmc(materPara, '+', time, ndim, &
                    VARC_STRAIN_TEMP, allVarcStrain, &
                    epsiTher)
        epsi(1:3) = -epsiTher(1:3)
        epsi(4:6) = -2.d0*epsiTher(4:6)
        do iDof = 1, ndim*nno
            do iSigm = 1, nbsig
                epsi(iSigm) = epsi(iSigm)+b(iSigm+nbsig*(iDof-1))*nodeDisp(iDof)
            end do
        end do

! ----- Energy
        enerKpg = 0.d0
        do jSigm = 1, nbsig
            do iSigm = 1, nbsig
                enerKpg = enerKpg+epsi(iSigm)*d(iSigm+nbsig*(jSigm-1))*epsi(jSigm)
            end do
        end do
        enerPote = enerPote+0.5d0*enerKpg*jacob
    end do
!
end subroutine
