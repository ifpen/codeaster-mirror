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

subroutine apalmd(kptsc)
!
#include "asterf_types.h"
#include "asterf_petsc.h"
!
!
    use aster_petsc_module
    use petsc_data_module

    implicit none

#include "jeveux.h"
#include "asterf_debug.h"
#include "asterc/asmpi_comm.h"
#include "asterfort/apbloc.h"
#include "asterfort/asmpi_comm_point.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/codent.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/wkvect.h"
    integer(kind=8) :: kptsc
!----------------------------------------------------------------
!
!  CREATION DE LA MATRICE PETSC (INSTANCE NUMERO KPTSC)
!  PREALLOCATION DANS LE CAS MATR_DISTRIBUEE
!
!----------------------------------------------------------------
!
#ifdef ASTER_HAVE_PETSC
!
!     VARIABLES LOCALES
    integer(kind=8) :: rang, nbproc, jnbjoi, nbjoin, jnequ, jnequl, jnugll
    integer(kind=8) :: nsmdi, nsmhc, nz, jprddl, nloc, nglo, jcoll
    integer(kind=8) :: jsmdi, jsmhc, ndprop, procol
    mpi_int :: mpicou
!
    PetscInt, parameter :: one = to_petsc_int(1)
!
    character(len=14) :: nonu
    character(len=19) :: nomat, nosolv
!
!----------------------------------------------------------------
!     Variables PETSc
    PetscInt :: low, high
    PetscErrorCode ::  ierr
    integer(kind=8) :: neql, neqg, bs
    Vec :: tmp
    mpi_int :: mrank, msize
!----------------------------------------------------------------
    call jemarq()
!
!   -- COMMUNICATEUR MPI DE TRAVAIL
    call asmpi_comm('GET', mpicou)
!
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
    DEBUG_MPI('apalmd', rang, nbproc)
!
!     -- LECTURE DU COMMUN
    nomat = nomat_courant
    nonu = nonu_courant
    nosolv = nosols(kptsc)
!
    call jeveuo(nonu//'.NUML.JOIN', 'L', jnbjoi)
    call jelira(nonu//'.NUML.JOIN', 'LONMAX', nbjoin)
!
    call jeveuo(nonu//'.SMOS.SMDI', 'L', jsmdi)
    call jelira(nonu//'.SMOS.SMDI', 'LONMAX', nsmdi)
    call jeveuo(nonu//'.SMOS.SMHC', 'L', jsmhc)
    call jelira(nonu//'.SMOS.SMHC', 'LONMAX', nsmhc)
    nz = zi(jsmdi-1+nsmdi)
!
    call apbloc(kptsc)
    bs = tblocs(kptsc)
    ASSERT(bs .ge. 1)
!
    call jeveuo(nonu//'.NUME.NEQU', 'L', jnequ)
    call jeveuo(nonu//'.NUML.NEQU', 'L', jnequl)
    call jeveuo(nonu//'.NUML.NLGP', 'L', jnugll)
    call jeveuo(nonu//'.NUML.PDDL', 'L', jprddl)
!
    nloc = zi(jnequl)
    nglo = zi(jnequ)
    neqg = nglo
    neql = nloc
!
    ndprop = 0
!
    do jcoll = 1, nloc
        procol = zi(jprddl-1+jcoll)
        if (procol .eq. rang) ndprop = ndprop+one
    end do
    call VecCreateMPI(mpicou, to_petsc_int(ndprop), to_petsc_int(neqg), tmp, ierr)
    ASSERT(ierr .eq. 0)
!
    call VecGetOwnershipRange(tmp, low, high, ierr)
    ASSERT(ierr .eq. 0)
    call VecDestroy(tmp, ierr)
    ASSERT(ierr .eq. 0)
!
!
    call MatCreate(mpicou, ap(kptsc), ierr)
    ASSERT(ierr .eq. 0)
    call MatSetSizes(ap(kptsc), to_petsc_int(ndprop), to_petsc_int(ndprop), &
                     to_petsc_int(neqg), to_petsc_int(neqg), ierr)
    ASSERT(ierr .eq. 0)
    call MatSetType(ap(kptsc), MATMPIAIJ, ierr)
    ASSERT(ierr .eq. 0)
!
    call MatSetBlockSize(ap(kptsc), to_petsc_int(bs), ierr)
    ASSERT(ierr .eq. 0)
!
!
    call jedema()
!
#else
    integer(kind=8) :: idummy
    idummy = kptsc
#endif
!
end subroutine
