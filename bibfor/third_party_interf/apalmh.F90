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

! This file is part of code_aster.
!
!
! code_aster is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
! --------------------------------------------------------------------

subroutine apalmh(kptsc)
!
#include "asterf_types.h"
#include "asterf_petsc.h"
!
!
    use aster_petsc_module
    use petsc_data_module
    implicit none

#include "jeveux.h"
#include "asterc/ismaem.h"
#include "asterfort/apbloc.h"
#include "asterfort/assert.h"
#include "asterc/asmpi_comm.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jeexin.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/wkvect.h"
#include "asterfort/asmpi_info.h"
    integer(kind=8) :: kptsc
!----------------------------------------------------------------
!
!  CREATION DE LA MATRICE PETSC (INSTANCE NUMERO KPTSC)
!  PREALLOCATION DANS LE CAS GENERAL
!
!----------------------------------------------------------------
!
#ifdef ASTER_HAVE_PETSC
!
!     VARIABLES LOCALES
    integer(kind=8) :: nsmdi, nsmhc, ndprop, nz, bs
    integer(kind=8) :: jsmdi, jsmhc, jnequ, jprddl, jcoll
    integer(kind=8) :: rang, nbproc, nloc, nglo, procol
!
    mpi_int :: mrank, msize, mpicou
!
    character(len=19) :: nomat, nosolv
    character(len=14) :: nonu
!
!
!----------------------------------------------------------------
!     Variables PETSc
    PetscErrorCode  :: ierr
    PetscInt :: neql, neqg
    Mat :: a
!----------------------------------------------------------------
    call jemarq()
!
!   -- COMMUNICATEUR MPI DE TRAVAIL
    call asmpi_comm('GET', mpicou)
!
!     -- LECTURE DU COMMUN
    nomat = nomat_courant
    nonu = nonu_courant
    nosolv = nosols(kptsc)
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

    call jeveuo(nonu//'.NUME.NEQU', 'L', jnequ)
    call jeveuo(nonu//'.NUME.PDDL', 'L', jprddl)
    nloc = zi(jnequ)
    nglo = zi(jnequ+1)
    neqg = to_petsc_int(nglo)
    neql = to_petsc_int(nloc)
!
#if ASTER_PETSC_INT_SIZE == 4
! maximum number of equation with short integer - use long int to remove this limit
    ASSERT(neqg <= huge(neqg))
#endif
!
!     -- RECUPERE LE RANG DU PROCESSUS ET LE NB DE PROCS
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
!
    ndprop = 0
    do jcoll = 1, nloc
        procol = zi(jprddl-1+jcoll)
        if (procol .eq. rang) then
            ndprop = ndprop+1
        end if
    end do

    call MatCreate(mpicou, a, ierr)
    ASSERT(ierr .eq. 0)
    call MatSetSizes(a, to_petsc_int(ndprop), to_petsc_int(ndprop), &
                     to_petsc_int(neqg), to_petsc_int(neqg), &
                     ierr)
    ASSERT(ierr .eq. 0)
!
    call MatSetBlockSize(a, to_petsc_int(bs), ierr)
    ASSERT(ierr .eq. 0)
!
    call MatSetType(a, MATMPIAIJ, ierr)
    ASSERT(ierr .eq. 0)
!
    ap(kptsc) = a
!
    call jedema()
!
#else
    integer(kind=8) :: idummy
    idummy = kptsc
#endif

end subroutine
