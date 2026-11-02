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

subroutine apalmc(kptsc)
!
#include "asterf_types.h"
#include "asterf_petsc.h"
!
    use aster_petsc_module
    use petsc_data_module
    implicit none

#include "jeveux.h"
#include "asterc/asmpi_comm.h"
#include "asterfort/apbloc.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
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
!  PREALLOCATION DANS LE CAS GENERAL
!
!----------------------------------------------------------------
!
#ifdef ASTER_HAVE_PETSC
!
!     VARIABLES LOCALES
    integer(kind=8) :: rang, nbproc
    integer(kind=8) :: nsmdi, nsmhc, nz, bs, nblloc2
    mpi_int :: mpicou
    integer(kind=8), pointer :: smdi(:) => null()
    integer(kind=4), pointer :: smhc(:) => null()
!
    character(len=19) :: nomat, nosolv
    character(len=14) :: nonu
!
!----------------------------------------------------------------
!     Variables PETSc
    PetscInt :: low2, high2
    PetscErrorCode ::  ierr
    integer(kind=8) :: neq
    Vec :: vtmp
    Mat :: a
    mpi_int :: mrank, msize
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
    call jeveuo(nonu//'.SMOS.SMDI', 'L', vi=smdi)
    call jelira(nonu//'.SMOS.SMDI', 'LONMAX', nsmdi)
    call jeveuo(nonu//'.SMOS.SMHC', 'L', vi4=smhc)
    call jelira(nonu//'.SMOS.SMHC', 'LONMAX', nsmhc)
    neq = nsmdi
    nz = smdi(neq)
!
    call apbloc(kptsc)
    bs = tblocs(kptsc)

    ASSERT(bs .ge. 1)
    ASSERT(mod(neq, bs) .eq. 0)

!
!     -- RECUPERE LE RANG DU PROCESSUS ET LE NB DE PROCS
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
!
!     low2  DONNE LA PREMIERE LIGNE STOCKEE LOCALEMENT
!     high2 DONNE LA PREMIERE LIGNE STOCKEE PAR LE PROCESSUS DE (RANG+1)
!     *ATTENTION* CES INDICES COMMENCENT A ZERO (CONVENTION C DE PETSc)
!
!     ON EST OBLIGE DE PASSER PAR UN VECTEUR TEMPORAIRE CONSTRUIT
!     PAR MORCEAUX POUR OBTENIR LE BON DECOUPAGE PAR BLOC
    call VecCreate(mpicou, vtmp, ierr)
    ASSERT(ierr .eq. 0)
    call VecSetBlockSize(vtmp, to_petsc_int(bs), ierr)
    ASSERT(ierr .eq. 0)
    call VecSetSizes(vtmp, PETSC_DECIDE, to_petsc_int(neq), ierr)
    ASSERT(ierr .eq. 0)
    call VecSetType(vtmp, VECMPI, ierr)
    ASSERT(ierr .eq. 0)
!
    call VecGetOwnershipRange(vtmp, low2, high2, ierr)
    ASSERT(ierr .eq. 0)
    call VecDestroy(vtmp, ierr)
    ASSERT(ierr .eq. 0)

!   -- NB DE LIGNES QUE L'ON STOCKE LOCALEMENT
    nblloc2 = high2-low2
!
    call MatCreate(mpicou, a, ierr)
    ASSERT(ierr .eq. 0)
    call MatSetSizes(a, to_petsc_int(nblloc2), to_petsc_int(nblloc2), &
                     to_petsc_int(neq), to_petsc_int(neq), &
                     ierr)
    ASSERT(ierr .eq. 0)
!
    call MatSetBlockSize(a, to_petsc_int(bs), ierr)
    ASSERT(ierr .eq. 0)

    if (nbproc .eq. 1) then
        call MatSetType(a, MATSEQAIJ, ierr)
        ASSERT(ierr .eq. 0)
    else
        call MatSetType(a, MATMPIAIJ, ierr)
        ASSERT(ierr .eq. 0)
    end if
!
    ap(kptsc) = a

    call jedema()
!
#else
    integer(kind=8) :: idummy
    idummy = kptsc
#endif
!
end subroutine
