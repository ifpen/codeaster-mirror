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
subroutine lcp_update_alias_values(nume_equa, vale)
!
    implicit none
!
#include "asterc/asmpi_allgather_i.h"
#include "asterc/asmpi_allgatherv_i.h"
#include "asterc/asmpi_comm.h"
#include "asterf_config.h"
#include "asterf_types.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/bsearch.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jeexin.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/uttrii.h"
#include "jeveux.h"
!
    character(len=*), intent(in) :: nume_equa
    real(kind=8), intent(inout) :: vale(*)
!
! --------------------------------------------------------------------------------------------------
!
! HPC - LIGREL_CP (coupling/contact finite element descriptors)
!
! The virtual nodes of a LIGREL_CP are aliases of physical nodes owned by another
! subdomain: their dofs are distinct local equations which share the global equation
! of the physical dof of the owner.
! This routine copies, for each alias equation, the value of the physical equation which
! has the same global equation number (.NULG), as given by its owner (.PDDL).
!
! The joints of the LIGREL_CP are not used on purpose: they may be not consistent with the
! global numbering (for instance in contact, after a new pairing).
!
! It must be called by all procs.
!
! In  nume_equa : name of the NUME_EQUA
! IO  vale      : vector of values on the local equations
!
! --------------------------------------------------------------------------------------------------
!
#ifdef ASTER_HAVE_MPI
    integer(kind=8) :: rang, nbproc, iret, neq, ieq, nalias, iproc, ntot, nuniq, pos
    mpi_int :: mrank, msize, mpicou
    mpi_int, parameter :: mpi_one = to_mpi_int(1)
    character(len=8) :: mesh
    character(len=19) :: numeq
    integer(kind=8), pointer :: v_nequ(:) => null()
    integer(kind=8), pointer :: v_nulg(:) => null()
    integer(kind=8), pointer :: v_pddl(:) => null()
    integer(kind=8), pointer :: v_deeq(:) => null()
    character(len=24), pointer :: v_refn(:) => null()
    integer(kind=8), pointer :: v_alias(:) => null()
    integer(kind=8), pointer :: v_nbalias(:) => null()
    integer(kind=8), pointer :: v_req(:) => null()
    real(kind=8), pointer :: v_ans(:) => null()
    mpi_int, pointer :: v_count(:) => null()
    mpi_int, pointer :: v_displ(:) => null()
!
    call jemarq()
!
    numeq = nume_equa
    call jeveuo(numeq//'.REFN', 'L', vk24=v_refn)
    mesh = v_refn(1) (1:8)
    if (.not. isParallelMesh(mesh)) goto 999
!
    call asmpi_comm('GET', mpicou)
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
    if (nbproc .eq. 1) goto 999
!
    call jeveuo(numeq//'.NEQU', 'L', vi=v_nequ)
    neq = v_nequ(1)
    call jeveuo(numeq//'.DEEQ', 'L', vi=v_deeq)
    call jeexin(numeq//'.NULG', iret)
    ASSERT(iret .ne. 0)
    call jeveuo(numeq//'.NULG', 'L', vi=v_nulg)
    call jeveuo(numeq//'.PDDL', 'L', vi=v_pddl)
!
! - Local alias equations: physical dof (cmp > 0) on a virtual node (node < 0)
!
    nalias = 0
    do ieq = 1, neq
        if (v_deeq(2*(ieq-1)+1) .lt. 0 .and. v_deeq(2*(ieq-1)+2) .gt. 0) then
            nalias = nalias+1
        end if
    end do
    AS_ALLOCATE(vi=v_alias, size=max(1_8, nalias))
    nalias = 0
    do ieq = 1, neq
        if (v_deeq(2*(ieq-1)+1) .lt. 0 .and. v_deeq(2*(ieq-1)+2) .gt. 0) then
            nalias = nalias+1
            v_alias(nalias) = v_nulg(ieq)
        end if
    end do
!
! - Gather the global equations of the aliases of all procs
!
    AS_ALLOCATE(vi=v_nbalias, size=nbproc)
    call asmpi_allgather_i([nalias], mpi_one, v_nbalias, mpi_one, mpicou)
    AS_ALLOCATE(vi4=v_count, size=nbproc)
    AS_ALLOCATE(vi4=v_displ, size=nbproc)
    ntot = 0
    do iproc = 1, nbproc
        v_count(iproc) = to_mpi_int(v_nbalias(iproc))
        v_displ(iproc) = to_mpi_int(ntot)
        ntot = ntot+v_nbalias(iproc)
    end do
    if (ntot .eq. 0) goto 998
!
    AS_ALLOCATE(vi=v_req, size=ntot)
    call asmpi_allgatherv_i(v_alias, to_mpi_int(nalias), v_req, v_count, v_displ, mpicou)
    nuniq = ntot
    call uttrii(v_req, nuniq)
!
! - The owner of each requested global equation gives its value
!
    AS_ALLOCATE(vr=v_ans, size=nuniq)
    v_ans(:) = 0.d0
    do ieq = 1, neq
        if (v_pddl(ieq) .ne. rang) cycle
        if (v_deeq(2*(ieq-1)+1) .le. 0) cycle
        pos = bsearch(v_nulg(ieq), nuniq, v_req)
        if (pos .gt. 0) v_ans(pos) = vale(ieq)
    end do
    call asmpi_comm_vect('MPI_SUM', 'R', nbval=nuniq, vr=v_ans)
!
! - Values of the aliases
!
    do ieq = 1, neq
        if (v_deeq(2*(ieq-1)+1) .lt. 0 .and. v_deeq(2*(ieq-1)+2) .gt. 0) then
            pos = bsearch(v_nulg(ieq), nuniq, v_req)
            if (pos .gt. 0) vale(ieq) = v_ans(pos)
        end if
    end do
!
    AS_DEALLOCATE(vi=v_req)
    AS_DEALLOCATE(vr=v_ans)
998 continue
    AS_DEALLOCATE(vi=v_alias)
    AS_DEALLOCATE(vi=v_nbalias)
    AS_DEALLOCATE(vi4=v_count)
    AS_DEALLOCATE(vi4=v_displ)
!
999 continue
    call jedema()
!
#else
    character(len=1) :: kdummy
    kdummy = nume_equa(1:1)
    vale(1) = vale(1)
#endif
!
end subroutine
