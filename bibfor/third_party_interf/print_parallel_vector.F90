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
subroutine print_parallel_vector(vec_name)
#include "asterf_types.h"
    implicit none
#include "asterc/asmpi_comm.h"
#include "asterf_config.h"
#include "asterf_debug.h"
#include "asterf.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/create_graph_comm.h"
#include "asterfort/crnustd.h"
#include "asterfort/dismoi.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jeexin.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jenuno.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/jexnum.h"
#include "asterfort/nbec.h"
#include "asterfort/wkvect.h"
#include "jeveux.h"
#include "MeshTypes_type.h"
!
    character(len=19), intent(in) :: vec_name
#if defined(ASTER_HAVE_MPI)
!
    integer(kind=8) :: rang, nbproc
    integer(kind=8) :: iaux
    integer(kind=8) :: jprddl, jnequ, nloc, nl, ili, iret
    integer(kind=8) :: nuno1, nucmp1
    aster_logical :: l_parallel_mesh
    integer(kind=8), pointer :: v_nuls(:) => null()
    integer(kind=8), pointer :: v_deeg(:) => null()
    real(kind=8), pointer :: vector(:) => null()
!
    mpi_int :: mrank, msize, mpicou
!
    character(len=8) :: mesh
    character(len=19) :: nume_equa
!
!----------------------------------------------------------------------
!
!   Print the values of a parallel vector in a file for each process
!   (for debugging purposes)
!
!----------------------------------------------------------------------
!
!---- FONCTION D ACCES AUX ELEMENTS DES CHAMPS PRNO DES S.D. LIGREL
!     REPERTORIEES DANS LE CHAMP LILI DE NUME_DDL ET A LEURS ADRESSES
!     ZZPRNO(ILI,NUNOEL,1) = NUMERO DE L'EQUATION ASSOCIEES AU 1ER DDL
!                            DU NOEUD NUNOEL DANS LA NUMEROTATION LOCALE
!                            AU LIGREL ILI DE .LILI
!     ZZPRNO(ILI,NUNOEL,2) = NOMBRE DE DDL PORTES PAR LE NOEUD NUNOEL
!     ZZPRNO(ILI,NUNOEL,2+1) = 1ER CODE
!     ZZPRNO(ILI,NUNOEL,2+NEC) = NEC IEME CODE
!
#define zzprno(ili, nunoel, l) zi(idprn1 - 1 + zi(idprn2 + ili - 1) + (nunoel - 1)*(nec + 2) + l-1)
!
    call jemarq()
!
    call dismoi('NUME_EQUA', vec_name, 'CHAM_NO', repk=nume_equa)

    call dismoi('NOM_MAILLA', nume_equa, 'NUME_EQUA', repk=mesh)

    l_parallel_mesh = isParallelMesh(mesh)
    ASSERT(l_parallel_mesh)
!
    call asmpi_comm('GET', mpicou)
!
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
!
    call jeveuo(nume_equa//'.PDDL', 'L', jprddl)
    call jeveuo(nume_equa//'.NEQU', 'L', jnequ)
    nloc = zi(jnequ)
!
    call jeexin(nume_equa//'.NULS', iret)
    if (iret == 0) then
        call crnustd(nume_equa)
    end if
    call jeveuo(nume_equa//'.NULS', 'L', vi=v_nuls)
    call jeveuo(nume_equa//'.DEEG', 'L', vi=v_deeg)
    call jeveuo(vec_name//'.VALE', 'L', vr=vector)
    do iaux = 1, nloc
        if (zi(jprddl+iaux-1) .eq. rang) then
            nuno1 = v_deeg(2*(iaux-1)+1)
            nucmp1 = v_deeg(2*(iaux-1)+2)
            write (30+rang, *) nuno1, nucmp1, v_nuls(iaux), vector(iaux)
            !,zi( - 1 + iaux)
        end if
    end do
    flush (30+rang)

    call jedema()
#endif
!
end subroutine
