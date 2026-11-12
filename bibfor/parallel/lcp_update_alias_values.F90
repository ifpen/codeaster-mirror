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
#include "asterc/asmpi_comm.h"
#include "asterc/asmpi_recv_r.h"
#include "asterc/asmpi_send_r.h"
#include "asterf_config.h"
#include "asterf_types.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/create_graph_comm.h"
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
#include "asterfort/jexnom.h"
#include "asterfort/jexnum.h"
#include "asterfort/nbec.h"
#include "asterfort/wkvect.h"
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
! This routine copies, for each alias equation, the value of the owner's physical
! equation (same node, same component). It must be called by all procs.
!
! In  nume_equa : name of the NUME_EQUA
! IO  vale      : vector of values on the local equations
!
! --------------------------------------------------------------------------------------------------
!
#ifdef ASTER_HAVE_MPI
    integer(kind=8) :: rang, nbproc, nbLigrTot, iLigrT, ili, ili2, iret, nec, gd
    integer(kind=8) :: nb_comm, i_join, domj_i, numpro, numpr2, ncmpmx
    integer(kind=8) :: nbnoee, nbnoer, jaux, numnoe, iddl, nbddl, iad, ieq, icmp
    integer(kind=8) :: idprn1, idprn2, iret1, iret2
    mpi_int :: mrank, msize, mpicou, tag4, numpr4, n4e, n4r
    character(len=8) :: mesh, k8bid
    character(len=19) :: nomlig, comm_name, tag_name, joints, numeq
    character(len=24) :: domj, send, recv, gcom, pgid
    character(len=32) :: nojoie, nojoir
    aster_logical :: lligrel_cp
    integer(kind=8), pointer :: v_lilt(:) => null()
    integer(kind=8), pointer :: v_refp(:) => null()
    integer(kind=8), pointer :: v_nueq(:) => null()
    integer(kind=8), pointer :: v_deeq(:) => null()
    integer(kind=8), pointer :: v_comm(:) => null()
    integer(kind=8), pointer :: v_tag(:) => null()
    integer(kind=8), pointer :: v_dom(:) => null()
    integer(kind=8), pointer :: v_gco(:) => null()
    integer(kind=8), pointer :: v_joie(:) => null()
    integer(kind=8), pointer :: v_joir(:) => null()
    integer(kind=4), pointer :: v_pgid(:) => null()
    real(kind=8), pointer :: v_bufe(:) => null()
    real(kind=8), pointer :: v_bufr(:) => null()
    character(len=24), pointer :: v_refn(:) => null()
    character(len=24), pointer :: tco(:) => null()
!
#define zzprno(ili, nunoel, l) zi(idprn1-1+zi(idprn2+ili-1)+(nunoel-1)*(nec+2)+l-1)
!
    call jemarq()
!
    numeq = nume_equa
    call jeveuo(numeq//'.REFN', 'L', vk24=v_refn)
    mesh = v_refn(1) (1:8)
    if (.not. isParallelMesh(mesh)) goto 999
    call jeexin(numeq//'.LILT', iret)
    if (iret .eq. 0) goto 999
    call jeexin(numeq//'.REFP', iret)
    if (iret .eq. 0) goto 999
!
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
    if (nbproc .eq. 1) goto 999
!
    call jeveuo(numeq//'.LILT', 'L', vi=v_lilt)
    call jelira(numeq//'.LILT', 'LONMAX', ival=nbLigrTot)
    call jeveuo(numeq//'.REFP', 'L', vi=v_refp)
    call jeveuo(numeq//'.NUEQ', 'L', vi=v_nueq)
    call jeveuo(numeq//'.DEEQ', 'L', vi=v_deeq)
    call jeveuo(numeq//'.PRNO', 'L', idprn1)
    call jeveuo(jexatr(numeq//'.PRNO', 'LONCUM'), 'L', idprn2)
    call dismoi('NUM_GD_SI', numeq, 'NUME_EQUA', repi=gd)
    nec = nbec(gd)
    call jelira(jexnum('&CATA.GD.NOMCMP', gd), 'LONMAX', ncmpmx, k8bid)
!
    comm_name = '&&LCPUAV.COMM'
    tag_name = '&&LCPUAV.TAG'
!
! - Same loop as in global_numbering_communicate (LIGREL_CP part)
!
    do iLigrT = 2, nbLigrTot
        if (v_lilt(iLigrT) .eq. -1) cycle
        ili = v_lilt(iLigrT)
        call jenuno(jexnum(numeq//'.LILI', ili), nomlig)
        lligrel_cp = ASTER_FALSE
        call jeexin(nomlig//'._TCO', iret)
        if (iret .ne. 0) then
            call jeveuo(nomlig//'._TCO', 'L', vk24=tco)
            lligrel_cp = (tco(1) .eq. 'LIGREL_CP')
        end if
        if (.not. lligrel_cp) cycle
        ili2 = v_refp(ili)
!
        call create_graph_comm(nomlig, 'LIGREL', nb_comm, comm_name, tag_name)
        if (nb_comm > 0) then
            call jeveuo(comm_name, 'L', vi=v_comm)
            call jeveuo(tag_name, 'L', vi=v_tag)
            call dismoi('JOINTS', nomlig, 'LIGREL', repk=joints, arret='F')
            domj = joints//'.DOMJ'
            send = joints//'.SEND'
            recv = joints//'.RECV'
            pgid = joints//'.PGID'
            gcom = joints//'.GCOM'
            call jeveuo(pgid, 'L', vi4=v_pgid)
            call jeveuo(domj, 'L', vi=v_dom)
            call jeveuo(gcom, 'L', vi=v_gco)
            mpicou = to_mpi_int(v_gco(1))
            do i_join = 1, nb_comm
                domj_i = v_comm(i_join)
                numpro = v_dom(domj_i)
                numpr2 = v_pgid(numpro+1)
                numpr4 = to_mpi_int(numpr2)
                tag4 = to_mpi_int(v_tag(i_join))
!
! ------------- Values of the physical dofs owned by this proc (all components)
                nojoie = jexnum(send, domj_i)
                call jeexin(nojoie, iret1)
                if (iret1 .ne. 0) then
                    call jeveuo(nojoie, 'L', vi=v_joie)
                    call jelira(nojoie, 'LONMAX', nbnoee)
                    call wkvect('&&LCPUAV.BUFE', 'V V R', max(1, nbnoee*ncmpmx), vr=v_bufe)
                    do jaux = 1, nbnoee
                        numnoe = v_joie(jaux)
                        iad = zzprno(1, numnoe, 1)
                        nbddl = zzprno(1, numnoe, 2)
                        do iddl = 1, nbddl
                            ieq = v_nueq(iad+iddl-1)
                            icmp = v_deeq(2*(ieq-1)+2)
                            ASSERT(icmp .ge. 1 .and. icmp .le. ncmpmx)
                            v_bufe((jaux-1)*ncmpmx+icmp) = vale(ieq)
                        end do
                    end do
                    n4e = to_mpi_int(nbnoee*ncmpmx)
                end if
!
! ------------- Values for the aliases (virtual nodes) of this proc
                nojoir = jexnum(recv, domj_i)
                call jeexin(nojoir, iret2)
                if (iret2 .ne. 0) then
                    call jeveuo(nojoir, 'L', vi=v_joir)
                    call jelira(nojoir, 'LONMAX', nbnoer)
                    call wkvect('&&LCPUAV.BUFR', 'V V R', max(1, nbnoer*ncmpmx), vr=v_bufr)
                    n4r = to_mpi_int(nbnoer*ncmpmx)
                end if
!
                if (rang .lt. numpro) then
                    if (iret1 .ne. 0) then
                        call asmpi_send_r(v_bufe, n4e, numpr4, tag4, mpicou)
                    end if
                    if (iret2 .ne. 0) then
                        call asmpi_recv_r(v_bufr, n4r, numpr4, tag4, mpicou)
                    end if
                else if (rang .gt. numpro) then
                    if (iret2 .ne. 0) then
                        call asmpi_recv_r(v_bufr, n4r, numpr4, tag4, mpicou)
                    end if
                    if (iret1 .ne. 0) then
                        call asmpi_send_r(v_bufe, n4e, numpr4, tag4, mpicou)
                    end if
                end if
!
                if (iret2 .ne. 0) then
                    do jaux = 1, nbnoer
                        numnoe = -v_joir(jaux)
                        iad = zzprno(ili2, numnoe, 1)
                        nbddl = zzprno(ili2, numnoe, 2)
                        do iddl = 1, nbddl
                            ieq = v_nueq(iad+iddl-1)
                            icmp = v_deeq(2*(ieq-1)+2)
                            ASSERT(icmp .ge. 1 .and. icmp .le. ncmpmx)
                            vale(ieq) = v_bufr((jaux-1)*ncmpmx+icmp)
                        end do
                    end do
                end if
                call jedetr('&&LCPUAV.BUFE')
                call jedetr('&&LCPUAV.BUFR')
            end do
        end if
        call jedetr(comm_name)
        call jedetr(tag_name)
    end do
!
999 continue
    call jedema()
#else
    character(len=1) :: kdummy
    kdummy = nume_equa(1:1)
    vale(1) = vale(1)
#endif
!
end subroutine
