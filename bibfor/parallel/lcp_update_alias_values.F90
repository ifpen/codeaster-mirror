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
#include "asterc/asmpi_sendrecv_i.h"
#include "asterc/asmpi_sendrecv_r.h"
#include "asterf_config.h"
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/create_graph_comm.h"
#include "asterfort/dismoi.h"
#include "asterfort/exisdg.h"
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
! equation (same node, same component).
!
! Point to point communications through the joints of each LIGREL_CP:
!   - .SEND: local ids of the physical nodes owned by this proc,
!   - .RECV: -(id of the virtual node in the LIGREL_CP) for the aliases on this proc.
! All the LIGREL_CP share the PRNO of the reference one (.REFP): the id of a virtual node
! in this PRNO is given by .CRCO.
! For each joint, the owner sends the encoded components of its nodes (PRNO) and the
! values of their dofs: each alias dof gets the value of the same component.
!
! It must be called by all the procs sharing a LIGREL_CP.
!
! In  nume_equa : name of the NUME_EQUA
! IO  vale      : vector of values on the local equations
!
! --------------------------------------------------------------------------------------------------
!
#ifdef ASTER_HAVE_MPI
    integer(kind=8) :: nbLigrTot, iLigrT, ili, ili2, iret, nec, gd
    integer(kind=8) :: nb_comm, i_join, domj_i, numpro, numpr2
    integer(kind=8) :: nbnoee, nbnoer, jaux, numnoe, iddl, nbddl, iad, ieq, icmp, iec
    integer(kind=8) :: idprn1, idprn2, iret1, iret2, nbvale, nbvalr, ipos, jpos, ncrco
    mpi_int :: mpicou, tag4, numpr4, n4e, n4r
    character(len=8) :: mesh
    character(len=19) :: nomlig, comm_name, tag_name, joints, numeq
    character(len=24) :: domj, send, recv, gcom, pgid
    character(len=32) :: nojoie, nojoir
    aster_logical :: lligrel_cp
    integer(kind=8), pointer :: v_lilt(:) => null()
    integer(kind=8), pointer :: v_refp(:) => null()
    integer(kind=8), pointer :: v_nueq(:) => null()
    integer(kind=8), pointer :: v_deeq(:) => null()
    integer(kind=8), pointer :: v_crco(:) => null()
    integer(kind=8), pointer :: v_comm(:) => null()
    integer(kind=8), pointer :: v_tag(:) => null()
    integer(kind=8), pointer :: v_dom(:) => null()
    integer(kind=8), pointer :: v_gco(:) => null()
    integer(kind=8), pointer :: v_joie(:) => null()
    integer(kind=8), pointer :: v_joir(:) => null()
    integer(kind=8), pointer :: v_codee(:) => null()
    integer(kind=8), pointer :: v_coder(:) => null()
    integer(kind=8), pointer :: v_posr(:) => null()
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
    call jeveuo(numeq//'.LILT', 'L', vi=v_lilt)
    call jelira(numeq//'.LILT', 'LONMAX', ival=nbLigrTot)
    call jeveuo(numeq//'.REFP', 'L', vi=v_refp)
    call jeveuo(numeq//'.NUEQ', 'L', vi=v_nueq)
    call jeveuo(numeq//'.DEEQ', 'L', vi=v_deeq)
    call jeveuo(numeq//'.PRNO', 'L', idprn1)
    call jeveuo(jexatr(numeq//'.PRNO', 'LONCUM'), 'L', idprn2)
    call dismoi('NUM_GD_SI', numeq, 'NUME_EQUA', repi=gd)
    nec = nbec(gd)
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
! ----- Id of the virtual nodes of this LIGREL_CP in the PRNO of the reference one
        ncrco = 0
        call jeexin(jexnum(numeq//'.CRCO', ili), iret)
        if (iret .ne. 0) then
            call jelira(jexnum(numeq//'.CRCO', ili), 'LONMAX', ncrco)
            if (ncrco .gt. 0) then
                call jeveuo(jexnum(numeq//'.CRCO', ili), 'L', vi=v_crco)
            end if
        end if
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
! ------------- Physical nodes owned by this proc: encoded components and values
                nbnoee = 0
                nbvale = 0
                nojoie = jexnum(send, domj_i)
                call jeexin(nojoie, iret1)
                if (iret1 .ne. 0) then
                    call jeveuo(nojoie, 'L', vi=v_joie)
                    call jelira(nojoie, 'LONMAX', nbnoee)
                    do jaux = 1, nbnoee
                        nbvale = nbvale+zzprno(1, v_joie(jaux), 2)
                    end do
                end if
                call wkvect('&&LCPUAV.CODEE', 'V V I', max(1, nbnoee*nec), vi=v_codee)
                call wkvect('&&LCPUAV.BUFE', 'V V R', max(1, nbvale), vr=v_bufe)
                ipos = 0
                do jaux = 1, nbnoee
                    numnoe = v_joie(jaux)
                    do iec = 1, nec
                        v_codee((jaux-1)*nec+iec) = zzprno(1, numnoe, 2+iec)
                    end do
                    iad = zzprno(1, numnoe, 1)
                    nbddl = zzprno(1, numnoe, 2)
                    do iddl = 1, nbddl
                        v_bufe(ipos+iddl) = vale(v_nueq(iad+iddl-1))
                    end do
                    ipos = ipos+nbddl
                end do
!
! ------------- Aliases on this proc: receive the encoded components of the owner's nodes
                nbnoer = 0
                nojoir = jexnum(recv, domj_i)
                call jeexin(nojoir, iret2)
                if (iret2 .ne. 0) then
                    call jeveuo(nojoir, 'L', vi=v_joir)
                    call jelira(nojoir, 'LONMAX', nbnoer)
                end if
                call wkvect('&&LCPUAV.CODER', 'V V I', max(1, nbnoer*nec), vi=v_coder)
!
                n4e = to_mpi_int(nbnoee*nec)
                n4r = to_mpi_int(nbnoer*nec)
                call asmpi_sendrecv_i(v_codee, n4e, numpr4, tag4, &
                                      v_coder, n4r, numpr4, tag4, mpicou)
!
! ------------- Position of the values of each owner's node in the received buffer
                call wkvect('&&LCPUAV.POSR', 'V V I', max(1, nbnoer), vi=v_posr)
                nbvalr = 0
                do jaux = 1, nbnoer
                    v_posr(jaux) = nbvalr
                    do icmp = 1, 30*nec
                        if (exisdg(v_coder((jaux-1)*nec+1:jaux*nec), icmp)) nbvalr = nbvalr+1
                    end do
                end do
                call wkvect('&&LCPUAV.BUFR', 'V V R', max(1, nbvalr), vr=v_bufr)
!
                n4e = to_mpi_int(nbvale)
                n4r = to_mpi_int(nbvalr)
                call asmpi_sendrecv_r(v_bufe, n4e, numpr4, tag4, &
                                      v_bufr, n4r, numpr4, tag4, mpicou)
!
! ------------- Values of the aliases: same component on the owner's node
                do jaux = 1, nbnoer
                    numnoe = -v_joir(jaux)
                    if (ncrco .gt. 0) then
                        ASSERT(numnoe .ge. 1 .and. numnoe .le. ncrco)
                        numnoe = v_crco(numnoe)
                    end if
                    iad = zzprno(ili2, numnoe, 1)
                    nbddl = zzprno(ili2, numnoe, 2)
                    do iddl = 1, nbddl
                        ieq = v_nueq(iad+iddl-1)
                        icmp = v_deeq(2*(ieq-1)+2)
                        if (icmp .le. 0) cycle
                        if (.not. exisdg(v_coder((jaux-1)*nec+1:jaux*nec), icmp)) cycle
                        jpos = 0
                        do iec = 1, icmp
                            if (exisdg(v_coder((jaux-1)*nec+1:jaux*nec), iec)) jpos = jpos+1
                        end do
                        vale(ieq) = v_bufr(v_posr(jaux)+jpos)
                    end do
                end do
!
                call jedetr('&&LCPUAV.CODEE')
                call jedetr('&&LCPUAV.CODER')
                call jedetr('&&LCPUAV.BUFE')
                call jedetr('&&LCPUAV.BUFR')
                call jedetr('&&LCPUAV.POSR')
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
