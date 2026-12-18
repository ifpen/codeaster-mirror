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
subroutine peair1(mesh, nbma, lisma, aire, long)
    implicit none
#include "jeveux.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/infniv.h"
#include "asterfort/jeexin.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/jenuno.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnum.h"
#include "asterfort/normev.h"
#include "asterfort/provec.h"
#include "asterfort/utmess.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/as_allocate.h"
#include "blas/ddot.h"
#include "asterfort/int_to_char8.h"
!
    integer(kind=8) :: nbma, lisma(*)
    real(kind=8) :: aire, long
    character(len=8), intent(in) :: mesh
!
!
!     CALCUL DE L'AIRE_INTERNE A UN CONTOUR
!     IN : LISMA (NBMA) : LISTE DES NUMEROS DE MAILLES DU CONTOUR FERME
!     OUT : AIRE : AIRE DELIMITEE PAR LE CONTOUR
!     OUT : LONG : LONGUEUR DU CONTOUR
!
!
    integer(kind=8) :: jma, ifm, niv, ima, numa, ino, jno
    integer(kind=8) :: nutyma, nbel, jdno, nbext1, nbext2, iext1
    integer(kind=8) :: iext2, ni1, ni2, nj1, nj2, nbe, nj3, nj0, i
    integer(kind=8) :: rang, nbproc, nbma_int, no_1, no_2, ma_ext, iret, deca
    real(kind=8) :: orig(3), zero, vgn1(3), vn1n2(3), aire1, aire2, vgn3(3)
    real(kind=8) :: vn1n3(3)
    real(kind=8) :: xx1(3), xx2(3), xx3(3), xn(3), pv(3), xnorm, vn3n2(3)
    real(kind=8) :: vgn2(3)
    real(kind=8) :: x1, y1, z1, x2, y2, z2, xxl
    character(len=8) :: nomail, typel
    character(len=24) :: mlgcnx
    character(len=24) :: valk(2)
    integer(kind=8), pointer :: mailles(:) => null()
    integer(kind=8), pointer :: noeud1(:) => null()
    integer(kind=8), pointer :: noeud2(:) => null()
    real(kind=8), pointer :: vale(:) => null()
    integer(kind=8), pointer :: typmail(:) => null()
    integer(kind=8), pointer :: maex(:) => null()
    integer(kind=8), pointer :: nulg(:) => null()
    integer(kind=8), pointer :: lisma_int(:) => null()
    integer(kind=8), pointer :: nbma_proc(:) => null()
    integer(kind=8), pointer :: node_glob(:) => null()
    real(kind=8), pointer :: coor_glob(:) => null()
    blas_int :: b_incx, b_incy, b_n
    mpi_int :: mrank, msize
    aster_logical :: l_par
!
    call jemarq()
!
    call infniv(ifm, niv)
!
    zero = 0.0d0
    orig(1) = zero
    orig(2) = zero
    orig(3) = zero
!
    mlgcnx = mesh//'.CONNEX'
!
    call jeveuo(mesh//'.TYPMAIL', 'L', vi=typmail)
    call jeveuo(mesh//'.COORDO    .VALE', 'L', vr=vale)
    call jeexin(mesh//'.MAEX', iret)
    l_par = .false.
    if (iret .ne. 0) then
        call jeveuo(mesh//'.MAEX', 'L', vi=maex)
        call jeveuo(mesh//'.NUNOLG', 'L', vi=nulg)
        l_par = .true.
    end if
    AS_ALLOCATE(vi=lisma_int, size=max(1, nbma))
    call asmpi_info(rank=mrank, size=msize)
    rang = to_aster_int(mrank)
    nbproc = to_aster_int(msize)
    nbma_int = 0
    do ima = 1, nbma
        numa = lisma(ima)
        if (l_par) then
            if (maex(numa) .eq. rang) then
                nbma_int = nbma_int+1
                lisma_int(nbma_int) = numa
            end if
        else
            nbma_int = nbma_int+1
            lisma_int(nbma_int) = numa
        end if
    end do
!
    AS_ALLOCATE(vi=noeud1, size=max(1, nbma_int)*3)
!
!     VERIFICATION DU TYPE DES MAILLES ET STOCKAGE DES CONNECTIVITES
!
    long = 0.d0
    nbel = 0
    do ima = 1, nbma_int
        numa = lisma_int(ima)
!
!        TYPE DE LA MAILLE COURANTE :
!
        nutyma = typmail(numa)
        call jenuno(jexnum('&CATA.TM.NOMTM', nutyma), typel)
!
        if (typel(1:3) .ne. 'SEG') then
            nomail = int_to_char8(numa)
            valk(1) = nomail
            valk(2) = typel
            call utmess('F', 'UTILITY_1', nk=2, valk=valk)
        end if
        nbel = nbel+1
        call jeveuo(jexnum(mlgcnx, numa), 'L', jdno)
        noeud1(3*nbel-2) = zi(jdno)
        noeud1(3*nbel-1) = zi(jdno+1)
        if (typel(1:4) .eq. 'SEG3') then
            noeud1(3*nbel) = zi(jdno+2)
            x1 = vale(1+3*(zi(jdno)-1)+1-1)
            y1 = vale(1+3*(zi(jdno)-1)+2-1)
            z1 = vale(1+3*(zi(jdno)-1)+3-1)
            x2 = vale(1+3*(zi(jdno+2)-1)+1-1)
            y2 = vale(1+3*(zi(jdno+2)-1)+2-1)
            z2 = vale(1+3*(zi(jdno+2)-1)+3-1)
            xxl = (x1-x2)*(x1-x2)+(y1-y2)*(y1-y2)+(z1-z2)*(z1-z2)
            long = long+sqrt(xxl)
            x1 = vale(1+3*(zi(jdno+1)-1)+1-1)
            y1 = vale(1+3*(zi(jdno+1)-1)+2-1)
            z1 = vale(1+3*(zi(jdno+1)-1)+3-1)
            xxl = (x1-x2)*(x1-x2)+(y1-y2)*(y1-y2)+(z1-z2)*(z1-z2)
            long = long+sqrt(xxl)
        else
            x1 = vale(1+3*(zi(jdno)-1)+1-1)
            y1 = vale(1+3*(zi(jdno)-1)+2-1)
            z1 = vale(1+3*(zi(jdno)-1)+3-1)
            x2 = vale(1+3*(zi(jdno+1)-1)+1-1)
            y2 = vale(1+3*(zi(jdno+1)-1)+2-1)
            z2 = vale(1+3*(zi(jdno+1)-1)+3-1)
            xxl = (x1-x2)*(x1-x2)+(y1-y2)*(y1-y2)+(z1-z2)*(z1-z2)
            long = long+sqrt(xxl)
        end if
    end do
    ASSERT(nbma_int .eq. nbel)
!
!     EN PARALLELE, CHAQUE PROCESSUS RASSEMBLE LE CONTOUR COMPLET (EN NUMEROTATION GLOBALE)
!     LES NOEUDS SONT RENUMEROTES DANS LE CONTOUR
!
    if (l_par) then
        AS_ALLOCATE(vi=nbma_proc, size=nbproc)
        nbma_proc(rang+1) = nbma_int
        call asmpi_comm_vect('MPI_SUM', 'I', nbval=nbproc, vi=nbma_proc)
        deca = 3*sum(nbma_proc(1:rang))
        nbel = sum(nbma_proc(1:nbproc))
        AS_ALLOCATE(vi=node_glob, size=3*nbel)
        AS_ALLOCATE(vr=coor_glob, size=9*nbel)
        do ino = 1, 3*nbma_int
            if (noeud1(ino) .eq. 0) cycle
            node_glob(deca+ino) = nulg(noeud1(ino))+1
            do i = 1, 3
                coor_glob(3*(deca+ino-1)+i) = vale(3*(noeud1(ino)-1)+i)
            end do
        end do
        call asmpi_comm_vect('MPI_SUM', 'I', nbval=3*nbel, vi=node_glob)
        call asmpi_comm_vect('MPI_SUM', 'R', nbval=9*nbel, vr=coor_glob)
        call asmpi_comm_vect('MPI_SUM', 'R', scr=long)
        nbma_int = nbel
        vale => coor_glob
        AS_DEALLOCATE(vi=noeud1)
        AS_ALLOCATE(vi=noeud1, size=3*nbel)
        do ino = 1, 3*nbel
            if (node_glob(ino) .eq. 0) cycle
            do jno = 1, ino
                if (node_glob(jno) .eq. node_glob(ino)) exit
            end do
            noeud1(ino) = jno
        end do
        AS_DEALLOCATE(vi=node_glob)
        AS_DEALLOCATE(vi=nbma_proc)
    end if
    AS_ALLOCATE(vi=noeud2, size=nbma_int*3)
    AS_ALLOCATE(vi=mailles, size=nbma_int)
!
!     VERIFICATION QUE LE CONTOUR EST FERME
!
    ma_ext = 0
    nbext1 = 0
    nbext2 = 0
    do ima = 1, nbel
        iext1 = 0
        iext2 = 0
        ni1 = noeud1(3*ima-2)
        ni2 = noeud1(3*ima-1)
        mailles(ima) = ima
        do jma = 1, nbel
            if (jma .ne. ima) then
                nj1 = noeud1(3*jma-2)
                nj2 = noeud1(3*jma-1)
                if ((ni1 .eq. nj2) .or. (ni1 .eq. nj1)) iext1 = 1
                if ((ni2 .eq. nj1) .or. (ni2 .eq. nj2)) iext2 = 1
            end if
        end do
        if (iext1 .eq. 0) then
            ma_ext = ima
            no_1 = 2
            no_2 = 1
            nbext1 = nbext1+1
        end if
        if (iext2 .eq. 0) then
            ma_ext = ima
            no_1 = 1
            no_2 = 2
            nbext2 = nbext2+1
        end if
    end do
    if (ma_ext .eq. 0) then
        ma_ext = 1
        no_1 = 2
        no_2 = 1
    end if
    if ((nbext1 .ne. 0) .and. (nbext2 .ne. 0)) then
        call utmess('F', 'UTILITY_2')
    end if
!
!     VERIFICATION QUE LE CONTOUR EST CONTINU ET REORIENTATION
!
    nbe = 1
    mailles(ma_ext) = 0
    noeud2(1) = noeud1(3*ma_ext-no_1)
    noeud2(1+1) = noeud1(3*ma_ext-no_2)
    noeud2(1+2) = noeud1(3*ma_ext)

! Skip si le sous-domaine n'a qu'une seule maille
    if (nbe .ge. nbma_int) goto 11

41  continue
    ni1 = noeud2(3*nbe-2)
    ni2 = noeud2(3*nbe-1)
    do jma = 1, nbel
        if (mailles(jma) .ne. 0) then
            nj1 = noeud1(3*jma-2)
            nj2 = noeud1(3*jma-1)
            nj3 = noeud1(3*jma)
            if (ni2 .eq. nj1) then
                nbe = nbe+1
                noeud2(3*nbe-2) = nj1
                noeud2(3*nbe-1) = nj2
                if (nj3 .ne. 0) noeud2(3*nbe) = nj3
                mailles(jma) = 0
                goto 43
            else if (ni2 .eq. nj2) then
                nbe = nbe+1
                noeud2(3*nbe-2) = nj2
                noeud2(3*nbe-1) = nj1
                if (nj3 .ne. 0) noeud2(3*nbe) = nj3
                mailles(jma) = 0
                goto 43
            end if
        end if
    end do
    call utmess('F', 'UTILITY_2')
43  continue
    if (nbe .ge. nbma_int) then
        goto 11
    else
        goto 41
    end if
11  continue
    ASSERT(nbma_int .eq. nbe)
    nj2 = noeud2(3*nbe-1)
    nj0 = noeud2(1)
!
!     CALCUL DU CDG APPROXIMATIF
!
    do ima = 1, nbma_int
        nj1 = noeud2(3*ima-no_1)
        orig(1) = orig(1)+vale(3*nj1-2)
        orig(2) = orig(2)+vale(3*nj1-1)
        orig(3) = orig(3)+vale(3*nj1)
    end do
    orig(1) = orig(1)/nbma_int
    orig(2) = orig(2)/nbma_int
    orig(3) = orig(3)/nbma_int
!
!     CALCUL DE L'AIRE GM.VECT.DL
!
    nj1 = noeud2(1)
    nj2 = noeud2(2)
!
!     CALCUL DE LA NORMALE A LA COURBE SUPPOSEE PLANE
!
    xx1(1) = vale(3*nj1-2)
    xx1(2) = vale(3*nj1-1)
    xx1(3) = vale(3*nj1)
    xx2(1) = vale(3*nj2-2)
    xx2(2) = vale(3*nj2-1)
    xx2(3) = vale(3*nj2)
    do i = 1, 3
        vgn1(i) = xx1(i)-orig(i)
        vgn2(i) = xx2(i)-orig(i)
    end do
    call provec(vgn1, vgn2, xn)
    call normev(xn, xnorm)
    aire = 0.d0
    do ima = 1, nbma_int
        nj1 = noeud2(3*ima-2)
        nj2 = noeud2(3*ima-1)
        nj3 = noeud2(3*ima)
        if (nj3 .eq. 0) then
            xx1(1) = vale(3*nj1-2)
            xx1(2) = vale(3*nj1-1)
            xx1(3) = vale(3*nj1)
            xx2(1) = vale(3*nj2-2)
            xx2(2) = vale(3*nj2-1)
            xx2(3) = vale(3*nj2)
            do i = 1, 3
                vgn1(i) = xx1(i)-orig(i)
                vn1n2(i) = xx2(i)-xx1(i)
            end do
            call provec(vgn1, vn1n2, pv)
            b_n = to_blas_int(3)
            b_incx = to_blas_int(1)
            b_incy = to_blas_int(1)
            aire1 = ddot(b_n, pv, b_incx, xn, b_incy)
            aire = aire+aire1/2.d0
        else
            xx1(1) = vale(3*nj1-2)
            xx1(2) = vale(3*nj1-1)
            xx1(3) = vale(3*nj1)
            xx2(1) = vale(3*nj2-2)
            xx2(2) = vale(3*nj2-1)
            xx2(3) = vale(3*nj2)
            xx3(1) = vale(3*nj3-2)
            xx3(2) = vale(3*nj3-1)
            xx3(3) = vale(3*nj3)
            do i = 1, 3
                vgn1(i) = xx1(i)-orig(i)
                vn1n3(i) = xx3(i)-xx1(i)
            end do
            call provec(vgn1, vn1n3, pv)
            b_n = to_blas_int(3)
            b_incx = to_blas_int(1)
            b_incy = to_blas_int(1)
            aire1 = ddot(b_n, pv, b_incx, xn, b_incy)
            aire = aire+aire1/2.d0
            do i = 1, 3
                vgn3(i) = xx3(i)-orig(i)
                vn3n2(i) = xx2(i)-xx3(i)
            end do
            call provec(vgn3, vn3n2, pv)
            b_n = to_blas_int(3)
            b_incx = to_blas_int(1)
            b_incy = to_blas_int(1)
            aire2 = ddot(b_n, pv, b_incx, xn, b_incy)
            aire = aire+aire2/2.d0
        end if
    end do
    AS_DEALLOCATE(vi=noeud1)
    AS_DEALLOCATE(vi=noeud2)
    AS_DEALLOCATE(vi=mailles)
    AS_DEALLOCATE(vi=lisma_int)
    AS_DEALLOCATE(vr=coor_glob)
    call jedema()
end subroutine
