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
subroutine pemica(champ, long, vr, nbmail, nummai, &
                  orig, iorig, icage)
    implicit none
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/r8miem.h"
#include "asterc/r8prem.h"
#include "asterc/r8rddg.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "asterfort/celver.h"
#include "asterfort/digdel.h"
#include "asterfort/dismoi.h"
#include "asterfort/jacobi.h"
#include "asterfort/jedema.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexnum.h"
#include "asterfort/nbelem.h"
#include "asterfort/nbgrel.h"
#include "asterfort/orien2.h"
#include "asterfort/scalai.h"
#include "asterfort/utmess.h"
!
    character(len=*) :: champ
    integer(kind=8) :: long, nbmail, nummai(*), iorig
    real(kind=8) :: vr(*), orig(3)
!     FAIRE DES OPERATIONS SUR UN CHAM_ELEM (OU D'UN RESUELEM)
!            (NOTION D'INTEGRALE DU CHAMP SUR LE MODELE)
!     ------------------------------------------------------------------
! IN  : CHAMP  : NOM DU CHAM_ELEM
! IN  : LONG   : LONGUEUR DU VECTEUR VR
! OUT : VR     : VECTEUR CONTENANT LES RESULTATS GLOBAUX
! IN  : NBMAIL : = 0  , CALCUL SUR TOUT LE CHAM_ELEM
!                SINON, CALCUL SUR UN NOMBRE DE MAILLES
! IN  : NUMMAI : NUMEROS DES MAILLES
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
    integer(kind=8) :: longt, long2, mode, nperm
    integer(kind=8) :: itype, iordre
    real(kind=8) :: masse, ixx, iyy, izz, ixy, ixz, iyz, angl(3)
    character(len=8) :: scal, mesh
    character(len=4) :: docu
    character(len=19) :: champ2, ligrel
    aster_logical :: first
    real(kind=8) :: ar(6), br(6), vecpro(3, 3), valpro(3), tol, toldyn
    real(kind=8) :: v1(3), v2(3), v3(3), jacaux(6), ixpr2, iypr2
!     ------------------------------------------------------------------
!-----------------------------------------------------------------------
    integer(kind=8) :: i, ibid, icage, icoef, idecgr, iel, im, ioffset
    integer(kind=8) :: j, jgr, k, nb_total_mailles
    integer(kind=8) :: nbgr, nbvec, nel, nitjac
    real(kind=8) :: dx, dy, dz, epsi, pgx, pgy, pgz
    real(kind=8) :: rddg
    character(len=24), pointer :: celk(:) => null()
    integer(kind=8), pointer :: celd(:) => null()
    real(kind=8), pointer :: celv(:) => null()
    integer(kind=8), pointer :: mask_mai(:) => null()
    aster_logical :: select_all
!-----------------------------------------------------------------------
    call jemarq()
!
    champ2 = champ
    rddg = r8rddg()
!
!
!     -- ON VERIFIE QUE LE CHAM_ELEM N'EST PAS TROP DYNAMIQUE :
    call celver(champ2, 'NBVARI_CST', 'STOP', ibid)
    call celver(champ2, 'NBSPT_1', 'STOP', ibid)
!
    call jelira(champ2//'.CELD', 'DOCU', cval=docu)
    if (docu .ne. 'CHML') then
        call utmess('F', 'CALCULEL3_52')
    end if
    call jeveuo(champ2//'.CELK', 'L', vk24=celk)
    ligrel = celk(1) (1:19)
!
    call jeveuo(champ2//'.CELD', 'L', vi=celd)
!
!     --- TYPE DE LA GRANDEUR ---
    scal = scalai(celd(1))
!
!     -- ON VERIFIE LES LONGUEURS:
    ASSERT(long .ge. 16)
    first = .true.
    nbgr = nbgrel(ligrel)
    do j = 1, nbgr
        mode = celd(celd(4+j)+2)
        if (mode .ne. 0) then
!           --- NOMBRE D'ELEMENTS DANS LE MODE LOCAL ---
            long2 = digdel(mode)
            icoef = max(1_8, celd(4))
            long2 = long2*icoef
            if (first) then
                longt = long2
            else if (longt .ne. long2) then
                call utmess('F', 'CALCULEL4_53')
            end if
            first = .false.
        end if
    end do
    ASSERT(longt .le. long)
!
!     -- ON MET A ZERO LE VECTEUR "VSCAL":
    if (scal(1:1) .eq. 'R') then
        vr(1:long) = 0.d0
    else
        call utmess('F', 'CALCULEL3_74', sk=scal)
    end if
!
    call jeveuo(champ2//'.CELV', 'L', vr=celv)
!
!     -- CREATION DU MASQUE D'INDEXATION RAPIDE EN O(1) --
    select_all = (nbmail .le. 0)
    if (.not. select_all) then
        call dismoi('NOM_MAILLA', ligrel, 'LIGREL', repk=mesh)
        call dismoi('NB_MA_MAILLA', mesh, 'MAILLAGE', repi=nb_total_mailles)
        AS_ALLOCATE(vi=mask_mai, size=nb_total_mailles)
        mask_mai(:) = 0
        do im = 1, nbmail
            if (nummai(im) .ge. 1 .and. nummai(im) .le. nb_total_mailles) then
                mask_mai(nummai(im)) = 1
            end if
        end do
    end if
!
!
! CALCUL DE LA MASSE ET DU CENTRE DE GRAVITE
!
    do j = 1, nbgr
        mode = celd(celd(4+j)+2)
        if (mode .eq. 0) cycle
        nel = nbelem(ligrel, j)
        idecgr = celd(celd(4+j)+8)
        call jeveuo(jexnum(ligrel//'.LIEL', j), 'L', jgr)
        do k = 1, nel
            iel = zi(jgr+k-1)
            if (.not. select_all) then
                if (iel .le. 0 .or. iel .gt. nb_total_mailles) cycle
                if (mask_mai(iel) .eq. 0) cycle
            end if
!
            ioffset = idecgr+(k-1)*longt
!          -- MASSE DE LA STRUCTURE ----
            masse = celv(ioffset)
            vr(1) = vr(1)+masse
!          -- CENTRE DE GRAVITE DE LA STRUCTURE ----
            vr(2) = vr(2)+celv(ioffset+1)*masse
            vr(3) = vr(3)+celv(ioffset+2)*masse
            vr(4) = vr(4)+celv(ioffset+3)*masse
        end do
    end do
!
!     --- CENTRE DE GRAVITE ---
    if (abs(vr(1)) .gt. r8miem()) then
        vr(2) = vr(2)/vr(1)
        vr(3) = vr(3)/vr(1)
        vr(4) = vr(4)/vr(1)
    end if
!
    if (iorig .eq. 1) then
!
!       --- NOEUD P CHOISI PAR L'UTILISATEUR POUR CALCULER LE ---
!       --- TENSEUR D'INERTIE                                 ---
        vr(17) = orig(1)
        vr(18) = orig(2)
        vr(19) = orig(3)
!
!       --- VECTEUR PG ---
        pgx = vr(2)-orig(1)
        pgy = vr(3)-orig(2)
        pgz = vr(4)-orig(3)
    end if
!
!       --- INERTIES DE LA STRUCTURE ---
!           ixx = celv(idecgr+(k-1)*longt+4)
!           Iyy = celv(idecgr+(k-1)*longt+5)
!           Izz = celv(idecgr+(k-1)*longt+6)
!           Ixy = celv(idecgr+(k-1)*longt+7)
!           Ixz = celv(idecgr+(k-1)*longt+8)
!           Iyz = celv(idecgr+(k-1)*longt+9)
!

    do j = 1, nbgr
        mode = celd(celd(4+j)+2)
        if (mode .eq. 0) cycle
        nel = nbelem(ligrel, j)
        idecgr = celd(celd(4+j)+8)
        call jeveuo(jexnum(ligrel//'.LIEL', j), 'L', jgr)
        do k = 1, nel
            iel = zi(jgr+k-1)
            if (.not. select_all) then
                if (iel .le. 0 .or. iel .gt. nb_total_mailles) cycle
                if (mask_mai(iel) .eq. 0) cycle
            end if
!
            ioffset = idecgr+(k-1)*longt
            masse = celv(ioffset)
!
            dx = celv(ioffset+1)-vr(2)
            dy = celv(ioffset+2)-vr(3)
            dz = celv(ioffset+3)-vr(4)
!
            vr(5) = vr(5)+celv(ioffset+4)+masse*(dy*dy+dz*dz)
            vr(6) = vr(6)+celv(ioffset+5)+masse*(dx*dx+dz*dz)
            vr(7) = vr(7)+celv(ioffset+6)+masse*(dx*dx+dy*dy)
            vr(8) = vr(8)+celv(ioffset+7)+masse*dx*dy
            vr(9) = vr(9)+celv(ioffset+8)+masse*dx*dz
            vr(10) = vr(10)+celv(ioffset+9)+masse*dy*dz
!
            if (icage .ne. 0) then
                ixpr2 = celv(ioffset+10)
                iypr2 = celv(ioffset+11)
                ixx = celv(ioffset+4)
                iyy = celv(ioffset+5)
                izz = celv(ioffset+6)
                ixy = celv(ioffset+7)
                ixz = celv(ioffset+8)
                iyz = celv(ioffset+9)
                ASSERT(long .ge. 27)
                vr(26) = vr(26)+ixpr2+dy*(3.0d0*ixx+iyy)+ &
                         masse*dy*(dx*dx+dy*dy)+2.0d0*dx*ixy
                vr(27) = vr(27)+iypr2+dx*(3.0d0*iyy+ixx)+ &
                         masse*dx*(dx*dx+dy*dy)+2.0d0*dy*ixy
            end if
        end do
    end do
!
    if (.not. select_all) then
        AS_DEALLOCATE(vi=mask_mai)
    end if
!
    if (iorig .eq. 1) then
!
!     --- INERTIES DE LA STRUCTURE AU NOEUD UTILISATEUR P  ---
        ASSERT(long .ge. 25)
        vr(20) = vr(5)+vr(1)*(pgy*pgy+pgz*pgz)
        vr(21) = vr(6)+vr(1)*(pgx*pgx+pgz*pgz)
        vr(22) = vr(7)+vr(1)*(pgx*pgx+pgy*pgy)
        vr(23) = vr(8)+vr(1)*pgx*pgy
        vr(24) = vr(9)+vr(1)*pgx*pgz
        vr(25) = vr(10)+vr(1)*pgy*pgz
    end if
!
    nbvec = 3
    epsi = r8miem()+r8prem()*abs(vr(1))*dot_product(vr(2:4), vr(2:4))
    if (abs(vr(5)) .lt. epsi .and. abs(vr(6)) .lt. epsi .and. abs(vr(7)) .lt. epsi .and. &
        abs(vr(8)) .lt. epsi .and. abs(vr(9)) .lt. epsi .and. abs(vr(10)) .lt. epsi) then
        vr(11) = 0.d0
        vr(12) = 0.d0
        vr(13) = 0.d0
        vr(14) = 0.d0
        vr(15) = 0.d0
        vr(16) = 0.d0
        if (icage .ne. 0) then
            ASSERT(long .ge. 29)
            vr(26) = 0.d0
            vr(27) = 0.d0
            vr(28) = 0.d0
            vr(29) = 0.d0
        end if
    else
!        LORS DE LA CONSTRUCTION DE LA MATRICE D'INERTIE,
!        ON RAJOUTE DES MOINS SUR LES TERMES EXTRA_DIAGONAUX
        ar(1) = vr(5)
        ar(2) = -vr(8)
        ar(3) = -vr(9)
        ar(4) = vr(6)
        ar(5) = -vr(10)
        ar(6) = vr(7)
        br(1) = 1.d0
        br(2) = 0.d0
        br(3) = 0.d0
        br(4) = 1.d0
        br(5) = 0.d0
        br(6) = 1.d0
        nperm = 12
        tol = 1.d-10
        toldyn = 1.d-2
        itype = 0
        iordre = 0
        call jacobi(nbvec, nperm, tol, toldyn, ar, &
                    br, vecpro, valpro, jacaux, nitjac, &
                    itype, iordre)
        v1(1) = 0.d0
        v1(2) = 0.d0
        v1(3) = 0.d0
        v2(1) = vecpro(1, 1)
        v2(2) = vecpro(2, 1)
        v2(3) = vecpro(3, 1)
        v3(1) = vecpro(1, 2)
        v3(2) = vecpro(2, 2)
        v3(3) = vecpro(3, 2)
        call orien2(v1, v2, v3, angl)
        vr(11) = valpro(1)
        vr(12) = valpro(2)
        vr(13) = valpro(3)
        vr(14) = angl(1)*rddg
        vr(15) = angl(2)*rddg
        vr(16) = angl(3)*rddg
        if (icage .ne. 0) then
            ASSERT(long .ge. 29)
            vr(28) = -sin(angl(1))*vr(27)+cos(angl(1))*vr(26)
            vr(29) = cos(angl(1))*vr(27)+sin(angl(1))*vr(26)
        end if
    end if
!
    call jedema()
end subroutine
