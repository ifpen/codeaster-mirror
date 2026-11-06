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
subroutine te0056(option, nomte)
!
    implicit none
!
#include "jeveux.h"
#include "asterc/r8prem.h"
#include "asterfort/elrefe_info.h"
#include "asterfort/jevech.h"
#include "asterfort/rcvalb.h"
#include "asterfort/vff2dn.h"
#include "asterfort/writeMatrix.h"
#include "asterfort/Behaviour_type.h"
#include "asterfort/assert.h"
!
    character(len=16), intent(in) :: option, nomte
!
! --------------------------------------------------------------------------------------------------
!
! Elementary computation
!
! Elements : D_PLAN_ABSO_HM (frontiere absorbante hydro-mecanique)
!            SEG3, interpolation mixte Q2/P1 :
!              - deplacement quadratique aux 3 noeuds (2 sommets + 1 milieu)
!              - pression  lineaire    aux 2 sommets
!
! Options : AMOR_MECA, RIGI_MECA(_TANG, _ELAS), RAPH_MECA, FULL_MECA, FORC_NODA
!
! Ordre des 8 ddl elementaires :
!     [ ux1  uy1  p1 | ux2  uy2  p2 | ux3  uy3 ]
!        1    2    3     4    5    6     7    8
!
! Integration : boucle de Gauss sur le schema de la famille 'RIGI' de l'element ;
!   la normale et la mesure d'integration sont fournies par vff2dn a chaque point.
!
! Matrices elementaires (bloc u-u uniquement, symetriques) :
!   Amortissement (AMOR_MECA) - porte le couplage HM via les celerites non drainees :
!       C_(a_i,b_j) = A_ij * int_Gamma N_a N_b dGamma
!       A_xx = ap n_x^2 + as n_y^2 ; A_yy = ap n_y^2 + as n_x^2 ; A_xy = (ap-as) n_x n_y
!       ap = COEF_AMOR * rho * Vp_nd ,  as = COEF_AMOR * rho * Cs
!   Rigidite de bord (RIGI_MECA..., si LONG_CARA) - partie purement mecanique :
!       meme forme avec  kn = (lambda + 2 mu + b^2 M) / L0 ,  kt = mu / L0
!   Pas de terme hydraulique de bord (ni Z_pp, ni Z_pu, ni masse b_Phi) : le couplage p-u
!   est deja porte par l'element de volume.
!
! Materiau : ELAS      -> E, NU, RHO (masse volumique totale)
!            ABSO_THM  -> BIOT_COEF, PORO, UN_SUR_K, COEF_AMOR, LONG_CARA (facultatif)
!
! --------------------------------------------------------------------------------------------------
!
! In  option           : name of option to compute
! In  nomte            : type of finite element
!
! --------------------------------------------------------------------------------------------------
!
    character(len=8) :: fami, poum
    character(len=8) :: nompar(2)
    integer(kind=8) :: icodre(3), icodrefa(5)
    integer(kind=8) :: nno, nnos, npg, ndim, ndim2
    integer(kind=8) :: ipoids, ivf, idfde, igeom, imate, mater
    integer(kind=8) :: kpg, i, j, a, b
    integer(kind=8) :: idecpg, idecno
    integer(kind=8) :: jvDisp, jvDispm, jvDispp, jvVect, jvCret, jvCpred
!
    aster_logical :: lDamp, lRigi, lRmec, lFmec, lForc, lVect
!
    real(kind=8) :: nx, ny, poids
    real(kind=8) :: xygau(2), ff(3)
    real(kind=8) :: matr(8, 8), depla(8)
    real(kind=8) :: Axx, Ayy, Axy, valab
!
!   --- correspondance (noeud, composante) -> indice ddl elementaire ---
    integer(kind=8) :: mapux(3), mapuy(3)
!
!   --- materiau ---
    real(kind=8) :: valres(3), valresfa(5)
    real(kind=8) :: e, nu, rho
    real(kind=8) :: c_biot, n_poro, inv_kappa_f, coef_amor
    real(kind=8) :: lambda, mu, kappa_0, inv_q
    real(kind=8) :: cs, vp_nd
    real(kind=8) :: ap, as
    real(kind=8) :: usl0, l0
!
    character(len=16), parameter :: nomres(3) = (/'E        ', 'NU       ', &
                                                  'RHO      '/)
    character(len=16), parameter :: nomresfa(5) = (/'BIOT_COEF', 'PORO     ', &
                                                    'UN_SUR_K ', 'COEF_AMOR', &
                                                    'LONG_CARA'/)
!
! --------------------------------------------------------------------------------------------------
!
!   --- map des ddl de deplacement : [ux1 uy1 p1 ux2 uy2 p2 ux3 uy3] ---
    mapux(1) = 1
    mapux(2) = 4
    mapux(3) = 7
    mapuy(1) = 2
    mapuy(2) = 5
    mapuy(3) = 8
!
!   --- options ---
    lDamp = option .eq. 'AMOR_MECA'
    lRigi = option(1:9) .eq. 'RIGI_MECA'
    lRmec = option .eq. 'RAPH_MECA'
    lFmec = option .eq. 'FULL_MECA'
    lForc = option .eq. 'FORC_NODA'
    lVect = L_VECT(option)
    ASSERT(lDamp .or. lRigi .or. lRmec .or. lFmec .or. lForc)
!
!   --- infos element : famille 'RIGI', fonctions de forme quadratiques ---
    call elrefe_info(fami='RIGI', ndim=ndim, nno=nno, nnos=nnos, &
                     npg=npg, jpoids=ipoids, jvf=ivf, jdfde=idfde)
    ASSERT(ndim .eq. 1)
    ASSERT(nno .eq. 3 .and. nnos .eq. 2)
    ndim2 = ndim+1
!
    call jevech('PGEOMER', 'L', igeom)
    call jevech('PMATERC', 'L', imate)
    mater = zi(imate)
!
    fami = 'RIGI'
    poum = '+'
    nompar(1) = 'X'
    nompar(2) = 'Y'
!
    matr(:, :) = 0.d0
!
! ==================================================================================================
!   Boucle sur les points de Gauss
! ==================================================================================================
    do kpg = 1, npg
!
! ----- Normale unitaire (nx,ny) et mesure d'integration (poids = w * jacobien)
        call vff2dn(ndim, nno, kpg, ipoids, idfde, &
                    zr(igeom), nx, ny, poids)
!
! ----- Coordonnees du point de Gauss (pour materiau eventuellement fonction de X,Y)
        idecpg = nno*(kpg-1)-1
        xygau(:) = 0.d0
        do i = 1, nno
            idecno = ndim2*(i-1)-1
            do j = 1, ndim2
                xygau(j) = xygau(j)+zr(ivf+i+idecpg)*zr(igeom+j+idecno)
            end do
        end do
!
! ----- Fonctions de forme au point de Gauss
        do a = 1, nno
            ff(a) = zr(ivf+(kpg-1)*nno+a-1)
        end do
!
! ----- Proprietes materiau au point de Gauss
        call rcvalb(fami, kpg, 1, poum, mater, &
                    ' ', 'ELAS', 2, nompar, xygau, &
                    3, nomres, valres, icodre, 1)
        e = valres(1)
        nu = valres(2)
        rho = valres(3)
!
        call rcvalb(fami, kpg, 1, poum, mater, &
                    ' ', 'ABSO_THM', 2, nompar, xygau, &
                    4, nomresfa, valresfa, icodrefa, 1)
        call rcvalb(fami, kpg, 1, poum, mater, &
                    ' ', 'ABSO_THM', 2, nompar, xygau, &
                    1, nomresfa(5), valresfa(5), icodrefa(5), 0)
        c_biot = valresfa(1)
        n_poro = valresfa(2)
        inv_kappa_f = valresfa(3)
        coef_amor = valresfa(4)
        usl0 = 0.d0
        if (icodrefa(5) .eq. 0) then
            l0 = valresfa(5)
            if (l0 .gt. r8prem()) then
                usl0 = 1.d0/l0
            end if
        end if
!
! ----- Grandeurs derivees
!       module de Biot : 1/M = phi/K_f + (b-phi)(1-b)/K_0   (K_s = K_0/(1-b))
        lambda = e*nu/(1.d0+nu)/(1.d0-2.d0*nu)
        mu = e/2.d0/(1.d0+nu)
        kappa_0 = e/(3.d0*(1.d0-2.d0*nu))
        inv_q = n_poro*inv_kappa_f+(c_biot-n_poro)*(1.d0-c_biot)/kappa_0
        ASSERT(inv_q .gt. r8prem())
!       celerites non drainees (onde P couplee) et de cisaillement
        vp_nd = sqrt((lambda+2.d0*mu+c_biot**2/inv_q)/rho)
        cs = sqrt(mu/rho)
!
!       impedances (amortissement) ou raideurs de bord (LONG_CARA)
        if (lDamp) then
            ap = coef_amor*rho*vp_nd
            as = coef_amor*rho*cs
        else
            ap = (lambda+2.d0*mu+c_biot**2/inv_q)*usl0
            as = mu*usl0
        end if
!
! ----- Tenseur d'absorption (depend de la normale locale -> valable bord courbe)
        Axx = ap*nx**2+as*ny**2
        Ayy = ap*ny**2+as*nx**2
        Axy = (ap-as)*nx*ny
!
! ----- Matrice (bloc u-u) : M_(a_i,b_j) = A_ij * int(N_a N_b) dGamma
        do a = 1, nno
            do b = 1, nno
                valab = ff(a)*ff(b)*poids
                matr(mapux(a), mapux(b)) = matr(mapux(a), mapux(b))+Axx*valab
                matr(mapux(a), mapuy(b)) = matr(mapux(a), mapuy(b))+Axy*valab
                matr(mapuy(a), mapux(b)) = matr(mapuy(a), mapux(b))+Axy*valab
                matr(mapuy(a), mapuy(b)) = matr(mapuy(a), mapuy(b))+Ayy*valab
            end do
        end do
!
    end do
!
! ==================================================================================================
!   Sorties
! ==================================================================================================
!
! - Matrices (symetriques)
    if (lDamp .or. lRigi .or. lFmec) then
        call writeMatrix('PMATUUR', 8, 8, ASTER_TRUE, matr)
    end if
!
! - Vecteurs (FORC_NODA, RAPH_MECA, FULL_MECA) : F = K . u
    if (lVect .or. lForc) then
        call jevech('PVECTUR', 'E', jvVect)
        if (lForc) then
            call jevech('PDEPLAR', 'L', jvDisp)
            do i = 1, 8
                depla(i) = zr(jvDisp+i-1)
            end do
        else
            call jevech('PDEPLMR', 'L', jvDispm)
            call jevech('PDEPLPR', 'L', jvDispp)
            do i = 1, 8
                depla(i) = zr(jvDispm+i-1)+zr(jvDispp+i-1)
            end do
        end if
        do i = 1, 8
            zr(jvVect+i-1) = 0.d0
            do j = 1, 8
                zr(jvVect+i-1) = zr(jvVect+i-1)+matr(i, j)*depla(j)
            end do
        end do
    end if
!
! - Codes retour (RIGI_MECA_TANG) : calcul elementaire lineaire, toujours valide
    if (option .eq. 'RIGI_MECA_TANG') then
        call jevech('PCODRET', 'E', jvCret)
        zi(jvCret) = 0
        call jevech('PCOPRED', 'E', jvCpred)
        zi(jvCpred) = 0
    end if
!
end subroutine
