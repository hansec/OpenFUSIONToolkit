!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file neoclassical_utils.F90
!
!> Shared neoclassical transport and bootstrap current utilities
!!
!! Provides the Redl et al. (2021) all-collisionality bootstrap current formula
!! and physical collisionality evaluators shared between TokaMaker (2D axisymmetric
!! Grad-Shafranov) and 3D MUG equilibrium solvers (via the Landreman-Buller-Drevlak
!! quasi-symmetry isomorphism).
!!
!! @authors Stuart Benjamin, Daniel Burgess, Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE neoclassical_utils
USE oft_base
IMPLICIT NONE
PRIVATE
PUBLIC :: redl_bootstrap, redl_collisionality
CONTAINS
!------------------------------------------------------------------------------
!> Compute electron and ion collisionalities for the Redl (2021) bootstrap model.
!!
!! Uses the Sauter/Redl/Landreman/Saxena Coulomb logarithms and collisionality
!! formulas (Landreman et al., Phys. Plasmas 29, 082501 (2022) Eq. 8;
!! Saxena et al., J. Plasma Phys. 91, E141 (2025) Eqs. A4-A5):
!! \f[ \ln\Lambda_e = 31.3 - \ln(\sqrt{n_e}/T_e), \qquad
!!     \ln\Lambda_{ii} = 30.0 - \ln(Z^3\sqrt{n_i}/T_i^{3/2}) \f]
!! \f[ \nu_{*e} = 6.921\times 10^{-18} \frac{qR\,n_e\,Z_{\mathrm{eff}}\,\ln\Lambda_e}{T_e^2\,\varepsilon^{3/2}}, \qquad
!!     \nu_{*i} = 4.90\times 10^{-18} \frac{qR\,n_i\,Z^4\,\ln\Lambda_{ii}}{T_i^2\,\varepsilon^{3/2}} \f]
!! with \f$ T_e, T_i \f$ in eV and \f$ n_e, n_i \f$ in \f$ \mathrm{m}^{-3} \f$.
!!
!! @param[in]  n          Number of flux surfaces
!! @param[in]  Te         Electron temperature [eV]
!! @param[in]  Ti         Ion temperature [eV]
!! @param[in]  ne         Electron density [m^-3]
!! @param[in]  ni         Ion density [m^-3]
!! @param[in]  Zeff       Effective charge
!! @param[in]  Zion       Main ion charge Z
!! @param[in]  qR         Connection length factor \f$ q R \f$ [m]
!! @param[in]  eps        Effective inverse aspect ratio \f$ \varepsilon \f$
!! @param[out] nu_e_star  Electron collisionality \f$ \nu_{*e} \f$
!! @param[out] nu_i_star  Ion collisionality \f$ \nu_{*i} \f$
!------------------------------------------------------------------------------
SUBROUTINE redl_collisionality(n, Te, Ti, ne, ni, Zeff, Zion, qR, eps, nu_e_star, nu_i_star)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: Te(n), Ti(n), ne(n), ni(n)
REAL(r8), INTENT(in) :: Zeff(n), Zion(n), qR(n), eps(n)
REAL(r8), INTENT(out) :: nu_e_star(n), nu_i_star(n)
INTEGER(i4) :: i
REAL(r8) :: te_loc, ti_loc, ne_loc, ni_loc, eps_loc, ln_le, ln_lii
DO i = 1, n
  te_loc  = MAX(Te(i), 1.0_r8)
  ti_loc  = MAX(Ti(i), 1.0_r8)
  ne_loc  = MAX(ne(i), 1.0e14_r8)
  ni_loc  = MAX(ni(i), 1.0e14_r8)
  eps_loc = MAX(eps(i), 1.0e-4_r8)
  ln_le   = MAX(31.3_r8 - LOG(SQRT(ne_loc) / te_loc), 10.0_r8)
  ln_lii  = MAX(30.0_r8 - LOG(Zion(i)**3 * SQRT(ni_loc) / (ti_loc**1.5_r8)), 10.0_r8)
  nu_e_star(i) = 6.921e-18_r8 * ABS(qR(i)) * ne_loc * Zeff(i) * ln_le &
               / (te_loc**2 * eps_loc**1.5_r8)
  nu_i_star(i) = 4.90e-18_r8 * ABS(qR(i)) * ni_loc * (Zion(i)**4) * ln_lii &
               / (ti_loc**2 * eps_loc**1.5_r8)
END DO
END SUBROUTINE redl_collisionality
!------------------------------------------------------------------------------
!> Redl 2021 bootstrap current formula.
!!
!! Translates Python bootstrap.py:redl_bootstrap with fixed settings:
!!   - use_legacy_L34 = .FALSE.  (L34 = L31)
!!   - no sign(q) factor (<j.B> is odd in F through I_psi)
!!   - formula_form   = 'jboot1'
!!   - nu_e_star and nu_i_star are passed in pre-computed (no internal fallback)
!!
!! Reference: Redl et al., Phys. Plasmas 28, 022502 (2021)
!!
!! @param n           Number of flux surfaces
!! @param Te          Electron temperature [eV]
!! @param Ti          Ion temperature [eV]
!! @param ne          Electron density [m^-3]
!! @param ni          Ion density [m^-3]
!! @param pe          Electron pressure [Pa]
!! @param pi          Ion pressure [Pa]
!! @param Zeff        Effective charge
!! @param eps         Inverse aspect ratio
!! @param fT          Trapped particle fraction
!! @param I_psi       Toroidal current function F = R*Bt [T*m]
!! @param dT_e_dpsi   d(Te)/d(psi) [eV/Wb]
!! @param dT_i_dpsi   d(Ti)/d(psi) [eV/Wb]
!! @param dn_e_dpsi   d(ne)/d(psi) [m^-3/Wb]
!! @param dn_i_dpsi   d(ni)/d(psi) [m^-3/Wb]
!! @param nu_e_star   Electron collisionality (pre-computed)
!! @param nu_i_star   Ion collisionality (pre-computed)
!! @param avg_j_bootstrap_times_B Output: <j_{bs,parallel}*B> [same units as -I_psi * pe * d/dpsi]
!------------------------------------------------------------------------------
SUBROUTINE redl_bootstrap(n, Te, Ti, ne, ni, pe, pi, Zeff, eps, fT, I_psi, &
    dT_e_dpsi, dT_i_dpsi, dn_e_dpsi, dn_i_dpsi, &
    nu_e_star, nu_i_star, avg_j_bootstrap_times_B)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: Te(n), Ti(n), ne(n), ni(n)
REAL(r8), INTENT(in) :: pe(n), pi(n), Zeff(n)
REAL(r8), INTENT(in) :: eps(n), fT(n), I_psi(n)
REAL(r8), INTENT(in) :: dT_e_dpsi(n), dT_i_dpsi(n)
REAL(r8), INTENT(in) :: dn_e_dpsi(n), dn_i_dpsi(n)
REAL(r8), INTENT(in) :: nu_e_star(n), nu_i_star(n)
REAL(r8), INTENT(out) :: avg_j_bootstrap_times_B(n)
!---
REAL(r8) :: R_pe(n)
REAL(r8) :: ft_31_d1(n), ft_31_d2(n), X31(n), L31(n), L34(n), dZ(n)
REAL(r8) :: dee_2(n), dee_3(n), X32_ee(n), F32_ee(n)
REAL(r8) :: dei_2(n), dei_3(n), X32_ei(n), F32_ei(n), L32(n)
REAL(r8) :: alpha0(n), alpha(n)
REAL(r8) :: dp_dpsi(n), bra1(n), bra2(n), bra3(n)
REAL(r8), PARAMETER :: EC = 1.602176634e-19_r8
!---
R_pe = pe / (pe + pi)
! =====================================================================
! L31 (Redl Eqs. 10-11)
! =====================================================================
ft_31_d1 = (0.67_r8 * (1.0_r8 - 0.7_r8*fT) * SQRT(nu_e_star)) &
         / (0.56_r8 + 0.44_r8*Zeff)
ft_31_d2 = ((0.52_r8 + 0.086_r8*SQRT(nu_e_star)) &
          * (1.0_r8 + 0.87_r8*fT) * nu_e_star) &
         / (1.0_r8 + 1.13_r8*SQRT(MAX(Zeff - 1.0_r8, 0.0_r8)))
X31 = fT / (1.0_r8 + ft_31_d1 + ft_31_d2)
dZ = Zeff**1.2_r8 - 0.71_r8
L31 = (1.0_r8 + 0.15_r8/dZ)*X31 &
    - (0.22_r8/dZ)*X31**2 &
    + (0.01_r8/dZ)*X31**3 &
    + (0.06_r8/dZ)*X31**4
! L34 = L31 (use_legacy_L34 = .FALSE.)
L34 = L31
! =====================================================================
! L32 (Redl Eqs. 12-16)
! =====================================================================
dee_2 = (0.23_r8 * (1.0_r8 - 0.96_r8*fT) * SQRT(nu_e_star)) &
      / SQRT(Zeff)
dee_3 = (0.13_r8 * (1.0_r8 - 0.38_r8*fT) * nu_e_star / (Zeff**2)) &
      * (SQRT(1.0_r8 + 2.0_r8*SQRT(MAX(Zeff - 1.0_r8, 0.0_r8))) &
       + fT**2 * SQRT((0.075_r8 + 0.25_r8*(Zeff - 1.0_r8)**2) * nu_e_star))
X32_ee = fT / (1.0_r8 + dee_2 + dee_3)
F32_ee = ( (0.1_r8 + 0.6_r8*Zeff) &
         / (Zeff*(0.77_r8 + 0.63_r8*(1.0_r8 + MAX(Zeff - 1.0_r8, 0.0_r8)**1.1_r8))) &
         * (X32_ee - X32_ee**4) &
         + 0.7_r8/(1.0_r8 + 0.2_r8*Zeff) &
         * (X32_ee**2 - X32_ee**4 - 1.2_r8*(X32_ee**3 - X32_ee**4)) &
         + 1.3_r8/(1.0_r8 + 0.5_r8*Zeff) * X32_ee**4 )
dei_2 = (0.87_r8 * (1.0_r8 + 0.39_r8*fT) * SQRT(nu_e_star)) &
      / (1.0_r8 + 2.95_r8*(Zeff - 1.0_r8)**2)
dei_3 = 1.53_r8 * (1.0_r8 - 0.37_r8*fT) * nu_e_star &
      * (2.0_r8 + 0.375_r8*(Zeff - 1.0_r8))
X32_ei = fT / (1.0_r8 + dei_2 + dei_3)
F32_ei = ( -(0.4_r8 + 1.93_r8*Zeff) / (Zeff*(0.8_r8 + 0.6_r8*Zeff)) &
           * (X32_ei - X32_ei**4) &
           + 5.5_r8/(1.5_r8 + 2.0_r8*Zeff) &
           * (X32_ei**2 - X32_ei**4 - 0.8_r8*(X32_ei**3 - X32_ei**4)) &
           - 1.3_r8/(1.0_r8 + 0.5_r8*Zeff) * X32_ei**4 )
L32 = F32_ee + F32_ei
! =====================================================================
! Alpha (Redl Eqs. 20-21)
! =====================================================================
alpha0 = -(0.62_r8 + 0.055_r8*(Zeff - 1.0_r8)) &
        / (0.53_r8 + 0.17_r8*(Zeff - 1.0_r8)) &
        * (1.0_r8 - fT) &
        / (1.0_r8 - (0.31_r8 - 0.065_r8*(Zeff - 1.0_r8))*fT - 0.25_r8*fT**2)
alpha = ((alpha0 + 0.7_r8*Zeff*SQRT(fT)*SQRT(nu_i_star)) &
       / (1.0_r8 + 0.18_r8*SQRT(nu_i_star)) &
       - 0.002_r8*nu_i_star**2*fT**6) &
      / (1.0_r8 + 0.004_r8*nu_i_star**2*fT**6)
! =====================================================================
! Assemble: jboot1 form
! =====================================================================
dp_dpsi = (ne*dT_e_dpsi + Te*dn_e_dpsi &
         + ni*dT_i_dpsi + Ti*dn_i_dpsi) * EC
bra1 = L31 * dp_dpsi / pe
bra2 = L32 * dT_e_dpsi / Te
bra3 = L34 * alpha * (1.0_r8 - R_pe) / R_pe * dT_i_dpsi / Ti
avg_j_bootstrap_times_B = -I_psi * pe * (bra1 + bra2 + bra3)
END SUBROUTINE redl_bootstrap
END MODULE neoclassical_utils
