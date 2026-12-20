# Constraint-preserving outer BCs for the Maxwell field (`em_cpbc`)

Branch `maxwell_cpbc` (off `hbh_nonuniform`). Code: `Spacetime::maxwell_cpbc` in EvolutionVariables.cpp, called at the end of
`sommerfeld_BC`. Needs `charged = 1` and `constraint_preserving_BCs = 1` (which makes `slice_rhs` evaluate the interior
equations with one-sided stencils at the two outer points). `em_cpbc = 0` (default) is the old behaviour.

## Equations (spherical symmetry, B = 0)

    d_t E^z   = beta d_z E^z - E^z d_z beta + alpha K E^z - 4 pi alpha J^z
    d_t A_z   = beta d_z A_z + A_z d_z beta - alpha (E_z + d_z Phi_e) - Phi_e d_z alpha
    d_t Phi_e = beta d_z Phi_e + alpha K Phi_e - alpha D_i A^i - A^i d_i alpha        (Lorenz gauge)
    Gauss:  G = (1/W) d_z (W E^z) - 4 pi rho_e,   W = z^n sqrt(gamma)

## E^z and the Gauss constraint

With zero shift E^z has **no spatial derivative** in its equation: it is a zero-speed field and needs no boundary data.
Using d_t sqrt(gamma) = -alpha K sqrt(gamma) and charge conservation d_t rho_e = alpha K rho_e - D_i(alpha J^i),

    d_t G = alpha K G        (zero shift; + beta d_z G - G d_z beta in general)

so G has no propagating mode at all. Evolving E^z at the outer points with its own equation therefore keeps G = 0 there
(exactly at the semi-discrete level up to the consistency of d_t W with the BSSN equations).

The old Sommerfeld condition with p = 2,

    d_t E^z = -(d_z E^z + 2 E^z / z) = -(1/z^2) d_z (z^2 E^z),

is minus the *flat-space, vacuum* Gauss operator. It drives E^z towards d_z(z^2 E^z) = 0 instead of d_z(W E^z) = 0. For
isotropic Reissner-Nordstrom, E^z = Q / (z^2 psi^6), so the mismatch is d_t E^z ~ -3 M Q / z^4 and the boundary point settles
at a Gauss violation of that order, which does not converge away. Because E^z has zero speed (and KO is off near the edge,
`KO_outer_cutoff`, and off on E^z, `em_damp_E = 0`), that error cannot propagate inwards: it stays on the outermost point.

`em_cpbc = 1`: E^z by its own equation at both outer points; A_z, Phi_e keep Sommerfeld.

## (A_z, Phi_e): the Lorenz-gauge pair

No constraint involves A_z or Phi_e (the Lorenz condition *is* the Phi_e equation, and with B = 0 there is no
B = curl A constraint), so their BC cannot affect Gauss, Ham or Mom; it only has to be well posed and non-reflecting.
Principal part (beta = 0), c = sqrt(chi / h_zz) = sqrt(gamma^zz):

    d_t A_z = -alpha d_z Phi_e,   d_t Phi_e = -alpha c^2 d_z A_z
    =>  u_+/- = Phi_e +/- c A_z,   d_t u_+/- = -/+ alpha c d_z u_+/-   (outgoing / incoming)

Sommerfeld on both fields over-determines the boundary (it also overwrites the outgoing field). `em_cpbc = 2` = `em_cpbc = 1`
plus: both fields by their interior equations at the second-outermost point; at the outermost point u_+ from the interior
equations and only the incoming field set by

    d_t u_- = -alpha c [ d_z u_- + (u_- - Phi_inf) / z ],

which is exact for the static Coulomb solution Phi_e = Phi_inf + k / z, A_z = 0 (Phi_inf from the data header in the
A_t(r_H) = 0 gauge of hairy-BH data).

## Coupling to the metric CPBCs (Ham/Mom)

The Alcubierre-Torres CPBCs already use the full rho (scalar + E^2 / 8 pi) and j_z (no Poynting flux for B = 0) in the
incoming-mode condition Omega_- = 0, so they are consistent with the Maxwell field as long as E^z at the boundary satisfies
Gauss, which em_cpbc now guarantees. The asymptotic Schwarzschild values (vs RN, Q^2 / 2 r^2 difference) enter only the
Sommerfeld metric BCs, which the CPBCs replace; the CPBC gauge condition w^alpha_- = (alpha - 1)/(alpha z) is exact for
alpha = 1 - c/z and differs from static RN at O((Q^2 - M^2)/z^3), i.e. it is a gauge-only effect that vanishes at extremality to
that order.

## Do the metric CPBCs need changing for the Maxwell field? (2026-12-20)

No change to the conditions themselves. The Alcubierre-Torres analysis is about the principal part of the BSSN system; matter
only enters through rho, j_z (and S_ij) as lower-order terms, and the code's Omega_- already uses the full rho (scalar +
E^2 / 8 pi) and j_z (no Poynting flux for B = 0). What the derivation does assume is that Ham/Mom propagate as a closed
system, which needs div T = 0 at the boundary. For the EM part, div T_EM = -F j needs the Maxwell equations *including Gauss*
to hold there; the old Sommerfeld E^z broke both (tiny in practice: E dG / 4 pi ~ 1e-11). With em_cpbc they hold exactly.
The remaining source of div T != 0 at the edge is the scalar fields' Sommerfeld conditions, which overwrite both phi and K_phi:
- matter_cpbc = 1: interior equations for phi, K_phi (psi, K_psi) at the second point and for phi (psi) at the outermost
  point, Sommerfeld on K_phi (K_psi) only. d_t phi = -2 alpha K_phi + ... then holds everywhere.
- matter_bc_speed = 1: the Sommerfeld speed is the local radial light speed alpha sqrt(chi / h_zz) instead of 1. With speed 1
  an outgoing pulse is reflected with amplitude ~ (1 - v) / (1 + v), v ~ 1 - 2M/z in isotropic coordinates: 5% at z = 120,
  10% at z = 53 for M = 5.7. This was the largest boundary effect found (see the tests): it adds reflected energy to the hole.
The CPBC gauge condition (alpha - 1)/(alpha z) and the Schwarzschild asymptotics are unaffected at the order that matters
(RN differs at O(Q^2/z^2) in alpha, a gauge effect only).

## With a shift at the boundary (not implemented; no current run has one)

E^z then moves at coordinate speed -beta: for beta > 0 it is incoming and does need data. The Gauss-preserving choice is to
eliminate d_z E^z in the beta term with the constraint, beta d_z E^z -> beta (4 pi rho_e - E^z d_z ln W), which makes G = 0 the
boundary condition for the incoming constraint mode.

## Tests

See /mnt/project-files/charged_evolution/maxwell_cpbc/README.md.
