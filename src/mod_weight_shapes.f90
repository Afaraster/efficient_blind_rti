module mod_weight_shapes
    !> The five elliptical weight shapes used as the controlled variable of the
    !> study, evaluated pointwise inside the first Fresnel ellipse.
    !>
    !> All routines here are *shape* evaluators: they return the weight of one
    !> voxel for one link, given the two leg lengths r_tx = |P - F1| and
    !> r_rx = |P - F2|.  Note that these are NOT the d1/d2 of the manuscript:
    !> there d1 is the LOS length and d2 = r_tx + r_rx is the NLOS length
    !> (the code's phi1 and phi2).  Keeping the legs named r_tx/r_rx avoids
    !> that collision. Normalisation is applied separately by the caller.
    use mod_precision, only: wp, i4, PI
    implicit none
    private

    public :: NSHAPE
    public :: SHAPE_NE, SHAPE_IAE, SHAPE_GE, SHAPE_REX, SHAPE_EEX
    public :: shape_weight

    !> Number of shapes implemented here.
    integer(i4), parameter :: NSHAPE = 5
    integer(i4), parameter :: SHAPE_NE = 1
    integer(i4), parameter :: SHAPE_IAE = 2
    integer(i4), parameter :: SHAPE_GE = 3
    integer(i4), parameter :: SHAPE_REX = 4
    integer(i4), parameter :: SHAPE_EEX = 5

    !> Guard for the s ~ phi1 singularity of the inverse-area model.
    real(wp), parameter :: GEOM_EPS = 1.0e-12_wp

contains

    pure subroutine shape_weight(kind, r_tx, r_rx, phi1, lambda_hat, delta_cells, &
                                 k_frac, h0_cells, lend_cells, w)
        !> Shape id.
        integer(i4), intent(in) :: kind
        !> Distance from the voxel to the first focus (TX) [cells].
        real(wp), intent(in) :: r_tx
        !> Distance from the voxel to the second focus (RX) [cells].
        real(wp), intent(in) :: r_rx
        !> Focal distance (LOS length) [cells].
        real(wp), intent(in) :: phi1
        !> Cell-unit wavelength, sets the ellipse width (s <= phi1 + lambda_hat/2).
        real(wp), intent(in) :: lambda_hat
        !> Cell-unit delta of the inverse-area model (beta plateau width).
        real(wp), intent(in) :: delta_cells
        !> GE knob k as a fraction of phi1 (k = k_frac * phi1).
        real(wp), intent(in) :: k_frac
        !> REX decay length [cells] (h0 = h0_rel * b).
        real(wp), intent(in) :: h0_cells
        !> EEX decay length [cells] (l_end = lend_rel * phi1).
        real(wp), intent(in) :: lend_cells
        !> Resulting weight (0 outside the ellipse).
        real(wp), intent(out) :: w

        real(wp) :: s, dmin, h, phi_1_p_delta, ceiling_val, omega_val

        s = r_tx + r_rx
        if (s > phi1 + 0.5_wp*lambda_hat) then
            w = 0.0_wp
            return
        end if

        select case (kind)
        case (SHAPE_NE)
            ! Scheme B retains relative gains between links.
            w = 1.0_wp/sqrt(phi1)

        case (SHAPE_IAE)
            phi_1_p_delta = sqrt(phi1**2 + delta_cells**2)
            ceiling_val = 4.0_wp/(PI*phi_1_p_delta*sqrt(phi_1_p_delta**2 - phi1**2))
            if ((s - phi1) < GEOM_EPS) then
                w = ceiling_val
            else
                omega_val = 4.0_wp/(PI*s*sqrt(s**2 - phi1**2))
                w = min(omega_val, ceiling_val)
            end if

        case (SHAPE_GE)
            ! (k + max(r_tx,r_rx)) / phi1: largest next to a focus, smallest at the
            ! centre of the link because max(r_tx,r_rx) = s/2 there.
            w = (k_frac*phi1 + max(r_tx, r_rx))/phi1

        case (SHAPE_REX)
            ! Distance to the focal axis: with u the axial coordinate measured
            ! from the midpoint, r_tx^2 = (u + phi1/2)^2 + h^2 and
            ! r_rx^2 = (u - phi1/2)^2 + h^2, so u = (r_tx^2 - r_rx^2)/(2*phi1) and
            ! h^2 = r_tx^2 - (u + phi1/2)^2.  Axially flat, radially decaying.
            h = (r_tx**2 - r_rx**2)/(2.0_wp*phi1) + 0.5_wp*phi1
            h = r_tx**2 - h**2
            h = sqrt(max(h, 0.0_wp))
            w = exp(-h/max(h0_cells, GEOM_EPS))

        case (SHAPE_EEX)
            ! exp(-min(r_tx,r_rx)/l_end): highest at the two foci, lowest at the
            ! middle of the link; also decays mildly off axis because both legs
            ! grow there.
            dmin = min(r_tx, r_rx)
            w = exp(-dmin/max(lend_cells, GEOM_EPS))

        case default
            w = 0.0_wp
        end select
    end subroutine shape_weight

end module mod_weight_shapes
