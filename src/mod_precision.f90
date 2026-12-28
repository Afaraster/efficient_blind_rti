module mod_precision
    !> Working precision and shared constants.
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    implicit none
    private

    public :: wp, i4, i8
    public :: PI, ZERO_TOL

    !> Working precision: double precision.  Recommended for inverse problems to
    !> minimise the accumulation of round-off error.
    integer, parameter :: wp = real64

    !> Integer kinds for standard and large indexing.
    integer, parameter :: i4 = int32
    integer, parameter :: i8 = int64

    !> Pi.
    real(wp), parameter :: PI = 3.14159265358979323846_wp

    !> Zero tolerance for floating-point comparisons; used to regularise the
    !> singularity of the weight function at phi2 = phi1.
    real(wp), parameter :: ZERO_TOL = 1.0e-12_wp

end module mod_precision
