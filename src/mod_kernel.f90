module mod_kernel
    use mod_precision, only: wp
    use mod_types, only: KernelBasis_t
    implicit none
    private
    public :: gram_build_scaled
contains
    subroutine gram_build_scaled(basis, widths_sq)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(KernelBasis_t), intent(inout) :: basis
        real(wp), intent(in) :: widths_sq(:)
        integer :: m,n
        if (size(widths_sq)/=size(basis%centroids,1)) error stop 'kernel width dimension mismatch'
        if (any(widths_sq<=0) .or. .not. all(ieee_is_finite(widths_sq))) error stop 'invalid squared kernel widths'
        do n=1,basis%n_basis
            do m=1,n
                basis%kernel_mat(m,n)=exp(-0.5_wp*sum((basis%centroids(:,m)-basis%centroids(:,n))**2/widths_sq))
                basis%kernel_mat(n,m)=basis%kernel_mat(m,n)
            end do
        end do
    end subroutine gram_build_scaled
end module mod_kernel
