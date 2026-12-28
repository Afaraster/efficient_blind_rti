module mod_linalg
    !> Dense linear algebra helpers.
    use mod_precision, only: wp
    implicit none
    private

    public :: chol_solve_checked
    interface
        subroutine dpotrf(uplo,n,a,lda,info)
            import wp
            character, intent(in) :: uplo
            integer, intent(in) :: n,lda
            real(wp), intent(inout) :: a(lda,*)
            integer, intent(out) :: info
        end subroutine
        subroutine dpotrs(uplo,n,nrhs,a,lda,b,ldb,info)
            import wp
            character, intent(in) :: uplo
            integer, intent(in) :: n,nrhs,lda,ldb
            real(wp), intent(in) :: a(lda,*)
            real(wp), intent(inout) :: b(ldb,*)
            integer, intent(out) :: info
        end subroutine
    end interface
contains
    subroutine chol_solve_checked(A,b,x,info)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(wp), intent(in) :: A(:,:),b(:)
        real(wp), intent(out) :: x(:)
        integer, intent(out) :: info
        real(wp), allocatable :: factor(:,:),rhs(:,:)
        integer :: lapack_info,n
        info=-1
        x=0
        n=size(b)
        if (size(A,1)/=n .or. size(A,2)/=n .or. size(x)/=n .or. n<1) return
        if (.not. all(ieee_is_finite(A)) .or. .not. all(ieee_is_finite(b))) return
        factor=A
        allocate(rhs(n,1));rhs(:,1)=b
        call dpotrf('U',n,factor,n,lapack_info)
        info=int(lapack_info)
        if (info/=0) return
        call dpotrs('U',n,1,factor,n,rhs,n,lapack_info)
        info=int(lapack_info)
        if (info/=0) return
        x=rhs(:,1)
        if (.not. all(ieee_is_finite(x))) info=-2
    end subroutine chol_solve_checked

end module mod_linalg
