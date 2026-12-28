module mod_operator
    !> Forward operator L, its adjoint, and the regularization / Fisher matrices.
    use mod_precision, only: wp, i4
    use mod_types, only: MeasurementData_t, KernelBasis_t, SparseIndexMap_t
    implicit none
    private

    public :: build_matrix_H
    public :: apply_L
    public :: apply_Lt
    public :: compute_ltl_diag
    public :: apply_sparse_regularization, regularization_diagonal
    public :: EPS_0

    !> Default positive identity term for orders 1 and 2; order 0 is exactly I.
    real(wp), parameter :: EPS_0 = 1.0e-4_wp

contains

    subroutine build_matrix_H(mat_H, x_vec, meas, basis)
        !> Output matrix [n_links, n_basis]
        real(wp), allocatable, intent(out) :: mat_H(:,:)
        !> Current SLF estimate [n_grid]
        real(wp), intent(in) :: x_vec(:)
        !> Measurement data (contains CSR map)
        type(MeasurementData_t), intent(in) :: meas
        !> Kernel basis (contains K matrix)
        type(KernelBasis_t), intent(in) :: basis

        ! Local variables
        real(wp), allocatable :: mat_S(:,:) ! [n_links, n_basis]
        integer(i4) :: l, csr_idx, grid_idx, cluster_idx

        ! 1. Allocate S
        allocate(mat_S(meas%n_links, basis%n_basis))
        mat_S = 0.0_wp

        ! 2. Build S using CSR traversal
        !    S_{lk} = sum_{j where I(l,j)=k} x_j
        do l = 1, meas%n_links
            ! Iterate only over valid grid points for this link
            ! Number of non‑zero entries in row L
            do csr_idx = meas%map%row_ptr(l), meas%map%row_ptr(l+1) - 1
                ! Column index of non‑zero entry (grid point)
                grid_idx = meas%map%col_ind(csr_idx)
                cluster_idx = meas%map%values(csr_idx) ! Cluster index of non‑zero entry

                ! Accumulate x value into the corresponding cluster bin
                mat_S(l, cluster_idx) = mat_S(l, cluster_idx) + x_vec(grid_idx)
            end do
        end do

        ! 3. Compute H = S * K
        if (allocated(mat_H)) deallocate(mat_H)
        allocate(mat_H(meas%n_links, basis%n_basis))

        mat_H = matmul(mat_S, basis%kernel_mat)

    end subroutine build_matrix_H

    subroutine apply_L(y_out, x_in, meas, basis_weights)
        !> Predicted measurements [n_links]
        real(wp), intent(out) :: y_out(:)
        !> Input SLF [n_grid]
        real(wp), intent(in) :: x_in(:)
        !> Measurement data
        type(MeasurementData_t), intent(in) :: meas
        !> Pre-computed weights w = K * theta [n_basis]
        real(wp), intent(in) :: basis_weights(:)

        integer(i4) :: l, csr_idx, grid_idx, cluster_idx
        real(wp) :: weight

        y_out = 0.0_wp

        ! CSR SpMV (Sparse Matrix-Vector Multiplication)
        do l = 1, meas%n_links
            do csr_idx = meas%map%row_ptr(l), meas%map%row_ptr(l+1) - 1
                grid_idx = meas%map%col_ind(csr_idx)
                cluster_idx = meas%map%values(csr_idx)

                ! Retrieve weight for this cluster
                weight = basis_weights(cluster_idx)

                ! y_l += weight * x_j
                y_out(l) = y_out(l) + weight * x_in(grid_idx)
            end do
        end do

    end subroutine apply_L

    subroutine apply_Lt(x_out, y_in, meas, basis_weights)
        !> Back-projected field [n_grid]
        real(wp), intent(out) :: x_out(:)
        !> Residuals/Measurements [n_links]
        real(wp), intent(in) :: y_in(:)
        !> Measurement data
        type(MeasurementData_t), intent(in) :: meas
        !> Pre-computed weights [n_basis]
        real(wp), intent(in) :: basis_weights(:)

        integer(i4) :: l, csr_idx, grid_idx, cluster_idx
        real(wp) :: weight, val_y

        x_out = 0.0_wp

        ! CSR Transpose Multiplication
        ! Note: This scatters into x_out.
        ! Since we iterate over links (rows), multiple links might update
        ! the same grid point.
        ! This is safe in serial execution.
        do l = 1, meas%n_links
            val_y = y_in(l)

            do csr_idx = meas%map%row_ptr(l), meas%map%row_ptr(l+1) - 1
                grid_idx = meas%map%col_ind(csr_idx)
                cluster_idx = meas%map%values(csr_idx)

                weight = basis_weights(cluster_idx)

                ! x_j += weight * y_l
                x_out(grid_idx) = x_out(grid_idx) + weight * val_y
            end do
        end do

    end subroutine apply_Lt

    subroutine compute_ltl_diag(diag_LtL, meas, basis_weights)
        real(wp), intent(out) :: diag_LtL(:)        ! [n_grid]
        type(MeasurementData_t), intent(in) :: meas
        real(wp), intent(in) :: basis_weights(:)     ! w = K * theta

        integer(i4) :: l, csr_idx, grid_idx, cluster_idx
        real(wp) :: w

        diag_LtL = 0.0_wp
        do l = 1, meas%n_links
            do csr_idx = meas%map%row_ptr(l), meas%map%row_ptr(l+1) - 1
                grid_idx = meas%map%col_ind(csr_idx)
                cluster_idx = meas%map%values(csr_idx)
                w = basis_weights(cluster_idx)
                diag_LtL(grid_idx) = diag_LtL(grid_idx) + w * w
            end do
        end do
    end subroutine compute_ltl_diag

    subroutine apply_sparse_regularization(y, x, n_x, n_y, order, epsilon0)
        real(wp), intent(out) :: y(:)        ! [n_x*n_y]
        real(wp), intent(in)  :: x(:)        ! [n_x*n_y]
        integer(i4), intent(in) :: n_x, n_y, order
        real(wp), intent(in), optional :: epsilon0
        real(wp) :: eps

        integer(i4) :: ix, iy, idx, idx_j, neighbor_count
        real(wp), allocatable :: temp(:)

        eps = EPS_0
        if (present(epsilon0)) eps = epsilon0
        if (eps <= 0.0_wp) error stop "regularization: epsilon0 must be positive"
        y = 0.0_wp

        select case (order)
          case (0)   ! R0 = I
            y = x

          case (1)   ! Four-neighbour graph Laplacian
            do iy = 1, n_y
                do ix = 1, n_x
                    idx = (iy - 1) * n_x + ix
                    neighbor_count = 0

                    ! Left (ix-1, iy)
                    if (ix > 1) then
                        idx_j = (iy - 1) * n_x + (ix - 1)
                        y(idx) = y(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    ! Right (ix+1, iy)
                    if (ix < n_x) then
                        idx_j = (iy - 1) * n_x + (ix + 1)
                        y(idx) = y(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    ! Bottom (ix, iy-1)
                    if (iy > 1) then
                        idx_j = (iy - 2) * n_x + ix
                        y(idx) = y(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    ! Top (ix, iy+1)
                    if (iy < n_y) then
                        idx_j = iy * n_x + ix
                        y(idx) = y(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if

                    ! Diagonal
                    y(idx) = y(idx) + real(neighbor_count, wp) * x(idx)
                end do
            end do
            ! Add the diagonal shift
            y = y + eps * x

          case (2)
            ! Apply the symmetric graph Laplacian twice
            allocate(temp(size(x)))
            temp = 0.0_wp
            ! First pass: temp = G x
            do iy = 1, n_y
                do ix = 1, n_x
                    idx = (iy-1)*n_x + ix
                    neighbor_count = 0
                    if (ix > 1) then
                        idx_j = (iy-1)*n_x + (ix-1)
                        temp(idx) = temp(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    if (ix < n_x) then
                        idx_j = (iy-1)*n_x + (ix+1)
                        temp(idx) = temp(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    if (iy > 1) then
                        idx_j = (iy-2)*n_x + ix
                        temp(idx) = temp(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    if (iy < n_y) then
                        idx_j = iy*n_x + ix
                        temp(idx) = temp(idx) - x(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    temp(idx) = temp(idx) + real(neighbor_count,wp) * x(idx)
                end do
            end do
            ! Second pass: y = G temp
            y = 0.0_wp
            do iy = 1, n_y
                do ix = 1, n_x
                    idx = (iy-1)*n_x + ix
                    neighbor_count = 0
                    if (ix > 1) then
                        idx_j = (iy-1)*n_x + (ix-1)
                        y(idx) = y(idx) - temp(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    if (ix < n_x) then
                        idx_j = (iy-1)*n_x + (ix+1)
                        y(idx) = y(idx) - temp(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    if (iy > 1) then
                        idx_j = (iy-2)*n_x + ix
                        y(idx) = y(idx) - temp(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    if (iy < n_y) then
                        idx_j = iy*n_x + ix
                        y(idx) = y(idx) - temp(idx_j)
                        neighbor_count = neighbor_count + 1
                    end if
                    y(idx) = y(idx) + real(neighbor_count,wp) * temp(idx)
                end do
            end do
            y = y + eps * x     ! R2 = G^T G + eps I
            deallocate(temp)

          case default
            error stop "apply_sparse_regularization: invalid order"
        end select
    end subroutine apply_sparse_regularization

    subroutine regularization_diagonal(diag, nx, ny, order, epsilon0)
        real(wp), intent(out) :: diag(:)
        integer(i4), intent(in) :: nx, ny, order
        real(wp), intent(in), optional :: epsilon0
        real(wp) :: eps, degree
        integer(i4) :: ix, iy, j
        eps = EPS_0
        if (present(epsilon0)) eps = epsilon0
        if (eps <= 0.0_wp) error stop 'regularization: epsilon0 must be positive'
        do iy = 1, ny
            do ix = 1, nx
                j = (iy-1)*nx + ix
                degree = real(count([ix>1, ix<nx, iy>1, iy<ny]), wp)
                select case(order)
                case(0)
                    diag(j) = 1.0_wp
                case(1)
                    diag(j) = degree + eps
                case(2)
                    diag(j) = degree**2 + degree + eps
                case default
                    error stop 'regularization_diagonal: invalid order'
                end select
            end do
        end do
    end subroutine regularization_diagonal

end module mod_operator
