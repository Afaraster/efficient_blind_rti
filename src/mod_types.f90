module mod_types
    !> Derived data containers for the blind RTI framework.
    !> Pure data + lifetime management only: no algorithm is bound to a type.
    use mod_precision, only: wp, i4
    implicit none
    private

    public :: GridSystem_t
    public :: SparseIndexMap_t
    public :: MeasurementData_t
    public :: KernelBasis_t
    public :: SolutionState_t, FieldSolveReport_t, BlindSolveReport_t
    public :: grid_init, grid_free
    public :: sparse_map_init, sparse_map_free
    public :: meas_init, meas_free
    public :: basis_init, basis_init_aniso, basis_free
    public :: state_init, state_reset, state_free

    !> Status 0=converged, 1=iteration limit, 2=numerical breakdown, 3=invalid input.
    type :: FieldSolveReport_t
        integer(i4) :: status = 3
        integer(i4) :: iterations = 0
        real(wp) :: residual_norm = huge(1.0_wp)
        real(wp) :: rhs_norm = 0.0_wp
        real(wp) :: target = 0.0_wp
    end type FieldSolveReport_t

    !> Blind status: 0=x-change tolerance, 1=outer limit, 2=theta failure,
    !> 3=field failure, 4=nonfinite objective, 5=objective increase, 6=invalid setup.
    type :: BlindSolveReport_t
        integer(i4) :: status = 6
        integer(i4) :: iterations = 0
        integer(i4) :: trace_rows = 0
        integer(i4) :: theta_info = 0
        !> Number of deliberately budget-limited field updates accepted by opt-in mode.
        integer(i4) :: inexact_field_steps = 0
    end type BlindSolveReport_t

    !> Public Types

    !> Type: GridSystem_t
    !> Represents the discretized spatial domain.
    type :: GridSystem_t
        !> Total number of grid points ($N_{grid}$)
        integer(i4) :: n_grid = 0
        !> Number of points along X-axis
        integer(i4) :: n_x = 0
        !> Number of points along Y-axis
        integer(i4) :: n_y = 0
        !> Coordinate array [2, n_grid]. Row 1: x, Row 2: y.
        real(wp), allocatable :: coords(:,:)
    contains
        !> Initialize the grid system
        procedure :: init => grid_init
        !> Free allocated memory
        procedure :: free => grid_free
    end type GridSystem_t

    !> Type: SparseIndexMap_t (CSR Format)
    !> Stores the mapping I(l, j) -> k efficiently using CSR format.
    !> Only stores pairs (l, j) that are inside the Fresnel zone.
    !> - row_ptr: Start index of each row (link) in col_ind/values.
    !> - col_ind: Column index (grid point j).
    !> - values:  The cluster index k.
    type :: SparseIndexMap_t
        integer(i4) :: n_rows = 0 ! Number of links
        integer(i4) :: n_cols = 0 ! Number of grid points
        integer(i4) :: nnz    = 0 ! Number of Non-Zero entries (valid points)

        !> CSR Arrays
        !> Size: n_rows + 1
        integer(i4), allocatable :: row_ptr(:)
        !> Size: nnz
        integer(i4), allocatable :: col_ind(:)
        !> Size: nnz (Stores the cluster index k)
        integer(i4), allocatable :: values(:)
    contains
        procedure :: init => sparse_map_init
        procedure :: free => sparse_map_free
        !> Helper to get value (slow, for debug only)
    end type SparseIndexMap_t

    !> Type: MeasurementData_t
    !> Encapsulates link geometry, observations, and feature mappings.
    type :: MeasurementData_t
        !> Total number of measurement links ($N_{link}$)
        integer(i4) :: n_links = 0

        !> Observation vector $\mathbf{y}$ (Shadowing in dB) [n_links]
        real(wp), allocatable :: obs_data(:)

        !> Transmitter coordinates [2, n_links]
        real(wp), allocatable :: tx_pos(:,:)
        !> Receiver coordinates [2, n_links]
        real(wp), allocatable :: rx_pos(:,:)

        !> Feature Mapping Matrix $\mathcal{I}(l, j)$
        !> Maps (link l, grid j) to the nearest cluster center index k.
        !> Dimensions: [n_links, n_grid].
        !> Value 0 indicates the point is outside the Fresnel zone (invalid).
        !> Sparse Feature Mapping I(l, j) -> k
        !> Replaces the dense array to save memory.
        type(SparseIndexMap_t) :: map
    contains
        !> Initialize measurement data structures
        procedure :: init => meas_init
        !> Free allocated memory
        procedure :: free => meas_free
    end type MeasurementData_t

    !> Type: KernelBasis_t
    !> Represents the kernel dictionary and Gram matrix.
    type :: KernelBasis_t
        !> Number of basis functions/centroids ($N_{basis}$)
        integer(i4) :: n_basis = 0

        !> Cluster centroids $\boldsymbol{\mu}_k$ [n_features, n_basis]; legacy default 2
        !> Stores geometric features (e.g., $\phi_1, \phi_2$).
        real(wp), allocatable :: centroids(:,:)

        !> Kernel Gram Matrix $\mathcal{K}$ [n_basis, n_basis]
        !> $\mathcal{K}_{mn} = \kappa(\boldsymbol{\mu}_m, \boldsymbol{\mu}_n)$
        real(wp), allocatable :: kernel_mat(:,:)

        !> Squared kernel width parameter ($\sigma^2$) - isotropic backward compatibility
        real(wp) :: sigma_sq = 1.0_wp
        !> Anisotropic squared kernel width parameters ($\sigma_1^2$, $\sigma_2^2$)
        real(wp) :: sigma1_sq = 1.0_wp
        real(wp) :: sigma2_sq = 1.0_wp
    contains
        !> Initialize basis structures (isotropic)
        procedure :: init => basis_init
        !> Initialize basis structures (anisotropic)
        procedure :: init_aniso => basis_init_aniso
        !> Free allocated memory
        procedure :: free => basis_free
    end type KernelBasis_t

    !> Type: SolutionState_t
    !> Container for the unknown variables to be estimated.
    type :: SolutionState_t
        !> Spatial Loss Field (SLF) vector $\mathbf{x}$ [n_grid]
        real(wp), allocatable :: x_vec(:)

        !> Kernel coefficients $\boldsymbol{\theta}$ [n_basis]
        real(wp), allocatable :: theta_vec(:)
    contains
        !> Initialize solution vectors
        procedure :: init => state_init
        !> Reset vectors to zero
        procedure :: reset => state_reset
        !> Free allocated memory
        procedure :: free => state_free
    end type SolutionState_t

    !> -------------------------------------------------------------------------
    !> Implementation: GridSystem_t
    !> -------------------------------------------------------------------------

    !> Initialize the grid system dimensions and allocate memory.

contains

    subroutine grid_init(self, nx, ny)
        !> Instance of GridSystem_t (inout)
        class(GridSystem_t), intent(inout) :: self
        !> Number of points in X direction
        integer(i4), intent(in) :: nx
        !> Number of points in Y direction
        integer(i4), intent(in) :: ny

        ! Set dimensions
        self%n_x = nx
        self%n_y = ny
        self%n_grid = nx * ny

        if (allocated(self%coords)) deallocate(self%coords)
        allocate(self%coords(2, self%n_grid))

        ! Initialize to zero (coordinates should be filled by L3 logic later)
        self%coords = 0.0_wp

    end subroutine grid_init

    subroutine grid_free(self)
        !> Instance of GridSystem_t (inout)
        class(GridSystem_t), intent(inout) :: self
        if (allocated(self%coords)) deallocate(self%coords)
        self%n_grid = 0
        self%n_x = 0
        self%n_y = 0
    end subroutine grid_free

    subroutine sparse_map_init(self, n_rows, n_cols)
        !> Instance of SparseIndexMap_t (inout)
        class(SparseIndexMap_t), intent(inout) :: self
        !> Number of rows (links)
        integer(i4), intent(in) :: n_rows
        !> Number of columns (grid points)
        integer(i4), intent(in) :: n_cols

        self%n_rows = n_rows
        self%n_cols = n_cols
        self%nnz = 0

        if (allocated(self%row_ptr)) deallocate(self%row_ptr)
        ! row_ptr always has size n_rows + 1
        allocate(self%row_ptr(n_rows + 1))
        self%row_ptr = 1 ! 1-based indexing start

        ! col_ind and values are not allocated here because NNZ is unknown yet.
        if (allocated(self%col_ind)) deallocate(self%col_ind)
        if (allocated(self%values))  deallocate(self%values)
    end subroutine sparse_map_init

    subroutine sparse_map_free(self)
        class(SparseIndexMap_t), intent(inout) :: self
        if (allocated(self%row_ptr)) deallocate(self%row_ptr)
        if (allocated(self%col_ind)) deallocate(self%col_ind)
        if (allocated(self%values))  deallocate(self%values)
        self%nnz = 0
    end subroutine sparse_map_free

    subroutine meas_init(self, n_links)
        !> Instance of MeasurementData_t
        class(MeasurementData_t), intent(inout) :: self
        !> Number of measurement links
        integer(i4), intent(in) :: n_links

        self%n_links = n_links

        if (allocated(self%obs_data)) deallocate(self%obs_data)
        allocate(self%obs_data(n_links))
        self%obs_data = 0.0_wp

        if (allocated(self%tx_pos)) deallocate(self%tx_pos)
        allocate(self%tx_pos(2, n_links))
        self%tx_pos = 0.0_wp

        if (allocated(self%rx_pos)) deallocate(self%rx_pos)
        allocate(self%rx_pos(2, n_links))
        self%rx_pos = 0.0_wp

        ! Note: feature_map is NOT allocated here.
        ! It depends on n_grid and is typically allocated in the
        ! clustering/mapping phase (L3).

    end subroutine meas_init

    subroutine meas_free(self)
        class(MeasurementData_t), intent(inout) :: self
        if (allocated(self%obs_data)) deallocate(self%obs_data)
        if (allocated(self%tx_pos)) deallocate(self%tx_pos)
        if (allocated(self%rx_pos)) deallocate(self%rx_pos)
        call self%map%free()
        self%n_links = 0
    end subroutine meas_free

    subroutine basis_init(self, n_basis, sigma, n_features)
        !> Instance of KernelBasis_t
        class(KernelBasis_t), intent(inout) :: self
        !> Number of basis functions (clusters)
        integer(i4), intent(in) :: n_basis
        !> Kernel width parameter
        real(wp), intent(in) :: sigma

        integer(i4), intent(in), optional :: n_features
        integer(i4) :: ndim
        ndim=2
        if (present(n_features)) ndim=n_features
        if (ndim<1) error stop 'basis_init: invalid feature dimension'
        self%n_basis = n_basis
        self%sigma_sq = sigma**2

        if (allocated(self%centroids)) deallocate(self%centroids)
        allocate(self%centroids(ndim, n_basis))
        self%centroids = 0.0_wp

        if (allocated(self%kernel_mat)) deallocate(self%kernel_mat)
        allocate(self%kernel_mat(n_basis, n_basis))
        self%kernel_mat = 0.0_wp

    end subroutine basis_init

    subroutine basis_init_aniso(self, n_basis, sigma1, sigma2)
        !> Instance of KernelBasis_t
        class(KernelBasis_t), intent(inout) :: self
        !> Number of basis functions (clusters)
        integer(i4), intent(in) :: n_basis
        !> Kernel width parameter for first feature dimension
        real(wp), intent(in) :: sigma1
        !> Kernel width parameter for second feature dimension
        real(wp), intent(in) :: sigma2

        self%n_basis = n_basis
        self%sigma1_sq = sigma1**2
        self%sigma2_sq = sigma2**2
        ! Keep isotropic sigma_sq for backward compatibility (set to average)
        self%sigma_sq = 0.5_wp * (self%sigma1_sq + self%sigma2_sq)

        if (allocated(self%centroids)) deallocate(self%centroids)
        allocate(self%centroids(2, n_basis))
        self%centroids = 0.0_wp

        if (allocated(self%kernel_mat)) deallocate(self%kernel_mat)
        allocate(self%kernel_mat(n_basis, n_basis))
        self%kernel_mat = 0.0_wp

    end subroutine basis_init_aniso

    subroutine basis_free(self)
        class(KernelBasis_t), intent(inout) :: self
        if (allocated(self%centroids)) deallocate(self%centroids)
        if (allocated(self%kernel_mat)) deallocate(self%kernel_mat)
        self%n_basis = 0
    end subroutine basis_free

    subroutine state_init(self, n_grid, n_basis)
        !> Instance of SolutionState_t
        class(SolutionState_t), intent(inout) :: self
        !> Size of SLF vector
        integer(i4), intent(in) :: n_grid
        !> Size of coefficient vector
        integer(i4), intent(in) :: n_basis

        if (allocated(self%x_vec)) deallocate(self%x_vec)
        allocate(self%x_vec(n_grid))

        if (allocated(self%theta_vec)) deallocate(self%theta_vec)
        allocate(self%theta_vec(n_basis))

        ! Initialize to zero
        call self%reset()

    end subroutine state_init

    subroutine state_reset(self)
        class(SolutionState_t), intent(inout) :: self
        if (allocated(self%x_vec)) self%x_vec = 0.0_wp
        if (allocated(self%theta_vec)) self%theta_vec = 0.0_wp
    end subroutine state_reset

    subroutine state_free(self)
        class(SolutionState_t), intent(inout) :: self
        if (allocated(self%x_vec)) deallocate(self%x_vec)
        if (allocated(self%theta_vec)) deallocate(self%theta_vec)
    end subroutine state_free

end module mod_types
