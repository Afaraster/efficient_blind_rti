module mod_solver
    !> Alternating minimization for the blind tomography objective.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use mod_precision, only: wp, i4
    use mod_types, only: GridSystem_t, MeasurementData_t, KernelBasis_t, SolutionState_t, FieldSolveReport_t, BlindSolveReport_t
    use mod_operator, only: build_matrix_H, apply_L, apply_Lt, &
        compute_ltl_diag, apply_sparse_regularization, regularization_diagonal, EPS_0
    use mod_linalg, only: chol_solve_checked
    implicit none
    private

    public :: SolverParameters_t
    public :: solve_blind
    public :: theta_update
    public :: x_update_pcg, solve_field_pcg
    public :: CG_TOL, MAX_CG_ITER, EPS_0
    real(wp), parameter :: CG_TOL = 1.0e-5_wp
    integer(i4), parameter :: MAX_CG_ITER = 100

    !> -------------------------------------------------------------------------
    !> Type: SolverParameters_t
    !> brief Container for solver hyperparameters and control settings.
    !> -------------------------------------------------------------------------
    type :: SolverParameters_t
        !> Maximum number of alternating iterations
        integer(i4) :: max_iter = 10
        !> Relative tolerance for convergence (based on x change)
        real(wp) :: tol = 1.0e-4_wp
        !> Regularization parameter for kernel coefficients (theta)
        real(wp) :: lambda_w = 0.0002_wp
        !> Regularization parameter for SLF field (x)
        real(wp) :: lambda_x = 1.0e-4_wp
        !> Regularization order for SLF field (0=identity, 1=Laplacian, 2=biharmonic)
        integer(i4) :: reg_order = 0
        real(wp) :: epsilon0 = EPS_0
        real(wp) :: cg_rtol = CG_TOL
        real(wp) :: cg_atol = 0.0_wp
        integer(i4) :: cg_max_iter = MAX_CG_ITER
        !> Opt in to using a finite PCG iterate when its iteration cap is reached.
        !> Numerical breakdown/invalid input still stop the outer solve.
        logical :: allow_inexact_field = .false.
    end type SolverParameters_t

    !> -------------------------------------------------------------------------
    !> Main Solver Routine
    !> -------------------------------------------------------------------------

    !> brief Solves the blind tomography problem via alternating minimization.
    !> details Alternates between updating kernel coefficients (theta) and
    !> spatial loss field (x) until convergence or max iterations.

contains

    subroutine solve_blind(sol, meas, grid, basis, params, n_iter, field_report, blind_report, trace, inner_trace, &
        wall_trace, x_history, theta_history, field_diagnostics)
        type(SolutionState_t), intent(inout) :: sol
        type(MeasurementData_t), intent(inout) :: meas
        type(GridSystem_t), intent(in) :: grid
        type(KernelBasis_t), intent(inout) :: basis
        type(SolverParameters_t), intent(in) :: params
        integer(i4), intent(out), optional :: n_iter
        type(FieldSolveReport_t), intent(out), optional :: field_report
        type(BlindSolveReport_t), intent(out), optional :: blind_report
        !> Columns: iteration, objective, data term, theta prior, x prior,
        !> x change, PCG iterations, true PCG residual, theta relative residual.
        real(wp), allocatable, intent(out), optional :: trace(:,:)
        !> Recursive PCG residuals, columns=outer updates; unused entries=-1.
        !> The final entry in each column is replaced by the checked true residual.
        real(wp), allocatable, intent(out), optional :: inner_trace(:,:)
        real(wp), allocatable, intent(out), optional :: wall_trace(:,:),x_history(:,:),theta_history(:,:)
        real(wp), allocatable, intent(out), optional :: field_diagnostics(:,:)
        integer(int64) :: wall_rate,t_begin,t_theta0,t_theta1,t_field0,t_field1,t_end
        type(FieldSolveReport_t) :: report
        type(BlindSolveReport_t) :: result
        real(wp), allocatable :: old_x(:), weights(:), pred(:), rx(:), field_history(:)
        real(wp) :: rel_change, previous, objective, data_term, theta_prior, x_prior, theta_res
        integer :: iter,info
        result=BlindSolveReport_t();report=FieldSolveReport_t()
        if (present(n_iter)) n_iter=0
        if (params%max_iter<1 .or. params%lambda_w<=0 .or. params%lambda_x<=0 .or. params%tol<0) then
            if (present(blind_report)) then
                blind_report=result
                return
            end if
            error stop 'solve_blind: invalid setup'
        end if
        if (params%allow_inexact_field .and. params%cg_max_iter<1) then
            if (present(blind_report)) then
                blind_report=result
                return
            end if
            error stop 'solve_blind: finite-budget mode requires a positive PCG cap'
        end if
        allocate(old_x(grid%n_grid),weights(basis%n_basis),pred(meas%n_links),rx(grid%n_grid))
        if (present(trace)) then
            allocate(trace(params%max_iter+1,9));trace=0
        end if
        if (present(inner_trace)) then
            allocate(inner_trace(max(params%cg_max_iter,0)+1,params%max_iter))
            inner_trace=-1
        end if
        if (present(wall_trace)) then
            allocate(wall_trace(params%max_iter,5));wall_trace=0
            call system_clock(count_rate=wall_rate)
        end if
        if (present(x_history)) then
            allocate(x_history(grid%n_grid,params%max_iter+1));x_history(:,1)=sol%x_vec
        end if
        if (present(theta_history)) then
            allocate(theta_history(basis%n_basis,params%max_iter+1));theta_history(:,1)=sol%theta_vec
        end if
        if (present(field_diagnostics)) then
            allocate(field_diagnostics(params%max_iter,5));field_diagnostics=-1
        end if
        call objective_terms()
        previous=objective
        result%trace_rows=1
        if (present(trace)) trace(1,:)=[0.0_wp,objective,data_term,theta_prior,x_prior,0.0_wp,0.0_wp,0.0_wp,0.0_wp]
        result%status=1
        do iter=1,params%max_iter
            if (present(wall_trace)) call system_clock(t_begin)
            result%iterations=iter
            old_x=sol%x_vec
            if (present(wall_trace)) call system_clock(t_theta0)
            call theta_update(sol,meas,basis,params%lambda_w,info,theta_res)
            if (present(wall_trace)) call system_clock(t_theta1)
            result%theta_info=info
            if (info/=0) then
                result%status=2
                if (.not. present(blind_report)) error stop 'solve_blind: coefficient solve failed'
                exit
            end if
            if (present(wall_trace)) call system_clock(t_field0)
            if (present(inner_trace)) then
                call x_update_pcg(sol,meas,basis,params%lambda_x,grid,params%reg_order, &
                    report,params%cg_rtol,params%cg_atol,params%cg_max_iter,params%epsilon0,field_history)
                if (allocated(field_history)) inner_trace(:size(field_history),iter)=field_history
            else
                call x_update_pcg(sol,meas,basis,params%lambda_x,grid,params%reg_order, &
                    report,params%cg_rtol,params%cg_atol,params%cg_max_iter,params%epsilon0)
            end if
            if (present(wall_trace)) call system_clock(t_field1)
            if (present(field_diagnostics)) field_diagnostics(iter,:)=[real(report%status,wp), &
                real(report%iterations,wp),report%residual_norm,report%rhs_norm,report%target]
            if (report%status==1 .and. params%allow_inexact_field) then
                result%inexact_field_steps=result%inexact_field_steps+1
            else if (report%status/=0) then
                result%status=3
                if (.not. present(field_report) .and. .not. present(blind_report)) error stop 'solve_blind: field solve failed'
                exit
            end if
            rel_change=norm2(sol%x_vec-old_x)/max(norm2(old_x),1e-12_wp)
            call objective_terms()
            result%trace_rows=iter+1
            if (present(trace)) trace(iter+1,:)=[real(iter,wp),objective,data_term,theta_prior,x_prior, &
                rel_change,real(report%iterations,wp),report%residual_norm,theta_res]
            if (present(wall_trace)) then
                call system_clock(t_end)
                wall_trace(iter,:)=[real(iter,wp),real(t_theta1-t_theta0,wp)/real(wall_rate,wp), &
                    real(t_field1-t_field0,wp)/real(wall_rate,wp), &
                    real((t_end-t_begin)-(t_theta1-t_theta0)-(t_field1-t_field0),wp)/real(wall_rate,wp), &
                    real(t_end-t_begin,wp)/real(wall_rate,wp)]
            end if
            if (present(x_history)) x_history(:,iter+1)=sol%x_vec
            if (present(theta_history)) theta_history(:,iter+1)=sol%theta_vec
            if (.not. ieee_is_finite(objective)) then
                result%status=4
                exit
            end if
            if (objective>previous+1e-9_wp*max(1.0_wp,abs(previous))) then
                result%status=5
                exit
            end if
            if (rel_change<params%tol) then
                result%status=0
                exit
            end if
            previous=objective
        end do
        if (present(n_iter)) n_iter=result%iterations
        if (present(field_report)) field_report=report
        if (present(blind_report)) blind_report=result
        if (result%status>=4 .and. .not. present(blind_report)) error stop 'solve_blind: objective diagnostic failed'
    contains
        subroutine objective_terms()
            weights=matmul(basis%kernel_mat,sol%theta_vec)
            call apply_L(pred,sol%x_vec,meas,weights)
            call apply_sparse_regularization(rx,sol%x_vec,grid%n_x,grid%n_y,params%reg_order,params%epsilon0)
            data_term=sum((pred-meas%obs_data)**2)/real(meas%n_links,wp)
            theta_prior=params%lambda_w*dot_product(sol%theta_vec,weights)
            x_prior=params%lambda_x*dot_product(sol%x_vec,rx)
            objective=data_term+theta_prior+x_prior
        end subroutine objective_terms
    end subroutine solve_blind

    subroutine theta_update(sol, meas, basis, lambda_w, info, relative_residual)
        !> Solution state (x fixed, theta updated)
        type(SolutionState_t), intent(inout) :: sol
        !> Measurement data
        type(MeasurementData_t), intent(in) :: meas
        !> Kernel basis (contains K matrix)
        type(KernelBasis_t), intent(in) :: basis
        !> Regularization parameter for theta
        real(wp), intent(in) :: lambda_w
        integer, intent(out), optional :: info
        real(wp), intent(out), optional :: relative_residual
        integer :: result
        real(wp) :: residual

        real(wp), allocatable :: H(:,:), A(:,:), b(:)
        integer(i4) :: n_links, n_basis

        n_links = meas%n_links
        n_basis = basis%n_basis

        ! H = S * K where S is aggregation matrix
        call build_matrix_H(H, sol%x_vec, meas, basis)

        ! A = H^T H + lambda_w * n_links * K
        allocate(A(n_basis, n_basis))
        allocate(b(n_basis))

        A = matmul(transpose(H), H)

        ! Add regularization: lambda_w * n_links * K
        A = A + lambda_w * real(n_links, wp) * basis%kernel_mat

        ! b = H^T * y
        b = matmul(transpose(H), meas%obs_data)

        call chol_solve_checked(A,b,sol%theta_vec,result)
        residual=huge(1.0_wp)
        if (result==0) then
            residual=norm2(matmul(A,sol%theta_vec)-b)/max(norm2(b),tiny(1.0_wp))
            if (.not. ieee_is_finite(residual) .or. residual>1e-8_wp) result=-3
        end if
        if (present(info)) then
            info=result
        else if (result/=0) then
            error stop 'theta_update: coefficient solve failed'
        end if
        if (present(relative_residual)) relative_residual=residual

        ! Clean up
        deallocate(H, A, b)

    end subroutine theta_update

    subroutine x_update_pcg(sol, meas, basis, lambda_x, grid, reg_order, report, rtol, atol, max_iter, epsilon0, residual_history)
        type(SolutionState_t), intent(inout) :: sol
        type(MeasurementData_t), intent(in) :: meas
        type(KernelBasis_t), intent(in) :: basis
        real(wp), intent(in) :: lambda_x
        type(GridSystem_t), intent(in) :: grid
        integer(i4), intent(in) :: reg_order
        type(FieldSolveReport_t), intent(out), optional :: report
        real(wp), intent(in), optional :: rtol, atol, epsilon0
        integer(i4), intent(in), optional :: max_iter
        real(wp), allocatable, intent(out), optional :: residual_history(:)
        type(FieldSolveReport_t) :: result
        real(wp), allocatable :: weights(:)
        weights = matmul(basis%kernel_mat, sol%theta_vec)
        call solve_field_pcg(sol%x_vec, meas, weights, lambda_x, grid, reg_order, &
            result, rtol, atol, max_iter, epsilon0, residual_history)
        if (present(report)) then
            report = result
        else if (result%status /= 0) then
            error stop 'x_update_pcg: field solve failed (request report for details)'
        end if
    end subroutine x_update_pcg

    !> Shared fixed/dictionary weight solve; fixed weights use map%values(k)=k.
    !> No kernel dictionary or dense N_g by N_g matrix is built here.
    !> Accept only the explicitly recomputed residual ||b-Ax|| <= max(atol,rtol*||b||).
    subroutine solve_field_pcg(x, meas, weights, lambda_x, grid, reg_order, report, rtol, atol, max_iter, epsilon0, residual_history)
        real(wp), intent(inout) :: x(:)
        type(MeasurementData_t), intent(in) :: meas
        real(wp), intent(in) :: weights(:), lambda_x
        type(GridSystem_t), intent(in) :: grid
        integer(i4), intent(in) :: reg_order
        type(FieldSolveReport_t), intent(out) :: report
        real(wp), intent(in), optional :: rtol, atol, epsilon0
        integer(i4), intent(in), optional :: max_iter
        real(wp), allocatable, intent(out), optional :: residual_history(:)
        real(wp), allocatable :: b(:), r(:), z(:), p(:), ap(:), diag(:), rd(:), tmp(:), rx(:)
        real(wp) :: reltol, abstol, eps, factor, rho, rho_new, denom, alpha, rn
        integer(i4) :: limit, k, n
        report = FieldSolveReport_t()
        reltol = CG_TOL
        abstol = 0.0_wp
        eps = EPS_0
        limit = MAX_CG_ITER
        if (present(rtol)) reltol = rtol
        if (present(atol)) abstol = atol
        if (present(epsilon0)) eps = epsilon0
        if (present(max_iter)) limit = max_iter
        if (.not. all(ieee_is_finite([lambda_x,reltol,abstol,eps]))) return
        if (lambda_x<=0 .or. eps<=0 .or. reltol<0 .or. abstol<0 .or. limit<0) return
        if (reg_order<0 .or. reg_order>2 .or. meas%n_links<=0) return
        n = grid%n_grid
        if (n<=0 .or. size(x)/=n .or. grid%n_x*grid%n_y/=n) return
        if (.not. allocated(meas%obs_data)) return
        if (size(meas%obs_data)/=meas%n_links) return
        if (.not. allocated(meas%map%row_ptr)) return
        if (.not. allocated(meas%map%col_ind)) return
        if (.not. allocated(meas%map%values)) return
        if (size(meas%map%row_ptr)/=meas%n_links+1) return
        if (size(meas%map%col_ind)/=meas%map%nnz .or. size(meas%map%values)/=meas%map%nnz) return
        if (meas%map%row_ptr(1)/=1 .or. meas%map%row_ptr(meas%n_links+1)/=meas%map%nnz+1) return
        if (any(meas%map%row_ptr(2:)<meas%map%row_ptr(:meas%n_links))) return
        if (any(meas%map%col_ind<1) .or. any(meas%map%col_ind>n)) return
        if (any(meas%map%values<1) .or. any(meas%map%values>size(weights))) return
        ! A voxel appears at most once per CSR row, as required by the diagonal sum.
        do k=1,meas%n_links
            block
                integer :: first,last
                first=meas%map%row_ptr(k); last=meas%map%row_ptr(k+1)-1
                if (last>first) then
                    if (any(meas%map%col_ind(first+1:last)<=meas%map%col_ind(first:last-1))) return
                end if
            end block
        end do
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(weights))) return
        if (.not. all(ieee_is_finite(meas%obs_data))) return
        allocate(b(n),r(n),z(n),p(n),ap(n),diag(n),rd(n),tmp(meas%n_links),rx(n))
        if (present(residual_history)) then
            allocate(residual_history(limit+1));residual_history=-1
        end if
        factor = lambda_x*real(meas%n_links,wp)
        call apply_Lt(b, meas%obs_data, meas, weights)
        call compute_ltl_diag(diag, meas, weights)
        call regularization_diagonal(rd, grid%n_x, grid%n_y, reg_order, eps)
        diag = diag + factor*rd
        if (.not. all(ieee_is_finite(diag)) .or. any(diag<=0)) then
            report%status = 2
            return
        end if
        report%rhs_norm = norm2(b)
        report%target = max(abstol,reltol*report%rhs_norm)
        if (.not. ieee_is_finite(report%rhs_norm) .or. .not. ieee_is_finite(report%target)) then
            report%status = 2
            return
        end if
        call apply_A(x,ap)
        r = b-ap
        rn = norm2(r)
        report%residual_norm = rn
        if (present(residual_history)) residual_history(1)=rn
        if (.not. ieee_is_finite(rn)) then
            report%status = 2
            return
        end if
        if (rn<=report%target) then
            report%status = 0
            return
        end if
        z = r/diag
        p = z
        rho = dot_product(r,z)
        report%status = 1
        do k=1,limit
            if (.not. ieee_is_finite(rho) .or. rho<=0) then
                report%status = 2
                exit
            end if
            call apply_A(p,ap)
            denom = dot_product(p,ap)
            if (.not. ieee_is_finite(denom) .or. denom<=0) then
                report%status = 2
                exit
            end if
            alpha = rho/denom
            if (.not. ieee_is_finite(alpha)) then
                report%status = 2
                exit
            end if
            x = x+alpha*p
            r = r-alpha*ap
            report%iterations = k
            rn = norm2(r)
            if (present(residual_history)) residual_history(k+1)=rn
            if (.not. ieee_is_finite(rn) .or. .not. all(ieee_is_finite(x))) then
                report%status = 2
                exit
            end if
            if (rn<=report%target) then
                ! Recursive residuals can drift; check the true residual and
                ! restart from it if the requested accuracy was not attained.
                call apply_A(x,ap)
                r = b-ap
                if (present(residual_history)) residual_history(k+1)=norm2(r)
                if (norm2(r)<=report%target) then
                    report%status = 0
                    exit
                end if
                z = r/diag
                p = z
                rho = dot_product(r,z)
                cycle
            end if
            z = r/diag
            rho_new = dot_product(r,z)
            p = z+(rho_new/rho)*p
            rho = rho_new
        end do
        call apply_A(x,ap)
        report%residual_norm = norm2(b-ap)
        if (present(residual_history)) residual_history(report%iterations+1)=report%residual_norm
        if (.not. ieee_is_finite(report%residual_norm)) then
            report%status = 2
        else if (report%status==1 .and. report%residual_norm<=report%target) then
            report%status = 0
        end if
    contains
        subroutine apply_A(v,av)
            real(wp), intent(in) :: v(:)
            real(wp), intent(out) :: av(:)
            call apply_L(tmp,v,meas,weights)
            call apply_Lt(av,tmp,meas,weights)
            call apply_sparse_regularization(rx,v,grid%n_x,grid%n_y,reg_order,eps)
            av = av+factor*rx
        end subroutine apply_A
    end subroutine solve_field_pcg

end module mod_solver
