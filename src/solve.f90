program solve
    use mod_precision, only: wp, i8
    use mod_types
    use mod_operator, only: apply_L
    use mod_kernel, only: gram_build_scaled
    use mod_solver
    implicit none
    type(GridSystem_t) :: grid
    type(MeasurementData_t) :: meas
    type(KernelBasis_t) :: basis
    type(SolutionState_t) :: sol
    type(FieldSolveReport_t) :: field
    type(BlindSolveReport_t) :: blind
    type(SolverParameters_t) :: params
    integer(i8) :: start,finish,rate
    integer :: u,nl,nnz,nb,ndim,order,limit
    real(wp) :: lx,lt,diagnostics(3)
    real(wp),allocatable :: widths(:),weights(:),pred(:),times(:,:)

    ! Native stream format shared with experiments/core.py. CSR indices start at 1.
    open(newunit=u,file='input.bin',access='stream',form='unformatted',status='old')
    read(u) nl,nnz,nb,ndim,order,limit,lx,lt
    call grid%init(30,30)
    call meas%init(nl)
    call meas%map%init(nl,900)
    meas%map%nnz=nnz
    allocate(meas%map%col_ind(nnz),meas%map%values(nnz),pred(nl))
    call sol%init(900,max(nb,1))
    read(u) meas%map%row_ptr,meas%map%col_ind,meas%map%values,meas%obs_data,sol%x_vec
    if (nb==0) then
        allocate(weights(nnz))
        read(u) weights
        call solve_field_pcg(sol%x_vec,meas,weights,lx,grid,order,field,1.e-7_wp,0._wp,limit,1.e-4_wp)
        if (field%status>1) error stop 'PCG failed'
        diagnostics=[real(field%status,wp),0._wp,0._wp]
    else
        call basis%init(nb,1._wp,ndim)
        allocate(widths(ndim))
        read(u) basis%centroids,widths,sol%theta_vec
        params%reg_order=order
        params%lambda_x=lx
        params%lambda_w=lt
        params%epsilon0=1.e-4_wp
        params%cg_rtol=1.e-7_wp
        params%cg_atol=0._wp
        params%cg_max_iter=limit
        params%max_iter=80
        params%tol=0._wp
        params%allow_inexact_field=.true.
        call system_clock(start,rate)
        call gram_build_scaled(basis,widths)
        call solve_blind(sol,meas,grid,basis,params,blind_report=blind,wall_trace=times)
        call system_clock(finish)
        if (blind%status>1 .or. blind%iterations/=params%max_iter) error stop 'AM failed'
        weights=matmul(basis%kernel_mat,sol%theta_vec)
        diagnostics=[real(blind%inexact_field_steps,wp),sum(times(:,2)),real(finish-start,wp)/real(rate,wp)]
    end if
    close(u)
    call apply_L(pred,sol%x_vec,meas,weights)
    open(newunit=u,file='output.bin',access='stream',form='unformatted',status='replace')
    write(u) diagnostics,sol%x_vec,pred,weights
    close(u)
end program solve
