program benchmark
    ! Replay the same field systems with dense Cholesky and matrix-free PCG.
    use mod_precision, only: wp
    use mod_types, only: GridSystem_t, MeasurementData_t, KernelBasis_t, &
        SolutionState_t, FieldSolveReport_t
    use mod_solver, only: theta_update, solve_field_pcg
    use mod_kernel, only: gram_build_scaled
    use mod_operator, only: apply_L, apply_Lt, apply_sparse_regularization
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_int
    implicit none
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
        function openblas_get_num_threads() bind(C,name="openblas_get_num_threads") result(nthreads)
            import c_int
            integer(c_int) :: nthreads
        end function
    end interface
    type(GridSystem_t) :: grid
    type(MeasurementData_t) :: meas
    type(KernelBasis_t) :: basis
    type(SolutionState_t) :: sol
    type(FieldSolveReport_t) :: report
    integer :: nx,nl,nnz,nb,ndim,outer_limit,cg_limit,model,u,iu,t,step,info
    integer(int64) :: rate,t0,t1,t2,t3,t4
    real(wp) :: lx,lt,eps,rtol,theta_res,theta_s,field_s
    real(wp), allocatable :: widths(:),obs(:,:),weights(:),previous(:),a(:,:),rhs(:,:)
    real(wp), allocatable :: b(:),pred(:),ax(:),rx(:)
    real(wp) :: residual,bnorm
    character(1024) :: mode,inp,out,arg,trajectory
    character(2) :: tag
    call get_command_argument(1,mode)
    call get_command_argument(2,inp)
    call get_command_argument(3,out)
    call get_command_argument(4,arg);read(arg,*) model
    if (len_trim(out)==0 .or. model<1 .or. model>2) error stop 'invalid benchmark arguments'
    call system_clock(count_rate=rate)
    if (rate<=0) error stop 'invalid wall clock'
    open(newunit=u,file=trim(inp)//'/problem.txt',status='old')
    read(u,*) nx,nl,nnz,nb,ndim,outer_limit,cg_limit
    read(u,*) lx,lt,eps,rtol
    close(u)
    if (.not.any(nx==[30,40,50,60,80,100])) error stop 'unsupported grid size'
    if (nx<30 .or. nx>100 .or. nb/=64 .or. ndim<2 .or. ndim>3) error stop 'benchmark dimension guard'
    if (outer_limit<1 .or. outer_limit>10 .or. cg_limit<1 .or. cg_limit>4000) &
        error stop 'benchmark iteration guard'
    if (nl<1 .or. nl>2415 .or. nnz<1 .or. nnz>12000000) error stop 'benchmark sparse-size guard'
    if (openblas_get_num_threads()/=1) error stop 'benchmark requires one OpenBLAS thread'
    call grid%init(nx,nx)
    call meas%init(nl)
    call meas%map%init(nl,nx*nx)
    meas%map%nnz=nnz
    allocate(meas%map%col_ind(nnz),meas%map%values(nnz))
    call basis%init(nb,1.0_wp,ndim)
    call sol%init(nx*nx,nb)
    allocate(widths(ndim),obs(nl,2),weights(nb),previous(nx*nx))
    open(newunit=u,file=trim(inp)//'/geometry.bin',access='stream',form='unformatted',status='old')
    read(u) meas%map%row_ptr,meas%map%col_ind,meas%map%values,basis%centroids,widths
    close(u)
    open(newunit=u,file=trim(inp)//'/initial.bin',access='stream',form='unformatted',status='old')
    read(u) sol%x_vec,sol%theta_vec
    close(u)
    open(newunit=u,file=trim(inp)//'/observations.bin',access='stream',form='unformatted',status='old')
    read(u) obs
    close(u)
    meas%obs_data=obs(:,model)
    call gram_build_scaled(basis,widths)
    select case(trim(mode))
    case('trajectory')
        open(newunit=iu,file=trim(out)//'/pcg_steps.txt',status='replace')
        write(iu,'(A)') '# step theta_s field_s status iterations residual rhs_norm target'
        do t=1,outer_limit
            call system_clock(t0)
            call theta_update(sol,meas,basis,lt,info,theta_res)
            call system_clock(t1)
            if (info/=0) error stop 'benchmark theta solve failed'
            theta_s=real(t1-t0,wp)/real(rate,wp)
            weights=matmul(basis%kernel_mat,sol%theta_vec)
            previous=sol%x_vec
            write(tag,'(I2.2)') t
            call save_vector(trim(out)//'/w_'//tag//'.bin',weights)
            call save_vector(trim(out)//'/xprev_'//tag//'.bin',previous)
            call system_clock(t0)
            call solve_field_pcg(sol%x_vec,meas,weights,lx,grid,2,report,rtol,0.0_wp,cg_limit,eps)
            call system_clock(t1)
            field_s=real(t1-t0,wp)/real(rate,wp)
            write(iu,'(I0,1X,2(ES25.16,1X),2(I0,1X),3(ES25.16,1X))') &
                t,theta_s,field_s,report%status,report%iterations, &
                report%residual_norm,report%rhs_norm,report%target
            flush(iu)
            call save_vector(trim(out)//'/xpcg_'//tag//'.bin',sol%x_vec)
            if (report%status/=0) then
                close(iu)
                stop 42
            end if
        end do
        close(iu)
        call save_vector(trim(out)//'/x_final.bin',sol%x_vec)
        call save_vector(trim(out)//'/theta_final.bin',sol%theta_vec)
    case('pcg','dense')
        if (nx>100) error stop 'benchmark dense matrix-size guard'
        call get_command_argument(5,arg);read(arg,*) step
        call get_command_argument(6,trajectory)
        if (step<1 .or. step>10) error stop 'benchmark step outside the saved trajectory'
        write(tag,'(I2.2)') step
        open(newunit=u,file=trim(trajectory)//'/w_'//tag//'.bin', &
            access='stream',form='unformatted',status='old')
        read(u) weights
        close(u)
        if (trim(mode)=='pcg') then
            open(newunit=u,file=trim(trajectory)//'/xprev_'//tag//'.bin', &
                access='stream',form='unformatted',status='old')
            read(u) sol%x_vec
            close(u)
            call system_clock(t0)
            call solve_field_pcg(sol%x_vec,meas,weights,lx,grid,2,report,rtol,0.0_wp,cg_limit,eps)
            call system_clock(t1)
            open(newunit=u,file=trim(out)//'/pcg_result.txt',status='replace')
            write(u,'(A)') '# field_s status iterations residual rhs_norm target'
            write(u,'(ES25.16,1X,2(I0,1X),3(ES25.16,1X))') &
                real(t1-t0,wp)/real(rate,wp),report%status,report%iterations, &
                report%residual_norm,report%rhs_norm,report%target
            close(u)
            call save_vector(trim(out)//'/x_pcg.bin',sol%x_vec)
            if (report%status/=0) stop 42
        else
        ! Include all field setup, matrix construction, factorization, backsolve
        ! and independent true-residual evaluation in the field timing.
        call system_clock(t0)
        allocate(a(nx*nx,nx*nx),rhs(nx*nx,1),b(nx*nx),pred(nl),ax(nx*nx),rx(nx*nx))
        call build_dense_lower(a,weights,lx*real(nl,wp),eps)
        call apply_Lt(b,meas%obs_data,meas,weights)
        rhs(:,1)=b
        call system_clock(t1)
        call dpotrf('L',nx*nx,a,nx*nx,info)
        call system_clock(t2)
        if (info/=0) error stop 'external dpotrf failed'
        call dpotrs('L',nx*nx,1,a,nx*nx,rhs,nx*nx,info)
        call system_clock(t3)
        if (info/=0) error stop 'external dpotrs failed'
        call apply_L(pred,rhs(:,1),meas,weights)
        call apply_Lt(ax,pred,meas,weights)
        call apply_sparse_regularization(rx,rhs(:,1),nx,nx,2,eps)
        residual=norm2(b-ax-lx*real(nl,wp)*rx)
        bnorm=norm2(b)
        call system_clock(t4)
        open(newunit=u,file=trim(out)//'/dense_result.txt',status='replace')
        write(u,'(A)') '# total_s build_s factor_s backsolve_s check_s residual rhs_norm target'
        write(u,'(8(ES25.16,1X))') real(t4-t0,wp)/real(rate,wp),real(t1-t0,wp)/real(rate,wp), &
            real(t2-t1,wp)/real(rate,wp),real(t3-t2,wp)/real(rate,wp), &
            real(t4-t3,wp)/real(rate,wp),residual,bnorm,rtol*bnorm
        close(u)
        call save_vector(trim(out)//'/x_dense.bin',rhs(:,1))
        if (residual>rtol*bnorm) stop 43
        end if
    case default
        error stop 'unknown benchmark mode'
    end select
contains

    subroutine save_vector(path,v)
        character(*), intent(in) :: path
        real(wp), intent(in) :: v(:)
        integer :: unit
        open(newunit=unit,file=path,access='stream',form='unformatted',status='replace')
        write(unit) v
        close(unit)
    end subroutine

    subroutine build_dense_lower(mat,w,factor,e0)
        real(wp), intent(out) :: mat(:,:)
        real(wp), intent(in) :: w(:),factor,e0
        integer :: l,j,k,ci,cj,ix,iy,v,deg,m,ia,ib
        integer :: ids(5)
        real(wp) :: vals(5),wj
        mat=0.0_wp
        do l=1,meas%n_links
            do j=meas%map%row_ptr(l),meas%map%row_ptr(l+1)-1
                cj=meas%map%col_ind(j)
                wj=w(meas%map%values(j))
                do k=j,meas%map%row_ptr(l+1)-1
                    ci=meas%map%col_ind(k)
                    mat(ci,cj)=mat(ci,cj)+w(meas%map%values(k))*wj
                end do
            end do
        end do
        ! Sum the sparse rows of G as rank-one contributions to G^T G.
        ! No dense G, dense regularizer, or dense matrix multiplication.
        do ix=1,nx
            do iy=1,nx
                v=(ix-1)*nx+iy
                m=1;ids(1)=v;deg=0
                if (ix>1) then
                    m=m+1;ids(m)=v-nx;vals(m)=-1.0_wp;deg=deg+1
                end if
                if (ix<nx) then
                    m=m+1;ids(m)=v+nx;vals(m)=-1.0_wp;deg=deg+1
                end if
                if (iy>1) then
                    m=m+1;ids(m)=v-1;vals(m)=-1.0_wp;deg=deg+1
                end if
                if (iy<nx) then
                    m=m+1;ids(m)=v+1;vals(m)=-1.0_wp;deg=deg+1
                end if
                vals(1)=real(deg,wp)
                do ia=1,m
                    do ib=1,ia
                        ci=max(ids(ia),ids(ib));cj=min(ids(ia),ids(ib))
                        mat(ci,cj)=mat(ci,cj)+factor*vals(ia)*vals(ib)
                    end do
                end do
                mat(v,v)=mat(v,v)+factor*e0
            end do
        end do
    end subroutine
end program benchmark
