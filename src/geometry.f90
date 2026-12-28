program geometry
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mod_precision, only: wp
    use mod_weight_shapes, only: NSHAPE, shape_weight
    implicit none
    integer :: n,ns,nraw,nl,nnz,u,i,j,l,t,k,g
    real(wp) :: wave,beta_rel,kfrac,hrel,erel,gamma,d,r1,r2,b,beta,h0,ell
    real(wp),allocatable :: coords(:,:),sensors(:,:),weights(:,:),factors(:)
    integer,allocatable :: counts(:),kept(:),tx(:),rx(:),rp(:),ci(:)
    open(newunit=u,file='geometry.txt',status='old')
    read(u,*) n,ns
    read(u,*) wave,beta_rel,kfrac,hrel,erel,gamma
    close(u)
    if (n/=30 .or. ns/=70) error stop 'The scene is 30x30 with 70 sensors'
    if (.not.all(ieee_is_finite([wave,beta_rel,kfrac,hrel,erel,gamma]))) error stop 'nonfinite parameters'
    if (min(wave,beta_rel,hrel,erel,gamma)<=0 .or. kfrac<0) error stop 'invalid parameters'
    nraw=ns*(ns-1)/2
    allocate(coords(2,n*n),sensors(2,ns),counts(nraw),tx(nraw),rx(nraw))
    open(newunit=u,file='sensors.txt',status='old')
    do i=1,ns
        read(u,*) sensors(:,i)
    end do
    close(u)
    if (.not.all(ieee_is_finite(sensors))) error stop 'nonfinite sensors'
    if (any(sensors<1) .or. any(sensors>n)) error stop 'sensor outside integer grid'
    if (any(sensors/=anint(sensors))) error stop 'noninteger sensor'
    do i=1,n
        do j=1,n
            coords(:,(i-1)*n+j)=[real(i,wp),real(j,wp)]
        end do
    end do
    t=0;counts=0
    do i=1,ns-1
        do j=i+1,ns
            t=t+1;tx(t)=i;rx(t)=j
            d=norm2(sensors(:,i)-sensors(:,j))
            if (d<=0) error stop 'coincident sensors'
            do k=1,n*n
                r1=norm2(coords(:,k)-sensors(:,i));r2=norm2(coords(:,k)-sensors(:,j))
                if (r1+r2<=d+wave/2) counts(t)=counts(t)+1
            end do
        end do
    end do
    kept=pack([(l,l=1,nraw)],counts>0);nl=size(kept);nnz=sum(counts)
    if (nl==0) error stop 'empty common support'
    allocate(rp(nl+1),ci(nnz),weights(nnz,NSHAPE),factors(NSHAPE))
    k=0
    do l=1,nl
        t=kept(l);rp(l)=k+1
        d=norm2(sensors(:,tx(t))-sensors(:,rx(t)))
        b=sqrt(d*wave+wave**2/4)/2;beta=beta_rel*2*b;h0=hrel*b;ell=erel*d
        do j=1,n*n
            r1=norm2(coords(:,j)-sensors(:,tx(t)));r2=norm2(coords(:,j)-sensors(:,rx(t)))
            if (r1+r2>d+wave/2) cycle
            k=k+1;ci(k)=j
            do g=1,NSHAPE
                call shape_weight(g,r1,r2,d,wave,beta,kfrac,h0,ell,weights(k,g))
            end do
        end do
    end do
    rp(nl+1)=k+1
    if (k/=nnz .or. .not.all(ieee_is_finite(weights)) .or. any(weights<=0)) error stop 'bad weights'
    do g=1,NSHAPE
        factors(g)=gamma*real(nl,wp)/sum(weights(:,g))
        weights(:,g)=weights(:,g)*factors(g)
    end do
    open(newunit=u,file='links.bin',access='stream',form='unformatted',status='replace')
    write(u) nl,nnz,rp,ci,weights,factors
    close(u)
end program geometry
