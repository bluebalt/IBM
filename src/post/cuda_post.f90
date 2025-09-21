module cuda_post
    use mpi_topology
    use global
    use cuda_subdomain
    use mpi_subdomain

    implicit none
    
    !> @{ MPI derived datatype for file IO
    integer :: ddtype_inner_domain
    integer :: ddtype_global_domain_pr_IO
    integer :: ddtype_global_domain_MPI_IO
    integer :: ddtype_global_domain_MPI_IO_aggregation
    integer :: ddtype_inner_domain_surrogate
    integer :: ddtype_global_domain_surrogate
    integer :: ddtype_aggregation_chunk
    !> @}

    !> @{ Temporary variables for building DDT for file IO
    integer, allocatable, DIMENSION(:)  :: cnts_pr, disp_pr, cnts_aggr, disp_aggr, cnts_surrogate, disp_surrogate
    !> @}

    !> @{ Communicator type for aggregated file IO
    type, private :: comm_IO
        integer :: myrank
        integer :: nprocs
        integer :: mpi_comm
    end type comm_IO
    !> @}

    type(comm_IO)  :: comm_IO_aggregation   !> Communicator for aggregation
    type(comm_IO)  :: comm_IO_master        !> Communicator for master process having aggregated data

    real(rp) :: maxdivU

    character(len=17) :: xyzrank

    real(rp), allocatable, dimension(:,:,:) :: Q, lambda2 ! Q-value(for isosurface)

    ! Make su
    ! cuda_post_stat.f90
    logical :: firstprint_2d_xy_stat, firstprint_2d_xz_stat
    ! cuda_post_surrogate.f90
    logical :: firstprint_grid
    ! cuda_post_instant.f90
    logical :: firstprint_2d_xy, firstprint_2d_xz, firstprint_2d_yz , firstprint_2d_h  
    logical :: firstprint_3d   , firstprint_3d_Q , firstprint_3d_div, firstprint_3d_nut

contains

    subroutine cuda_Post_init
        implicit none

        call cuda_post_allocation
        call cuda_post_comm_and_dtypes
        call cuda_post_xyzrank

    end subroutine cuda_Post_init

    subroutine cuda_post_allocation
        implicit none

        allocate(Q(0:n1sub,0:n2sub,0:n3sub))
        Q=real(0.0,rp)

        allocate(lambda2(0:n1sub,0:n2sub,0:n3sub))
        lambda2=real(0.0,rp)

        ! For creating firstprint at the multiple run
        ! cuda_post_stat.f90
        firstprint_2d_xy_stat=.true.; firstprint_2d_xz_stat=.true.
        ! cuda_post_surrogate.f90
        firstprint_grid=.true.
        ! cuda_post_instant.f90
        firstprint_2d_xy =.true.; firstprint_2d_xz =.true.; firstprint_2d_yz  =.true.; firstprint_2d_h   =.true.
        firstprint_3d    =.true.; firstprint_3d_Q  =.true.; firstprint_3d_div =.true.; firstprint_3d_nut =.true.

    end subroutine cuda_post_allocation

    subroutine cuda_post_comm_and_dtypes
        implicit none
        integer, parameter :: chunk_size = 1
        integer :: color, i, ierr
        integer :: sizes(3), subsizes(3), starts(3)
        integer :: ddtype_temp, r8size, mpi_world_group, mpi_master_group
        integer, allocatable, dimension(:,:) :: cart_coord
        integer, allocatable, dimension(:)   :: n1msub_cnt, n2msub_cnt, n3msub_cnt
        integer, allocatable, dimension(:)   :: n1msub_disp, n2msub_disp, n3msub_disp
        integer, allocatable, dimension(:)   :: maste_group_rank
        integer(kind=MPI_ADDRESS_KIND) :: extent, lb

        integer :: start_x, start_y, start_z 
        integer :: count_x, count_y, count_z 
        integer :: offset_x, offset_y, offset_z 
        
        !>>>>>>>>>> MPI communicator for data aggregation (comm_IO_aggregation)
        comm_IO_aggregation%nprocs = chunk_size
        if (mod(comm_1d_x3%nprocs, comm_IO_aggregation%nprocs) /= 0) then
            if (myrank == 0) print *, '[Error] Chunk_size for IO aggregation should be a measure of mpisize in z-direction'
            call MPI_Abort(MPI_COMM_WORLD, 11, ierr)
        endif
        color = myrank / comm_IO_aggregation%nprocs
        call MPI_Comm_split(MPI_COMM_WORLD, color, myrank, comm_IO_aggregation%mpi_comm, ierr)
        call MPI_Comm_rank(comm_IO_aggregation%mpi_comm, comm_IO_aggregation%myrank, ierr)
        
        !>>>>>>>>>> MPI communicator for aggregation_master (comm_IO_master)
        comm_IO_master%mpi_comm = MPI_COMM_NULL
        comm_IO_master%nprocs = nprocs / comm_IO_aggregation%nprocs
        allocate(maste_group_rank(comm_IO_master%nprocs))
        do i = 1, comm_IO_master%nprocs
            maste_group_rank(i) = (i - 1) * comm_IO_aggregation%nprocs
        enddo
        call MPI_Comm_group(MPI_COMM_WORLD, mpi_world_group, ierr)
        call MPI_Group_incl(mpi_world_group, comm_IO_master%nprocs, maste_group_rank, mpi_master_group, ierr)
        call MPI_Comm_create_group(MPI_COMM_WORLD, mpi_master_group, 0, comm_IO_master%mpi_comm, ierr)
        if (comm_IO_master%mpi_comm /= MPI_COMM_NULL) then
            call MPI_Comm_rank(comm_IO_master%mpi_comm, comm_IO_master%myrank, ierr)
        endif
        deallocate(maste_group_rank)
        
        !>>>>>>>>>> Derived datatype for inner domain without ghost cells
        sizes    = (/ n1msub + 2, n2msub + 2, n3msub + 2 /)
        subsizes = (/ n1msub,     n2msub,     n3msub     /)
        starts   = (/ 1, 1, 1 /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                        MPI_DOUBLE_PRECISION, ddtype_inner_domain, ierr)
        call MPI_Type_commit(ddtype_inner_domain, ierr)
        
        !>>>>>>>>>> Derived datatype for post reassembly IO
        sizes    = (/ n1m, n2m, n3m /)
        subsizes = (/ n1msub, n2msub, n3msub /)
        starts   = (/ 0, 0, 0 /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                        MPI_DOUBLE_PRECISION, ddtype_temp, ierr)
        call MPI_Type_size(MPI_DOUBLE_PRECISION, r8size, ierr)
        lb     = 0
        extent = r8size
        call MPI_Type_create_resized(ddtype_temp, lb, extent, ddtype_global_domain_pr_IO, ierr)
        call MPI_Type_commit(ddtype_global_domain_pr_IO, ierr)

        ! For X dimension:
        if (comm_1d_x1%myrank == 0) then
            ! Core0 sends 1..n1sub
            start_x  = 1
            count_x  = n1sub
            offset_x = 1
        else
            ! Other ranks send 2..n1sub
            start_x  = 2
            count_x  = n1sub - 1
            offset_x = comm_1d_x1%myrank * (n1sub - 1) + 1
        endif

        ! For Y dimension:
        if (comm_1d_x2%myrank == 0) then
            start_y  = 1
            count_y  = n2sub
            offset_y = 1
        else
            start_y  = 2
            count_y  = n2sub - 1
            offset_y = comm_1d_x2%myrank * (n2sub - 1) + 1
        endif

        ! For Z dimension:
        start_z = 1
        if (comm_1d_x3%myrank == comm_1d_x3%nprocs - 1) then
            count_z = n3sub
        else
            count_z = n3sub - 1
        endif
        offset_z = comm_1d_x3%myrank * (n3sub - 1) + 1

        !---------------------------------------------------------
        ! Create local derived datatype
        ! sizes : full local array shape (n1sub,n2sub,n3sub)
        ! subsizes : (count_x, count_y, count_z)
        ! starts : 0-based => (start_x - 1, ...)
        !---------------------------------------------------------
        sizes    = (/ n1sub, n2sub, n3sub /)
        subsizes = (/ count_x, count_y, count_z /)
        starts   = (/ start_x - 1, start_y - 1, start_z - 1 /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                    MPI_DOUBLE_PRECISION, ddtype_inner_domain_surrogate, ierr)
        call MPI_Type_commit(ddtype_inner_domain_surrogate, ierr)

        !---------------------------------------------------------
        ! Create global derived datatype
        ! sizes : global array shape (n1, n2, n3)
        ! subsizes : same (count_x, count_y, count_z)
        ! starts : offset_x - 1, ...
        !---------------------------------------------------------
        sizes    = (/ n1, n2, n3 /)
        subsizes = (/ count_x, count_y, count_z /)
        starts   = (/ offset_x - 1, offset_y - 1, offset_z - 1 /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                    MPI_DOUBLE_PRECISION, ddtype_temp, ierr)
        call MPI_Type_size(MPI_DOUBLE_PRECISION, r8size, ierr)
        lb     = 0
        extent = r8size
        call MPI_Type_create_resized(ddtype_temp, lb, extent, ddtype_global_domain_surrogate, ierr)
        call MPI_Type_commit(ddtype_global_domain_surrogate, ierr)

        !---------------------------------------------------------
        ! Build cnts and disp for MPI_Gatherv
        !---------------------------------------------------------
        allocate(cart_coord(3,0:nprocs-1))
        do i = 0, nprocs - 1
            call MPI_Cart_coords(mpi_world_cart, i, 3, cart_coord(:, i), ierr)
        enddo

        allocate(n1msub_cnt(0:comm_1d_x1%nprocs - 1), n1msub_disp(0:comm_1d_x1%nprocs - 1))
        allocate(n2msub_cnt(0:comm_1d_x2%nprocs - 1), n2msub_disp(0:comm_1d_x2%nprocs - 1))
        allocate(n3msub_cnt(0:comm_1d_x3%nprocs - 1), n3msub_disp(0:comm_1d_x3%nprocs - 1))

        ! For rank=0, n1msub_cnt(...) = n1sub
        ! For rank>0, n1msub_cnt(...) = n1sub - 1
        ! => same for n2msub_cnt, n3msub_cnt
        call MPI_Allgather(count_x, 1, MPI_INTEGER, n1msub_cnt, 1, MPI_INTEGER, comm_1d_x1%mpi_comm, ierr)
        call MPI_Allgather(count_y, 1, MPI_INTEGER, n2msub_cnt, 1, MPI_INTEGER, comm_1d_x2%mpi_comm, ierr)
        call MPI_Allgather(count_z, 1, MPI_INTEGER, n3msub_cnt, 1, MPI_INTEGER, comm_1d_x3%mpi_comm, ierr)

        ! Compute prefix sums for each dimension
        n1msub_disp(0) = 0
        do i = 1, comm_1d_x1%nprocs - 1
            n1msub_disp(i) = n1msub_disp(i-1) + n1msub_cnt(i-1)
        enddo
        n2msub_disp(0) = 0
        do i = 1, comm_1d_x2%nprocs - 1
            n2msub_disp(i) = n2msub_disp(i-1) + n2msub_cnt(i-1)
        enddo
        n3msub_disp(0) = 0
        do i = 1, comm_1d_x3%nprocs - 1
            n3msub_disp(i) = n3msub_disp(i-1) + n3msub_cnt(i-1)
        enddo

        allocate(cnts_surrogate(0:nprocs-1), disp_surrogate(0:nprocs-1))
        do i = 0, nprocs - 1
            cnts_surrogate(i) = 1
            disp_surrogate(i) = n1msub_disp(cart_coord(1,i)) + &
                                n2msub_disp(cart_coord(2,i)) * n1 + &
                                n3msub_disp(cart_coord(3,i)) * (n1 * n2)
        enddo

        deallocate(cart_coord)
        deallocate(n1msub_cnt, n2msub_cnt, n3msub_cnt)
        deallocate(n1msub_disp, n2msub_disp, n3msub_disp)
        

        !>>>>>>>>>> Counts and displacements for MPI_Gatherv and MPI_Scatterv 
        allocate(cart_coord(3, 0:nprocs - 1))
        do i = 0, nprocs - 1
            call MPI_Cart_coords(mpi_world_cart, i, 3, cart_coord(:, i), ierr)
        enddo
        
        allocate(n1msub_cnt(0:comm_1d_x1%nprocs - 1), n1msub_disp(0:comm_1d_x1%nprocs - 1))
        allocate(n2msub_cnt(0:comm_1d_x2%nprocs - 1), n2msub_disp(0:comm_1d_x2%nprocs - 1))
        allocate(n3msub_cnt(0:comm_1d_x3%nprocs - 1), n3msub_disp(0:comm_1d_x3%nprocs - 1))
        call MPI_Allgather(n1msub, 1, MPI_INTEGER, n1msub_cnt, 1, MPI_INTEGER, comm_1d_x1%mpi_comm, ierr)
        call MPI_Allgather(n2msub, 1, MPI_INTEGER, n2msub_cnt, 1, MPI_INTEGER, comm_1d_x2%mpi_comm, ierr)
        call MPI_Allgather(n3msub, 1, MPI_INTEGER, n3msub_cnt, 1, MPI_INTEGER, comm_1d_x3%mpi_comm, ierr)
        
        n1msub_disp(0) = 0
        do i = 1, comm_1d_x1%nprocs - 1
            n1msub_disp(i) = sum(n1msub_cnt(0:i - 1))
        enddo
        n2msub_disp(0) = 0
        do i = 1, comm_1d_x2%nprocs - 1
            n2msub_disp(i) = sum(n2msub_cnt(0:i - 1))
        enddo
        n3msub_disp(0) = 0
        do i = 1, comm_1d_x3%nprocs - 1
            n3msub_disp(i) = sum(n3msub_cnt(0:i - 1))
        enddo
        
        allocate(cnts_pr(0:nprocs - 1))
        allocate(disp_pr(0:nprocs - 1))
        do i = 0, nprocs - 1
            cnts_pr(i) = 1
            disp_pr(i) = n1msub_disp(cart_coord(1, i)) + &
                         n2msub_disp(cart_coord(2, i)) * n1m + &
                         n3msub_disp(cart_coord(3, i)) * n1m * n2m
        enddo
        
        deallocate(cart_coord)
        deallocate(n1msub_cnt, n2msub_cnt, n3msub_cnt)
        deallocate(n1msub_disp, n2msub_disp, n3msub_disp)
        
        !>>>>>>>>>> Derived datatype for MPI IO
        sizes    = (/ n1m, n2m, n3m /)
        subsizes = (/ n1msub, n2msub, n3msub /)
        starts   = (/ ista - 1, jsta - 1, ksta - 1 /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                        MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, ierr)
        call MPI_Type_commit(ddtype_global_domain_MPI_IO, ierr)
        
        !>>>>>>>>>> Derived datatype for data aggregation
        sizes    = (/ n1msub, n2msub, n3msub * comm_IO_aggregation%nprocs /)
        subsizes = (/ n1msub, n2msub, n3msub /)
        starts   = (/ 0, 0, n3msub * comm_IO_aggregation%myrank /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                        MPI_DOUBLE_PRECISION, ddtype_temp, ierr)
        call MPI_Type_size(MPI_DOUBLE_PRECISION, r8size, ierr)
        lb     = 0
        extent = r8size
        call MPI_Type_create_resized(ddtype_temp, lb, extent, ddtype_aggregation_chunk, ierr)
        call MPI_Type_commit(ddtype_aggregation_chunk, ierr)
        allocate(cnts_aggr(0:comm_IO_aggregation%nprocs - 1))
        allocate(disp_aggr(0:comm_IO_aggregation%nprocs - 1))
        do i = 0, comm_IO_aggregation%nprocs - 1
            cnts_aggr(i) = 1
            disp_aggr(i) = n1msub * n2msub * n3msub * i
        enddo
        
        !>>>>>>>>>> Derived datatype for aggregated MPI IO
        sizes    = (/ n1m, n2m, n3m /)
        subsizes = (/ n1msub, n2msub, n3msub * comm_IO_aggregation%nprocs /)
        starts   = (/ ista - 1, jsta - 1, ksta - 1 - n3msub * comm_IO_aggregation%myrank /)
        call MPI_Type_create_subarray(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                        MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, ierr)
        call MPI_Type_commit(ddtype_global_domain_MPI_IO_aggregation, ierr)
        
    end subroutine cuda_post_comm_and_dtypes

    subroutine cuda_post_xyzrank
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        implicit none
    
        !-- String of rank ID in x, y, and z-direction
        write(xyzrank, '(I5.5,1A1,I5.5,1A1,I5.5)') comm_1d_x1%myrank, '_', &
                                                   comm_1d_x2%myrank, '_', &
                                                   comm_1d_x3%myrank

    end subroutine cuda_post_xyzrank

    subroutine cuda_Post_clear
        implicit none

        deallocate(Q)
        deallocate(lambda2)
        deallocate(cnts_pr, disp_pr, cnts_surrogate, disp_surrogate, cnts_aggr, disp_aggr)

    end subroutine cuda_Post_clear

    subroutine cuda_Post_Div(U_d,V_d,W_d,H_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d
        use MPI
        implicit none
        real(rp), device, dimension( 0:, 0:, 0:), intent(in)  :: U_d, V_d, W_d
        integer , device, dimension(-1:,-1:,-1:), intent(in)  :: H_d

        integer :: i,j,k
        integer :: im,jm,km
        integer :: ip,jp,kp
        integer :: Sc,Ec
        integer :: Sm,Em
        integer :: Sp,Ep
        real(rp) :: maxI, maxIJ, maxIJK, findmax, Div
        integer :: ierr
        integer :: H

            Div = real(0.0, rp)
        findmax = real(0.0, rp)

        !$acc parallel loop collapse(3) private(kp,km,jp,jm,ip,im,Div,H) copy(findmax) reduction(max:findmax)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k + 1
            km = k - 1
            jp = j + 1
            jm = j - 1
            ip = i + 1
            im = i - 1
            H = H_d(i ,j ,k ) + H_d(i ,jp,k ) + H_d(i ,j ,kp) + H_d(i ,jp,kp)  &
              + H_d(ip,j ,k ) + H_d(ip,jp,k ) + H_d(ip,j ,kp) + H_d(ip,jp,kp)
        
            Div = ( U_d(ip,j ,k ) - U_d(i,j,k)  ) / dx1_d(i)        &
                + ( V_d(i ,jp,k ) - V_d(i,j,k)  ) / dx2_d(j)        &
                + ( W_d(i ,j ,kp) - W_d(i,j,k)  ) / dx3_d(k)
            findmax= DMAX1(findmax, DABS(Div))
        end do
        end do
        end do
        !$acc end parallel
        
        maxDivU=findmax
        call MPI_ALLREDUCE(maxDivU, maxI  , 1, MPI_real_type, MPI_MAX, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(maxI   , maxIJ , 1, MPI_real_type, MPI_MAX, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(maxIJ  , maxIJK, 1, MPI_real_type, MPI_MAX, comm_1d_x3%mpi_comm, ierr)
        maxDivU=maxIJK

    end subroutine cuda_Post_Div

    ! subroutine cuda_Post_CFL(U_d,V_d,W_d)
    !     use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d
    !     use MPI
    !     implicit none
    !     real(rp), device, dimension(0:n1sub,0:n2sub,0:n3sub) :: U_d,V_d,W_d
    
    !     integer :: i,j,k
    !     integer :: im,jm,km
    !     integer :: ip,jp,kp

    !     real(rp) :: maxI,maxIJ,maxIJK,maxUovX,findmax,CFL, Utemp
    !     integer :: ierr


    !     CFL    =real(0.0,rp)
    !     findmax=real(0.0,rp)

    !     !$acc parallel loop collapse(3) private(kp,km,jp,jm,ip,im,CFL,Utemp) copy(findmax) reduction(max:findmax)
    !     do k = 1, n3sub-1
    !     do j = 1, n2sub-1
    !     do i = 1, n1sub-1
    !         kp = k + 1
    !         km = k - 1
    !         jp = j + 1
    !         jm = j - 1
    !         im = i - 1
    !         ip = i + 1
    !         CFL = (DABS( U_d(ip,j ,k ) + U_d(i,j,k)  )/real(2.0,rp) )/dx1_d(i)    &
    !             + (DABS( V_d(i ,jp,k ) + V_d(i,j,k)  )/real(2.0,rp) )/dx2_d(j)    &
    !             + (DABS( W_d(i ,j ,kp) + W_d(i,j,k)  )/real(2.0,rp) )/dx3_d(k)
    !         findmax= DMAX1(findmax,CFL)
    !     enddo
    !     end do
    !     end do
    !     !$acc end parallel

    !     maxUovX=findmax
    !     call MPI_ALLREDUCE(maxUovX, maxI  , 1, MPI_real_type, MPI_MAX, comm_1d_x1%mpi_comm, ierr)
    !     call MPI_ALLREDUCE(maxI   , maxIJ , 1, MPI_real_type, MPI_MAX, comm_1d_x2%mpi_comm, ierr)
    !     call MPI_ALLREDUCE(maxIJ  , maxIJK, 1, MPI_real_type, MPI_MAX, comm_1d_x3%mpi_comm, ierr)
    !     maxUovX=maxIJK

    !     ! Determine dt
    !     dt=MaxCFL/maxUovX
    !     if(dt>dtMax) dt=dtMax
    !     ! Calculate CFL
    !     CFL=dt*maxUovX
    
    ! end subroutine cuda_Post_CFL

    subroutine cuda_Post_CFL(U_d, V_d, W_d)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d
        use MPI
        implicit none
    
        real(rp), device, dimension(0:n1sub,0:n2sub,0:n3sub) :: U_d,V_d,W_d
        real(rp), parameter :: SMALL_DX = real(1.0e-15, rp)
    
        integer :: i,j,k
        integer :: ip, jp, kp
    
        real(rp) :: findmax_local
        real(rp) :: max_combined_term_global
        real(rp) :: max_term_I, max_term_IJ
        real(rp) :: CFL_final
        real(rp) :: term_adv, term_t_analog, term_combined
    
        integer :: ierr
    
        findmax_local = real(0.0, rp)
    
        !$acc parallel loop collapse(3) private(ip, jp, kp, term_adv, term_t_analog, term_combined) reduction(max:findmax_local) present(U_d, V_d, W_d, dx1_d, dx2_d, dx3_d)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            ip = i + 1
            jp = j + 1
            kp = k + 1
    
            
            term_adv = ( DABS( U_d(ip,j ,k ) + U_d(i,j,k)  )/real(2.0,rp) ) / max(dx1_d(i), SMALL_DX)  &
                     + ( DABS( V_d(i ,jp,k ) + V_d(i,j,k)  )/real(2.0,rp) ) / max(dx2_d(j), SMALL_DX)  &
                     + ( DABS( W_d(i ,j ,kp) + W_d(i,j,k)  )/real(2.0,rp) ) / max(dx3_d(k), SMALL_DX)
    
            term_t_analog = Ct / max(dx1_d(i), SMALL_DX) &
                          + Ct / max(dx2_d(j), SMALL_DX) &
                          + Ct / max(dx3_d(k), SMALL_DX)
    
            term_combined = term_adv + term_t_analog
    
            findmax_local = max(findmax_local, term_combined)
    
        enddo
        end do
        end do
        !$acc end parallel
    
        max_combined_term_global = findmax_local
        call MPI_ALLREDUCE(max_combined_term_global, max_term_I,  1, MPI_real_type, MPI_MAX, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(max_term_I,               max_term_IJ, 1, MPI_real_type, MPI_MAX, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(max_term_IJ,  max_combined_term_global, 1, MPI_real_type, MPI_MAX, comm_1d_x3%mpi_comm, ierr)
    
        dt = MaxCFL / max(max_combined_term_global, SMALL_DX)
        if(dt > dtMax) dt = dtMax
    
        CFL_final = dt * max_combined_term_global
    
    end subroutine cuda_Post_CFL
    
    subroutine cuda_post_shearstress(U_d,V_d,W_d,T_d)
        use MPI
        use mpi_topology,     only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use cuda_subdomain,   only : dx2_d
        implicit none

        real(rp), device, dimension(0:,0:,0:) :: U_d,V_d,W_d,T_d
        real(rp) :: dUdz_loc,dUdz_I,dUdz_J
		real(rp) :: dTdz_loc,dTdz_I,dTdz_J
        real(rp) :: C_f
        character(len=128) :: filename_shearstress

        integer :: i,j,k
        integer :: im,jm,km
        integer :: ip,jp,kp
        integer :: Sc,Ec
        integer :: Sm,Em
        integer :: Sp,Ep
        integer :: ierr

             WSS=real(0.0,rp);      TSS=real(0.0,rp);
        dUdz_loc=real(0.0,rp); dTdz_loc=real(0.0,rp);

        if(comm_1d_x3%myrank==0) then
            !$acc parallel loop collapse(2) reduction(+:dudz_loc,dTdz_loc) copy(dudz_loc,dTdz_loc)
            do j=1,n2sub
            do i=1,n1sub
                dudz_loc=dudz_loc+(U_d(i,j,2)-U_d(i,j,1))/(dx3_d(1)*real(0.5,rp))
				dTdz_loc=dTdz_loc+(T_d(i,j,2)-T_d(i,j,1))/(dx3_d(1)*real(0.5,rp))
            enddo
            enddo
            !$acc end parallel
        endif

        ! Upper plate
        selectcase (trim(problem))
        case('RBC')
            if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1) then
                !$acc parallel loop collapse(2) reduction(+:dudz_loc,dTdz_loc) copy(dudz_loc,dTdz_loc)
                do j=1,n2sub
                do i=1,n1sub
                    dudz_loc=dudz_loc+(U_d(i,j,n3sub-1)-U_d(i,j,n3sub))/(dx3_d(n3sub-1)*real(0.5,rp))
                    dTdz_loc=dTdz_loc+(T_d(i,j,n3sub-1)-T_d(i,j,n3sub))/(dx3_d(n3sub-1)*real(0.5,rp))
                enddo
                enddo
                !$acc end parallel
            endif
        case('Channel-periodic')
            if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1) then
                !$acc parallel loop collapse(2) reduction(+:dudz_loc,dTdz_loc) copy(dudz_loc,dTdz_loc)
                do j=1,n2sub
                do i=1,n1sub
                    dudz_loc=dudz_loc+(U_d(i,j,n3sub-1)-U_d(i,j,n3sub))/(dx3_d(n3sub-1)*real(0.5,rp))
                    dTdz_loc=dTdz_loc+(T_d(i,j,n3sub-1)-T_d(i,j,n3sub))/(dx3_d(n3sub-1)*real(0.5,rp))
                enddo
                enddo
                !$acc end parallel
            endif
        end select
       
        dUdz_loc=dUdz_loc/real(n1sub*n2sub,rp)
		dTdz_loc=dTdz_loc/real(n1sub*n2sub,rp)
         
        dUdz_I=real(0.0,rp); dUdz_J=real(0.0,rp)
        call MPI_ALLREDUCE(dUdz_loc, dUdz_I, 1, MPI_real_type, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(dUdz_I  , dUdz_J, 1, MPI_real_type, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(dUdz_J  , WSS   , 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)

        dTdz_I=real(0.0,rp); dTdz_J=real(0.0,rp)
        call MPI_ALLREDUCE(dTdz_loc, dTdz_I, 1, MPI_real_type, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(dTdz_I  , dTdz_J, 1, MPI_real_type, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(dTdz_J  , TSS   , 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)

        WSS=WSS/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
        TSS=TSS/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)

        selectcase (trim(problem))
        case('RBC')
            WSS = WSS / real(2.0,rp) * Cmu
            TSS = TSS / real(2.0,rp)
        case('Channel-periodic')
            WSS = WSS / real(2.0,rp) * Cmu
            TSS = TSS / real(2.0,rp) 
        case('UBL')
            WSS = WSS / real(1.0,rp) * Cmu
            TSS = TSS / real(1.0,rp) 
        end select

            C_f = WSS / real(0.5,rp) * Cmu
            C_f = WSS / real(0.5,rp) * Cmu
            C_f = WSS / real(0.5,rp) * Cmu

        filename_shearstress='Monitor_ShearStress'
        if(myrank==0) then
            open(unit=myrank,file=trim(dir_instantfield)//trim(filename_shearstress)//'.plt',position='append')
                if(timestep==1) write(myrank,*) 'VARIABLES="Timestep","WSS","TSS","Cf"'
                write(myrank,'(1I8, 3E12.4)') timestep, WSS, TSS, C_f
            close(myrank)
        endif

    end subroutine cuda_post_shearstress

    subroutine cuda_Post_Monitor(wallclocktime)
        use mpi_topology, only : myrank
        implicit none

        real(rp) :: wallclocktime

        if(mod(TimeStep,monitor_stride*10)==1) then
            if(myrank==0) write(*,*)
            if(myrank==0) write(*,'(9A15)') 'Timestep', 'Time', 'dt', 'WTime/step', 'dt/Wtime(=R*)', 'CFL', 'maxDivU', 'WSS', 'TSS'
        endif
        if(mod(TimeStep,monitor_stride)==0) then
            if(myrank==0) write(*,'(1I15,9E15.5)') timeStep, time, dt, wallclocktime, dt/wallclocktime, CFL, maxDivU,  WSS, TSS
        endif
        
    end subroutine cuda_Post_Monitor

    subroutine cuda_Post_FileIn_Continue_Single_Process_IO(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)
        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: i,j,k

        ! Read time step information
        open(myrank, FILE=trim(dir_cont_filein)//'cont_time_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
        read(myrank, REC=1) timein,dt
        close(myrank)

        ! Read U
        open(myrank, FILE=trim(dir_cont_filein)//'cont_U_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(Uin) )
        read(myrank, REC=1) Uin
        close(myrank)

        ! Read V
        open(myrank, FILE=trim(dir_cont_filein)//'cont_V_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(Vin) )
        read(myrank, REC=1) Vin
        close(myrank)

        ! Read W
        open(myrank, FILE=trim(dir_cont_filein)//'cont_W_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(Win) )
        read(myrank, REC=1) Win
        close(myrank)

        ! Read P
        open(myrank, FILE=trim(dir_cont_filein)//'cont_P_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(Pin) )
        read(myrank, REC=1) Pin
        close(myrank)

        ! Read T
        open(myrank, FILE=trim(dir_cont_filein)//'cont_THETA_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(Tin) )
        read(myrank, REC=1) Tin
        close(myrank)

        if(myrank.eq.0) print '(a)', 'Read continue file using single process IO'

    end subroutine cuda_Post_FileIn_Continue_Single_Process_IO

    subroutine cuda_Post_FileOut_Continue_Single_Process_IO(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)
        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: i,j,k
        
        ! Write time step information
        open(myrank, FILE=trim(dir_cont_fileout)//'cont_time_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
        write(myrank, REC=1) timein,dt
        close(myrank)

        ! Write U
        open(myrank, FILE=trim(dir_cont_fileout)//'cont_U_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(Uin) )
        write(myrank, REC=1) Uin
        close(myrank)

        ! Write V
        open(myrank, FILE=trim(dir_cont_fileout)//'cont_V_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(Vin) )
        write(myrank, REC=1) Vin
        close(myrank)

        ! Write W
        open(myrank, FILE=trim(dir_cont_fileout)//'cont_W_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(Win) )
        write(myrank, REC=1) Win
        close(myrank)

        ! Write P
        open(myrank, FILE=trim(dir_cont_fileout)//'cont_P_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(Pin) )
        write(myrank, REC=1) Pin
        close(myrank)

        ! Write T
        open(myrank, FILE=trim(dir_cont_fileout)//'cont_THETA_'//xyzrank//'.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(Tin) )
        write(myrank, REC=1) Tin
        close(myrank)

        if(myrank.eq.0) print '(a)', 'Write continue file using single process IO'

    end subroutine cuda_Post_FileOut_Continue_Single_Process_IO

    subroutine cuda_Post_FileIn_Continue_Single_Process_IO_with_Aggregation(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)
        use mpi
        implicit none
        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: ierr
        double precision, allocatable, dimension(:,:,:) :: var_chunk

        ! The master rank for data aggregation allocates chunk array which have aggregated data
        if(comm_IO_aggregation%myrank.eq.0) then
            allocate( var_chunk(n1msub, n2msub, n3msub * comm_IO_aggregation%nprocs) )
        endif

        ! The master rank for data aggregation reads time step information
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_time_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            read(myrank, REC=1) timein,dt
            close(myrank)
        endif
        ! The master rank for data aggregation broadcast its local communicator for aggregation
        call MPI_Bcast(timein, 1, MPI_DOUBLE_PRECISION, 0, comm_IO_aggregation%mpi_comm, ierr)
        call MPI_Bcast(dt,     1, MPI_DOUBLE_PRECISION, 0, comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads U
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_U_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            read(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation scatter the readed U to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Uin, 1, ddtype_inner_domain, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads V
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_V_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            read(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation scatter the readed V to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Vin, 1, ddtype_inner_domain, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads W
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_W_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            read(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation scatter the readed W to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Win, 1, ddtype_inner_domain, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads P
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_P_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            read(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation scatter the readed P to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Pin, 1, ddtype_inner_domain, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads T
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_THETA_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            read(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation scatter the readed T to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Tin, 1, ddtype_inner_domain, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation deallocates the chunk array for aggregation
        if(comm_IO_aggregation%myrank.eq.0) then
            deallocate( var_chunk )
        endif

        ! Ghostcell update
        call mpi_subdomain_ghostcell_update_real(Uin)
        call mpi_subdomain_ghostcell_update_real(Vin)
        call mpi_subdomain_ghostcell_update_real(Win)
        call mpi_subdomain_ghostcell_update_real(Pin)
        call mpi_subdomain_ghostcell_update_real(Tin)

        if(myrank.eq.0) print '(a)', 'Read continue file using single process IO with aggregation'
    end subroutine cuda_Post_FileIn_Continue_Single_Process_IO_with_Aggregation

    subroutine cuda_Post_FileOut_Continue_Single_Process_IO_with_Aggregation(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)
        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        double precision, allocatable, dimension(:,:,:) :: var_chunk
        integer :: ierr
        
        ! The master rank for data aggregation allocates chunk array which have aggregated data
        if(comm_IO_aggregation%myrank.eq.0) then
            allocate( var_chunk(n1msub, n2msub, n3msub * comm_IO_aggregation%nprocs) )
        endif

        ! The master rank for data aggregation writes time step information
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_time_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            write(myrank, REC=1) timein,dt
            close(myrank)
        endif

        ! The master rank for data aggregation gathers U to its chunk array
        call MPI_Gatherv( Uin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes U
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_U_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            write(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation gathers V to its chunk array
        call MPI_Gatherv( Vin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes V
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_V_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            write(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation gathers W to its chunk array
        call MPI_Gatherv( Win, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes W
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_W_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            write(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation gathers P to its chunk array
        call MPI_Gatherv( Pin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes P
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_P_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            write(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation gathers T to its chunk array
        call MPI_Gatherv( Tin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes T
        if(comm_IO_aggregation%myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_THETA_'//xyzrank//'.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_chunk) )
            write(myrank, REC=1) var_chunk
            close(myrank)
        endif

        ! The master rank for data aggregation deallocates the chunk array for aggregation
        if(comm_IO_aggregation%myrank.eq.0) then
            deallocate( var_chunk )
        endif

        if(myrank.eq.0) print '(a)', 'Write continue file using single process IO with aggregation'
    end subroutine cuda_Post_FileOut_Continue_Single_Process_IO_with_Aggregation

    subroutine cuda_Post_FileIn_Continue_MPI_IO(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)

        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: filep, ierr
        integer(kind=MPI_OFFSET_KIND) :: disp
        
        ! Rank 0 reads time step information and broadcast to every rank
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_time.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            read(myrank, REC=1) timein,dt
            close(myrank)
        endif
        call MPI_Bcast(timein, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
        call MPI_Bcast(dt,     1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

        disp = 0

        ! Read U from a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_filein)//'cont_U.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_read(filep, Uin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Read V from a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_filein)//'cont_V.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_read(filep, Vin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Read W from a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_filein)//'cont_W.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_read(filep, Win, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Read P from a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_filein)//'cont_P.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_read(filep, Pin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Read T from a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_filein)//'cont_THETA.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_read(filep, Tin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Ghostcell update
        call mpi_subdomain_ghostcell_update_real(Uin)
        call mpi_subdomain_ghostcell_update_real(Vin)
        call mpi_subdomain_ghostcell_update_real(Win)
        call mpi_subdomain_ghostcell_update_real(Pin)
        call mpi_subdomain_ghostcell_update_real(Tin)

        if(myrank.eq.0) print '(a)', 'Read continue file using MPI IO'

    end subroutine cuda_Post_FileIn_Continue_MPI_IO

    subroutine cuda_Post_FileOut_Continue_MPI_IO(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)

        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: filep, ierr
        integer(kind=MPI_OFFSET_KIND) :: disp

        ! Rank 0 writes time step information
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_time.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            write(myrank, REC=1) timein,dt
            close(myrank)
        endif

        disp = 0

        ! Write U to a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_fileout)//'cont_U.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_write(filep, Uin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Write V to a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_fileout)//'cont_V.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_write(filep, Vin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Write W to a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_fileout)//'cont_W.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_write(filep, Win, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Write P to a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_fileout)//'cont_P.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_write(filep, Pin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        ! Write T to a single file using MPI IO
        call MPI_File_open(MPI_COMM_WORLD, trim(dir_cont_fileout)//'cont_THETA.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
        call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO, 'native', MPI_INFO_NULL, ierr)
        call MPI_File_write(filep, Tin, 1, ddtype_inner_domain, MPI_STATUS_IGNORE, ierr)
        call MPI_File_close(filep, ierr)

        if(myrank.eq.0) print '(a)', 'Write continue file using MPI IO'

    end subroutine cuda_Post_FileOut_Continue_MPI_IO

    subroutine cuda_Post_FileIn_Continue_MPI_IO_with_Aggregation(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)

        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: filep, ierr
        integer(kind=MPI_OFFSET_KIND) :: disp
        
        double precision, allocatable, dimension(:,:,:) :: var_chunk

        ! Rank 0 reads time step information and broadcast to every rank
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_time.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            read(myrank, REC=1) timein,dt
            close(myrank)
        endif
        call MPI_Bcast(timein, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
        call MPI_Bcast(dt,     1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

        ! The master rank for data aggregation allocates chunk array which have aggregated data
        if(comm_IO_aggregation%myrank.eq.0) then
            allocate( var_chunk(n1msub, n2msub, n3msub * comm_IO_aggregation%nprocs) )
        endif

        disp = 0

        ! The master rank for data aggregation reads U from a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_filein)//'cont_U.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_read(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation scatter the readed U to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Uin, 1, ddtype_inner_domain, 0, comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads V from a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_filein)//'cont_V.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_read(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation scatter the readed V to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Vin, 1, ddtype_inner_domain, 0, comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads W from a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_filein)//'cont_W.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_read(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation scatter the readed W to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Win, 1, ddtype_inner_domain, 0, comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads P from a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_filein)//'cont_P.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_read(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation scatter the readed P to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Pin, 1, ddtype_inner_domain, 0, comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation reads T from a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_filein)//'cont_THETA.bin', MPI_MODE_RDONLY, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_read(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation scatter the readed T to its local communicator using the defined DDT
        call MPI_Scatterv( var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, Tin, 1, ddtype_inner_domain, 0, comm_IO_aggregation%mpi_comm, ierr)

        if(comm_IO_aggregation%myrank.eq.0) then
            deallocate( var_chunk )
        endif

        ! Ghostcell update
        call mpi_subdomain_ghostcell_update_real(Uin)
        call mpi_subdomain_ghostcell_update_real(Vin)
        call mpi_subdomain_ghostcell_update_real(Win)
        call mpi_subdomain_ghostcell_update_real(Pin)
        call mpi_subdomain_ghostcell_update_real(Tin)
    
        if(myrank.eq.0) print '(a)', 'Read continue file using MPI IO with aggregation'

    end subroutine cuda_Post_FileIn_Continue_MPI_IO_with_Aggregation

    subroutine cuda_Post_FileOut_Continue_MPI_IO_with_Aggregation(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)

        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        integer :: filep, ierr
        integer(kind=MPI_OFFSET_KIND) :: disp
        
        double precision, allocatable, dimension(:,:,:) :: var_chunk

        ! Rank 0 writes time step information
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_time.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            write(myrank, REC=1) timein,dt
            close(myrank)
        endif

        ! The master rank for data aggregation allocates chunk array which have aggregated data
        if(comm_IO_aggregation%myrank.eq.0) then
            allocate( var_chunk(n1msub, n2msub, n3msub * comm_IO_aggregation%nprocs) )
        endif

        disp = 0

        ! The master rank for data aggregation gathers U to its chunk array
        call MPI_Gatherv( Uin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes U to a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_fileout)//'cont_U.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_write(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation gathers V to its chunk array
        call MPI_Gatherv( Vin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes V to a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_fileout)//'cont_V.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_write(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation gathers W to its chunk array
        call MPI_Gatherv( Win, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes W to a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_fileout)//'cont_W.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_write(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation gathers P to its chunk array
        call MPI_Gatherv( Pin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes P to a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_fileout)//'cont_P.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_write(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation gathers T to its chunk array
        call MPI_Gatherv( Tin, 1, ddtype_inner_domain, var_chunk, cnts_aggr, disp_aggr, ddtype_aggregation_chunk, 0, &
                        comm_IO_aggregation%mpi_comm, ierr)

        ! The master rank for data aggregation writes T to a single file using MPI IO
        if(comm_IO_aggregation%myrank.eq.0) then
            call MPI_File_open(comm_IO_master%mpi_comm, trim(dir_cont_fileout)//'cont_THETA.bin', MPI_MODE_WRONLY+MPI_MODE_CREATE, MPI_INFO_NULL, filep, ierr)
            call MPI_File_set_view(filep, disp, MPI_DOUBLE_PRECISION, ddtype_global_domain_MPI_IO_aggregation, 'native', MPI_INFO_NULL, ierr)
            call MPI_File_write(filep, var_chunk, size(var_chunk), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
            call MPI_File_close(filep, ierr)
        endif

        ! The master rank for data aggregation deallocates the chunk array for aggregation
        if(comm_IO_aggregation%myrank.eq.0) then
            deallocate( var_chunk )
        endif

        if(myrank.eq.0) print '(a)', 'Write continue file using MPI IO with aggregation'

    end subroutine cuda_Post_FileOut_Continue_MPI_IO_with_Aggregation

    subroutine cuda_Post_FileIn_Continue_Post_Reassembly_IO(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)

        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        double precision, allocatable, dimension(:,:,:) :: var_all
        integer :: ierr

        ! Rank 0 reads time step information and broadcast to every rank
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_time.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            read(myrank, REC=1) timein,dt
            close(myrank)
        endif
        call MPI_Bcast(timein, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
        call MPI_Bcast(dt,     1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 allocates chunk array which have all field array data
        if(myrank.eq.0) allocate( var_all( n1m, n2m, n3m) )

        ! Rank 0 reads U from a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_U.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_all) )
            read(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 scatter U using the defined DDT
        call MPI_Scatterv(var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, Uin, 1, ddtype_inner_domain, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 reads V from a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_V.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_all) )
            read(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 scatter V using the defined DDT
        call MPI_Scatterv(var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, Vin, 1, ddtype_inner_domain, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 reads W from a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_W.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_all) )
            read(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 scatter W using the defined DDT
        call MPI_Scatterv(var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, Win, 1, ddtype_inner_domain, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 reads P from a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_P.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_all) )
            read(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 scatter P using the defined DDT
        call MPI_Scatterv(var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, Pin, 1, ddtype_inner_domain, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 reads T from a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_filein)//'cont_THETA.bin', FORM='UNFORMATTED', &
                STATUS='OLD', ACTION='READ', ACCESS='DIRECT', RECL=sizeof(var_all) )
            read(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 scatter T using the defined DDT
        call MPI_Scatterv(var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, Tin, 1, ddtype_inner_domain, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 deallocates chunk array
        if(myrank.eq.0) deallocate( var_all )

        ! Ghostcell update
        call mpi_subdomain_ghostcell_update_real(Uin)
        call mpi_subdomain_ghostcell_update_real(Vin)
        call mpi_subdomain_ghostcell_update_real(Win)
        call mpi_subdomain_ghostcell_update_real(Pin)
        call mpi_subdomain_ghostcell_update_real(Tin)
    
        if(myrank.eq.0) print '(a)', 'Read continue file using post reassembly IO'

    end subroutine cuda_Post_FileIn_Continue_Post_Reassembly_IO

    subroutine cuda_Post_FileOut_Continue_Post_Reassembly_IO(myrank,timein,dt,Uin,Vin,Win,Pin,Tin)
        use mpi

        implicit none

        integer :: myrank
        double precision :: timein,dt
        double precision, dimension(0:n1sub, 0:n2sub, 0:n3sub) :: Uin,Vin,Win,Pin,Tin

        double precision, allocatable, dimension(:,:,:) :: var_all
        integer :: ierr, i, j, k

        ! Rank 0 writes time step information
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_time.bin', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(timein)*2 )
            write(myrank, REC=1) timein,dt
            close(myrank)
        endif

        ! Rank 0 allocates chunk array which have all field array data
        if(myrank.eq.0) allocate( var_all(n1m, n2m, n3m) )

        ! Rank 0 gathers U using the defined DDT
        call MPI_Gatherv(Uin, 1, ddtype_inner_domain, var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes U to a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_U.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_all) )
            write(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 gathers V using the defined DDT
        call MPI_Gatherv(Vin, 1, ddtype_inner_domain, var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes V to a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_V.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_all) )
            write(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 gathers W using the defined DDT
        call MPI_Gatherv(Win, 1, ddtype_inner_domain, var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes W to a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_W.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_all) )
            write(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 gathers P using the defined DDT
        call MPI_Gatherv(Pin, 1, ddtype_inner_domain, var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes P to a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_P.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_all) )
            write(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 gathers T using the defined DDT
        call MPI_Gatherv(Tin, 1, ddtype_inner_domain, var_all, cnts_pr, disp_pr, ddtype_global_domain_pr_IO, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes T to a single file
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_cont_fileout)//'cont_THETA.bin', FORM='UNFORMATTED', &
                STATUS='REPLACE', ACTION='WRITE', ACCESS='DIRECT', RECL=sizeof(var_all) )
            write(myrank, REC=1) var_all
            close(myrank)
        endif

        ! Rank 0 deallocates chunk array
        if(myrank.eq.0) deallocate( var_all )

        if(myrank.eq.0) print '(a)', 'Write continue file using post reassembly IO'

    end subroutine cuda_Post_FileOut_Continue_Post_Reassembly_IO

    real(rp) function calc_Ug(U, i, j, k, jm, km) result(Ug)
        use mpi_subdomain,  only : dx1, dx2, dx3, dmx1, dmx2, dmx3
        implicit none
        real(rp), dimension(0:,0:,0:), intent(in) :: U
        integer, intent(in) :: i, j, k, jm, km
        real(rp) :: U1, U2

        U1 = ( U(i,j,km)*dx2(jm)+U(i,jm,km)*dx2(j) )/( dx2(j)+dx2(jm) )
        U2 = ( U(i,j,k )*dx2(jm)+U(i,jm,k )*dx2(j) )/( dx2(j)+dx2(jm) )
        Ug = ( U2       *dx3(km)+U1        *dx3(k) )/( dx3(k)+dx3(km) )
    end function calc_Ug

    real(rp) function calc_Vg(V, i, j, k, km, im) result(Vg)
        use mpi_subdomain,  only : dx1, dx2, dx3, dmx1, dmx2, dmx3
        implicit none
        real(rp), dimension(0:,0:,0:), intent(in) :: V
        integer, intent(in) :: i, j, k, km, im
        real(rp) :: V1, V2

        V1   = ( V(im,j,k)*dx3(km)+V(im,j,km)*dx3(k) )/( dx3(k)+dx3(km) )
        V2   = ( V(i ,j,k)*dx3(km)+V(i ,j,km)*dx3(k) )/( dx3(k)+dx3(km) )
        Vg   = ( v2       *dx1(im)+v1        *dx1(i) )/( dx1(i)+dx1(im) )
    end function calc_Vg

    real(rp) function calc_Wg(W, i, j, k, im, jm) result(Wg)
        use mpi_subdomain,  only : dx1, dx2, dx3, dmx1, dmx2, dmx3
        implicit none
        real(rp), dimension(0:,0:,0:), intent(in) :: W
        integer, intent(in) :: i, j, k, im, jm
        real(rp) :: W1, W2

        W1   = ( W(i,jm,k)*dx1(im)+W(im,jm,k)*dx1(i) )/( dx1(i)+dx1(im) )
        W2   = ( W(i,j ,k)*dx1(im)+W(im,j ,k)*dx1(i) )/( dx1(i)+dx1(im) )
        Wg   = ( w2       *dx2(jm)+w1        *dx2(j) )/( dx2(j)+dx2(jm) )
    end function calc_Wg

    real(rp) function calc_C2g(X, i, j, k, im, jm, km) result(Xg)
        use mpi_subdomain,  only : dx1, dx2, dx3, dmx1, dmx2, dmx3
        implicit none
        real(rp), dimension(0:,0:,0:), intent(in) :: X
        integer, intent(in) :: i, j, k, im, jm, km
        real(rp) :: X1, X2, X_y1, X_y2

        X1   = ( X(im,jm,k)*dx3(km)+X(im,jm,km)*dx3(k) )/( dx3(k)+dx3(km) )
        X2   = ( X(i ,jm,k)*dx3(km)+X(i ,jm,km)*dx3(k) )/( dx3(k)+dx3(km) )
        X_y1 = ( X2        *dx1(im)+X1         *dx1(i) )/( dx1(i)+dx1(im) )
        X1   = ( X(im,j ,k)*dx3(km)+X(im,j ,km)*dx3(k) )/( dx3(k)+dx3(km) )
        X2   = ( X(i ,j ,k)*dx3(km)+X(i ,j ,km)*dx3(k) )/( dx3(k)+dx3(km) )
        X_y2 = ( X2        *dx1(im)+X1         *dx1(i) )/( dx1(i)+dx1(im) )
        Xg   = ( X_y2      *dx2(jm)+X_y1       *dx2(j) )/( dx2(j)+dx2(jm) )
    end function calc_C2g

    real(rp) function calc_Ug_d(U_d, i, j, k, jm, km) result(Ug)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        !$acc routine seq
        real(rp), device, dimension(0:,0:,0:), intent(in) :: U_d
        integer, intent(in) :: i, j, k, jm, km
        real(rp) :: U1, U2

        U1 = ( U_d(i,j,km)*dx2_d(jm)+U_d(i,jm,km)*dx2_d(j) )/( dx2_d(j)+dx2_d(jm) )
        U2 = ( U_d(i,j,k )*dx2_d(jm)+U_d(i,jm,k )*dx2_d(j) )/( dx2_d(j)+dx2_d(jm) )
        Ug = ( U2         *dx3_d(km)+U1          *dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
    end function calc_Ug_d

    real(rp) function calc_Vg_d(V_d, i, j, k, km, im) result(Vg)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        !$acc routine seq
        real(rp), device, dimension(0:,0:,0:), intent(in) :: V_d
        integer, intent(in) :: i, j, k, km, im
        real(rp) :: V1, V2

        V1   = ( V_d(im,j,k)*dx3_d(km)+V_d(im,j,km)*dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
        V2   = ( V_d(i ,j,k)*dx3_d(km)+V_d(i ,j,km)*dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
        Vg   = ( v2         *dx1_d(im)+v1          *dx1_d(i) )/( dx1_d(i)+dx1_d(im) )
    end function calc_Vg_d

    real(rp) function calc_Wg_d(W_d, i, j, k, im, jm) result(Wg)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        !$acc routine seq
        real(rp), device, dimension(0:,0:,0:), intent(in) :: W_d
        integer, intent(in) :: i, j, k, im, jm
        real(rp) :: W1, W2

        W1   = ( W_d(i,jm,k)*dx1_d(im)+W_d(im,jm,k)*dx1_d(i) )/( dx1_d(i)+dx1_d(im) )
        W2   = ( W_d(i,j ,k)*dx1_d(im)+W_d(im,j ,k)*dx1_d(i) )/( dx1_d(i)+dx1_d(im) )
        Wg   = ( w2         *dx2_d(jm)+w1          *dx2_d(j) )/( dx2_d(j)+dx2_d(jm) )
    end function calc_Wg_d

    real(rp) function calc_C2g_d(X_d, i, j, k, im, jm, km) result(Xg)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        !$acc routine seq
        real(rp), device, dimension(0:,0:,0:), intent(in) :: X_d
        integer, intent(in) :: i, j, k, im, jm, km
        real(rp) :: X1, X2, X_y1, X_y2

        X1   = ( X_d(im,jm,k)*dx3_d(km)+X_d(im,jm,km)*dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
        X2   = ( X_d(i ,jm,k)*dx3_d(km)+X_d(i ,jm,km)*dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
        X_y1 = ( X2          *dx1_d(im)+X1           *dx1_d(i) )/( dx1_d(i)+dx1_d(im) )
        X1   = ( X_d(im,j ,k)*dx3_d(km)+X_d(im,j ,km)*dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
        X2   = ( X_d(i ,j ,k)*dx3_d(km)+X_d(i ,j ,km)*dx3_d(k) )/( dx3_d(k)+dx3_d(km) )
        X_y2 = ( X2          *dx1_d(im)+X1           *dx1_d(i) )/( dx1_d(i)+dx1_d(im) )
        Xg   = ( X_y2        *dx2_d(jm)+X_y1         *dx2_d(j) )/( dx2_d(j)+dx2_d(jm) )
    end function calc_C2g_d

    subroutine cuda_Post_Fileout_error_3D(P)
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank
        use mpi

        implicit none

        real(rp),         dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub         ) :: P

        real(rp) :: xx, yy, zz
        real(rp) :: pr, err, rmse
        character(len=22) :: filename_instantfield3D, filename, cfile 

        integer :: i,j,k,im,jm,km
    
        filename_instantfield3D='Output_error_3D'
        rmse=0.0d0

        write(cfile, '(I3.3)') myrank 

        filename = 'P_'//trim(adjustl(cfile))//'.PLT'
    
        open(unit=myrank,file=trim(dir_instantfield)//filename)
            write(myrank,*) 'VARIABLES="X","Y","Z","P","exact","err"'  !--
            write(myrank,*) 'zone t="',1,'"','i=',(n1sub-1),'j=',(n2sub-1),'k=',(n3sub-1)

            do k=1, n3msub
            do j=1, n2msub
            do i=1, n1msub
                im = i-1 ; jm = j-1; km = k-1;

                xx = 0.5d0*(x1(i)+x1(i+1))
                yy = 0.5d0*(x2(j)+x2(j+1))
                zz = 0.5d0*(x3(k)+x3(k+1))
                pr = cos(xx*PI)*cos(yy*PI)*cos(zz*PI)
                err = P(i,j,k) - pr
                rmse=rmse + err**2
                write(myrank,'(6(E21.15,1x))' ) x1(i), x2(j), x3(k), P(i,j,k), pr, err
            enddo
            enddo
            enddo
        close(myrank)

        rmse = sqrt(rmse/(n3sub-2)/(n2sub-2)/(n1sub-2))
        write(*,*) 'rmse=', rmse
    
    end subroutine cuda_Post_Fileout_error_3D

end module cuda_Post
