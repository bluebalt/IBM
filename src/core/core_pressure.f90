module core_pressure
    ! use debug
    use global
    use openacc
    use nvtx
    use cufft
    use cudafor
    use mpi_subdomain
    use cuda_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub

    implicit none

    integer :: n3mssub,wv1,wv1sub,wv1ssub,wv1ssubA,wv1ssubB
    integer :: nn1mI,wv1I,nn3mIssb
    integer :: wv1sb,nn3msb
    integer :: wv1Kssb,nn3mK,wv3K

    integer, dimension(2,2) :: plan_fft

    real(rp), allocatable, device, dimension(:,:,:) :: dPhat_d, dP0_d
    real(rp), allocatable, device, dimension(:,:,:) :: dp_d, PRHS_d

    ! For FFT/DCT TDMA coefficient
    real(rp),    allocatable, device, dimension(:)     :: dxk2, dyk2

    ! Pointer (For DCT)
    complex(rp), device, target, allocatable, dimension(:) :: Buff_c1, Buff_c2
       real(rp), device, target, allocatable, dimension(:) :: Buff_1 , Buff_2

    ! BCtype
    character(len=1) :: BCtype(3)

    interface cuda_pressure_TDMA_z
        module procedure cuda_pressure_TDMA_z_real, cuda_pressure_TDMA_z_complex
    end interface

    interface cuda_pressure_transpose_f
        module procedure cuda_pressure_transpose_f_real, cuda_pressure_transpose_f_complex
    end interface

    interface cuda_pressure_transpose_b
        module procedure cuda_pressure_transpose_b_real, cuda_pressure_transpose_b_complex
    end interface

contains 

    subroutine cuda_pressure_BCtype
        use mpi_topology, only : myrank

        if(pbc1==.True.) then
            BCtype(1)='P'
        else
            BCtype(1)='N'
        endif
        if(pbc2==.True.) then
            BCtype(2)='P'
        else
            BCtype(2)='N'
        endif
        if(pbc3==.True.) then
            BCtype(3)='P'
        else
            BCtype(3)='N'
        endif

        if(myrank.eq.0) write(*,'(A, 3X, 3(A, A1, 3X))') "Poisson BC type", 'x-direction: ', BCtype(1), 'y-direction: ', BCtype(2), 'z-direction: ', BCtype(3)

    end subroutine cuda_pressure_BCtype

    subroutine cuda_pressure_init
        use cuda_subdomain,  only : x1_d, x2_d, x3_d
        implicit none
        integer :: i,j,k

        call cuda_pressure_BCtype()

        call cuda_pressure_memory('allocate')

        select case(trim(Poisson_model))
        case('FFT')
            call cuda_pressure_FFT_memory('allocate')
            call cuda_cufft_plan_memory('allocate')
            call cuda_pressure_Poisson_FFT_coefficient()
        case('Multigrid')

        end select

    end subroutine cuda_pressure_init

    subroutine cuda_pressure_clear
        implicit none

        select case(trim(Poisson_model))
        case('FFT')
            call cuda_cufft_plan_memory('clear')
            call cuda_pressure_FFT_memory('clear')
        case('Multigrid')

        end select
        
        call cuda_pressure_memory('clear')

    end subroutine cuda_pressure_clear

    subroutine cuda_pressure_memory(action)
        implicit none
        character(len=*), intent(in) :: action
        integer :: i, j, k

        selectcase(action)
        case('allocate')
            allocate(dPhat_d(0:n1sub,0:n2sub,0:n3sub),dP0_d(0:n1sub,0:n2sub,0:n3sub))
            !$cuf kernel do(3) <<< *,* >>>
            do k=0, n3sub
            do j=0, n2sub
            do i=0, n1sub
                dPhat_d(i,j,k)=real(0.0,rp)
                dP0_d(i,j,k)=real(0.0,rp)
            enddo
            enddo
            enddo

            allocate(prhs_d(1:n1msub,1:n2msub,1:n3msub), dp_d(0:n1sub,0:n2sub,0:n3sub))
            !$cuf kernel do(3) <<< *,* >>>
            do k=0, n3sub
            do j=0, n2sub
            do i=0, n1sub
                dp_d(i,j,k)=real(0.0,rp)
            enddo
            enddo
            enddo

            !$cuf kernel do(3) <<< *,* >>>
            do k=1, n3msub
            do j=1, n2msub
            do i=1, n1msub
                prhs_d(i,j,k)=real(0.0,rp)
            enddo
            enddo
            enddo
            
        case('clear')
            deallocate(dPhat_d, dP0_d)
            deallocate(PRHS_d, dP_d)
        endselect

    end subroutine cuda_pressure_memory

    subroutine cuda_pressure_FFT_memory(action)
        implicit none
        character(len=*), intent(in) :: action

        selectcase(action)
        case('allocate')
            if    (BCtype(1)=='N'.and.BCtype(2)=='N') then
                allocate(Buff_c1(n1msub*n3msub*n2msub/2 + max0(n1msub,n2msub)*n3msub)) ! Considering n/2+1
                allocate(Buff_1( n1sub*n3msub*n2sub ), Buff_2( n1sub*n3msub*n2sub ))
            elseif(BCtype(1)=='N'.and.BCtype(2)=='P') then
                allocate(Buff_c1(n1msub*n3msub*n2msub/2 + max0(n1msub,n2msub)*n3msub), Buff_c2(n1msub*n3msub*n2msub/2 + max0(n1msub,n2msub)*n3msub)) ! Considering n/2+1
                allocate(Buff_1( n1sub*n3msub*n2sub ), Buff_2( n1sub*n3msub*n2sub ))
            elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then
                allocate(Buff_c1(n2msub*n3msub*n1msub/2 + max0(n1msub,n2msub)*n3msub), Buff_c2(n2msub*n3msub*n1msub/2 + max0(n1msub,n2msub)*n3msub)) ! Considering n/2+1
                allocate(Buff_1( n1sub*n3msub*n2sub ), Buff_2( n1sub*n3msub*n2sub )) 
            elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then
                allocate(Buff_c1(n2msub*n3msub*(n1msub/2+1)), Buff_c2(n2msub*n3msub*(n1msub/2+1))) ! Considering n/2+1
                allocate(Buff_1(n1msub*n2msub*n3msub ))
            endif

            allocate(dxk2(1:n1m), dyk2(1:n2m))
        case('clear')
            if    (BCtype(1)=='N'.and.BCtype(2)=='N') then
                deallocate(Buff_c1)
                deallocate(Buff_1,Buff_2)
            elseif(BCtype(1)=='N'.and.BCtype(2)=='P') then
                deallocate(Buff_c1, Buff_c2)
                deallocate(Buff_1,Buff_2)
            elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then
                deallocate(Buff_c1, Buff_c2)
                deallocate(Buff_1,Buff_2)
            elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then
                deallocate(Buff_c1, Buff_c2)
                deallocate(Buff_1)
            endif

            deallocate(dxk2,dyk2)
        endselect

    end subroutine cuda_pressure_FFT_memory

    subroutine cuda_cufft_plan_memory(action)
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        implicit none
        character(len=*), intent(in) :: action
        integer :: nsize, istride, ostride, idist, odist, nbatch, ierr

        selectcase(action)
        case('allocate')
            ! plan_dct_f_x
            nsize = n1m
            istride = 1
            ostride = 1
            idist = n1m
            odist = h1p
            nbatch = n2msub*n3msub
            #ifdef SINGLE_PRECISION
                ierr = cufftPlanMany(plan_fft(1,1), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_R2C, nbatch)
            #elif DOUBLE_PRECISION
                ierr = cufftPlanMany(plan_fft(1,1), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_D2Z, nbatch)
            #endif
            ! plan_dct_b_x
            nsize = n1m
            istride = 1
            ostride = 1
            idist = h1p
            odist = n1m
            nbatch = n2msub*n3msub
            #ifdef SINGLE_PRECISION
                ierr = cufftPlanMany(plan_fft(2,1), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_C2R, nbatch)	
            #elif DOUBLE_PRECISION
                ierr = cufftPlanMany(plan_fft(2,1), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_Z2D, nbatch)	
            #endif

            if(BCtype(1)=='P'.and.BCtype(2)=='P') then
                ! plan_fft_f_y	
                nsize = n2m
                istride = 1
                ostride = 1
                idist = n2m
                odist = n2m
                nbatch = h1p*n3msub
                #ifdef SINGLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(1,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_C2C, nbatch)	
                #elif DOUBLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(1,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_Z2Z, nbatch)	
                #endif
                ! plan_fft_b_y	
                nsize = n2m
                istride = 1
                ostride = 1
                idist = n2m
                odist = n2m
                nbatch = h1p*n3msub
                #ifdef SINGLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(2,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_C2C, nbatch)	
                #elif DOUBLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(2,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_Z2Z, nbatch)
                #endif
            else
                ! plan_dct_f_y
                nsize = n2m
                istride = 1
                ostride = 1
                idist = n2m
                odist = n2m/2+1
                nbatch = n1m*n3msub
                #ifdef SINGLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(1,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_R2C, nbatch)	
                #elif DOUBLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(1,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_D2Z, nbatch)	
                #endif

                ! plan_dct_b_y
                nsize = n2m
                istride = 1
                ostride = 1
                idist = n2m/2+1
                odist = n2m
                nbatch = n1m*n3msub
                #ifdef SINGLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(2,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_C2R, nbatch)	
                #elif DOUBLE_PRECISION
                    ierr = cufftPlanMany(plan_fft(2,2), 1, nsize, null(), istride, idist, null(), ostride, odist, CUFFT_Z2D, nbatch)	
                #endif
            endif
        case('clear')   
            ierr = cufftDestroy(plan_fft(1,1))
            ierr = cufftDestroy(plan_fft(1,2))
            ierr = cufftDestroy(plan_fft(2,2))
            ierr = cufftDestroy(plan_fft(2,1))
        endselect

    end subroutine cuda_cufft_plan_memory

    subroutine cuda_pressure_Poisson_FFT_coefficient()
        implicit none
        real(rp) :: dx1, dx2

        integer :: i, j, k, im, jm, km

        dx1=L1/real(n1m,rp)
        dx2=L2/real(n2m,rp)

        if    (BCtype(1)=='N'.and.BCtype(2)=='N') then
            !$acc parallel loop collapse(1) private(im)
            do i = 1, n1m
                im = i-1
                dxk2(i) = real(4.0,rp) * ( dsin(real(0.5,rp) * real(im,rp) * PI / real(n1m,rp)) )**real(2.0,rp) /(dx1*dx1) 
            enddo
            !$acc parallel loop collapse(1) private(jm)
            do j = 1, n2m
                jm = j-1
                dyk2(j) = real(4.0,rp) * ( dsin(real(0.5,rp) * real(jm,rp) * PI / real(n2m,rp)) )**real(2.0,rp) /(dx2*dx2) 
            enddo
            !$acc end parallel
        elseif(BCtype(1)=='N'.and.BCtype(2)=='P') then
            !$acc parallel loop collapse(1) private(im)
            do i = 1, n1m
                im = i-1
                dxk2(i) = real(4.0,rp) * ( dsin(real(0.5,rp) * real(im,rp) * PI / real(n1m,rp)) )**real(2.0,rp) /(dx1*dx1) 
            enddo
            !$acc parallel loop collapse(1) private(jm)
            do j = 1, n2m
                jm = j-1
                dyk2(j) = real(2.0,rp) * ( real(1.0,rp) - dcos(real(2.0,rp) * real(jm,rp) * PI / real(n2m,rp))) /(dx2*dx2)
            enddo
            !$acc end parallel
        elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then
            !$acc parallel loop collapse(1) private(jm)
            do j = 1, n2m
                jm = j-1
                dyk2(j) = real(4.0,rp) * ( dsin(real(0.5,rp) * real(jm,rp) * PI / real(n2m,rp)) )**real(2.0,rp) /(dx2*dx2) 
            enddo
            !$acc parallel loop collapse(1) private(im)
            do i = 1, n1m
                im = i-1
                dxk2(i) = real(2.0,rp) * ( real(1.0,rp) - dcos(real(2.0,rp) * real(im,rp) * PI / real(n1m,rp))) /(dx1*dx1)
            enddo
            !$acc end parallel
        elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then
            !$acc parallel loop collapse(1) private(im)
            do i = 1, n1m
                im = i-1
                dxk2(i) = real(2.0,rp) * ( real(1.0,rp) - dcos(real(2.0,rp) * real(im,rp) * PI / real(n1m,rp))) /(dx1*dx1)
            enddo
            !$acc parallel loop collapse(1) private(jm)
            do j = 1, n2m
                if(j <= n2m/2+1) then
                    jm = j - 1
                else
                    jm = n2m - j + 1
                endif
                dyk2(j) = real(2.0,rp) * ( real(1.0,rp) - dcos(real(2.0,rp) * real(jm,rp) * PI / real(n2m,rp))) /(dx2*dx2) 
            enddo
            !$acc end parallel
        endif

    end subroutine cuda_pressure_Poisson_FFT_coefficient

    subroutine cuda_pressure_main()
        
        implicit none
        select case(trim(Poisson_model))
        case('FFT')
            call cuda_pressure_Poisson_FFT_1D(PRHS_d, dp_d)
        case('Multigrid')
            ! Multi-grid method!
        end select

    end subroutine cuda_pressure_main
    
    subroutine cuda_pressure_RHS(invRho_d,u_d,v_d,w_d, H_d)
        use cuda_subdomain,   only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks, share_size
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(in )  :: invRho_d, u_d,v_d,w_d
        integer , device, dimension(-1:,-1:,-1:), intent(in )  :: H_d

        blocks  = dim3(block_in_x ,  block_in_y,  block_in_z)
        threads = dim3(thread_in_x, thread_in_y, thread_in_z)

        call nvtxStartRange("Poisson-RHS")
            call cuda_pressure_RHS_kernel<<<blocks, threads, 5*share_size>>>(prhs_d, invRho_d, dPhat_d, u_d,v_d,w_d, H_d, dt, Cmp, n1msub, n2msub, n3msub)     
        call nvtxEndRange

    end subroutine cuda_pressure_RHS

    subroutine cuda_pressure_Poisson_FFT_1D(PRHS_d, dp_d)
        use cuda_subdomain, only : cuda_neumann_BC, cuda_subdomain_ghostcell_update
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        use cublas
        use MPI
        implicit none

        real(rp),             device, dimension(1:,1:,1:) :: PRHS_d
        real(rp),             device, dimension(0:,0:,0:) :: dp_d

        real(rp),    pointer, device, dimension( :, :, :) :: FFT_x1, FFT_x2, FFT_y1, FFT_y2, FFT_x3, FFT_y3
        complex(rp), pointer, device, dimension( :, :, :) :: FFT_xc, FFT_yc

        integer :: ierr

        ! Forward dct
        call nvtxStartRange("Poisson")
        call nvtxStartRange("Poisson-F_x")

        if    ((BCtype(1)=='N'.and.BCtype(2)=='N') .or. (BCtype(1)=='N'.and.BCtype(2)=='P')) then ! X-R2R

            FFT_x2(1:n1msub    ,1:n2msub,1:n3msub) => Buff_1
            call cuda_pressure_DCT_f_pre (PRHS_d, FFT_x2, n1msub, n2msub, n3msub)

            FFT_xc(1:n1msub/2+1,1:n2msub,1:n3msub) => Buff_c1
            ierr = cufftExecD2Z(plan_fft(1,1), FFT_x2, FFT_xc)
            nullify(FFT_x2)

            FFT_x1(1:n1msub    ,1:n2msub,1:n3msub) => Buff_2
            call cuda_pressure_DCT_f_post(FFT_xc, FFT_x1, n1msub, n2msub, n3msub)
            nullify(FFT_xc)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then ! Y-R2R

            FFT_y1(1:n2msub    ,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_transpose_b_real(PRHS_d, FFT_y1, n2msub, n3msub, n1msub, real(1.0,rp))
            
            FFT_y2(1:n2msub    ,1:n3msub,1:n1msub) => Buff_1
            call cuda_pressure_DCT_f_pre (FFT_y1, FFT_y2, n2msub, n3msub, n1msub)
            nullify(FFT_y1)

            FFT_yc(1:n2msub/2+1,1:n3msub,1:n1msub) => Buff_c1
            ierr = cufftExecD2Z(plan_fft(1,2), FFT_y2, FFT_yc)
            nullify(FFT_y2)

            FFT_y1(1:n2msub    ,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_DCT_f_post(FFT_yc, FFT_y1, n2msub, n3msub, n1msub)
            nullify(FFT_yc)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then ! X-R2C

            FFT_x1(1:n1msub    ,1:n2msub,1:n3msub) => Buff_1
            call dcopy(n1msub*n2msub*n3msub, PRHS_d, 1, FFT_x1, 1)  

            FFT_xc(1:n1msub/2+1,1:n2msub,1:n3msub) => Buff_c1
            ierr = cufftExecD2Z(plan_fft(1,1), FFT_x1, FFT_xc)
            nullify(FFT_x1)
    
        endif

        call nvtxEndRange
        call nvtxStartRange("Poisson-F_y")

        if    (BCtype(1)=='N'.and.BCtype(2)=='N') then ! Y-R2R

            FFT_y1(1:n2msub    ,1:n3msub,1:n1msub) => Buff_1
            call cuda_pressure_transpose_b(FFT_x1, FFT_y1, n2msub, n3msub, n1msub, real(1.0,rp))
            nullify(FFT_x1)

            FFT_y2(1:n2msub    ,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_DCT_f_pre (FFT_y1, FFT_y2, n2msub, n3msub, n1msub)
            nullify(FFT_y1)

            FFT_yc(1:n2msub/2+1,1:n3msub,1:n1msub) => Buff_c1
            ierr = cufftExecD2Z(plan_fft(1,2), FFT_y2, FFT_yc)
            nullify(FFT_y2)

            FFT_y1(1:n2msub    ,1:n3msub,1:n1msub) => Buff_1
            call cuda_pressure_DCT_f_post(FFT_yc, FFT_y1, n2msub, n3msub, n1msub)
            nullify(FFT_yc)

            FFT_x1(1:n1msub    ,1:n2msub,1:n3msub) => Buff_2
            call cuda_pressure_transpose_f(FFT_y1, FFT_x1, n1msub, n2msub, n3msub, real(1.0,rp))
            nullify(FFT_y1)

        elseif(BCtype(1)=='N'.and.BCtype(2)=='P') then ! Y-R2C

            FFT_y1(1:n2msub    ,1:n3msub,1:n1msub) => Buff_1
            call cuda_pressure_transpose_b(FFT_x1, FFT_y1, n2msub, n3msub, n1msub, real(1.0,rp))
            nullify(FFT_x1)

            FFT_yc(1:n2msub/2+1,1:n3msub,1:n1msub) => Buff_c1
            ierr = cufftExecD2Z(plan_fft(1,2), FFT_y1, FFT_yc)
            nullify(FFT_y1)

            FFT_xc(1:n1msub,1:n2msub/2+1,1:n3msub) => Buff_c2
            call cuda_pressure_transpose_f(FFT_yc, FFT_xc, n1msub, n2msub/2+1, n3msub, real(1.0,rp))
            nullify(FFT_yc)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then ! X-R2C

            FFT_x1(1:n1msub    ,1:n2msub,1:n3msub) => Buff_1
            call cuda_pressure_transpose_f(FFT_y1, FFT_x1, n1msub, n2msub, n3msub, real(1.0,rp))
            nullify(FFT_y1)

            FFT_xc(1:n1msub/2+1,1:n2msub,1:n3msub) => Buff_c1
            ierr = cufftExecD2Z(plan_fft(1,1), FFT_x1, FFT_xc)
            nullify(FFT_x1)
            
        elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then ! Y-C2C

            FFT_yc(1:n2msub,1:n3msub,1:n1msub/2+1) => Buff_c2
            call cuda_pressure_transpose_b(FFT_xc, FFT_yc, n2msub, n3msub, n1msub/2+1, real(1.0,rp))
            nullify(FFT_xc)

            ierr = cufftExecZ2Z(plan_fft(1,2), FFT_yc, FFT_yc, CUFFT_FORWARD)

            FFT_xc(1:n1msub/2+1,1:n2msub,1:n3msub) => Buff_c1
            call cuda_pressure_transpose_f(FFT_yc, FFT_xc, n1msub/2+1, n2msub, n3msub, real(1.0,rp))
            nullify(FFT_yc)

        endif

        call nvtxEndRange

        call nvtxStartRange("Poisson-TDMA-z")
        if(BCtype(1)=='N'.and.BCtype(2)=='N') then
            call cuda_pressure_TDMA_z(FFT_x1)
        else
            call cuda_pressure_TDMA_z(FFT_xc)
        endif
        call nvtxEndRange

        ! Backward DCT
        call nvtxStartRange("Poisson-B_y")

        if(BCtype(1)=='N'.and.BCtype(2)=='N') then

            FFT_y1(1:n2msub,1:n3msub,1:n1msub) => Buff_1
            call cuda_pressure_transpose_b(FFT_x1, FFT_y1, n2msub, n3msub, n1msub, real(1.0,rp))
            nullify(FFT_x1)

            FFT_yc(1:(n2msub)/2+1,1:n3msub,1:n1msub) => Buff_c1
            FFT_y3(1:n2sub       ,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_DCT_b_pre(FFT_y1, FFT_y3, FFT_yc, n2msub, n3msub, n1msub)
            nullify(FFT_y3, FFT_y1)

            FFT_y1(1:n2msub,1:n3msub,1:n1msub) => Buff_1
            ierr = cufftExecZ2D(plan_fft(2,2), FFT_yc, FFT_y1)
            nullify(FFT_yc)

            FFT_y2(1:n2msub,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_DCT_b_post(FFT_y1, FFT_y2, n2msub, n3msub, n1msub)
            nullify(FFT_y1)

            FFT_x1(1:n1msub,1:n2msub,1:n3msub) => Buff_1
            call cuda_pressure_transpose_f(FFT_y2, FFT_x1, n1msub, n2msub, n3msub, real(1,rp)/real(2*n2m,rp))
            nullify(FFT_y2)

        elseif(BCtype(1)=='N'.and.BCtype(2)=='P') then ! Y-C2R

            FFT_yc(1:n2msub/2+1,1:n3msub,1:n1msub) => Buff_c1
            call cuda_pressure_transpose_b(FFT_xc, FFT_yc, n2msub/2+1, n3msub, n1msub, real(1.0,rp))
            nullify(FFT_xc)

            FFT_y2(1:n2msub,1:n3msub,1:n1msub) => Buff_2
            ierr = cufftExecZ2D(plan_fft(2,2), FFT_yc, FFT_y2)
            nullify(FFT_yc)

            FFT_x1(1:n1msub,1:n2msub,1:n3msub) => Buff_1
            call cuda_pressure_transpose_f(FFT_y2, FFT_x1, n1msub, n2msub, n3msub, real(1,rp)/real(n2m,rp))
            nullify(FFT_y2)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then ! X-C2R

            FFT_x1(1:n1msub,1:n2msub,1:n3msub) => Buff_2
            ierr = cufftExecZ2D(plan_fft(2,1), FFT_xc, FFT_x1)
            nullify(FFT_xc)

            FFT_y1(1:n2msub,1:n3msub,1:n1msub) => Buff_1
            call cuda_pressure_transpose_b(FFT_x1, FFT_y1, n2msub, n3msub, n1msub, real(1,rp)/real(n1m,rp))
            nullify(FFT_x1)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then ! Y-C2C

            FFT_yc(1:n2msub,1:n3msub,1:n1msub/2+1) => Buff_c2
            call cuda_pressure_transpose_b(FFT_xc, FFT_yc, n2msub, n3msub, n1msub/2+1, real(1.0,rp))
            nullify(FFT_xc)

            ierr = cufftExecZ2Z(plan_fft(2,2), FFT_yc, FFT_yc, CUFFT_INVERSE)

            FFT_xc(1:n1msub/2+1,1:n2msub,1:n3msub) => Buff_c1
            call cuda_pressure_transpose_f(FFT_yc, FFT_xc, n1msub/2+1, n2msub, n3msub, real(1,rp)/real(n2m,rp))
            nullify(FFT_yc)

        endif

        call nvtxEndRange

        call nvtxStartRange("Poisson-B_x")

        if((BCtype(1)=='N'.and.BCtype(2)=='N') .or. (BCtype(1)=='N'.and.BCtype(2)=='P')) then ! X-R2R
            FFT_xc(1:n1msub/2+1,1:n2msub,1:n3msub) => Buff_c1
            FFT_x3(1:n1sub     ,1:n2msub,1:n3msub) => Buff_2
            call cuda_pressure_DCT_b_pre(FFT_x1, FFT_x3, FFT_xc, n1msub, n2msub, n3msub)
            nullify(FFT_x1, FFT_x3)

            FFT_x1(1:n1msub,1:n2msub,1:n3msub) => Buff_1
            ierr = cufftExecZ2D(plan_fft(2,1), FFT_xc, FFT_x1)
            nullify(FFT_xc)

            FFT_x2(1:n1msub,1:n2msub,1:n3msub) => Buff_2
            call cuda_pressure_DCT_b_post(FFT_x1, FFT_x2, n1msub, n2msub, n3msub)
            nullify(FFT_x1)

            call dcopy(n1msub*n2msub*n3msub, FFT_x2, 1, PRHS_d, 1)  
            nullify(FFT_x2)

            call dscal(n1msub*n2msub*n3msub, real(1,rp)/real(2*n1m,rp), PRHS_d, 1)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='N') then ! Y-R2R
            
            FFT_yc(1:n2msub/2+1,1:n3msub,1:n1msub) => Buff_c1
            FFT_y3(1:n2sub     ,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_DCT_b_pre(FFT_y1, FFT_y3, FFT_yc, n2msub, n3msub, n1msub)
            nullify(FFT_y1, FFT_y3)

            FFT_y1(1:n2msub,1:n3msub,1:n1msub) => Buff_1
            ierr = cufftExecZ2D(plan_fft(2,2), FFT_yc, FFT_y1)
            nullify(FFT_yc)

            FFT_y2(1:n2msub,1:n3msub,1:n1msub) => Buff_2
            call cuda_pressure_DCT_b_post(FFT_y1, FFT_y2, n2msub, n3msub, n1msub)
            nullify(FFT_y1)

            FFT_x1(1:n1msub,1:n2msub,1:n3msub) => Buff_1
            call cuda_pressure_transpose_f(FFT_y2, FFT_x1, n1msub, n2msub, n3msub, real(1.0,rp))
            nullify(FFT_y2)

            call dcopy(n1msub*n2msub*n3msub, FFT_x1, 1, PRHS_d, 1)
            nullify(FFT_x1)

            call dscal(n1msub*n2msub*n3msub, real(1,rp)/real(2*n2m,rp), PRHS_d, 1)

        elseif(BCtype(1)=='P'.and.BCtype(2)=='P') then ! X-C2R

            FFT_x1(1:n1msub+1,1:n2msub,1:n3msub) => Buff_1
            ierr = cufftExecZ2D(plan_fft(2,1), FFT_xc, FFT_x1)
            nullify(FFT_xc)

            call dcopy(n1msub*n2msub*n3msub, FFT_x1, 1, PRHS_d, 1)
            nullify(FFT_x1)

            call dscal(n1msub*n2msub*n3msub, real(1,rp)/real(n1m,rp), PRHS_d, 1)

        endif

        call nvtxEndRange

        call cuda_pressure_average_elimination(dp_d, PRHS_d)
        call cuda_neumann_BC(dp_d)
        call cuda_subdomain_ghostcell_update(dp_d)

        call nvtxEndRange

    end subroutine cuda_pressure_Poisson_FFT_1D

    subroutine cuda_pressure_Projection(invRho_d,u_d,v_d,w_d,p_d,H_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iS_BC_d, jS_BC_d, kS_BC_d
        use cuda_subdomain,  only : cuda_neumann_BC
        use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        use core_IBM      ,  only : is_solid_center, is_band_center, is_fluid_center, is_band_face, is_fluid_face, is_solid_face
        implicit none
        real(rp), device, dimension( 0:, 0:, 0:)                 :: invRho_d,u_d,v_d,w_d,p_d
        integer , device, dimension(-1:,-1:,-1:), intent(in)     :: H_d
        integer :: i,j,k
        integer :: kp,km  
        integer :: jp,jm
        integer :: ip,im
        integer :: iuc, jvc, kwc
        integer :: H, Him, Hip, Hjm, Hjp, Hkm, Hkp
        integer :: H_x, H_y, H_z

        real(rp) :: invRhoc        
        real(rp) :: Pbc_a,Pbc_b

        call nvtxStartRange("Poisson-Projection")

        !$acc parallel loop collapse(3) &
        !$acc& private(kp,km,jp,jm,ip,im,iuc,jvc,kwc) &
        !$acc& private(invRhoc, H, H_x, H_y, H_z)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            im = i-1; ip = i+1;
            jm = j-1; jp = j+1;
            km = k-1; kp = k+1;
            
            iuc= iS_BC_d(i)
            jvc= jS_BC_d(j)
            kwc= kS_BC_d(k)
            H  = H_d(i ,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp) + &
                 H_d(ip,j,k)+H_d(ip,jp,k)+H_d(ip,j,kp)+H_d(ip,jp,kp)
            H_x = H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)
            H_y = H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,j ,kp)+H_d(ip,j ,kp)
            H_z = H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,jp,k )+H_d(ip,jp,k )

            
            !if(  is_fluid_face(H_x) .or. is_band_face(H_x) ) then
                invRhoc = real(0.5,rp)/dmx1_d(i)*(dx1_d(i)*invRho_d(im,j,k) + dx1_d(im)*invRho_d(i,j,k))
                u_d(i,j,k) = u_d(i,j,k) - dt*Cmp*( (dp_d(i,j,k) - dp_d(im,j,k))/dmx1_d(i)                            *real(iuc,rp)  &
                                            + (invRhoc - real(1.0,rp))*(dPhat_d(i,j,k) - dPhat_d(im,j,k))/dmx1_d(i)) *real(iuc,rp)
            !endif
            !if(  is_fluid_face(H_y) .or. is_band_face(H_y) ) then
                invRhoc = real(0.5,rp)/dmx2_d(j)*(dx2_d(j)*invRho_d(i,jm,k) + dx2_d(jm)*invRho_d(i,j,k))
                v_d(i,j,k) = v_d(i,j,k) - dt*Cmp*( (dp_d(i,j,k) - dp_d(i,jm,k))/dmx2_d(j)                            *real(jvc,rp)  &
                                            + (invRhoc - real(1.0,rp))*(dPhat_d(i,j,k) - dPhat_d(i,jm,k))/dmx2_d(j)) *real(jvc,rp)
            !endif
            !if(  is_fluid_face(H_z) .or. is_band_face(H_z) ) then
                invRhoc = real(0.5,rp)/dmx3_d(k)*(dx3_d(k)*invRho_d(i,j ,km) + dx3_d(km)*invRho_d(i,j,k))
                w_d(i,j,k) = w_d(i,j,k) - dt*Cmp*( (dp_d(i,j,k) - dp_d(i,j,km))/dmx3_d(k)                            *real(kwc,rp)   &
                                            + (invRhoc - real(1.0,rp))*(dPhat_d(i,j,k) - dPhat_d(i,j,km))/dmx3_d(k)) *real(kwc,rp)
            !endif

                p_d(i,j,k) = p_d(i,j,k) + dp_d(i,j,k)
              dP0_d(i,j,k) = (dPhat_d(i,j,k)+dP0_d(i,j,k))/real(2.0,rp)
            dPhat_d(i,j,k) = real(2.0,rp)*dp_d(i,j,k)-dP0_d(i,j,k)

           ! 250327 additional treatment for p_d with IBM by YMG.
            !if( .not. is_fluid_center(H) ) then
             !       p_d(i,j,k) = real(0.0,rp)
             !     dP0_d(i,j,k) = real(0.0,rp)
             !   dPhat_d(i,j,k) = real(0.0,rp)
            !endif
        enddo
        enddo
        enddo
        !$acc end parallel

        call cuda_neumann_BC(p_d)
        
        call nvtxEndRange

    end subroutine cuda_pressure_Projection

    subroutine cuda_pressure_average_elimination(dp_d, PRHS_d)
        use MPI
        use mpi_topology,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3

        implicit none

        real(rp), device, dimension(0:n1sub ,0:n2sub ,0:n3sub )   :: dp_d
        real(rp), device, dimension(1:n1msub,1:n2msub,1:n3msub)   :: PRHS_d
        real(rp) :: AVERsub, AVERmpi_I, AVERmpi_J, AVERmpi_K, AVERmpi
        integer  :: i,j,k, ierr

        AVERsub=real(0.0,rp)
        
        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            AVERsub = AVERsub+PRHS_d(i,j,k)
        enddo
        enddo
        enddo

        AVERmpi_I=real(0.0,rp);AVERmpi_J=real(0.0,rp);AVERmpi_K=real(0.0,rp);AVERmpi=real(0.0,rp);
        call MPI_ALLREDUCE(AVERsub  , AVERmpi_I, 1, MPI_real_type, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(AVERmpi_I, AVERmpi_K, 1, MPI_real_type, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(AVERmpi_K, AVERmpi  , 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)    
        AVERmpi=AVERmpi/real(n1m,rp)/real(n2m,rp)/real(n3m,rp)

        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            dp_d(i,j,k)=PRHS_d(i,j,k)-AVERmpi
        enddo
        enddo
        enddo

    end subroutine cuda_pressure_average_elimination

    subroutine cuda_pressure_DCT_f_pre(in,out,n1,n2,n3)
        implicit none

        integer                                              :: n1, n2, n3
        integer                                              :: i, j, k

        real(rp) , device, dimension(1:n1,1:n2,1:n3) :: in
        real(rp) , device, dimension(1:n1,1:n2,1:n3) :: out

        !$acc parallel loop collapse(3)
        do k=1,n3
        do j=1,n2
        do i=1,n1/2
            out(i     ,j,k) = in(2*i-1              ,j,k) !v(n)
            out(i+n1/2,j,k) = in(2*(n1-(i+(n1/2))+1),j,k) !w(n)
        end do
        end do
        end do
        !$acc end parallel

    end subroutine cuda_pressure_DCT_f_pre

    subroutine cuda_pressure_DCT_f_post(in,out,n1,n2,n3)
        implicit none

        integer                                              :: n1, n2, n3
        integer                                              :: i, j, k

        complex(rp), device, dimension(1:(n1/2)+1,1:n2,1:n3) :: in      
        real(rp)   , device, dimension(1:n1      ,1:n2,1:n3) :: out
    
        real(rp)                                             :: arg

        !$acc parallel loop collapse(3) private(arg)
        do k=1,n3
        do j=1,n2
        do i=1,n1/2
            arg = -PI*real(i-1,rp)/(real(2.0,rp)*real(n1,rp))
            out(i,j,k) = real(2.0,rp)*(dcos(arg)*real(in(i,j,k),rp) - dsin(arg)*dimag(in(i,j,k)))
        end do
        end do
        end do
        !$acc end parallel
        !$acc parallel loop collapse(3) private(arg)
        do k=1,n3
        do j=1,n2
        do i=n1/2+1, n1
            arg = -PI*real(i-1,rp)/(real(2.0,rp)*real(n1,rp))
            out(i,j,k) = real(2.0,rp)*(dcos(arg)*real(in(n1-i+2,j,k),rp) + dsin(arg)*dimag(in(n1-i+2,j,k)))
        end do
        end do
        end do
        !$acc end parallel

    end subroutine cuda_pressure_DCT_f_post

    subroutine cuda_pressure_DCT_b_pre(in1,in2,out,n1,n2,n3)
        implicit none

        integer                                              :: n1, n2, n3
        integer                                              :: i, j, k

        real(rp)   , device, dimension(1:n1      ,1:n2,1:n3) :: in1
        real(rp)   , device, dimension(1:n1+1    ,1:n2,1:n3) :: in2
        complex(rp), device, dimension(1:(n1/2)+1,1:n2,1:n3) :: out
    
        real(rp)                                             :: arg

        !$acc parallel loop collapse(2)
        do k=1,n3
        do j=1,n2
            in2(n1+1,j,k) = real(0.0,rp)
        end do
        end do
        !$acc end parallel
        !$acc parallel loop collapse(3)
        do k=1,n3
        do j=1,n2
        do i=1,n1
            in2(i,j,k) = in1(i,j,k)
        end do
        end do
        end do
        !$acc end parallel
        !$acc parallel loop collapse(3) private(arg)
        do k=1,n3
        do j=1,n2
        do i=1,n1/2+1
            arg        = -PI*real(   i-1,rp)/(real(2.0,rp)*real(n1,rp))
            out(i,j,k) = DCMPLX( ( dcos(arg)*in2(i,j,k)-dsin(arg)*in2(n1+2-i,j,k)), &
                                 (-dsin(arg)*in2(i,j,k)-dcos(arg)*in2(n1+2-i,j,k))  )
        end do
        end do
        end do
        !$acc end parallel

    end subroutine cuda_pressure_DCT_b_pre

    subroutine cuda_pressure_DCT_b_post(in,out,n1,n2,n3)
        implicit none

        integer                                              :: n1, n2, n3
        integer                                              :: i, j, k

        real(rp) , device, dimension(1:n1,1:n2,1:n3) :: in
        real(rp) , device, dimension(1:n1,1:n2,1:n3) :: out

        !$acc parallel loop collapse(3)
        do k=1,n3
        do j=1,n2
        do i=1,n1/2
            out(2*i-1              ,j,k) =  in(i     ,j,k)
            out(2*(n1-(i+(n1/2))+1),j,k) =  in(i+n1/2,j,k)
        end do
        end do
        end do
        !$acc end parallel

    end subroutine cuda_pressure_DCT_b_post

    subroutine cuda_pressure_transpose_f_real(in,out,n1,n2,n3,coefficient)
        implicit none

        integer                                     :: n1, n2, n3
        integer                                     :: i, j, k

        real(rp), device, dimension(1:n2,1:n3,1:n1) :: in      
        real(rp), device, dimension(1:n1,1:n2,1:n3) :: out
        real(rp)                                    :: coefficient

        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3
        do j=1,n2
        do i=1,n1
            out(i,j,k)=in(j,k,i)*coefficient
        enddo
        enddo
        enddo

    end subroutine cuda_pressure_transpose_f_real

    subroutine cuda_pressure_transpose_b_real(in,out,n1,n2,n3,coefficient)
        implicit none

        integer                                     :: n1, n2, n3
        integer                                     :: i, j, k

        real(rp), device, dimension(1:n3,1:n1,1:n2) :: in      
        real(rp), device, dimension(1:n1,1:n2,1:n3) :: out
        real(rp)                                    :: coefficient


        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3
        do j=1,n2
        do i=1,n1
            out(i,j,k)=in(k,i,j)*coefficient
        enddo
        enddo
        enddo  

    end subroutine cuda_pressure_transpose_b_real

    subroutine cuda_pressure_transpose_f_complex(in,out,n1,n2,n3,coefficient)
        implicit none

        integer                                     :: n1, n2, n3
        integer                                     :: i, j, k

        complex(rp), device, dimension(1:n2,1:n3,1:n1) :: in      
        complex(rp), device, dimension(1:n1,1:n2,1:n3) :: out
        real(rp)                                       :: coefficient

        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3
        do j=1,n2
        do i=1,n1
            out(i,j,k)=in(j,k,i)*coefficient
        enddo
        enddo
        enddo

    end subroutine cuda_pressure_transpose_f_complex

    subroutine cuda_pressure_transpose_b_complex(in,out,n1,n2,n3,coefficient)
        implicit none

        integer                                     :: n1, n2, n3
        integer                                     :: i, j, k

        complex(rp), device, dimension(1:n3,1:n1,1:n2) :: in      
        complex(rp), device, dimension(1:n1,1:n2,1:n3) :: out
        real(rp)                                    :: coefficient


        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3
        do j=1,n2
        do i=1,n1
            out(i,j,k)=in(k,i,j)*coefficient
        enddo
        enddo
        enddo  

    end subroutine cuda_pressure_transpose_b_complex 

    subroutine cuda_pressure_TDMA_z_real(d_d)
        use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        use cuda_subdomain,  only : AMI_ptr, ACI_ptr, API_ptr
        use cuda_subdomain,  only : dx3_d, dmx3_d
        use cuda_PaScaL_TDMA_wrapper, only : ptdma_plan_cuda_fft, cuda_ptdma_core

        real(rp),             device, dimension(:,:,:) :: d_d
        real(rp),    pointer, device, dimension(:,:,:) :: a_d, b_d, c_d
        real(rp) :: am, ac, ap
        integer :: i,j,k,kp

        ! Note that memory size are different!(Just for efficiency)
        a_d(1:n1msub,1:n2msub,1:n3msub) => AMI_ptr
        b_d(1:n1msub,1:n2msub,1:n3msub) => ACI_ptr
        c_d(1:n1msub,1:n2msub,1:n3msub) => API_ptr

        !$acc parallel loop collapse(3) private(kp, am, ac, ap) copyin(comm_1d_x1, comm_1d_x2,comm_1d_x3)
        do k = 1, n3msub
        do j = 1, n2m
        do i = 1, n1m
            kp = k+1   

            am = real(1.0,rp)/dx3_d(k)/dmx3_d(k ); if(comm_1d_x3%myrank==0                  .and.k==1      )  am = real(0.0,rp)
            ap = real(1.0,rp)/dx3_d(k)/dmx3_d(kp); if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1.and.k==n3msub )  ap = real(0.0,rp)

            ac =  - am - ap

            a_d(i,j,k) = am
            b_d(i,j,k) = ac - dxk2(i) - dyk2(j)
            c_d(i,j,k) = ap

            if(comm_1d_x1%myrank==0.and.comm_1d_x2%myrank==0.and.comm_1d_x3%myrank==0.and.i==1.and.j==1.and.k==1) then
                a_d(1,1,1) = real(0.0,rp)
                b_d(1,1,1) = real(1.0,rp)
                c_d(1,1,1) = real(0.0,rp)
                d_d(1,1,1) = real(0.0,rp)
            endif    
        end do
        end do
        end do
        !$acc end parallel

        call cuda_ptdma_core(ptdma_plan_cuda_fft, a_d, b_d, c_d, d_d, pbc3)

        nullify(a_d, b_d, c_d)     

    end subroutine cuda_pressure_TDMA_z_real
    
    subroutine cuda_pressure_TDMA_z_complex(d_d)
        use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank, mpi_comm_world
        use mpi_subdomain, only : dx3, dmx3
        use cuda_subdomain,  only : AMI_ptr, ACI_ptr, API_ptr, AMJ_ptr, ACJ_ptr, APJ_ptr, RHS_buff1, RHS_buff2
        use cuda_subdomain,  only : dx3_d, dmx3_d
        use cuda_PaScaL_TDMA_wrapper, only : ptdma_plan_cuda_fft, cuda_ptdma_core

        complex(rp),          device, dimension(:,:,:) :: d_d
        real(rp),    pointer, device, dimension(:,:,:) :: a_r_d, b_r_d, c_r_d, d_r_d
        real(rp),    pointer, device, dimension(:,:,:) :: a_c_d, b_c_d, c_c_d, d_c_d
        real(rp) :: am, ac, ap, temp
        integer  :: iend, jend, ierr
        integer  :: i,j,k, kp 

        ! Note that memory size are different!(Just for efficiency) 
        if    (BCtype(1)=='P') then ! P-N, P-P
            a_r_d(1:n2msub,1:n1msub/2+1,1:n3msub) => AMI_ptr   ; a_c_d(1:n2msub,1:n1msub/2+1,1:n3msub) => AMJ_ptr
            b_r_d(1:n2msub,1:n1msub/2+1,1:n3msub) => ACI_ptr   ; b_c_d(1:n2msub,1:n1msub/2+1,1:n3msub) => ACJ_ptr
            c_r_d(1:n2msub,1:n1msub/2+1,1:n3msub) => API_ptr   ; c_c_d(1:n2msub,1:n1msub/2+1,1:n3msub) => APJ_ptr
            d_r_d(1:n2msub,1:n1msub/2+1,1:n3msub) => RHS_buff1 ; d_c_d(1:n2msub,1:n1msub/2+1,1:n3msub) => RHS_buff2
        elseif(BCtype(2)=='P') then ! N-P
            a_r_d(1:n1msub,1:n2msub/2+1,1:n3msub) => AMI_ptr   ; a_c_d(1:n1msub,1:n2msub/2+1,1:n3msub) => AMJ_ptr
            b_r_d(1:n1msub,1:n2msub/2+1,1:n3msub) => ACI_ptr   ; b_c_d(1:n1msub,1:n2msub/2+1,1:n3msub) => ACJ_ptr
            c_r_d(1:n1msub,1:n2msub/2+1,1:n3msub) => API_ptr   ; c_c_d(1:n1msub,1:n2msub/2+1,1:n3msub) => APJ_ptr
            d_r_d(1:n1msub,1:n2msub/2+1,1:n3msub) => RHS_buff1 ; d_c_d(1:n1msub,1:n2msub/2+1,1:n3msub) => RHS_buff2
        endif

        if    (BCtype(1)=='P') then !Transpose for PASCAL_TDMA. First array row should be even number for alltoall communications.
            !$acc parallel loop collapse(3) private(kp, am, ac, ap) copyin(comm_1d_x1, comm_1d_x2,comm_1d_x3)
            do k = 1, n3msub
            do i = 1, n1msub/2+1
            do j = 1, n2msub
                kp = k+1   
    
                am = real(1.0,rp)/dx3_d(k)/dmx3_d(k ); if(comm_1d_x3%myrank==0                  .and.k==1      )  am = real(0.0,rp)
                ap = real(1.0,rp)/dx3_d(k)/dmx3_d(kp); if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1.and.k==n3msub )  ap = real(0.0,rp)
                ac =  - am - ap
    
                d_r_d(j,i,k) =  real(d_d(i,j,k),rp)
            #ifdef SINGLE_PRECISION
                d_c_d(j,i,k) =  aimag(d_d(i,j,k))
            #elif  DOUBLE_PRECISION
                d_c_d(j,i,k) =  dimag(d_d(i,j,k))
            #endif
    
                a_r_d(j,i,k) = am
                b_r_d(j,i,k) = ac - dxk2(i) - dyk2(j)
                c_r_d(j,i,k) = ap
                a_c_d(j,i,k) = am
                b_c_d(j,i,k) = ac - dxk2(i) - dyk2(j)
                c_c_d(j,i,k) = ap
    
            if(comm_1d_x3%myrank==0.and.i==1.and.j==1.and.k==1) then
                a_r_d(1,1,1) = real(0.0,rp)
                b_r_d(1,1,1) = real(1.0,rp)
                c_r_d(1,1,1) = real(0.0,rp)
                d_r_d(1,1,1) = real(0.0,rp)
                a_c_d(1,1,1) = real(0.0,rp)
                b_c_d(1,1,1) = real(1.0,rp)
                c_c_d(1,1,1) = real(0.0,rp)
                d_c_d(1,1,1) = real(0.0,rp)
            endif
    
            end do
            end do
            end do
            !$acc end parallel

            call cuda_ptdma_core(ptdma_plan_cuda_fft, a_r_d, b_r_d, c_r_d, d_r_d, pbc3)
            call cuda_ptdma_core(ptdma_plan_cuda_fft, a_c_d, b_c_d, c_c_d, d_c_d, pbc3)

            nullify(a_r_d, b_r_d, c_r_d, a_c_d, b_c_d, c_c_d)     

            !$cuf kernel do(3) <<<*,*>>>
            do k = 1, n3msub
            do j = 1, n2msub
            do i = 1, n1msub/2+1
            #ifdef SINGLE_PRECISION
                d_d(i,j,k) =  CMPLX(d_r_d(j,i,k), d_c_d(j,i,k))
            #elif  DOUBLE_PRECISION
                d_d(i,j,k) = DCMPLX(d_r_d(j,i,k), d_c_d(j,i,k))
            #endif
            enddo
            enddo
            enddo

        elseif(BCtype(2)=='P') then
            !$acc parallel loop collapse(3) private(kp, am, ac, ap) copyin(comm_1d_x1, comm_1d_x2,comm_1d_x3)
            do k = 1, n3msub
            do j = 1, n2msub/2+1
            do i = 1, n1msub
                kp = k+1   
    
                am = real(1.0,rp)/dx3_d(k)/dmx3_d(k ); if(comm_1d_x3%myrank==0                  .and.k==1      )  am = real(0.0,rp)
                ap = real(1.0,rp)/dx3_d(k)/dmx3_d(kp); if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1.and.k==n3msub )  ap = real(0.0,rp)
    
                ac =  - am - ap
    
                d_r_d(i,j,k) =  real(d_d(i,j,k),rp)
            #ifdef SINGLE_PRECISION
                d_c_d(i,j,k) =  aimag(d_d(i,j,k))
            #elif  DOUBLE_PRECISION
                d_c_d(i,j,k) =  dimag(d_d(i,j,k))
            #endif
    
                a_r_d(i,j,k) = am
                b_r_d(i,j,k) = ac - dxk2(i) - dyk2(j)
                c_r_d(i,j,k) = ap
                a_c_d(i,j,k) = am
                b_c_d(i,j,k) = ac - dxk2(i) - dyk2(j)
                c_c_d(i,j,k) = ap
    
            if(comm_1d_x3%myrank==0.and.i==1.and.j==1.and.k==1) then
                a_r_d(1,1,1) = real(0.0,rp)
                b_r_d(1,1,1) = real(1.0,rp)
                c_r_d(1,1,1) = real(0.0,rp)
                d_r_d(1,1,1) = real(0.0,rp)
                a_c_d(1,1,1) = real(0.0,rp)
                b_c_d(1,1,1) = real(1.0,rp)
                c_c_d(1,1,1) = real(0.0,rp)
                d_c_d(1,1,1) = real(0.0,rp)
            endif
    
            end do
            end do
            end do
            !$acc end parallel

            call cuda_ptdma_core(ptdma_plan_cuda_fft, a_r_d, b_r_d, c_r_d, d_r_d, pbc3)
            call cuda_ptdma_core(ptdma_plan_cuda_fft, a_c_d, b_c_d, c_c_d, d_c_d, pbc3)

            nullify(a_r_d, b_r_d, c_r_d, a_c_d, b_c_d, c_c_d)     

            !$cuf kernel do(3) <<<*,*>>>
            do k = 1, n3msub
            do j = 1, n2msub/2+1
            do i = 1, n1msub
            #ifdef SINGLE_PRECISION
                d_d(i,j,k) =  CMPLX(d_r_d(i,j,k), d_c_d(i,j,k))
            #elif  DOUBLE_PRECISION
                d_d(i,j,k) = DCMPLX(d_r_d(i,j,k), d_c_d(i,j,k))
            #endif
            enddo
            enddo
            enddo
        endif

        nullify(d_r_d, d_c_d)     

    end subroutine cuda_pressure_TDMA_z_complex

    attributes(global) subroutine cuda_pressure_RHS_kernel(prhs_d, invRho_d, dPhat_d, u_d,v_d,w_d, H_d, dt, Cmp, n1, n2, n3)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain, only : iC_BC_d, jC_BC_d, kC_BC_d
        use core_boundary,  only : XMBC_d, YMBC_d, ZMBC_d
        
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(in )  :: invRho_d, dPhat_d, u_d,v_d,w_d
        real(rp), device, dimension( 1:, 1:, 1:), intent(out)  :: prhs_d
        integer , device, dimension(-1:,-1:,-1:), intent(in )  :: H_d

        real(rp), value, intent(in) :: dt, Cmp
        integer,  value, intent(in) :: n1, n2, n3

        integer :: i, j, k
        integer :: im ,ip ,jm ,jp ,km ,kp
        integer :: ium,iup,jvm,jvp,kwm,kwp

        integer :: tim, ti, tip, tjm, tj, tjp, tkm, tk, tkp

        real(rp) :: DivUm,cbc
        real(rp) :: ddpdx1,ddpdx2,ddpdy3,ddpdy4,ddpdz5,ddpdz6
        real(rp) :: invRho1,invRho2,invRho3,invRho4,invRho5,invRho6
        real(rp) :: ExtraTerm

        real(rp), shared ::  dPhat(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1)
        real(rp), shared :: invRho(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1)
        real(rp), shared ::      U(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1)
        real(rp), shared ::      V(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1)
        real(rp), shared ::      W(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1)

        i = (blockidx%x-1) * blockdim%x + threadidx%x; im=i-1; ip=i+1;
        j = (blockidx%y-1) * blockdim%y + threadidx%y; jm=j-1; jp=j+1;
        k = (blockidx%z-1) * blockdim%z + threadidx%z; km=k-1; kp=k+1;

        ti = threadidx%x; tim = ti-1; tip = ti+1; 
        tj = threadidx%y; tjm = tj-1; tjp = tj+1; 
        tk = threadidx%z; tkm = tk-1; tkp = tk+1; 

        if ((i <= n1) .and. (j <= n2) .and. (k <= n3)) then

            ium = iC_BC_d(im); iup = iC_BC_d(ip)
            jvm = jC_BC_d(jm); jvp = jC_BC_d(jp)
            kwm = kC_BC_d(km); kwp = kC_BC_d(kp)

                                                  dPhat(ti,tj,tk)  = dPhat_d(i,j,k)
            if( ti.eq.1         )                 dPhat(tim,tj,tk) = dPhat_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) )dPhat(tip,tj,tk) = dPhat_d(ip,j,k)
            if( tj.eq.1         )                 dPhat(ti,tjm,tk) = dPhat_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) )dPhat(ti,tjp,tk) = dPhat_d(i,jp,k)
            if( tk.eq.1         )                 dPhat(ti,tj,tkm) = dPhat_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) )dPhat(ti,tj,tkp) = dPhat_d(i,j,kp)

                                                  invRho(ti,tj,tk)  = invRho_d(i,j,k)
            if( ti.eq.1         )                 invRho(tim,tj,tk) = invRho_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) )invRho(tip,tj,tk) = invRho_d(ip,j,k)
            if( tj.eq.1         )                 invRho(ti,tjm,tk) = invRho_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) )invRho(ti,tjp,tk) = invRho_d(i,jp,k)
            if( tk.eq.1         )                 invRho(ti,tj,tkm) = invRho_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) )invRho(ti,tj,tkp) = invRho_d(i,j,kp)

            U(ti,tj,tk) = U_d(i,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) U(tip,tj,tk) = U_d(ip,j,k)
            V(ti,tj,tk) = V_d(i,j,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) V(ti,tjp,tk) = V_d(i,jp,k)
            W(ti,tj,tk) = W_d(i,j,k)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) W(ti,tj,tkp) = W_d(i,j,kp)
            call syncthreads()

            DivUm = ( real(iup,rp) *U(tip,tj,tk) -  real(ium,rp) *U(ti,tj,tk)  )/dx1_d(i)    &
                  + ( real(jvp,rp) *V(ti,tjp,tk) -  real(jvm,rp) *V(ti,tj,tk)  )/dx2_d(j)    &
                  + ( real(kwp,rp) *W(ti,tj,tkp) -  real(kwm,rp) *W(ti,tj,tk)  )/dx3_d(k)

            cbc = ( real(1-ium,rp) * XMBC_d(j,k,1,1) /dx1_d(i) - real(1-iup,rp) * XMBC_d(j,k,2,1) /dx1_d(i) )  &
                + ( real(1-jvm,rp) * YMBC_d(i,k,1,2) /dx2_d(j) - real(1-jvp,rp) * YMBC_d(i,k,2,2) /dx2_d(j) )  &
                + ( real(1-kwm,rp) * ZMBC_d(i,j,1,3) /dx3_d(k) - real(1-kwp,rp) * ZMBC_d(i,j,2,3) /dx3_d(k) )

            ddpdx1 = (dPhat(ti ,tj,tk) - dPhat(tim,tj,tk))/dmx1_d(i )
            ddpdx2 = (dPhat(tip,tj,tk) - dPhat(ti ,tj,tk))/dmx1_d(ip)

            ddpdy3 = (dPhat(ti,tj ,tk) - dPhat(ti,tjm,tk))/dmx2_d(j )
            ddpdy4 = (dPhat(ti,tjp,tk) - dPhat(ti,tj ,tk))/dmx2_d(jp)

            ddpdz5 = (dPhat(ti,tj,tk ) - dPhat(ti,tj,tkm))/dmx3_d(k )
            ddpdz6 = (dPhat(ti,tj,tkp) - dPhat(ti,tj,tk ))/dmx3_d(kp)

            invRho1 = real(0.5,rp)/dmx1_d(i )*(dx1_d(im)*invRho(ti,tj,tk) + dx1_d(i)*invRho(tim,tj,tk))
            invRho2 = real(0.5,rp)/dmx1_d(ip)*(dx1_d(ip)*invRho(ti,tj,tk) + dx1_d(i)*invRho(tip,tj,tk))
            invRho3 = real(0.5,rp)/dmx2_d(j )*(dx2_d(jm)*invRho(ti,tj,tk) + dx2_d(j)*invRho(ti,tjm,tk))
            invRho4 = real(0.5,rp)/dmx2_d(jp)*(dx2_d(jp)*invRho(ti,tj,tk) + dx2_d(j)*invRho(ti,tjp,tk))
            invRho5 = real(0.5,rp)/dmx3_d(k )*(dx3_d(km)*invRho(ti,tj,tk) + dx3_d(k)*invRho(ti,tj,tkm))
            invRho6 = real(0.5,rp)/dmx3_d(kp)*(dx3_d(kp)*invRho(ti,tj,tk) + dx3_d(k)*invRho(ti,tj,tkp))

            ExtraTerm = ((real(1.0,rp)-invRho2)*ddpdx2 - (real(1.0,rp)-invRho1)*ddpdx1)/dx1_d(i)    &
                      + ((real(1.0,rp)-invRho4)*ddpdy4 - (real(1.0,rp)-invRho3)*ddpdy3)/dx2_d(j)    &
                      + ((real(1.0,rp)-invRho6)*ddpdz6 - (real(1.0,rp)-invRho5)*ddpdz5)/dx3_d(k) 
                            
            PRHS_d(i,j,k) = (DivUm - cbc)/dt/Cmp + ExtraTerm
        endif

    end subroutine cuda_pressure_RHS_kernel

end module core_pressure