module core_momentum
    ! use debug
    use global
    use nvtx
    use mpi_subdomain
    use cuda_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    use cudafor

    implicit none
    real(rp),         allocatable, dimension(:,:,:)  ::    u,    v,    w,   p
    real(rp), device, allocatable, dimension(:,:,:)  ::  u_d,  v_d,  w_d, p_d
    real(rp), device, allocatable, dimension(:,:,:)  :: du_d, dv_d, dw_d
    real(rp), device, allocatable, dimension(:,:,:)  :: invRho_d, Mu_d

contains    

    subroutine cuda_momentum_init
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none

        call cuda_momentum_variables_memory('allocate')
        call cuda_momentum_coeffi_memory('allocate')

        selectcase(trim(problem))
        case('RBC') !RBC
            call cuda_momentum_init_IBM()
        case('Channel-periodic') ! channel flow
            call cuda_momentum_init_channel()
        case('UBL') ! boundary layer flow
            call cuda_momentum_init_IBM()
        case('Channel-XSEM') ! XSEM channel flow
            call cuda_momentum_init_IBM()
        case('Manual')
            call cuda_momentum_init_manual()
        end select

        call cuda_subdomain_ghostcell_update(u_d)
        call cuda_subdomain_ghostcell_update(v_d)
        call cuda_subdomain_ghostcell_update(w_d)
        call cuda_subdomain_ghostcell_update(p_d)

    end subroutine cuda_momentum_init

    subroutine cuda_momentum_clear
        implicit none

        call cuda_momentum_coeffi_memory('clear')   
        call cuda_momentum_variables_memory('clear')
              
    end subroutine cuda_momentum_clear

    subroutine cuda_momentum_variables_memory(action)
        use interface    , only : allocate_and_init
        implicit none
        character(len=*), intent(in) :: action

        selectcase(action)
        case('allocate')
            call allocate_and_init(u, n1sub, n2sub, n3sub)
            call allocate_and_init(v, n1sub, n2sub, n3sub)
            call allocate_and_init(w, n1sub, n2sub, n3sub)
            call allocate_and_init(p, n1sub, n2sub, n3sub)

            allocate(u_d(0:n1sub,0:n2sub,0:n3sub),v_d(0:n1sub,0:n2sub,0:n3sub),w_d(0:n1sub,0:n2sub,0:n3sub), p_d(0:n1sub,0:n2sub,0:n3sub))
            u_d=u; v_d=v; w_d=w; p_d=p

            allocate(du_d(0:n1sub,0:n2sub,0:n3sub),dv_d(0:n1sub,0:n2sub,0:n3sub),dw_d(0:n1sub,0:n2sub,0:n3sub))
        case('clear')
            deallocate(u,v,w,p)
            deallocate(u_d,v_d,w_d,p_d)
            deallocate(du_d,dv_d,dw_d)
        endselect
    end subroutine cuda_momentum_variables_memory

    subroutine cuda_momentum_coeffi_memory(action)
        implicit none
        character(len=*), intent(in) :: action
        integer :: i, j, k

        selectcase(action)
        case('allocate')
            allocate(invRho_d(0:n1sub,0:n2sub,0:n3sub),Mu_d(0:n1sub,0:n2sub,0:n3sub))

            !$acc parallel loop collapse(3)
            do k=0,n3sub
            do j=0,n2sub
            do i=0,n1sub
                    invRho_d(i,j,k) = real(1.0,rp)
                        Mu_d(i,j,k) = real(1.0,rp)
            enddo               
            enddo
            enddo
            !$acc end parallel
        case('clear')
            deallocate(invRho_d,Mu_d)
        endselect
        
    end subroutine cuda_momentum_coeffi_memory

    subroutine cuda_momentum_init_IBM()
        use core_IBM       , only : H_d
        use cuda_subdomain,  only : x1_d, x2_d, x3_d
        implicit none
        integer :: i,j,k, ip,jp,kp, H

        !$acc parallel loop collapse(3) private(ip,jp,kp,H)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            ip = i+1
            jp = j+1
            kp = k+1
            H = H_d(i,j,k) + H_d(ip,j,k) + H_d(i,jp,k) + H_d(i,j,kp) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)
    
            u_d(i,j,k) = real(0.0,rp)
            v_d(i,j,k) = real(0.0,rp)
            w_d(i,j,k) = real(0.0,rp)
            p_d(i,j,k) = real(0.0,rp)
            ! Boundary condition of building domain will be needed!

        enddo
        enddo
        enddo

    end subroutine cuda_momentum_init_IBM

    subroutine cuda_momentum_init_manual()
        use core_IBM       , only : H_d
        use cuda_subdomain,  only : x1_d, x2_d, x3_d
        implicit none
        integer :: i,j,k, ip,jp,kp, H

        !$acc parallel loop collapse(3) private(ip,jp,kp,H)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            ip = i+1
            jp = j+1
            kp = k+1
            H = H_d(i,j,k) + H_d(ip,j,k) + H_d(i,jp,k) + H_d(i,j,kp) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)
    
            u_d(i,j,k) = real(1.0,rp)
            v_d(i,j,k) = real(0.0,rp)
            w_d(i,j,k) = real(0.0,rp)
            p_d(i,j,k) = real(0.0,rp)
            ! Boundary condition of building domain will be needed!

        enddo
        enddo
        enddo

    end subroutine cuda_momentum_init_manual
    
    ! Setting random seed for parrallel debuging
    subroutine cuda_momentum_init_random_seed(RanNum1, RanNum2, RanNum3)
        use mpi
        implicit none
    
        integer :: ierr, n
        integer :: myrank
        integer, allocatable :: seed(:)
        real(rp), dimension(0:n1sub,0:n2sub,0:n3sub) :: RanNum1, RanNum2, RanNum3
    
        ! Get the rank of the current process
        call MPI_Comm_rank(MPI_COMM_WORLD, myrank, ierr)
    
        ! Initialize the random number generator with a unique seed for each process
        call random_seed(size = n)
        allocate(seed(n))
        seed = myrank + 37  ! Ensure each process has a unique seed
        call random_seed(put=seed)
        deallocate(seed)
    
        ! Generate random numbers locally
        call random_number(RanNum1)
        call random_number(RanNum2)
        call random_number(RanNum3)
    end subroutine cuda_momentum_init_random_seed
    
    subroutine cuda_momentum_init_channel()
        use cuda_subdomain,  only : x1_d, x2_d, x3_d, dx1_d, dx2_d, dx3_d
        use mpi_topology  ,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use core_IBM      ,  only : H_d
        use MPI
        implicit none

        real(rp),         allocatable, dimension(:,:,:) :: RanNum1  , RanNum2  , RanNum3
        real(rp), device, allocatable, dimension(:,:,:) :: RanNum1_d, RanNum2_d, RanNum3_d

        integer :: i, j, k, kp, km, jp, jm, ip, im, ierr
        integer :: H, Hip, Hjp, Hkp, Hijp, Hikp, Hjkp
        
        real(rp) :: Zh, Umx
        real(rp) :: Um, Um_total, Vm, Vm_total, Wm, Wm_total
        
        Umx  = real(1.5,rp)

        !$cuf kernel do(3) <<<*,*>>>
        do k=0,n3sub
        do j=0,n2sub
        do i=0,n1sub
            u_d(i,j,k) = real(0.0,rp)
            v_d(i,j,k) = real(0.0,rp)
            w_d(i,j,k) = real(0.0,rp)
            p_d(i,j,k) = real(0.0,rp)
        enddo
        enddo
        enddo

        allocate(RanNum1  (0:n1sub,0:n2sub,0:n3sub), RanNum2  (0:n1sub,0:n2sub,0:n3sub), RanNum3  (0:n1sub,0:n2sub,0:n3sub))
        RanNum1 = real(0.0,rp);  RanNum2 = real(0.0,rp);  RanNum3 = real(0.0,rp)

        call random_seed()
        call random_number(RanNum1)
        call random_number(RanNum2)
        call random_number(RanNum3)

        ! call cuda_momentum_init_random_seed(RanNum1, RanNum2, RanNum3)

        allocate(RanNum1_d(0:n1sub,0:n2sub,0:n3sub), RanNum2_d(0:n1sub,0:n2sub,0:n3sub), RanNum3_d(0:n1sub,0:n2sub,0:n3sub))
        RanNum1_d=RanNum1; RanNum2_d=RanNum2;  RanNum3_d=RanNum3
        deallocate(RanNum1, RanNum2, RanNum3)

        ! Eliminate mean quantities
        Um=real(0.0,rp); Vm=real(0.0,rp); Wm=real(0.0,rp)

        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub       
            RanNum1_d(i,j,k) = RanNum1_d(i,j,k) - real(0.5,rp)
            RanNum2_d(i,j,k) = RanNum2_d(i,j,k) - real(0.5,rp)
            RanNum3_d(i,j,k) = RanNum3_d(i,j,k) - real(0.5,rp)
        enddo
        enddo
        enddo

        !$cuf kernel do(3) <<<*,*>>> !reduction(+:Um,Vm,Wm)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub       
            Um = Um + RanNum1_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
            Vm = Vm + RanNum2_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
            Wm = Wm + RanNum3_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
        enddo
        enddo
        enddo

        ierr = cudaDeviceSynchronize()
        call MPI_ALLREDUCE(Um    , Um_total,     1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLREDUCE(Vm    , Vm_total,     1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLREDUCE(Wm    , Wm_total,     1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)

        Um_total = Um_total / Volume
        Vm_total = Vm_total / Volume 
        Wm_total = Wm_total / Volume

        !$cuf kernel do(3) <<<*,*>>>
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub       
            RanNum1_d(i,j,k) = RanNum1_d(i,j,k) - Um_total
            RanNum2_d(i,j,k) = RanNum2_d(i,j,k) - Vm_total
            RanNum3_d(i,j,k) = RanNum3_d(i,j,k) - Wm_total
        enddo
        enddo
        enddo   

        Um=real(0.0,rp); Um_total=real(0.0,rp)
        Vm=real(0.0,rp); Vm_total=real(0.0,rp)
        Wm=real(0.0,rp); Wm_total=real(0.0,rp)

        !$acc parallel loop collapse(3) private(Zh) reduction(+:Um,Vm,Wm) copy(Um,Wm,Vm)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            Zh = real(0.5,rp)*( x3_d(k)+x3_d(k+1) )
            ! For channel flow
            U_d(i,j,k) = Umx*(real(1.0,rp)-(Zh/real(L3/2,rp)-real(1.0,rp))**real(2.0,rp)) + vper*Umx*RanNum1_d(i,j,k)
            ! For uniform
            !u_d(i,j,k) = real(1.0,rp) + vper*Umx*RanNum1_d(i,j,k)
            
            v_d(i,j,k) = vper*Umx*RanNum2_d(i,j,k)
            w_d(i,j,k) = vper*Umx*RanNum3_d(i,j,k)

            Um = Um + u_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
            Vm = Vm + v_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
            Wm = Wm + w_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
        enddo
        enddo
        enddo
        !$acc end parallel

        deallocate(RanNum1_d,RanNum2_d,RanNum3_d)

        !$acc parallel loop collapse(3) &
        !$acc& private(H, Hip, Hjp, Hkp, Hijp, Hikp, Hjkp) reduction(-:Um,Vm,Wm) copy(Um,Wm,Vm)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            kp = k + 1
            jp = j + 1
            ip = i + 1
            H   =H_d(i ,j ,k )
            Hip =H_d(ip,j ,k )
            Hjp =H_d(i ,jp,k )
            Hkp =H_d(i ,j ,kp)
            Hijp=H_d(ip,jp,k )
            Hikp=H_d(ip,j ,kp)
            Hjkp=H_d(i ,jp,kp)

            if( MOD((H+Hjp+Hkp+Hjkp),10) .eq. 0 ) then
                Um = Um - u_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
                u_d(i,j,k)=real(0.0,rp)
            endif
            if( MOD((H+Hip+Hkp+Hikp),10) .eq. 0 ) then
                Vm = Vm - v_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
                v_d(i,j,k)=real(0.0,rp)
            endif
            if( MOD((H+Hip+Hjp+Hijp),10) .eq. 0 ) then
                Wm = Wm - w_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
                w_d(i,j,k)=real(0.0,rp)
            endif
        enddo
        enddo
        enddo
        !$acc end parallel  
        ierr = cudaDeviceSynchronize()
        call MPI_ALLREDUCE(Um    , Um_total,     1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLREDUCE(Vm    , Vm_total,     1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLREDUCE(Wm    , Wm_total,     1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)

        Um_total = Um_total / Volume
        Vm_total = Vm_total / Volume 
        Wm_total = Wm_total / Volume

        Um=real(0.0,rp); Vm=real(0.0,rp); Wm=real(0.0,rp)

        !$acc parallel loop collapse(3) &
        !$acc& private(H, Hip, Hjp, Hkp, Hijp, Hikp, Hjkp) reduction(+:Um,Vm,Wm) copy(Um,Wm,Vm)
        do k=0,n3sub
        do j=0,n2sub
        do i=0,n1sub
            kp = k + 1
            jp = j + 1
            ip = i + 1
            H   =H_d(i ,j ,k )
            Hip =H_d(ip,j ,k )
            Hjp =H_d(i ,jp,k )
            Hkp =H_d(i ,j ,kp)
            Hijp=H_d(ip,jp,k )
            Hikp=H_d(ip,j ,kp)
            Hjkp=H_d(i ,jp,kp)

            if( MOD((H+Hjp+Hkp+Hjkp),10) .ne. 0 ) then
                u_d(i,j,k)=u_d(i,j,k) - (Um_total-real(1.0,rp))
            endif
            if( MOD((H+Hip+Hkp+Hikp),10) .ne. 0 ) then
                v_d(i,j,k)=v_d(i,j,k) - Vm_total
            endif
            if( MOD((H+Hip+Hjp+Hijp),10) .ne. 0 ) then
                w_d(i,j,k)=w_d(i,j,k) - Wm_total
            endif

            Um = Um + u_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
            Vm = Vm + v_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
            Wm = Wm + w_d(i,j,k) * dx1_d(i) * dx2_d(j) * dx3_d(k)
        enddo
        enddo
        enddo
        !$acc end parallel

        ierr = cudaDeviceSynchronize()
        call MPI_ALLREDUCE(Um, Um_total, 1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLREDUCE(Vm, Vm_total, 1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLREDUCE(Wm, Wm_total, 1, MPI_real_type, MPI_SUM, MPI_COMM_WORLD, ierr)
        Um_total = Um_total / Volume
        Vm_total = Vm_total / Volume 
        Wm_total = Wm_total / Volume

        if(myrank==0) Write(*,'(1A20,1A5,1F8.3,1A5,1F8.3,1A5,1F8.3)') "init Condition","Um:", Um_total,"Vm:", Vm_total, "Wm:", Wm_total

    end subroutine cuda_momentum_init_channel

    subroutine cuda_momentum_coeffi(T_d)
        implicit none
        real(rp), device, intent(in) :: T_d(0:,0:,0:)
        real(rp), device, allocatable, dimension(:) :: tmp_d
        integer :: i,j,k


        if(trim(problem).eq.'RBC') then
            !$acc parallel loop collapse(3)
            do k=0,n3sub
            do j=0,n2sub
            do i=0,n1sub
             ! tmp_d(i)=DeltaT*t(i,j,k)
             ! Mu(i,j,k) = (a10 + a10*(a11*tmp_d(i) + a12*tmp_d(i)**2. + a13*tmp_d(i)**3. + a14*tmp_d(i)**4. + a15*tmp_d(i)**5.))   &
             !            *(d10 + d10*(d11*tmp_d(i) + d12*tmp_d(i)**2. + d13*tmp_d(i)**3. + d14*tmp_d(i)**4. + d15*tmp_d(i)**5.))/Mu0
             ! invRho_d(i,j,k) = Rho0/(a10 + a10*(a11*tmp_d(i) + a12*tmp_d(i)**2.d0 + a13*tmp_d(i)**3.d0 + a14*tmp_d(i)**4.d0 + a15*tmp_d(i)**5.d0))
                Mu_d(i,j,k)     = real(1.0,rp)
                invRho_d(i,j,k) = real(1.0,rp)
            enddo
            enddo
            enddo
            !$acc end parallel
        else
            ! For forced Convection
            !$acc parallel loop collapse(3)
            do k=0,n3sub
            do j=0,n2sub
            do i=0,n1sub
                Mu_d(i,j,k)     = real(1.0,rp)
                invRho_d(i,j,k) = real(1.0,rp)
            enddo
            enddo
            enddo
            !$acc end parallel
        endif

    end subroutine cuda_momentum_coeffi

    ! Momentum solver ===========================================================================================================================!
    subroutine cuda_momentum_solvedU(T_d, H_d, action)
        use cuda_PaScaL_TDMA_wrapper, only : cuda_ptdma_core, ptdma_plan_cuda_x1, ptdma_plan_cuda_x2, ptdma_plan_cuda_x3
        use core_boundary           , only : XMBC_d, YMBC_d, ZMBC_d
        use cuda_subdomain          , only : RHS_buff1, RHS_buff2, AMK_ptr, ACK_ptr, APK_ptr, AMI_ptr, ACI_ptr, API_ptr, AMJ_ptr, ACJ_ptr, APJ_ptr
        use cuda_subdomain          , only : cuda_subdomain_ghostcell_update, cuda_transpose_kernel
        use cuda_subdomain          , only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks, share_size
        implicit none

        ! 1: Physical data
        real(rp), device, dimension( 0:, 0:, 0:), intent(in ) :: T_d
        integer , device, dimension(-1:,-1:,-1:), intent(in ) :: H_d
        character(len=*), intent(in) :: action

        ! 2: Temporatory data
        real(rp), device, pointer, dimension(:,:,:) :: API_d,  ACI_d,  AMI_d, &
                                                       APJ_d,  ACJ_d,  AMJ_d, &
                                                       APK_d,  ACK_d,  AMK_d, &
                                                      RHS1_d, RHS2_d, RHS3_d

        APK_d(1:n1msub,1:n2msub,1:n3msub) => APK_ptr; ACK_d(1:n1msub,1:n2msub,1:n3msub) => ACK_ptr; AMK_d(1:n1msub,1:n2msub,1:n3msub) => AMK_ptr
        API_d(1:n2msub,1:n3msub,1:n1msub) => API_ptr; ACI_d(1:n2msub,1:n3msub,1:n1msub) => ACI_ptr; AMI_d(1:n2msub,1:n3msub,1:n1msub) => AMI_ptr
        APJ_d(1:n3msub,1:n1msub,1:n2msub) => APJ_ptr; ACJ_d(1:n3msub,1:n1msub,1:n2msub) => ACJ_ptr; AMJ_d(1:n3msub,1:n1msub,1:n2msub) => AMJ_ptr

        call nvtxStartRange("Amatrix")
            RHS1_d(1:n1msub,1:n2msub,1:n3msub) => RHS_buff1
            blocks  = dim3( block_in_x,  block_in_y,  block_in_z)
            threads = dim3(thread_in_x, thread_in_y, thread_in_z)
            selectcase(action)
            case('U')
                call cuda_momentum_solvedU_Amatrix_kernel<<<blocks, threads, 1*share_size>>>(RHS1_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d,  &
                                                                                             T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, H_d,   &
                                                                                             XMBC_d, YMBC_d, ZMBC_d,  &
                                                                                             i_indexS,          &
                                                                                             Cmu, Cmp, Cmt, DeltaT, dt, presgrad1, n1msub, n2msub, n3msub)
            case('V')
                call cuda_momentum_solvedV_Amatrix_kernel<<<blocks, threads, 1*share_size>>>(RHS1_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                                             T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, du_d, H_d,        &
                                                                                             XMBC_d, YMBC_d, ZMBC_d,  &
                                                                                             j_indexS,          &
                                                                                             Cmu, Cmp, Cmt, DeltaT, dt, n1msub, n2msub, n3msub) 
            case('W')
                call cuda_momentum_solvedW_Amatrix_kernel<<<blocks, threads, 1*share_size>>>(RHS1_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                                            T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, du_d, dv_d, H_d,    &
                                                                                            XMBC_d, YMBC_d, ZMBC_d,  &
                                                                                            k_indexS,          &
                                                                                            Cmu, Cmp, Cmt, DeltaT, Buoyancy, Ground_T, dt, n1msub, n2msub, n3msub)
            endselect
        call nvtxEndRange
        call nvtxStartRange("TDMA1")
            call cuda_ptdma_core(ptdma_plan_cuda_x3, AMK_d, ACK_d, APK_d, RHS1_d, pbc3)
            nullify(AMK_d, ACK_d, APK_d)
        call nvtxEndRange
        call nvtxStartRange("Transpose1")
            RHS2_d(1:n2msub,1:n3msub,1:n1msub) => RHS_buff2
            blocks  = dim3( block_in_y,  block_in_z,  block_in_x)
            threads = dim3(thread_in_y, thread_in_z, thread_in_x)
            call cuda_transpose_kernel<<<blocks, threads>>>(RHS1_d, RHS2_d, n2msub, n3msub, n1msub)
            nullify(RHS1_d)
        call nvtxEndRange
        call nvtxStartRange("TDMA2")
            call cuda_ptdma_core(ptdma_plan_cuda_x1, AMI_d, ACI_d, API_d, RHS2_d, pbc1)
            nullify(AMI_d, ACI_d, API_d)
        call nvtxEndRange
        call nvtxStartRange("Transpose2")   
            RHS3_d(1:n3msub,1:n1msub,1:n2msub) => RHS_buff1
            blocks  = dim3( block_in_z,  block_in_x,  block_in_y)
            threads = dim3(thread_in_z, thread_in_x, thread_in_y)
            call cuda_transpose_kernel<<<blocks, threads>>>(RHS2_d, RHS3_d, n3msub, n1msub, n2msub)
            nullify(RHS2_d)
        call nvtxEndRange
        call nvtxStartRange("TDMA3")
            call cuda_ptdma_core(ptdma_plan_cuda_x2, AMJ_d, ACJ_d, APJ_d, RHS3_d, pbc2)
            nullify(AMJ_d, ACJ_d, APJ_d)
        call nvtxEndRange
        call nvtxStartRange("Transpose3")
            blocks  = dim3(block_in_x, block_in_y, block_in_z)
            threads = dim3(thread_in_x, thread_in_y, thread_in_z)
            selectcase(action)
            case('U')
                call cuda_momentum_solutionupdate_kernel<<<blocks, threads>>>(RHS3_d, du_d, 1, n1msub, n2msub, n3msub)
            case('V')
                call cuda_momentum_solutionupdate_kernel<<<blocks, threads>>>(RHS3_d, dv_d, 2, n1msub, n2msub, n3msub)
            case('W')
                call cuda_momentum_solutionupdate_kernel<<<blocks, threads>>>(RHS3_d, dw_d, 3, n1msub, n2msub, n3msub)
            endselect
            nullify(RHS3_d)
        call nvtxEndRange
        call nvtxStartRange("Ghostcell")
            selectcase(action)
            case('U')
                call cuda_subdomain_ghostcell_update(du_d)
            case('V')
                call cuda_subdomain_ghostcell_update(dv_d)
            case('W')
                call cuda_subdomain_ghostcell_update(dw_d)
            endselect
        call nvtxEndRange

    end subroutine cuda_momentum_solvedU

    subroutine cuda_momentum_blockLdU(T_d, H_d, action)
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        use cuda_subdomain, only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(in   ) :: T_d
        integer , device, dimension(-1:,-1:,-1:), intent(in   ) :: H_d
        character(len=*), intent(in) :: action
                                                                
        blocks  = dim3(block_in_x ,  block_in_y,  block_in_z)
        threads = dim3(thread_in_x, thread_in_y, thread_in_z)

        call nvtxStartRange("Kernel")
        selectcase(action)
        case('dV')
            call cuda_momentum_blockLdV_kernel<<<blocks, threads>>>(T_d, v_d, dv_d, dw_d, invRho_d, Mu_d, H_d, &
                                                                    dt, Cmu, j_indexS, n1msub, n2msub, n3msub)
        case('dU')
            call cuda_momentum_blockLdU_kernel<<<blocks, threads>>>(T_d, u_d, du_d, dv_d, dw_d, invRho_d, Mu_d, H_d, &
                                                                    dt, Cmu, i_indexS, n1msub, n2msub, n3msub)       
        endselect
        call nvtxEndRange
        call nvtxStartRange("Ghostcell")
        selectcase(action)
        case('dV')
                call cuda_subdomain_ghostcell_update(dv_d)
        case('dU')
                call cuda_subdomain_ghostcell_update(du_d)
        endselect
        call nvtxEndRange

    end subroutine cuda_momentum_blockLdU

    subroutine cuda_momentum_pseudoupdateUVW(H_d)
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        use cuda_subdomain, only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks
        implicit none

        integer , device, dimension(-1:,-1:,-1:), intent(in   ) ::  H_d
        integer(kind=cuda_stream_kind) :: stream1, stream2, stream3
        integer                        :: istat
                                                                
        blocks  = dim3( block_in_x,  block_in_y,  block_in_z)
        threads = dim3(thread_in_x, thread_in_y, thread_in_z)
        call nvtxStartRange("pseudoupdateUVW-update")
            istat = cudaStreamCreate(stream1)
            istat = cudaStreamCreate(stream2)
            istat = cudaStreamCreate(stream3)

            call cuda_momentum_pseudoupdateuvw_kernel<<<blocks, threads, 0, stream1>>>(u_d, du_d, H_d, 1, n1msub, n2msub, n3msub)
            call cuda_momentum_pseudoupdateuvw_kernel<<<blocks, threads, 0, stream2>>>(v_d, dv_d, H_d, 2, n1msub, n2msub, n3msub)
            call cuda_momentum_pseudoupdateuvw_kernel<<<blocks, threads, 0, stream3>>>(w_d, dw_d, H_d, 3, n1msub, n2msub, n3msub)

            istat = cudaStreamSynchronize(stream1)
            istat = cudaStreamSynchronize(stream2)
            istat = cudaStreamSynchronize(stream3)
            
            istat = cudaStreamDestroy(stream1)
            istat = cudaStreamDestroy(stream2)
            istat = cudaStreamDestroy(stream3)
        call nvtxEndRange
        call nvtxStartRange("pseudoupdateUVW-Ghostcell")
            call cuda_subdomain_ghostcell_update(u_d)
            call cuda_subdomain_ghostcell_update(v_d)
            call cuda_subdomain_ghostcell_update(w_d)
        call nvtxEndRange

    end subroutine cuda_momentum_pseudoupdateUVW

    subroutine cuda_momentum_masscorrection(H_d, dp_d, myrank)
        use MPI
        use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d

        implicit none
        integer :: i,j,k
        integer :: myrank
        real(rp), device, dimension( 0:, 0:, 0:), intent(in ) :: dp_d
        integer , device, dimension(-1:,-1:,-1:), intent(in ) :: H_d
        integer :: H, Hjp, Hkp, Hjkp

        real(rp) :: flow1, flow1_total
        real(rp) :: DMpresg, DMpresg_total
        real(rp), device :: package(1:2), package_I(1:2), package_K(1:2), package_total(1:2)
        integer :: ierr

        flow1      =real(0.0,rp); DMpresg      =real(0.0,rp)
        flow1_total=real(0.0,rp); DMpresg_total=real(0.0,rp)
        package=real(0.0,rp); package_I=real(0.0,rp); package_K=real(0.0,rp); package_total=real(0.0,rp)

        !$acc parallel loop collapse(3) reduction(+:flow1,DMpresg) private(H,Hjp, Hkp, Hjkp)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            H   =H_d(i,j  ,k  )
            Hjp =H_d(i,j+1,k  )
            Hkp =H_d(i,j  ,k+1)
            Hjkp=H_d(i,j+1,k+1)

            flow1  =  flow1 + (u_d(i,j,k)-du_d(i,j,k))*dx2_d(j)*dmx1_d(i)*dx3_d(k)
            DMpresg=DMpresg +  u_d(i,j,k)*dx2_d(j)*dmx1_d(i)*dx3_d(k) - dt*(dp_d(i,j,k)-dp_d(i-1,j,k))*dx2_d(j)*dx3_d(k)
        enddo
        enddo
        enddo
        !$acc end parallel

        package(1)=flow1
        package(2)=DMpresg
        ierr = cudaStreamSynchronize()
        call MPI_Allreduce(package  , package_I    ,2,MPI_real_type,MPI_SUM,comm_1d_x1%mpi_comm, ierr)
        call MPI_Allreduce(package_I, package_K    ,2,MPI_real_type,MPI_SUM,comm_1d_x3%mpi_comm, ierr)
        call MPI_Allreduce(package_K, package_total,2,MPI_real_type,MPI_SUM,comm_1d_x2%mpi_comm, ierr)
        
        flow1_total   = package_total(1)
        DMpresg_total = package_total(2)
        DMpresg_total = (DMpresg_total-flow1_total)/Volume/dt
        presgrad1     = presgrad1 + DMpresg_total

        !$acc parallel loop collapse(3) private(H,Hjp, Hkp, Hjkp)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            H   =H_d(i,j  ,k  )
            Hjp =H_d(i,j+1,k  )
            Hkp =H_d(i,j  ,k+1)
            Hjkp=H_d(i,j+1,k+1)

            u_d(i,j,k)=u_d(i,j,k)-dt*DMpresg_total
        enddo
        enddo
        enddo
        !$acc end parallel

    end subroutine cuda_momentum_masscorrection

    ! Kernel ==================================================================================================================================!
    attributes(global) subroutine cuda_momentum_solvedU_Amatrix_kernel(RHS_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                       T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, H_d,       &
                                                                       XMBC_d, YMBC_d, ZMBC_d,  &
                                                                       i_indexS,          &
                                                                       Cmu, Cmp, Cmt, DeltaT, dt, presgrad1, n1, n2, n3)

        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iS_BC_d, jC_BC_d, kC_BC_d
        use core_IBM      ,  only : is_band_face, is_fluid_face, is_solid_face
        implicit none
        ! 1: Physical data
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d
        real(rp), device, intent(in) :: XMBC_d(0:,0:,:,:), YMBC_d(0:,0:,:,:), ZMBC_d(0:,0:,:,:)

        ! 2: Temporatory data
        real(rp), device, intent(out), dimension(:,:,:) :: RHS_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMK_d, ACK_d, APK_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMI_d, ACI_d, API_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMJ_d, ACJ_d, APJ_d

        integer,  value, intent(in) :: i_indexS
        real(rp), value, intent(in) :: Cmu, Cmp, Cmt, DeltaT, dt, presgrad1
        integer,  value, intent(in) :: n1, n2, n3

        integer :: im, i, ip, ium, iuc, iup, tim, ti, tip
        integer :: jm, j, jp, jum, juc, jup, tjm, tj, tjp
        integer :: km, k, kp, kum, kuc, kup, tkm, tk, tkp

        integer :: H_x, HAPK, HAMK, HAPI, HAMI, HAPJ, HAMJ

        real(rp) :: u1,u2,v3,v4,w5,w6
        real(rp) :: dudx1,dudx2,dudy3,dudy4,dudz5,dudz6
        real(rp) :: dvdx3,dvdx4,dwdx5,dwdx6
        real(rp) :: mua, mub, muc, mu3, mu4, mu5, mu6
        real(rp) :: viscous_u1,viscous_u2,viscous_u3,viscous_u12,viscous_u13,Tc
        real(rp) :: ubc_down,ubc_up
        real(rp) :: M11MI, M11CI, M11PI, M11MJ, M11CJ, M11PJ, M11MK, M11CK, M11PK
        real(rp) :: M12Vn, M13Wn
        real(rp) :: M12Vall_down, M12Vall_up, M13Wall_down, M13Wall_up
        real(rp) :: invRhoc, invRhocCmu_half
        real(rp) :: RHS
        real(rp) :: Teijk, Teim
        real(rp) :: Vijk, Vim, Vjp, Vimjp
        real(rp) :: Wijk, Wim, Wkp, Wimkp
        real(rp) :: Pijk, Pim
        real(rp) :: Muijk, Mujm, Muimjm, Mujp, Muimjp, Mukm, Muimkm, Mukp, Muimkp, Muim
        real(rp) :: UBCxbt, UBCxup
        real(rp) :: UBCybt, UBCyup, VBCybtim, VBCybt, VBCyupim, VBCyup
        real(rp) :: UBCzbt, UBCzup, WBCzbtim, WBCzbt, WBCzupim, WBCzup

        real(rp), shared, dimension(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1) :: U

        real(rp), parameter :: alpha = 0.0d0
        real(rp) :: diss_u1, diss_u2, diss_v3, diss_v4, diss_w5, diss_w6

        i = (blockidx%x-1) * blockdim%x + threadidx%x; im = max(i,i_indexS)-1 ; ip = i+1; ! To prevent NaN values (when dividing by dx..)
        j = (blockidx%y-1) * blockdim%y + threadidx%y; jm = j-1               ; jp = j+1; 
        k = (blockidx%z-1) * blockdim%z + threadidx%z; km = k-1               ; kp = k+1;

        if (i <= n1 .and. j <= n2 .and. k <= n3) then
            
            ti = threadidx%x; tim = ti-1; tip = ti+1; 
            tj = threadidx%y; tjm = tj-1; tjp = tj+1; 
            tk = threadidx%z; tkm = tk-1; tkp = tk+1; 

            ium = iS_BC_d(im); iuc = iS_BC_d(i); iup = iS_BC_d(ip)
            jum = jC_BC_d(jm); juc = jC_BC_d(j); jup = jC_BC_d(jp)
            kum = kC_BC_d(km); kuc = kC_BC_d(k); kup = kC_BC_d(kp)

                                                   U(ti,tj,tk)  = u_d(i,j,k)
            if( ti.eq.1         )                  U(tim,tj,tk) = u_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) U(tip,tj,tk) = u_d(ip,j,k)
            if( tj.eq.1         )                  U(ti,tjm,tk) = u_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) U(ti,tjp,tk) = u_d(i,jp,k)
            if( tk.eq.1         )                  U(ti,tj,tkm) = u_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) U(ti,tj,tkp) = u_d(i,j,kp)
            call syncthreads()

            Vijk = v_d(i,j ,k) ; Vim   = v_d(im,j ,k)
            Vjp  = v_d(i,jp,k) ; Vimjp = v_d(im,jp,k)

            Wijk = w_d(i,j,k ) ; Wim  = w_d(im,j,k )
            Wkp  = w_d(i,j,kp) ; Wimkp= w_d(im,j,kp)

            Muijk = Mu_d(i ,j,k); Mujm   = Mu_d(i ,jm,k); Mujp   = Mu_d(i ,jp,k); Mukm  =Mu_d(i ,j,km); Mukp  =Mu_d(i ,j,kp)
            Muim  = Mu_d(im,j,k); Muimjm = Mu_d(im,jm,k); Muimjp = Mu_d(im,jp,k); Muimkm=Mu_d(im,j,km); Muimkp=Mu_d(im,j,kp)  

            Pijk  = p_d(i,j,k) ; Pim = p_d(im,j,k)

            invRhoc        = real(0.5,rp)*(dx1_d(im)*invRho_d(i,j ,k )+dx1_d(i)*invRho_d(im,j ,k ) )/dmx1_d(i)
            invRhocCmu_half= real(0.5,rp)* Cmu*invRhoc

            ! X direction
            UBCxbt = XMBC_d(j,k,1,1)
            UBCxup = XMBC_d(j,k,2,1)

            ! Y direction
            UBCybt  = YMBC_d(i ,k,1,1)   
            UBCyup  = YMBC_d(i ,k,2,1)   
            VBCybtim= YMBC_d(im,k,1,2)   
            VBCybt  = YMBC_d(i ,k,1,2) 
            VBCyupim= YMBC_d(im,k,2,2) 
            VBCyup  = YMBC_d(i ,k,2,2)

            ! Z direction
            UBCzbt  = ZMBC_d(i ,j,1,1)   
            UBCzup  = ZMBC_d(i ,j,2,1)   
            WBCzbtim= ZMBC_d(im,j,1,3)   
            WBCzbt  = ZMBC_d(i ,j,1,3) 
            WBCzupim= ZMBC_d(im,j,2,3) 
            WBCzup  = ZMBC_d(i ,j,2,3) 

            u1 = real(0.5,rp)*(U(tim,tj,tk) + U(ti,tj,tk))       
            u2 = real(0.5,rp)*(U(tip,tj,tk) + U(ti,tj,tk))  
            dudx1 = (U(ti ,tj ,tk ) - U(tim,tj ,tk ))/ dx1_d(im)
            dudx2 = (U(tip,tj ,tk ) - U(ti ,tj ,tk ))/ dx1_d(i )
            dudy3 = (U(ti ,tj ,tk ) - U(ti ,tjm,tk ))/dmx2_d(j )
            dudy4 = (U(ti ,tjp,tk ) - U(ti ,tj ,tk ))/dmx2_d(jp)
            dudz5 = (U(ti ,tj ,tk ) - U(ti ,tj ,tkm))/dmx3_d(k )
            dudz6 = (U(ti ,tj ,tkp) - U(ti ,tj ,tk ))/dmx3_d(kp)

            v3 = real(0.5,rp)*(dx1_d(im)*Vijk + dx1_d(i)*Vim  )/dmx1_d(i)
            v4 = real(0.5,rp)*(dx1_d(im)*Vjp  + dx1_d(i)*Vimjp)/dmx1_d(i)
            dvdx3 = (Vijk - Vim  )/dmx1_d(i)
            dvdx4 = (Vjp  - Vimjp)/dmx1_d(i)

            w5 = real(0.5,rp)*(dx1_d(im)*Wijk + dx1_d(i)*Wim  )/dmx1_d(i)
            w6 = real(0.5,rp)*(dx1_d(im)*Wkp  + dx1_d(i)*Wimkp)/dmx1_d(i)
            dwdx5 = (Wijk - Wim  )/dmx1_d(i)
            dwdx6 = (Wkp  - Wimkp)/dmx1_d(i)

            muc = real(0.5,rp)*(dx1_d(im)*Muijk + dx1_d(i)*Muim  )/dmx1_d(i )
            mua = real(0.5,rp)*(dx1_d(im)*Mujm  + dx1_d(i)*Muimjm)/dmx1_d(i )
            mub = real(0.5,rp)*(dx1_d(im)*Mujp  + dx1_d(i)*Muimjp)/dmx1_d(i )
            mu3 = real(0.5,rp)*(dx2_d(jm)*muc   + dx2_d(j)*mua   )/dmx2_d(j )
            mu4 = real(0.5,rp)*(dx2_d(jp)*muc   + dx2_d(j)*mub   )/dmx2_d(jp)

            mua = real(0.5,rp)*(dx1_d(im)*Mukm  + dx1_d(i)*Muimkm)/dmx1_d(i )
            mub = real(0.5,rp)*(dx1_d(im)*Mukp  + dx1_d(i)*Muimkp)/dmx1_d(i )
            mu5 = real(0.5,rp)*(dx3_d(km)*muc   + dx3_d(k)*mua   )/dmx3_d(k )
            mu6 = real(0.5,rp)*(dx3_d(kp)*muc   + dx3_d(k)*mub   )/dmx3_d(kp)

            diss_u1 = alpha * abs(u1) / dx1_d(im)
            diss_u2 = alpha * abs(u2) / dx1_d(i)
            diss_v3 = alpha * abs(v3) / dmx2_d(j)
            diss_v4 = alpha * abs(v4) / dmx2_d(jp)
            diss_w5 = alpha * abs(w5) / dmx3_d(k)
            diss_w6 = alpha * abs(w6) / dmx3_d(kp)

            !M11Un--------------------------------------------------------------------------------------------
            !1   : X-direction (NoBC)
            !1-1 : Viscous              ! mu * d^2( )/dx^2
            M11MI = - invRhocCmu_half *  (                    + Muim / dx1_d(im) ) / dmx1_d(i) * real(2.0,rp) 
            M11CI = - invRhocCmu_half *  ( - Muijk / dx1_d(i) - Muim / dx1_d(im) ) / dmx1_d(i) * real(2.0,rp) 
            M11PI = - invRhocCmu_half *  ( + Muijk / dx1_d(i)                    ) / dmx1_d(i) * real(2.0,rp) 
            !1-2 : Convection              ! Un*d( )/dx                   ! (dUn/dx)*( )       
            !M11MI = M11MI + real(0.25,rp)* (               - u1/dx1_d(im) + real(0.5,rp) * (         + dudx1 ) )
            !M11CI = M11CI + real(0.25,rp)* ( - u2/dx1_d(i) + u1/dx1_d(im) + real(0.5,rp) * ( + dudx2 + dudx1 ) )
            !M11PI = M11PI + real(0.25,rp)* ( + u2/dx1_d(i)                + real(0.5,rp) * ( + dudx2         ) )

            M11MI = M11MI + real(0.25,rp) * ( (-u1/dx1_d(im) - diss_u1) + real(0.5,rp) * (dudx1) )
            M11CI = M11CI + real(0.25,rp) * ( (-u2/dx1_d(i) + u1/dx1_d(im) + diss_u1 + diss_u2) + real(0.5,rp) * (dudx2 + dudx1) )
            M11PI = M11PI + real(0.25,rp) * ( ( u2/dx1_d(i) - diss_u2) + real(0.5,rp) * (dudx2) )

            !2   : Y-direction (NoBC)
            !2-1 : Viscous               ! mu * d^2( )/dy^2 
            M11MJ = - invRhocCmu_half * (                  + mu3/dmx2_d(j) ) / dx2_d(j)
            M11CJ = - invRhocCmu_half * ( - mu4/dmx2_d(jp) - mu3/dmx2_d(j) ) / dx2_d(j)  
            M11PJ = - invRhocCmu_half * ( + mu4/dmx2_d(jp)                 ) / dx2_d(j)               
            !2-2 : Convection         ! Vn*d( )/dy 
            !M11MJ = M11MJ + real(0.25,rp)* (                 - v3/dmx2_d(j) )
            !M11CJ = M11CJ + real(0.25,rp)* ( - v4/dmx2_d(jp) + v3/dmx2_d(j) )
            !M11PJ = M11PJ + real(0.25,rp)* ( + v4/dmx2_d(jp)                )
            M11MJ = M11MJ + real(0.25,rp) * ( -v3/dmx2_d(j)  - diss_v3 )
            M11CJ = M11CJ + real(0.25,rp) * ( -v4/dmx2_d(jp) + v3/dmx2_d(j) + diss_v3 + diss_v4 )
            M11PJ = M11PJ + real(0.25,rp) * (  v4/dmx2_d(jp) - diss_v4 )

            !3   : Z-direction (NoBC)
            !3-1 : Viscous             ! mu * d^2( )/dz^2 
            M11MK = - invRhocCmu_half * (                  + mu5/dmx3_d(k) ) / dx3_d(k) 
            M11CK = - invRhocCmu_half * ( - mu6/dmx3_d(kp) - mu5/dmx3_d(k) ) / dx3_d(k) 
            M11PK = - invRhocCmu_half * ( + mu6/dmx3_d(kp)                 ) / dx3_d(k) 
            !3-2 : Convection            ! Wn*d( )/dz 
            !M11MK = M11MK + real(0.25,rp)* (                 - w5/dmx3_d(k) )
            !M11CK = M11CK + real(0.25,rp)* ( - w6/dmx3_d(kp) + w5/dmx3_d(k) )
            !M11PK = M11PK + real(0.25,rp)* ( + w6/dmx3_d(kp)                )

            M11MK = M11MK + real(0.25,rp) * ( -w5/dmx3_d(k)  - diss_w5 )
            M11CK = M11CK + real(0.25,rp) * ( -w6/dmx3_d(kp) + w5/dmx3_d(k) + diss_w5 + diss_w6 )
            M11PK = M11PK + real(0.25,rp) * (  w6/dmx3_d(kp) - diss_w6 )

            !4   : RHS
            viscous_u1  = (Muijk*dudx2 - Muim*dudx1) / dmx1_d(i) 
            viscous_u2  = (mu4  *dudy4 - mu3 *dudy3) /  dx2_d(j)
            viscous_u3  = (mu6  *dudz6 - mu5 *dudz5) /  dx3_d(k)            
            viscous_u12 = (mu4  *dvdx4 - mu3 *dvdx3) /  dx2_d(j) 
            viscous_u13 = (mu6  *dwdx6 - mu5 *dwdx5) /  dx3_d(k)
            !4-1 : rn (* 1/dt*un are offseted in Au^n term.) (NoBC+BC)
            RHS  = invRhocCmu_half * ( (viscous_u1 + viscous_u2 + viscous_u3) + (viscous_u1 + viscous_u12 + viscous_u13) )

            !4-2A:       ! M11Un (NoBC)
            RHS  = RHS - ( + M11MI * real(ium,rp) * U(tim,tj,tk) + M11MJ * real(jum,rp) * U(ti,tjm,tk) + M11MK * real(kum,rp) * U(ti,tj,tkm)  &
                           +(M11CI                               + M11CJ                               + M11CK              ) * U(ti,tj,tk )  &
                           + M11PI * real(iup,rp) * U(tip,tj,tk) + M11PJ * real(jup,rp) * U(ti,tjp,tk) + M11PK * real(kup,rp) * U(ti,tj,tkp)  ) 

            !4-2B:       ! M12Vn (NoBC)
            M12Vn = real(0.25,rp)*( v3*real(jum,rp) *dudy3 + v4*real(jup,rp) *dudy4 ) - invRhocCmu_half * ( mu4* dvdx4*real(jup,rp) - mu3* dvdx3*real(jum,rp) ) / dx2_d(j)
            RHS   = RHS - M12Vn

            !4-2C:       ! M13Wn (NoBC)
            M13Wn = real(0.25,rp)*( w5*real(kum,rp) *dudz5 + w6*real(kup,rp) *dudz6 ) - invRhocCmu_half * ( mu6* dwdx6*real(kup,rp) - mu5* dwdx5*real(kum,rp) ) / dx3_d(k)
            RHS   = RHS - M13Wn
            
            !4-3 : Pressure
            RHS  = RHS  - Cmp*invRhoc * (Pijk - Pim )/dmx1_d(i) - presgrad1

            !4-4 : Buoyancy(we use Cmt*theta for the buoyancy term)
            !Teijk= T_d(i ,j,k)
            !Teim = T_d(im,j,k)
            !Tc  = real(0.5,rp)*(dx1_d(im)*Teijk + dx1_d(i)*Teim)/dmx1_d(i)
            !           !Buoyancy
            !RHS = RHS + Cmt*(Tc +Tc**real(2.0,rp)*DeltaT)*invRhoc

            !4-5 : BC
            ! X-direction
            ubc_down = - ( M11MI ) * UBCxbt
            ubc_up   = - ( M11PI ) * UBCxup

            RHS  = RHS + real(1-ium,rp)*ubc_down + real(1-iup,rp)*ubc_up

            ! Y-direction
            v3    = real(0.5,rp)*(dx1_d(im)*VBCybt + dx1_d(i)*VBCybtim) /dmx1_d(i)
            v4    = real(0.5,rp)*(dx1_d(im)*VBCyup + dx1_d(i)*VBCyupim) /dmx1_d(i)
            dvdx3 = (VBCybt - VBCybtim) /dmx1_d(i)
            dvdx4 = (VBCyup - VBCyupim) /dmx1_d(i)

            M12Vall_down = real(0.25,rp)* ( v3 * dudy3 ) - invRhocCmu_half * ( - mu3 * dvdx3 ) /dx2_d(j)
            M12Vall_up   = real(0.25,rp)* ( v4 * dudy4 ) - invRhocCmu_half * ( + mu4 * dvdx4 ) /dx2_d(j)

            ubc_down = - ( M11MJ ) * UBCybt - M12Vall_down
            ubc_up   = - ( M11PJ ) * UBCyup - M12Vall_up

            RHS = RHS  + real(1-jum,rp)*ubc_down + real(1-jup,rp)*ubc_up

            ! Z-direction
            w5    = real(0.5,rp)*(dx1_d(im)*WBCzbt + dx1_d(i)*WBCzbtim) /dmx1_d(i)
            w6    = real(0.5,rp)*(dx1_d(im)*WBCzup + dx1_d(i)*WBCzupim) /dmx1_d(i)
            dwdx5 = (WBCzbt - WBCzbtim) /dmx1_d(i)
            dwdx6 = (WBCzup - WBCzupim) /dmx1_d(i)

            M13Wall_down = real(0.25,rp)* ( w5 * dudz5 ) - invRhocCmu_half * ( - mu5 * dwdx5 ) /dx3_d(k)
            M13Wall_up   = real(0.25,rp)* ( w6 * dudz6 ) - invRhocCmu_half * ( + mu6 * dwdx6 ) /dx3_d(k)

            ubc_down = - ( M11MK ) * UBCzbt - M13Wall_down 
            ubc_up   = - ( M11PK ) * UBCzup - M13Wall_up 

            RHS = RHS  + real(1-kum,rp)*ubc_down + real(1-kup,rp)*ubc_up

            ! M11Un: Z-direction                         ! For avoiding calculation in x=2
            AMK_d(i,j,k) = ( M11MK * real(kum,rp) * dt ) * real(iuc,rp)
            ACK_d(i,j,k) = ( M11CK                * dt ) * real(iuc,rp) + real(1.0,rp)
            APK_d(i,j,k) = ( M11PK * real(kup,rp) * dt ) * real(iuc,rp)
            ! M11Un: X-direction
            AMI_d(j,k,i) = ( M11MI * real(ium,rp) * dt ) * real(iuc,rp)
            ACI_d(j,k,i) = ( M11CI                * dt ) * real(iuc,rp) + real(1.0,rp)
            API_d(j,k,i) = ( M11PI * real(iup,rp) * dt ) * real(iuc,rp)
            ! M11Un: Y-direction
            AMJ_d(k,i,j) = ( M11MJ * real(jum,rp) * dt ) * real(iuc,rp)
            ACJ_d(k,i,j) = ( M11CJ                * dt ) * real(iuc,rp) + real(1.0,rp)
            APJ_d(k,i,j) = ( M11PJ * real(jup,rp) * dt ) * real(iuc,rp)

            RHS_d(i,j,k) = RHS * dt * real(iuc,rp)

            ! Special Treatment for IB(Y&B): istart~iend
            H_x =H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)

            ! AC point
            !if(   is_solid_face(H_x) .or. is_band_face(H_x)  ) then
            !if(  .not. is_fluid_face(H_x)  ) then
            if( is_solid_face(H_x) ) then
                RHS_d(i,j,k) = real(0.0,rp)
                ACK_d(i,j,k) = real(1.0,rp)
                AMK_d(i,j,k) = real(0.0,rp)
                APK_d(i,j,k) = real(0.0,rp)
                ACJ_d(k,i,j) = real(1.0,rp)
                APJ_d(k,i,j) = real(0.0,rp)
                AMJ_d(k,i,j) = real(0.0,rp)
                ACI_d(j,k,i) = real(1.0,rp)
                API_d(j,k,i) = real(0.0,rp)
                AMI_d(j,k,i) = real(0.0,rp)
            endif
        endif

    end subroutine cuda_momentum_solvedU_Amatrix_kernel

    attributes(global) subroutine cuda_momentum_solvedV_Amatrix_kernel(RHS_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                       T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, du_d, H_d,         &
                                                                       XMBC_d, YMBC_d, ZMBC_d,   &
                                                                       j_indexS,           &
                                                                       Cmu, Cmp, Cmt, DeltaT, dt, n1, n2, n3)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iC_BC_d, jS_BC_d, kC_BC_d
        use core_IBM      ,  only : is_band_face, is_fluid_face, is_solid_face
        implicit none

        ! 1: Physical data
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, du_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d
        real(rp), device, intent(in) :: XMBC_d(0:,0:,:,:), YMBC_d(0:,0:,:,:), ZMBC_d(0:,0:,:,:)

        ! 2: Temporatory data
        real(rp), device, intent(out), dimension(:,:,:) :: RHS_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMK_d, ACK_d, APK_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMI_d, ACI_d, API_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMJ_d, ACJ_d, APJ_d
        
        integer , value, intent(in) :: j_indexS
        real(rp), value, intent(in) :: Cmu, Cmp, Cmt, DeltaT, dt
        integer,  value, intent(in) :: n1, n2, n3
        
        integer :: im, i, ip, ivm, ivc, ivp, tim, ti, tip
        integer :: jm, j, jp, jvm, jvc, jvp, tjm, tj, tjp
        integer :: km, k, kp, kvm, kvc, kvp, tkm, tk, tkp

        integer :: H_y, HAPK, HAMK, HAPI, HAMI,  HAPJ, HAMJ

        real(rp) :: u1,u2,v3,v4,w5,w6
        real(rp) :: ddu1,ddu2,dvdx1,dvdx2,dvdy3,dvdy4,dvdz5,dvdz6
        real(rp) :: dudy1,dudy2,dwdy5,dwdy6,ddudy1,ddudy2
        real(rp) :: mua,muc,mub,mu1,mu2,mu5,mu6,invRhoc,invRhocCmu_half
        real(rp) :: viscous_v1,viscous_v2,viscous_v3,viscous_v21,viscous_v23
        real(rp) :: vbc_down,vbc_up
        real(rp) :: M22MI, M22CI, M22PI, M22MJ, M22CJ, M22PJ, M22MK, M22CK, M22PK
        real(rp) :: M21Un, M23Wn
        real(rp) :: M21Uall_down, M21Uall_up, M23Wall_down, M23Wall_up

        real(rp) :: RHS
        real(rp) :: Uijk, Uip, Uim, Ujp, Ujm, Ukp, Ukm, Uipjm
        real(rp) :: Wijk, Wip, Wim, Wjp, Wjm, Wkp, Wkm, Wjmkp
        real(rp) :: dUijk, dUjm, dUip, dUipjm    
        real(rp) :: Pijk, Pjm
        real(rp) :: Muijk, Muim,Muimjm,Mujm,Muip,Muipjm,Mukm,Mujmkm,Mukp,Mujmkp
        real(rp) :: VBCybt, VBCyup
        real(rp) :: VBCzbt, VBCzup, WBCzbtjm, WBCzbt, WBCzupjm, WBCzup
        real(rp) :: VBCxbt, VBCxup, UBCxbtjm, UBCxbt, UBCxupjm, UBCxup

        real(rp), shared, dimension(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1) :: V

        real(rp), parameter :: alpha = 0.0d0
        real(rp) :: diss_u1, diss_u2, diss_v3, diss_v4, diss_w5, diss_w6

        i = (blockidx%x-1) * blockdim%x + threadidx%x; im = i-1               ; ip = i+1; 
        j = (blockidx%y-1) * blockdim%y + threadidx%y; jm = max(j,j_indexS)-1 ; jp = j+1; ! To prevent NaN values
        k = (blockidx%z-1) * blockdim%z + threadidx%z; km = k-1               ; kp = k+1;

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            ti = threadidx%x; tim = ti-1; tip = ti+1; 
            tj = threadidx%y; tjm = tj-1; tjp = tj+1; 
            tk = threadidx%z; tkm = tk-1; tkp = tk+1; 

            ivm = iC_BC_d(im); ivc = iC_BC_d(i); ivp = iC_BC_d(ip)
            jvm = jS_BC_d(jm); jvc = jS_BC_d(j); jvp = jS_BC_d(jp)
            kvm = kC_BC_d(km); kvc = kC_BC_d(k); kvp = kC_BC_d(kp)

                                                    V(ti,tj,tk)  = v_d(i,j,k)
            if( ti.eq.1         )                   V(tim,tj,tk) = v_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) )  V(tip,tj,tk) = v_d(ip,j,k)
            if( tj.eq.1         )                   V(ti,tjm,tk) = v_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) )  V(ti,tjp,tk) = v_d(i,jp,k)
            if( tk.eq.1         )                   V(ti,tj,tkm) = v_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) )  V(ti,tj,tkp) = v_d(i,j,kp)
            call syncthreads()

            Wijk = w_d(i,j,k ); Wjm    = w_d(i,jm,k )
            Wkp  = w_d(i,j,kp); Wjmkp  = w_d(i,jm,kp)

            Uijk = u_d(i ,j,k); Ujm    = u_d(i ,jm,k)
            Uip  = u_d(ip,j,k); Uipjm  = u_d(ip,jm,k)

            Muijk = Mu_d(i,j ,k); Muim   = Mu_d(im,j ,k); Muip  =Mu_d(ip,j ,k); Mukm  =Mu_d(i ,j ,km); Mukp  =Mu_d(i ,j ,kp)
            Mujm  = Mu_d(i,jm,k); Muimjm = Mu_d(im,jm,k); Muipjm=Mu_d(ip,jm,k); Mujmkm=Mu_d(i ,jm,km); Mujmkp=Mu_d(i ,jm,kp)

            Pijk  = p_d(i,j,k) ; Pjm = p_d(i,jm,k)

            invRhoc = real(0.5,rp)*(dx2_d(jm)*invRho_d(i,j ,k ) + dx2_d(j )*invRho_d(i,jm,k ))/dmx2_d(j)
            invRhocCmu_half= real(0.5,rp)* Cmu*invRhoc

            ! Y direction
            VBCybt = YMBC_d(i,k,1,2)
            VBCyup = YMBC_d(i,k,2,2)

            ! Z direction
            VBCzbt  = ZMBC_d(i,j ,1,2)   
            VBCzup  = ZMBC_d(i,j ,2,2)
            WBCzbt  = ZMBC_d(i,j ,1,3) 
            WBCzbtjm= ZMBC_d(i,jm,1,3) 
            WBCzup  = ZMBC_d(i,j ,2,3)  
            WBCzupjm= ZMBC_d(i,jm,2,3) 

            ! X direction
            VBCxbt  = XMBC_d(j ,k,1,2)   
            VBCxup  = XMBC_d(j ,k,2,2)   
            UBCxbt  = XMBC_d(j ,k,1,1) 
            UBCxbtjm= XMBC_d(jm,k,1,1)  
            UBCxup  = XMBC_d(j ,k,2,1) 
            UBCxupjm= XMBC_d(jm,k,2,1) 

            dUijk  = du_d(i ,j,k); dUjm   = du_d(i ,jm,k)
            dUip   = du_d(ip,j,k); dUipjm = du_d(ip,jm,k)

            v3 = real(0.5,rp)*(V(ti,tjm,tk) + V(ti,tj,tk))
            v4 = real(0.5,rp)*(V(ti,tjp,tk) + V(ti,tj,tk))
            dvdx1 = (V(ti ,tj ,tk ) - V(tim,tj ,tk ))/dmx1_d(i )
            dvdx2 = (V(tip,tj ,tk ) - V(ti ,tj ,tk ))/dmx1_d(ip)
            dvdy3 = (V(ti ,tj ,tk ) - V(ti ,tjm,tk ))/ dx2_d(jm)
            dvdy4 = (V(ti ,tjp,tk ) - V(ti ,tj ,tk ))/ dx2_d(j ) 
            dvdz5 = (V(ti ,tj ,tk ) - V(ti ,tj ,tkm))/dmx3_d(k )
            dvdz6 = (V(ti ,tj ,tkp) - V(ti ,tj ,tk ))/dmx3_d(kp)
            
            w5 = real(0.5,rp)*(dx2_d(jm)*Wijk + dx2_d(j)*Wjm  )/dmx2_d(j)
            w6 = real(0.5,rp)*(dx2_d(jm)*Wkp  + dx2_d(j)*Wjmkp)/dmx2_d(j)
            dwdy5 = (Wijk - Wjm  )/dmx2_d(j)
            dwdy6 = (Wkp  - Wjmkp)/dmx2_d(j)

            u1 = real(0.5,rp)*(dx2_d(jm)*Uijk + dx2_d(j)*Ujm  )/dmx2_d(j)
            u2 = real(0.5,rp)*(dx2_d(jm)*Uip  + dx2_d(j)*Uipjm)/dmx2_d(j)
            dudy1 = (Uijk - Ujm  )/dmx2_d(j)
            dudy2 = (Uip  - Uipjm)/dmx2_d(j)
            
            muc = real(0.5,rp)*(dx2_d(jm)*Muijk + dx2_d(j)*Mujm  )/dmx2_d(j)
            mua = real(0.5,rp)*(dx2_d(jm)*Muim  + dx2_d(j)*Muimjm)/dmx2_d(j)
            mub = real(0.5,rp)*(dx2_d(jm)*Muip  + dx2_d(j)*Muipjm)/dmx2_d(j)
            mu1 = real(0.5,rp)*(dx1_d(im)*muc   + dx1_d(i)*mua   )/dmx1_d(i)
            mu2 = real(0.5,rp)*(dx1_d(ip)*muc   + dx1_d(i)*mub   )/dmx1_d(ip)

            mua = real(0.5,rp)*(dx2_d(jm)*Mukm  + dx2_d(j)*Mujmkm)/dmx2_d(j)
            mub = real(0.5,rp)*(dx2_d(jm)*Mukp  + dx2_d(j)*Mujmkp)/dmx2_d(j)
            mu5 = real(0.5,rp)*(dx3_d(km)*muc   + dx3_d(k)*mua   )/dmx3_d(k )
            mu6 = real(0.5,rp)*(dx3_d(kp)*muc   + dx3_d(k)*mub   )/dmx3_d(kp)

            diss_u1 = alpha * abs(u1) / dmx1_d(i)
            diss_u2 = alpha * abs(u2) / dmx1_d(ip)
            diss_v3 = alpha * abs(v3) / dx2_d(jm)
            diss_v4 = alpha * abs(v4) / dx2_d(j)
            diss_w5 = alpha * abs(w5) / dmx3_d(k)
            diss_w6 = alpha * abs(w6) / dmx3_d(kp)

            !M22Vn--------------------------------------------------------------------------------------------
            !2   : Y-direction (NoBC)
            !2-1 : Viscous             ! mu * d^2( )/dy^2
            M22MJ = - invRhocCmu_half * (                    + Mujm / dx2_d(jm) ) / dmx2_d(j) * real(2.0,rp)      
            M22CJ = - invRhocCmu_half * ( - Muijk / dx2_d(j) - Mujm / dx2_d(jm) ) / dmx2_d(j) * real(2.0,rp)    
            M22PJ = - invRhocCmu_half * ( + Muijk / dx2_d(j)                    ) / dmx2_d(j) * real(2.0,rp)  
            !2-2 : Convection             ! Vn*d( )/dy                  ! (dVn/dy)*( )
            !M22MJ = M22MJ + real(0.25,rp)* (               - v3/dx2_d(jm) + real(0.5,rp) * (         + dvdy3 ) )
            !M22CJ = M22CJ + real(0.25,rp)* ( - v4/dx2_d(j) + v3/dx2_d(jm) + real(0.5,rp) * ( + dvdy4 + dvdy3 ) )
            !M22PJ = M22PJ + real(0.25,rp)* ( + v4/dx2_d(j)                + real(0.5,rp) * ( + dvdy4         ) )

            M22MJ = M22MJ + real(0.25,rp)* ( (-v3/dx2_d(jm) - diss_v3)                          + real(0.5,rp) * ( + dvdy3 ) )
            M22CJ = M22CJ + real(0.25,rp)* ( (-v4/dx2_d(j ) + v3/dx2_d(jm) + diss_v3 + diss_v4) + real(0.5,rp) * ( + dvdy4 + dvdy3 ) )
            M22PJ = M22PJ + real(0.25,rp)* ( ( v4/dx2_d(j ) - diss_v4)                          + real(0.5,rp) * ( + dvdy4 ) )

            !3   : Z-direction (NoBC)
            !3-1 : Viscous              ! mu * d^2( )/dz^2 
            M22MK = - invRhocCmu_half * (                  + mu5/dmx3_d(k) ) /dx3_d(k) 
            M22CK = - invRhocCmu_half * ( - mu6/dmx3_d(kp) - mu5/dmx3_d(k) ) /dx3_d(k) 
            M22PK = - invRhocCmu_half * ( + mu6/dmx3_d(kp)                 ) /dx3_d(k) 
            !3-2 : Convection             ! Wn*d( )/dz
            !M22MK = M22MK + real(0.25,rp)* (                 - w5/dmx3_d(k) )
            !M22CK = M22CK + real(0.25,rp)* ( - w6/dmx3_d(kp) + w5/dmx3_d(k) )
            !M22PK = M22PK + real(0.25,rp)* ( + w6/dmx3_d(kp)                )

            M22MK = M22MK + real(0.25,rp)* ( -w5/dmx3_d(k)  - diss_w5 )
            M22CK = M22CK + real(0.25,rp)* ( -w6/dmx3_d(kp) + w5/dmx3_d(k) + diss_w5 + diss_w6 )
            M22PK = M22PK + real(0.25,rp)* (  w6/dmx3_d(kp) - diss_w6 )

            !1   : X-direction (NoBC)
            !1-1 : Viscous                        ! mu * d^2( )/dx^2               
            M22MI = - invRhocCmu_half * (                  + mu1/dmx1_d(i) ) / dx1_d(i)   
            M22CI = - invRhocCmu_half * ( - mu2/dmx1_d(ip) - mu1/dmx1_d(i) ) / dx1_d(i)             
            M22PI = - invRhocCmu_half * ( + mu2/dmx1_d(ip)                 ) / dx1_d(i)        
            !1-2 : Convection            ! Un*d( )/dx 
            !M22MI = M22MI + real(0.25,rp)*(                 - u1/dmx1_d(i) )
            !M22CI = M22CI + real(0.25,rp)*( - u2/dmx1_d(ip) + u1/dmx1_d(i) )
            !M22PI = M22PI + real(0.25,rp)*( + u2/dmx1_d(ip)                )

            M22MI = M22MI + real(0.25,rp)*( -u1/dmx1_d(i)  - diss_u1 )
            M22CI = M22CI + real(0.25,rp)*( -u2/dmx1_d(ip) + u1/dmx1_d(i) + diss_u1 + diss_u2 )
            M22PI = M22PI + real(0.25,rp)*(  u2/dmx1_d(ip) - diss_u2 )

            !4   : RHS 
            viscous_v1  = (mu2  *dvdx2 - mu1 *dvdx1)/ dx1_d(i)
            viscous_v2  = (Muijk*dvdy4 - Mujm*dvdy3)/dmx2_d(j)
            viscous_v3  = (mu6  *dvdz6 - mu5 *dvdz5)/ dx3_d(k)
            viscous_v21 = (mu2  *dudy2 - mu1 *dudy1)/ dx1_d(i)
            viscous_v23 = (mu6  *dwdy6 - mu5 *dwdy5)/ dx3_d(k)
            !4-1 : rn (* 1/dt*un are offseted in Au^n term.) (NoBC+BC)
            RHS  = invRhocCmu_half * ( (viscous_v1 + viscous_v2 + viscous_v3) + (viscous_v21 + viscous_v2 + viscous_v23) )
            
            !4-2A:       ! M22Un (NoBC)
            RHS  = RHS - ( + M22MI * real(ivm,rp) * V(tim,tj,tk) + M22MJ * real(jvm,rp) * V(ti,tjm,tk) + M22MK * real(kvm,rp) * V(ti,tj,tkm)  &
                           +(M22CI                               + M22CJ                               + M22CK              ) * V(ti,tj,tk )  &
                           + M22PI * real(ivp,rp) * V(tip,tj,tk) + M22PJ * real(jvp,rp) * V(ti,tjp,tk) + M22PK * real(kvp,rp) * V(ti,tj,tkp)  ) 
                        
            !4-2B:       ! M21Un (NoBC)
            M21Un = + real(0.25,rp) * ( u1*real(ivm,rp) *dvdx1 + u2*real(ivp,rp) *dvdx2 ) - invRhocCmu_half * ( mu2* dudy2*real(ivp,rp)  - mu1* dudy1*real(ivm,rp) ) / dx1_d(i)
            RHS   = RHS - M21Un
            !4-2C:       ! M23Wn (NoBC)
            M23Wn = + real(0.25,rp) * ( w5*real(kvm,rp) *dvdz5 + w6*real(kvp,rp) *dvdz6 ) - invRhocCmu_half * ( mu6* dwdy6*real(kvp,rp)  - mu5* dwdy5*real(kvm,rp) ) / dx3_d(k)
            RHS   = RHS - M23Wn 

            !4-3 : Pressure
            RHS  = RHS - Cmp*invRhoc * ( Pijk - Pjm )/dmx2_d(j)

            !4-5 : BC
            ! Y-direction
            vbc_down = - ( M22MJ ) * VBCybt
            vbc_up   = - ( M22PJ ) * VBCyup

            RHS  = RHS + real(1-jvm,rp)*vbc_down + real(1-jvp,rp)*vbc_up

            ! Z-direction
            w5    = real(0.5,rp)* ( dx2_d(jm)*WBCzbt + dx2_d(j)*WBCzbtjm ) /dmx2_d(j)
            w6    = real(0.5,rp)* ( dx2_d(jm)*WBCzup + dx2_d(j)*WBCzupjm ) /dmx2_d(j)
            dwdy5 = (WBCzbt - WBCzbtjm) /dmx2_d(j)
            dwdy6 = (WBCzup - WBCzupjm) /dmx2_d(j)

            M23Wall_down = real(0.25,rp)* ( w5 * dvdz5 ) - invRhocCmu_half * ( - mu5 * dwdy5 ) /dx3_d(k)
            M23Wall_up   = real(0.25,rp)* ( w6 * dvdz6 ) - invRhocCmu_half * ( + mu6 * dwdy6 ) /dx3_d(k)

            vbc_down = - ( M22MK ) * VBCzbt - M23Wall_down
            vbc_up   = - ( M22PK ) * VBCzup - M23Wall_up

            RHS = RHS  + real(1-kvm,rp)*vbc_down + real(1-kvp,rp)*vbc_up

            ! X-direction
            u1    = real(0.5,rp)* ( dx2_d(jm)*UBCxbt + dx2_d(j)*UBCxbtjm ) /dmx2_d(j)
            u2    = real(0.5,rp)* ( dx2_d(jm)*UBCxup + dx2_d(j)*UBCxupjm ) /dmx2_d(j)
            dudy1 = (UBCxbt - UBCxbtjm)/dmx2_d(j)
            dudy2 = (UBCxup - UBCxupjm)/dmx2_d(j)

            M21Uall_down = real(0.25,rp)* ( u1 * dvdx1 ) - invRhocCmu_half * ( - mu1 * dudy1 ) /dx1_d(i)
            M21Uall_up   = real(0.25,rp)* ( u2 * dvdx2 ) - invRhocCmu_half * ( + mu2 * dudy2 ) /dx1_d(i)

            vbc_down = - ( M22MI ) * VBCxbt - M21Uall_down
            vbc_up   = - ( M22PI ) * VBCxup - M21Uall_up

            RHS = RHS  + real(1-ivm,rp)*vbc_down + real(1-ivp,rp)*vbc_up

            !5: M21ddU
            ddudy1 = ( dUijk - dUjm  )/dmx2_d(j)
            ddudy2 = ( dUip  - dUipjm)/dmx2_d(j)

            ddu1   = ( dx2_d(jm)*dUijk  + dx2_d(j)*dUjm   ) / dmx2_d(j) *real(0.5,rp)
            ddu2   = ( dx2_d(jm)*dUip   + dx2_d(j)*dUipjm ) / dmx2_d(j) *real(0.5,rp)
            
            RHS  = RHS - real(0.25,rp)* ( ddu1*real(ivm,rp) *dvdx1 + ddu2*real(ivp,rp) *dvdx2 ) + invRhocCmu_half * ( mu2* ddudy2*real(ivp,rp) - mu1* ddudy1*real(ivm,rp) ) / dx1_d(i)

            ! M22Vn: Z-direction                           ! For avoiding calculation in y=2
            AMK_d(i,j,k) = ( M22MK * real(kvm,rp) * dt ) * real(jvc,rp)
            ACK_d(i,j,k) = ( M22CK                * dt ) * real(jvc,rp) + real(1.0,rp)
            APK_d(i,j,k) = ( M22PK * real(kvp,rp) * dt ) * real(jvc,rp)
            ! M22Vn: X-direction
            AMI_d(j,k,i) = ( M22MI * real(ivm,rp) * dt ) * real(jvc,rp)
            ACI_d(j,k,i) = ( M22CI                * dt ) * real(jvc,rp) + real(1.0,rp)
            API_d(j,k,i) = ( M22PI * real(ivp,rp) * dt ) * real(jvc,rp)
            ! M22Vn: Y-direction
            AMJ_d(k,i,j) = ( M22MJ * real(jvm,rp) * dt ) * real(jvc,rp)
            ACJ_d(k,i,j) = ( M22CJ                * dt ) * real(jvc,rp) + real(1.0,rp)
            APJ_d(k,i,j) = ( M22PJ * real(jvp,rp) * dt ) * real(jvc,rp)

            RHS_d(i,j,k) = ( RHS * dt ) * real(jvc,rp)

            ! Special Treatment for IB(Y&B): jstart~jend
            H_y =H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,j ,kp)+H_d(ip,j ,kp)

            ! AC point
            !if(   is_solid_face(H_y) .or. is_band_face(H_y)  ) then
            !if(  .not. is_fluid_face(H_y)  ) then
            if( is_solid_face(H_y) ) then
                RHS_d(i,j,k) = real(0.0,rp)
                ACK_d(i,j,k) = real(1.0,rp)
                APK_d(i,j,k) = real(0.0,rp)
                AMK_d(i,j,k) = real(0.0,rp)
                ACI_d(j,k,i) = real(1.0,rp)
                API_d(j,k,i) = real(0.0,rp)
                AMI_d(j,k,i) = real(0.0,rp)
                ACJ_d(k,i,j) = real(1.0,rp)
                APJ_d(k,i,j) = real(0.0,rp)
                AMJ_d(k,i,j) = real(0.0,rp)
            endif
        endif

    end subroutine cuda_momentum_solvedV_Amatrix_kernel

    attributes(global) subroutine cuda_momentum_solvedW_Amatrix_kernel(RHS_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                    T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, du_d, dv_d, H_d,     &
                                                                    XMBC_d, YMBC_d, ZMBC_d,   &
                                                                    k_indexS,           &
                                                                    Cmu, Cmp, Cmt, DeltaT, Buoyancy, Ground_T, dt, n1, n2, n3)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iC_BC_d, jC_BC_d, kS_BC_d
        use core_IBM      ,  only : is_band_face, is_fluid_face, is_solid_face
        implicit none

        ! 1: Physical data
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: T_d, u_d, v_d, w_d, p_d, Mu_d, invRho_d, du_d, dv_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d
        real(rp), device, intent(in) :: XMBC_d(0:,0:,:,:), YMBC_d(0:,0:,:,:), ZMBC_d(0:,0:,:,:)

        ! 2: Temporatory data
        real(rp), device, intent(out), dimension(:,:,:) :: RHS_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMK_d, ACK_d, APK_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMI_d, ACI_d, API_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMJ_d, ACJ_d, APJ_d

        integer,  value, intent(in) :: k_indexS
        logical,  value, intent(in) :: Buoyancy
        real(rp), value, intent(in) :: Cmu, Cmp, Cmt, DeltaT, dt, Ground_T
        integer,  value, intent(in) :: n1, n2, n3
        
        integer :: im, i, ip, iwm, iwc, iwp, tim, ti, tip
        integer :: jm, j, jp, jwm, jwc, jwp, tjm, tj, tjp
        integer :: km, k, kp, kwm, kwc, kwp, tkm, tk, tkp

        integer :: H_z, HAPK, HAMK, HAPI, HAMI,  HAPJ, HAMJ

        real(rp) :: u1,u2,v3,v4,w5,w6,dwdx1,dwdx2,dwdy3,dwdy4,dwdz5,dwdz6
        real(rp) :: dudz1,dudz2,dvdz3,dvdz4,ddudz1,ddudz2,ddvdz3,ddvdz4,ddu1,ddu2,ddv3,ddv4
        real(rp) :: mua,muc,mub,mu1,mu2,mu3,mu4,invRhoc,invRhocCmu_half
        real(rp) :: viscous_w1,viscous_w2,viscous_w3,viscous_w31,viscous_w32
        real(rp) :: wbc_down, wbc_up
        real(rp) :: M33MI, M33CI, M33PI, M33MJ, M33CJ, M33PJ, M33MK, M33CK, M33PK
        real(rp) :: M31Un, M32Vn
        real(rp) :: M31Uall_down, M31Uall_up, M32Vall_down, M32Vall_up
        real(rp) :: RHS

        real(rp) :: Uijk, Uip, Uim, Ujp, Ujm, Ukp, Ukm, Uipkm
        real(rp) :: Vijk, Vip, Vim, Vjp, Vjm, Vkp, Vkm, Vjpkm
     !  real(rp) :: Wijk, Wip, Wim, Wjp, Wjm, Wkp, Wkm
        real(rp) :: dUijk, dUkm, dUip, dUipkm
        real(rp) :: dVijk, dVkm, dVjp, dVjpkm
        real(rp) :: Muijk, Muim, Muimkm, Mukm, Muip, Muipkm, Mujm, Mujmkm, Mujp, Mujpkm
        real(rp) :: Pijk, Pkm, Tc
        real(rp) :: WBCzbt, WBCzup 
        real(rp) :: WBCxbt, WBCxup, UBCxbt, UBCxbtkm, UBCxup, UBCxupkm
        real(rp) :: WBCybt, WBCyup, VBCybt, VBCybtkm, VBCyup, VBCyupkm
        
        real(rp), shared, dimension(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1) :: W

        real(rp), parameter :: alpha = 0.0d0
        real(rp) :: diss_u1, diss_u2, diss_v3, diss_v4, diss_w5, diss_w6

        i = (blockidx%x-1) * blockdim%x + threadidx%x; im = i-1               ; ip = i+1; 
        j = (blockidx%y-1) * blockdim%y + threadidx%y; jm = j-1               ; jp = j+1; 
        k = (blockidx%z-1) * blockdim%z + threadidx%z; km = max(k,k_indexS)-1 ; kp = k+1; ! To prevent NaN values

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            ti = threadidx%x; tim = ti-1; tip = ti+1; 
            tj = threadidx%y; tjm = tj-1; tjp = tj+1; 
            tk = threadidx%z; tkm = tk-1; tkp = tk+1; 

            iwm = iC_BC_d(im); iwc = iC_BC_d(i); iwp = iC_BC_d(ip)
            jwm = jC_BC_d(jm); jwc = jC_BC_d(j); jwp = jC_BC_d(jp)
            kwm = kS_BC_d(km); kwc = kS_BC_d(k); kwp = kS_BC_d(kp)

                                                   W(ti,tj,tk)  = w_d(i,j,k)
            if( ti.eq.1         )                  W(tim,tj,tk) = w_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) W(tip,tj,tk) = w_d(ip,j,k)
            if( tj.eq.1         )                  W(ti,tjm,tk) = w_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) W(ti,tjp,tk) = w_d(i,jp,k)
            if( tk.eq.1         )                  W(ti,tj,tkm) = w_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) W(ti,tj,tkp) = w_d(i,j,kp)
            call syncthreads()

            Uijk = u_d(i ,j,k); Ukm    = u_d(i ,j,km)
            Uip  = u_d(ip,j,k); Uipkm  = u_d(ip,j,km)

            Vijk = v_d(i,j ,k); Vkm    = v_d(i,j ,km)
            Vjp  = v_d(i,jp,k); Vjpkm  = v_d(i,jp,km)

            Muijk = Mu_d(i,j,k ); Muim   = Mu_d(im,j,k ); Muip   = Mu_d(ip,j,k ); Mujm   =Mu_d(i,jm,k ); Mujp   = Mu_d(i,jp,k )
            Mukm  = Mu_d(i,j,km); Muimkm = Mu_d(im,j,km); Muipkm = Mu_d(ip,j,km); Mujmkm =Mu_d(i,jm,km); Mujpkm = Mu_d(i,jp,km)

            Pijk  = p_d(i,j,k) ; Pkm = p_d(i,j,km)

            invRhoc = real(0.5,rp)*(dx3_d(km)*invRho_d(i,j,k ) + dx3_d(k )*invRho_d(i,j,km) )/dmx3_d(k)
            invRhocCmu_half = real(0.5,rp)* Cmu*invRhoc

            ! Z direction
            WBCzbt = ZMBC_d(i,j,1,3)
            WBCzup = ZMBC_d(i,j,2,3)

            ! X direction
            WBCxbt  =XMBC_d(j,k ,1,3)
            WBCxup  =XMBC_d(j,k ,2,3)
            UBCxbt  =XMBC_d(j,k ,1,1)
            UBCxbtkm=XMBC_d(j,km,1,1) 
            UBCxup  =XMBC_d(j,k ,2,1)
            UBCxupkm=XMBC_d(j,km,2,1)

            ! Y direction
            WBCybt  =YMBC_d(i,k ,1,3)
            WBCyup  =YMBC_d(i,k ,2,3)
            VBCybt  =YMBC_d(i,k ,1,2)
            VBCybtkm=YMBC_d(i,km,1,2) 
            VBCyup  =YMBC_d(i,k ,2,2)
            VBCyupkm=YMBC_d(i,km,2,2)

            dUijk  = du_d(i ,j,k); dUkm   = du_d(i ,j,km)
            dUip   = du_d(ip,j,k); dUipkm = du_d(ip,j,km)

            dVijk  = dv_d(i,j ,k); dVkm   = dv_d(i,j ,km)
            dVjp   = dv_d(i,jp,k); dVjpkm = dv_d(i,jp,km)

            w5 = real(0.5,rp)*(W(ti ,tj ,tkm) + W(ti,tj,tk))
            w6 = real(0.5,rp)*(W(ti ,tj ,tkp) + W(ti,tj,tk))
            dwdx1 = (W(ti ,tj ,tk ) - W(tim,tj ,tk ))/dmx1_d(i )
            dwdx2 = (W(tip,tj ,tk ) - W(ti ,tj ,tk ))/dmx1_d(ip)
            dwdy3 = (W(ti ,tj ,tk ) - W(ti ,tjm,tk ))/dmx2_d(j )
            dwdy4 = (W(ti ,tjp,tk ) - W(ti ,tj ,tk ))/dmx2_d(jp)
            dwdz5 = (W(ti ,tj ,tk ) - W(ti ,tj ,tkm))/ dx3_d(km)
            dwdz6 = (W(ti ,tj ,tkp) - W(ti ,tj ,tk ))/ dx3_d(k )

            u1 = real(0.5,rp)*(dx3_d(km)*Uijk + dx3_d(k)*Ukm  )/dmx3_d(k)
            u2 = real(0.5,rp)*(dx3_d(km)*Uip  + dx3_d(k)*Uipkm)/dmx3_d(k)
            dudz1 = (Uijk - Ukm  )/dmx3_d(k)
            dudz2 = (Uip  - Uipkm)/dmx3_d(k)

            v3 = real(0.5,rp)*(dx3_d(km)*Vijk + dx3_d(k)*Vkm  )/dmx3_d(k)
            v4 = real(0.5,rp)*(dx3_d(km)*Vjp  + dx3_d(k)*Vjpkm)/dmx3_d(k)
            dvdz3 = (Vijk - Vkm  )/dmx3_d(k)
            dvdz4 = (Vjp  - Vjpkm)/dmx3_d(k)

            muc = real(0.5,rp)*(dx3_d(km)*Muijk + dx3_d(k)*Mukm  )/dmx3_d(k)
            mua = real(0.5,rp)*(dx3_d(km)*Muim  + dx3_d(k)*Muimkm)/dmx3_d(k)
            mub = real(0.5,rp)*(dx3_d(km)*Muip  + dx3_d(k)*Muipkm)/dmx3_d(k)
            mu1 = real(0.5,rp)*(dx1_d(im)*muc   + dx1_d(i)*mua   )/dmx1_d(i)
            mu2 = real(0.5,rp)*(dx1_d(ip)*muc   + dx1_d(i)*mub   )/dmx1_d(ip)

            mua = real(0.5,rp)*(dx3_d(km)*Mujm  + dx3_d(k)*Mujmkm)/dmx3_d(k)
            mub = real(0.5,rp)*(dx3_d(km)*Mujp  + dx3_d(k)*Mujpkm)/dmx3_d(k)
            mu3 = real(0.5,rp)*(dx2_d(jm)*muc   + dx2_d(j)*mua   )/dmx2_d(j )
            mu4 = real(0.5,rp)*(dx2_d(jp)*muc   + dx2_d(j)*mub   )/dmx2_d(jp)

            diss_u1 = alpha * abs(u1) / dmx1_d(i)
            diss_u2 = alpha * abs(u2) / dmx1_d(ip)
            diss_v3 = alpha * abs(v3) / dmx2_d(j)
            diss_v4 = alpha * abs(v4) / dmx2_d(jp)
            diss_w5 = alpha * abs(w5) / dx3_d(km)
            diss_w6 = alpha * abs(w6) / dx3_d(k)

            !M33Wn--------------------------------------------------------------------------------------------
            !3   : Z-direction (NoBC)
            !3-1 : Viscous             ! mu * d^2( )/dz^2
            M33MK = - invRhocCmu_half * (                    + Mukm / dx3_d(km) ) /dmx3_d(k) *real(2.0,rp) 
            M33CK = - invRhocCmu_half * ( - Muijk / dx3_d(k) - Mukm / dx3_d(km) ) /dmx3_d(k) *real(2.0,rp) 
            M33PK = - invRhocCmu_half * ( + Muijk / dx3_d(k)                    ) /dmx3_d(k) *real(2.0,rp) 
            !3-2 : Convection              ! Wn*d( )/dz                 ! (dWn/dz)*( )         
            !M33MK = M33MK + real(0.25,rp)* (               - w5/dx3_d(km) + real(0.5,rp)* (         + dwdz5 ))
            !M33CK = M33CK + real(0.25,rp)* ( - w6/dx3_d(k) + w5/dx3_d(km) + real(0.5,rp)* ( + dwdz6 + dwdz5 ))
            !M33PK = M33PK + real(0.25,rp)* ( + w6/dx3_d(k)                + real(0.5,rp)* ( + dwdz6         ))

            M33MK = M33MK + real(0.25,rp)* ( (-w5/dx3_d(km) - diss_w5)                          + real(0.5,rp)* ( + dwdz5         ) )
            M33CK = M33CK + real(0.25,rp)* ( (-w6/dx3_d(k ) + w5/dx3_d(km) + diss_w5 + diss_w6) + real(0.5,rp)* ( + dwdz6 + dwdz5 ) )
            M33PK = M33PK + real(0.25,rp)* ( ( w6/dx3_d(k ) - diss_w6)                          + real(0.5,rp)* ( + dwdz6         ) )

            !1   : X-direction (NoBC)
            !1-1 : Viscous              ! mu * d^2( )/dx^2           
            M33MI = - invRhocCmu_half * (                  + mu1/dmx1_d(i) ) /dx1_d(i) 
            M33CI = - invRhocCmu_half * ( - mu2/dmx1_d(ip) - mu1/dmx1_d(i) ) /dx1_d(i) 
            M33PI = - invRhocCmu_half * ( + mu2/dmx1_d(ip)                 ) /dx1_d(i) 
            !1-2 : Convection              ! Un*d( )/dx 
            !M33MI = M33MI + real(0.25,rp) * (                 - u1/dmx1_d(i) )
            !M33CI = M33CI + real(0.25,rp) * ( - u2/dmx1_d(ip) + u1/dmx1_d(i) )
            !M33PI = M33PI + real(0.25,rp) * ( + u2/dmx1_d(ip)                )

            M33MI = M33MI + real(0.25,rp) * ( - u1/dmx1_d(i)  - diss_u1 )
            M33CI = M33CI + real(0.25,rp) * ( - u2/dmx1_d(ip) + u1/dmx1_d(i) + diss_u1 + diss_u2 )
            M33PI = M33PI + real(0.25,rp) * ( + u2/dmx1_d(ip) - diss_u2 )

            !2   : Y-direction (NoBC)
            !2-1 : Viscous                               ! mu * d^2( )/dy^2 
            M33MJ = - invRhocCmu_half *(                  + mu3/dmx2_d(j) ) /dx2_d(j)
            M33CJ = - invRhocCmu_half *( - mu4/dmx2_d(jp) - mu3/dmx2_d(j) ) /dx2_d(j)
            M33PJ = - invRhocCmu_half *( + mu4/dmx2_d(jp)                 ) /dx2_d(j)
            !2-2 : Convection            ! Vn*d( )/dy  
            !M33MJ = M33MJ + real(0.25,rp)* (                 - v3/dmx2_d(j) )
            !M33CJ = M33CJ + real(0.25,rp)* ( - v4/dmx2_d(jp) + v3/dmx2_d(j) ) 
            !M33PJ = M33PJ + real(0.25,rp)* ( + v4/dmx2_d(jp)                )

            M33MJ = M33MJ + real(0.25,rp)* ( - v3/dmx2_d(j)  - diss_v3 )
            M33CJ = M33CJ + real(0.25,rp)* ( - v4/dmx2_d(jp) + v3/dmx2_d(j) + diss_v3 + diss_v4 )
            M33PJ = M33PJ + real(0.25,rp)* ( + v4/dmx2_d(jp) - diss_v4 )
            
            !4   : RHS
            viscous_w1  = (mu2  *dwdx2 - mu1 *dwdx1)/ dx1_d(i)
            viscous_w2  = (mu4  *dwdy4 - mu3 *dwdy3)/ dx2_d(j)
            viscous_w3  = (Muijk*dwdz6 - Mukm*dwdz5)/dmx3_d(k)
            viscous_w31 = (mu2  *dudz2 - mu1 *dudz1)/ dx1_d(i)
            viscous_w32 = (mu4  *dvdz4 - mu3 *dvdz3)/ dx2_d(j)
            !4-1 : rn (* 1/dt*un are offseted in Au^n term.) (NoBC+BC)    
            RHS  =  invRhocCmu_half *( (viscous_w1 + viscous_w2 + viscous_w3) + (viscous_w31 + viscous_w32 + viscous_w3) )

            !4-2A:       ! M33Wn (NoBC)
            RHS  = RHS - ( + M33MI * real(iwm,rp) * W(tim,tj,tk) + M33MJ * real(jwm,rp) * W(ti,tjm,tk) + M33MK * real(kwm,rp) * W(ti,tj,tkm)  &
                           +(M33CI                               + M33CJ                               + M33CK              ) * W(ti,tj,tk )  &
                           + M33PI * real(iwp,rp) * W(tip,tj,tk) + M33PJ * real(jwp,rp) * W(ti,tjp,tk) + M33PK * real(kwp,rp) * W(ti,tj,tkp)  ) 

            !4-2B:       ! M31Un (NoBC)
            M31Un = + real(0.25,rp)* ( + u1*real(iwm,rp) *dwdx1 + u2*real(iwp,rp) *dwdx2 ) - invRhocCmu_half *( mu2*dudz2*real(iwp,rp) - mu1*dudz1*real(iwm,rp) ) / dx1_d(i)
            RHS   = RHS - M31Un
            !4-2C:       ! M32Vn (NoBC)
            M32Vn = + real(0.25,rp)* ( + v3*real(jwm,rp) *dwdy3 + v4*real(jwp,rp) *dwdy4 ) - invRhocCmu_half *( mu4*dvdz4*real(jwp,rp) - mu3*dvdz3*real(jwm,rp) ) / dx2_d(j)
            RHS   = RHS - M32Vn

            !4-3 : Pressure
            RHS  = RHS - Cmp*invRhoc * ( Pijk - Pkm ) / dmx3_d(k)

            !4-4 : Buoyancy (we use Cmt*theta for the buoyancy term)
            selectcase(Buoyancy)
            case(.true.)
                Tc = real(0.5,rp)*(dx3_d(km)*T_d(i,j,k) + dx3_d(k)*T_d(i,j,km))/dmx3_d(k)
                RHS = RHS  + Cmt*(Tc-Ground_T)*invRhoc
            end select

            !4-5 : BC
            ! Z-direction
            wbc_down = - ( M33MK ) * WBCzbt
            wbc_up   = - ( M33PK ) * WBCzup

            RHS  = RHS + real(1-kwm,rp)*wbc_down + real(1-kwp,rp)*wbc_up

            ! X-direction
            u1 = real(0.5,rp)* ( dx3_d(km)*UBCxbt + dx3_d(k)*UBCxbtkm ) /dmx3_d(k)
            u2 = real(0.5,rp)* ( dx3_d(km)*UBCxup + dx3_d(k)*UBCxupkm ) /dmx3_d(k)
            dudz1 = (UBCxbt - UBCxbtkm)/dmx3_d(k)
            dudz2 = (UBCxup - UBCxupkm)/dmx3_d(k)

            M31Uall_down = real(0.25,rp)* ( u1 * dwdx1 ) - invRhocCmu_half * ( - mu1 * dudz1 ) /dx1_d(i)
            M31Uall_up   = real(0.25,rp)* ( u2 * dwdx2 ) - invRhocCmu_half * ( + mu2 * dudz2 ) /dx1_d(i)

            wbc_down = - ( M33MI ) * WBCxbt - M31Uall_down 
            wbc_up   = - ( M33PI ) * WBCxup - M31Uall_up 

            RHS  = RHS + real(1-iwm,rp)*wbc_down + real(1-iwp,rp)*wbc_up

            ! Y-direction
            v3    = real(0.5,rp)* ( dx3_d(km)*VBCybt + dx3_d(k)*VBCybtkm ) /dmx3_d(k)
            v4    = real(0.5,rp)* ( dx3_d(km)*VBCyup + dx3_d(k)*VBCyupkm ) /dmx3_d(k)
            dvdz3 = (VBCybt - VBCybtkm)/dmx3_d(k)
            dvdz4 = (VBCyup - VBCyupkm)/dmx3_d(k)

            M32Vall_down = real(0.25,rp) * ( v3 * dwdy3 ) - invRhocCmu_half * ( - mu3 * dvdz3 ) /dx2_d(j)
            M32Vall_up   = real(0.25,rp) * ( v4 * dwdy4 ) - invRhocCmu_half * ( + mu4 * dvdz4 ) /dx2_d(j)

            wbc_down = - ( M33MJ ) * WBCybt - M32Vall_down 
            wbc_up   = - ( M33PJ ) * WBCyup - M32Vall_up 

            RHS  = RHS + real(1-jwm,rp)*wbc_down + real(1-jwp,rp)*wbc_up

            !5-1 : M31ddU
            ddudz1 = (dUijk - dUkm  )/dmx3_d(k)
            ddudz2 = (dUip  - dUipkm)/dmx3_d(k) 

            ddu1 = (dx3_d(km)*dUijk + dx3_d(k)*dUkm  )/dmx3_d(k)*real(0.5,rp)
            ddu2 = (dx3_d(km)*dUip  + dx3_d(k)*dUipkm)/dmx3_d(k)*real(0.5,rp)

            RHS  = RHS - real(0.25,rp)* ( ddu1*real(iwm,rp) *dwdx1 + ddu2*real(iwp,rp) *dwdx2 ) + invRhocCmu_half *( mu2* ddudz2*real(iwp,rp) - mu1* ddudz1*real(iwm,rp) ) /dx1_d(i)
            
            !5-2 : M32ddV
            ddvdz3 = (dVijk - dVkm  )/dmx3_d(k)
            ddvdz4 = (dVjp  - dVjpkm)/dmx3_d(k)

            ddv3 = ( dx3_d(km)*dVijk + dx3_d(k)*dVkm   ) / dmx3_d(k) *real(0.5,rp)
            ddv4 = ( dx3_d(km)*dVjp  + dx3_d(k)*dVjpkm ) / dmx3_d(k) *real(0.5,rp)
            
            RHS  = RHS - real(0.25,rp)* ( ddv3*real(jwm,rp) *dwdy3 + ddv4*real(jwp,rp) *dwdy4 ) + invRhocCmu_half *( mu4* ddvdz4*real(jwp,rp) - mu3* ddvdz3*real(jwm,rp) ) /dx2_d(j)
            
            !M33Wn: Z-direction                           ! For avoiding calculation in z=2
            AMK_d(i,j,k) = ( M33MK * real(kwm,rp) * dt ) * real(kwc,rp)
            ACK_d(i,j,k) = ( M33CK                * dt ) * real(kwc,rp) + real(1.0,rp)
            APK_d(i,j,k) = ( M33PK * real(kwp,rp) * dt ) * real(kwc,rp)
            !M33Wn: X-direction
            AMI_d(j,k,i) = ( M33MI * real(iwm,rp) * dt ) * real(kwc,rp)
            ACI_d(j,k,i) = ( M33CI                * dt ) * real(kwc,rp) + real(1.0,rp)
            API_d(j,k,i) = ( M33PI * real(iwp,rp) * dt ) * real(kwc,rp)
            !M33Wn: Y-direction
            AMJ_d(k,i,j) = ( M33MJ * real(jwm,rp) * dt ) * real(kwc,rp)
            ACJ_d(k,i,j) = ( M33CJ                * dt ) * real(kwc,rp) + real(1.0,rp)
            APJ_d(k,i,j) = ( M33PJ * real(jwp,rp) * dt ) * real(kwc,rp)

            RHS_d(i,j,k) = ( RHS  * dt ) * real(kwc,rp)

            ! Special Treatment for IB(Y&B): kstart~kend+1
            H_z =H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,jp,k )+H_d(ip,jp,k )

            ! AC point
            !if(   is_solid_face(H_z) .or. is_band_face(H_z)  ) then
            !if(  .not. is_fluid_face(H_z)  ) then
            if( is_solid_face(H_z) ) then
                RHS_d(i,j,k) = real(0.0,rp)
                ACK_d(i,j,k) = real(1.0,rp)
                APK_d(i,j,k) = real(0.0,rp)
                AMK_d(i,j,k) = real(0.0,rp)
                ACI_d(j,k,i) = real(1.0,rp) 
                API_d(j,k,i) = real(0.0,rp)
                AMI_d(j,k,i) = real(0.0,rp)
                ACJ_d(k,i,j) = real(1.0,rp)
                APJ_d(k,i,j) = real(0.0,rp)
                AMJ_d(k,i,j) = real(0.0,rp)
            endif
        endif

    end subroutine cuda_momentum_solvedW_Amatrix_kernel

    attributes(global) subroutine cuda_momentum_solutionupdate_kernel(idata, odata, direction, n1, n2, n3)
        use cuda_subdomain,  only : iS_BC_d, jS_BC_d, kS_BC_d
        implicit none
        
        real(rp), device, intent(in)   , dimension(1:,1:,1:) :: idata
        real(rp), device, intent(inout), dimension(0:,0:,0:) :: odata
        integer,   value                                     :: direction
        integer,   value, intent(in   )                      :: n1, n2, n3
        integer                                              :: i,j,k, iuc, jvc, kwc
        

        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            selectcase(direction)
            case(1)
                iuc = iS_BC_d(i)
                odata(i,j,k) = idata(k,i,j) * real(iuc,rp)
            case(2)
                jvc = jS_BC_d(j)
                odata(i,j,k) = idata(k,i,j) * real(jvc,rp)
            case(3)
                kwc = kS_BC_d(k)
                odata(i,j,k) = idata(k,i,j) * real(kwc,rp)
            end select

        endif  

    end subroutine cuda_momentum_solutionupdate_kernel

    attributes(global) subroutine cuda_momentum_blockLdV_kernel(T_d, v_d, dv_d, dw_d, invRho_d, Mu_d, H_d, &
                                                                dt, Cmu, j_indexS, n1, n2, n3)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iC_BC_d, jS_BC_d, kC_BC_d
        use core_IBM      ,  only : is_band_face, is_fluid_face, is_solid_face
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(inout) :: dv_d
        real(rp), device, dimension( 0:, 0:, 0:), intent(in   ) :: T_d, v_d, dw_d, invRho_d, Mu_d
        integer , device, dimension(-1:,-1:,-1:), intent(in   ) :: H_d
        integer ,  value,                         intent(in   ) :: n1, n2, n3

        integer , value, intent(in) :: j_indexS
        real(rp), value, intent(in) :: dt, Cmu

        integer :: im, i,  ip
        integer :: jm, j,  jp
        integer :: km, k,  kp
        integer :: ivm,ivc,ivp
        integer :: jvm,jvc,jvp
        integer :: kvm,kvc,kvp
        integer :: H_y

        real(rp) :: dwm5,dwm6
        real(rp) :: dvdz5,dvdz6,ddwdy5,ddwdy6
        real(rp) :: mua,muc,mub,mu5,mu6
        real(rp) :: invRhoc, invRhocCmu_half
        real(rp) :: M23dWm

        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            im = i-1
            ip = i+1
            jm = max(j,j_indexS)-1 ! To prevent NaN values
            jp = j+1
            km = k-1
            kp = k+1

            ivm = iC_BC_d(im); ivc = iC_BC_d(i); ivp = iC_BC_d(ip)
            jvm = jS_BC_d(jm); jvc = jS_BC_d(j); jvp = jS_BC_d(jp)
            kvm = kC_BC_d(km); kvc = kC_BC_d(k); kvp = kC_BC_d(kp)

            dwm5 = (dx2_d(jm)*dw_d(i,j,k ) + dx2_d(j)*dw_d(i,jm,k ))/dmx2_d(j)*real(0.5,rp)
            dwm6 = (dx2_d(jm)*dw_d(i,j,kp) + dx2_d(j)*dw_d(i,jm,kp))/dmx2_d(j)*real(0.5,rp)

            ddwdy5 = (dw_d(i,j,k ) - dw_d(i,jm,k ))/dmx2_d(j)
            ddwdy6 = (dw_d(i,j,kp) - dw_d(i,jm,kp))/dmx2_d(j)  

            dvdz5 = (v_d(i,j,k ) - v_d(i,j,km))/dmx3_d(k )
            dvdz6 = (v_d(i,j,kp) - v_d(i,j,k ))/dmx3_d(kp)

            muc = real(0.5,rp)*(dx2_d(jm)*Mu_d(i,j ,k ) + dx2_d(j)*Mu_d(i,jm,k ))/dmx2_d(j)
            mua = real(0.5,rp)*(dx2_d(jm)*Mu_d(i,j ,km) + dx2_d(j)*Mu_d(i,jm,km))/dmx2_d(j)
            mub = real(0.5,rp)*(dx2_d(jm)*Mu_d(i,j ,kp) + dx2_d(j)*Mu_d(i,jm,kp))/dmx2_d(j)
            mu5 = real(0.5,rp)*(dx3_d(km)*muc           + dx3_d(k)*mua          )/dmx3_d(k )
            mu6 = real(0.5,rp)*(dx3_d(kp)*muc           + dx3_d(k)*mub          )/dmx3_d(kp)

            invRhoc = real(0.5,rp)*(dx2_d(jm)*invRho_d(i,j,k ) + dx2_d(j )*invRho_d(i,jm,k ))/dmx2_d(j)
            invRhocCmu_half = real(0.5,rp)* Cmu*invRhoc

            H_y =H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,j ,kp)+H_d(ip,j ,kp)
                
            !if ( (.not. is_solid_face(H_y)) .and. (.not. is_band_face(H_y)) ) then
            !if ( is_fluid_face(H_y) ) then
            if( .not. is_solid_face(H_y) ) then
                !>  dV(i,j,k) = dV(i,j,k) - dt*M23dWm    
                M23dWm = + real(0.25,rp) * ( dwm5*real(kvm,rp) *dvdz5 + dwm6*real(kvp,rp) *dvdz6 ) - invRhocCmu_half * ( mu6* ddwdy6*real(kvp,rp)  - mu5* ddwdy5*real(kvm,rp) ) / dx3_d(k)
                dv_d(i,j,k) = dv_d(i,j,k) - dt * ( M23dWm ) * real(jvc,rp)
            endif

        endif

    end subroutine cuda_momentum_blockLdV_kernel

    attributes(global) subroutine cuda_momentum_blockLdU_kernel(T_d, u_d, du_d, dv_d, dw_d, invRho_d, Mu_d, H_d, &
                                                                dt, Cmu, i_indexS, n1, n2, n3)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iS_BC_d, jC_BC_d, kC_BC_d
        use core_IBM      ,  only : is_band_face, is_fluid_face, is_solid_face
        implicit none
        real(rp), device, dimension( 0:, 0:, 0:), intent(inout) :: du_d
        real(rp), device, dimension( 0:, 0:, 0:), intent(in   ) :: T_d, u_d, dv_d, dw_d, invRho_d, Mu_d
        integer , device, dimension(-1:,-1:,-1:), intent(in   ) :: H_d
        integer ,  value,                         intent(in   ) :: n1, n2, n3

        integer , value, intent(in) :: i_indexS
        real(rp), value, intent(in) :: dt, Cmu

        integer :: im, i,  ip
        integer :: jm, j,  jp
        integer :: km, k,  kp
        integer :: ium,iuc,iup
        integer :: jum,juc,jup
        integer :: kum,kuc,kup
        integer :: H_x

        real(rp) :: dvm3,dvm4
        real(rp) :: dudy3,dudy4,dvmdx3,dvmdx4
        real(rp) :: mua,mub,muc,mu3,mu4
        real(rp) :: invRhoc, invRhocCmu_half

        real(rp) :: dwm5,dwm6
        real(rp) :: dudz5,dudz6,dwmdx5,dwmdx6
        real(rp) :: mu5,mu6
        real(rp) :: M12dVm, M13dWm

        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            im = max(i,i_indexS)-1 ! To prevent NaN values
            ip = i+1
            jm = j-1
            jp = j+1
            km = k-1
            kp = k+1

            ium = iS_BC_d(im); iuc = iS_BC_d(i); iup = iS_BC_d(ip)
            jum = jC_BC_d(jm); juc = jC_BC_d(j); jup = jC_BC_d(jp)
            kum = kC_BC_d(km); kuc = kC_BC_d(k); kup = kC_BC_d(kp)

            invRhoc = real(0.5,rp)*(dx1_d(im)*invRho_d(i,j ,k ) + dx1_d(i)*invRho_d(im,j ,k ) )/dmx1_d(i)
            invRhocCmu_half = real(0.5,rp)* Cmu*invRhoc

            dvm3 = ( dx1_d(im)*dv_d(i,j, k) + dx1_d(i)*dv_d(im,j, k) )/dmx1_d(i)*real(0.5,rp)
            dvm4 = ( dx1_d(im)*dv_d(i,jp,k) + dx1_d(i)*dv_d(im,jp,k) )/dmx1_d(i)*real(0.5,rp)

            dudy3 = (u_d(i,j, k) - u_d(i,jm,k))/dmx2_d(j )
            dudy4 = (u_d(i,jp,k) - u_d(i,j, k))/dmx2_d(jp)

            dvmdx3 = (dv_d(i,j ,k) - dv_d(im,j ,k))/dmx1_d(i)
            dvmdx4 = (dv_d(i,jp,k) - dv_d(im,jp,k))/dmx1_d(i)

            mua = real(0.5,rp)*(dx1_d(im)*Mu_d(i,jm,k ) + dx1_d(i)*Mu_d(im,jm,k ))/dmx1_d(i)
            muc = real(0.5,rp)*(dx1_d(im)*Mu_d(i,j ,k ) + dx1_d(i)*Mu_d(im,j ,k ))/dmx1_d(i)
            mub = real(0.5,rp)*(dx1_d(im)*Mu_d(i,jp,k ) + dx1_d(i)*Mu_d(im,jp,k ))/dmx1_d(i)
            mu3 = real(0.5,rp)*(dx2_d(jm)*muc           + dx2_d(j)*mua           )/dmx2_d(j )
            mu4 = real(0.5,rp)*(dx2_d(jp)*muc           + dx2_d(j)*mub           )/dmx2_d(jp)

            dwm5 = (dx1_d(i)*dw_d(im,j,k ) + dx1_d(im)*dw_d(i,j,k ))/dmx1_d(i)*real(0.5,rp) 
            dwm6 = (dx1_d(i)*dw_d(im,j,kp) + dx1_d(im)*dw_d(i,j,kp))/dmx1_d(i)*real(0.5,rp) 

            dudz5 = (u_d(i,j,k ) - u_d(i,j,km))/dmx3_d(k )
            dudz6 = (u_d(i,j,kp) - u_d(i,j,k ))/dmx3_d(kp)

            dwmdx5 = (dw_d(i,j,k ) - dw_d(im,j,k ))/dmx1_d(i)
            dwmdx6 = (dw_d(i,j,kp) - dw_d(im,j,kp))/dmx1_d(i)

            muc = real(0.5,rp)*(dx1_d(im)*Mu_d(i,j ,k ) + dx1_d(i)*Mu_d(im,j ,k ))/dmx1_d(i)
            mua = real(0.5,rp)*(dx1_d(im)*Mu_d(i,j ,km) + dx1_d(i)*Mu_d(im,j ,km))/dmx1_d(i)
            mub = real(0.5,rp)*(dx1_d(im)*Mu_d(i,j ,kp) + dx1_d(i)*Mu_d(im,j ,kp))/dmx1_d(i)            
            mu5 = real(0.5,rp)*(dx3_d(km)*muc           + dx3_d(k)*mua           )/dmx3_d(k )
            mu6 = real(0.5,rp)*(dx3_d(kp)*muc           + dx3_d(k)*mub           )/dmx3_d(kp)

            H_x =H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)

            !if ( (.not. is_solid_face(H_x)) .and. (.not. is_band_face(H_x)) ) then
            if( .not. is_solid_face(H_x) ) then
                !>  dU(i,j,k) = dU(i,j,k) - dt*M12dVm - dt*M13dWm
                M12dVm = real(0.25,rp)*( dvm3*real(jum,rp) *dudy3 + dvm4*real(jup,rp) *dudy4 ) - invRhocCmu_half *( mu4* dvmdx4*real(jup,rp) - mu3* dvmdx3*real(jum,rp) )/dx2_d(j)
                M13dWm = real(0.25,rp)*( dwm5*real(kum,rp) *dudz5 + dwm6*real(kup,rp) *dudz6 ) - invRhocCmu_half *( mu6* dwmdx6*real(kup,rp) - mu5* dwmdx5*real(kum,rp) )/dx3_d(k)
                du_d(i,j,k) = du_d(i,j,k) - dt * ( M12dVm ) * real(iuc,rp) &
                                          - dt * ( M13dWm ) * real(iuc,rp)
           endif
        endif

    end subroutine cuda_momentum_blockLdU_kernel

    attributes(global) subroutine cuda_momentum_pseudoupdateUVW_kernel(U_d, dU_d, H_d, direction, n1, n2, n3)
        use cuda_subdomain,  only : iS_BC_d, jS_BC_d, kS_BC_d
        use core_IBM      ,  only : is_band_face, is_fluid_face, is_solid_face
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(inout) :: U_d, dU_d
        integer , device, dimension(-1:,-1:,-1:), intent(in   ) :: H_d
        integer ,  value,                         intent(in   ) :: direction
        integer ,  value,                         intent(in   ) :: n1, n2, n3
        
        integer :: i,j,k, ip,jp,kp
        integer :: iuc, jvc, kwc
        integer :: H_x, H_y, H_z

        i = (blockidx%x-1) * blockdim%x + threadidx%x; ; ip = i+1; 
        j = (blockidx%y-1) * blockdim%y + threadidx%y; ; jp = j+1; 
        k = (blockidx%z-1) * blockdim%z + threadidx%z; ; kp = k+1;

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            selectcase(direction)
                case(1)
                    iuc = iS_BC_d(i)
                    H_x = H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)
                    U_d(i,j,k) = U_d(i,j,k) + dU_d(i,j,k)*real(iuc, rp)
                case(2)
                    jvc = jS_BC_d(j)
                    H_y = H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,j ,kp)+H_d(ip,j ,kp)
                    U_d(i,j,k) = U_d(i,j,k) + dU_d(i,j,k)*real(jvc, rp)
                case(3)
                    kwc = kS_BC_d(k)
                    H_z = H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,jp,k )+H_d(ip,jp,k )
                    U_d(i,j,k) = U_d(i,j,k) + dU_d(i,j,k)*real(kwc, rp)
            endselect
        endif

    end subroutine cuda_momentum_pseudoupdateUVW_kernel

end module core_momentum

