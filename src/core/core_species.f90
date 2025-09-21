module core_species
    use global
    use nvtx
    use cudafor
    use openacc
    use mpi_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
     
    implicit none

    real(rp), allocatable,         dimension(:,:,:,:) :: C
    real(rp), allocatable, device, dimension(:,:,:,:) :: C_d
    real(rp), allocatable, device, dimension(:,:,:,:) :: Dm_d
    real(rp), allocatable, device, dimension(:,:,:)   :: source_d  

contains     

    subroutine cuda_species_init
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none

        call cuda_species_variables_memory('allocate')
        call cuda_species_coeffi_memory('allocate')
        call cuda_species_initial_IBM()
        call cuda_subdomain_ghostcell_update(C_d)

    end subroutine cuda_species_init

    subroutine cuda_species_clear
        implicit none

        call cuda_species_coeffi_memory('clear')
        call cuda_species_variables_memory('clear')

    end subroutine cuda_species_clear

    subroutine cuda_species_variables_memory(action)
        use interface    , only : allocate_and_init
        implicit none
        character(len=*), intent(in) :: action

        selectcase(action)
        case('allocate')
            call allocate_and_init(C, n1sub, n2sub, n3sub, Nps)

            allocate(C_d(0:n1sub,0:n2sub,0:n3sub,1:Nps))
            C_d = C
        case('clear')
            deallocate(C)
            deallocate(C_d)
        endselect
    end subroutine cuda_species_variables_memory

    subroutine cuda_species_coeffi_memory(action)
        implicit none
        character(len=*), intent(in) :: action
        integer :: i, j, k, l

        selectcase(action)
        case('allocate')
            allocate(Dm_d(0:n1sub,0:n2sub,0:n3sub,1:Nps))
            allocate(source_d(0:n1sub,0:n2sub,0:n3sub))

            !$acc parallel loop collapse(4)
            do l=1,Nps
            do k=0,n3sub
            do j=0,n2sub
            do i=0,n1sub
                Dm_d(i,j,k,l)=real(1.0,rp)
            enddo               
            enddo
            enddo
            enddo
            !$acc end parallel
        case('clear')
            deallocate(Dm_d)
            deallocate(source_d)
        endselect
        
    end subroutine cuda_species_coeffi_memory

    subroutine cuda_species_coeffi()
        implicit none
        real(rp) :: tkp
        integer :: i,j,k,l, ierr
        integer :: start_index, end_index    

        start_index = n1msub * 3/8 - 4  ! 142
        end_index = n1msub * 3/8 + 4  ! 146    
        
        !$acc parallel loop collapse(4)
        do l=1,Nps
        do k=0,n3sub
        do j=0,n2sub
        do i=0,n1sub
            Dm_d(i,j,k,l)=real(1.0,rp)
            source_d(i,j,k)=real(0.0,rp)
            ! RHS - source term add
            !if (i == n1msub * 3/8.and. j == 1) then
            if (i >= start_index .and. i <= end_index .and. j == 1) then
                source_d(i,j,k) = q_species
            end if               
        enddo               
        enddo
        enddo
        enddo
        !$acc end parallel
        
    end subroutine cuda_species_coeffi

    subroutine cuda_species_initial_IBM()
        use core_IBM       , only : H_d
        use cuda_subdomain,  only : x1_d, x2_d, x3_d
        implicit none

        integer :: H
        integer :: i, j, k, l, ip, jp, kp


        !$acc parallel loop collapse(4) private(ip,jp,kp,H)
        do l=1,Nps
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            ip = i+1
            jp = j+1
            kp = k+1
            H = H_d(i,j,k) + H_d(ip,j,k) + H_d(i,jp,k) + H_d(i,j,kp) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)

            C_d(i,j,k,l)=real(0.0,rp)

            if(mod(H,10).eq.0) then
                C_d(i,j,k,l)=C_building
            endif
        enddo
        enddo
        enddo
        enddo

        !!$cuf kernel do(3) <<<*,*>>>
        do k=1,n3msub
        do j=1,n2msub
        ! do i=1,n1msub
        !     C_d(:,j,k)=(Tup-Tbt)/L2*(x2(j+1)+x2(j))*real(0.5,rp)+Tbt
        !     C_d(:,j,k)=real(0.5,rp)*(real(1.0,rp)-(x2(j+1)+x2(j))**2.0d0)
        ! enddo
        do i=1,n1msub
        !     C_d(i,j,k) = (Tup-Tbt)/L2*(x2_d(j+1)+x2_d(j))*real(0.5,rp)+Tbt
        enddo
        enddo
        enddo

    end subroutine cuda_species_initial_IBM

    ! Species solver=============================================================================================================================!
    subroutine cuda_species_solver(C_d,Dm_d,U_d,V_d,W_d,H_d, XCBC_d, YCBC_d, ZCBC_d)
        use cuda_subdomain  , only : RHS_buff1, RHS_buff2, AMK_ptr, ACK_ptr, APK_ptr, AMI_ptr, ACI_ptr, API_ptr, AMJ_ptr, ACJ_ptr, APJ_ptr
        use cuda_subdomain  , only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks, share_size
        use cuda_subdomain  , only : cuda_subdomain_ghostcell_update, cuda_transpose_kernel
        use cuda_PaScaL_TDMA_wrapper, only : cuda_ptdma_core, ptdma_plan_cuda_x1, ptdma_plan_cuda_x2, ptdma_plan_cuda_x3
        implicit none

        ! 1: Physical data
        real(rp), device, target, intent(inout), dimension(0:n1sub,0:n2sub,0:n3sub, 1:Nps) :: C_d, Dm_d
        real(rp), device, target, intent(inout), dimension(0:n2sub,0:n3sub,    1:2, 1:Nps) :: XCBC_d
        real(rp), device, target, intent(inout), dimension(0:n1sub,0:n3sub,    1:2, 1:Nps) :: YCBC_d
        real(rp), device, target, intent(inout), dimension(0:n1sub,0:n2sub,    1:2, 1:Nps) :: ZCBC_d

        real(rp), device,         intent(in), dimension( 0:     , 0:     , 0:           ) :: U_d, V_d, W_d
        integer , device,         intent(in), dimension(-1:     ,-1:     ,-1:           ) :: H_d

        ! 2: Temporatory data
        real(rp), device, pointer, dimension(:,:,:) ::  API_d,  ACI_d,  AMI_d, &
                                                        APJ_d,  ACJ_d,  AMJ_d, &
                                                        APK_d,  ACK_d,  AMK_d, &
                                                    RHS1_d, RHS2_d, RHS3_d, &
                                                        C_ptr, Dm_ptr,  XCBC_ptr, YCBC_ptr, ZCBC_ptr

        ! 3: Integer data
        integer :: i, j, k, l 
        integer :: ierr, istat

        do l=1,Nps

            C_ptr(0:n1sub,0:n2sub,0:n3sub) =>    C_d(0:,0:,0:,l)
            Dm_ptr(0:n1sub,0:n2sub,0:n3sub) =>   Dm_d(0:,0:,0:,l)
            XCBC_ptr(0:n2sub,0:n3sub,   1:2)  => XCBC_d(0:,0:,1:,l)
            YCBC_ptr(0:n1sub,0:n3sub,   1:2)  => YCBC_d(0:,0:,1:,l)
            ZCBC_ptr(0:n1sub,0:n2sub,   1:2)  => ZCBC_d(0:,0:,1:,l)

            APK_d(1:n1msub,1:n2msub,1:n3msub) => APK_ptr; ACK_d(1:n1msub,1:n2msub,1:n3msub) => ACK_ptr; AMK_d(1:n1msub,1:n2msub,1:n3msub) => AMK_ptr
            API_d(1:n2msub,1:n3msub,1:n1msub) => API_ptr; ACI_d(1:n2msub,1:n3msub,1:n1msub) => ACI_ptr; AMI_d(1:n2msub,1:n3msub,1:n1msub) => AMI_ptr
            APJ_d(1:n3msub,1:n1msub,1:n2msub) => APJ_ptr; ACJ_d(1:n3msub,1:n1msub,1:n2msub) => ACJ_ptr; AMJ_d(1:n3msub,1:n1msub,1:n2msub) => AMJ_ptr

            call nvtxStartRange("species-Amatrix")
            
                RHS1_d(1:n1msub,1:n2msub,1:n3msub) => RHS_buff1
                blocks  = dim3( block_in_x,  block_in_y,  block_in_z)
                threads = dim3(thread_in_x, thread_in_y, thread_in_z)
                call cuda_species_Amatrix_kernel<<<blocks, threads, 5*share_size>>>(RHS1_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d,  &
                                                                                    C_ptr, U_d, V_d, W_d, Dm_ptr, H_d,                                      &
                                                                                    XCBC_ptr, YCBC_ptr, ZCBC_ptr,                                           &
                                                                                    n1sub, n2sub, n3sub, Cc, dt, n1msub, n2msub, n3msub)
                nullify(Dm_ptr, XCBC_ptr, YCBC_ptr, ZCBC_ptr)
            call nvtxEndRange
            call nvtxStartRange("species-TDMA1")
                call cuda_ptdma_core(ptdma_plan_cuda_x3, AMK_d, ACK_d, APK_d, RHS1_d, pbc3)
                nullify(AMK_d, ACK_d, APK_d)
            call nvtxEndRange
            call nvtxStartRange("species-Transpose1")  
                RHS2_d(1:n2msub,1:n3msub,1:n1msub) => RHS_buff2
                blocks  = dim3( block_in_y,  block_in_z,  block_in_x)
                threads = dim3(thread_in_y, thread_in_z, thread_in_x)
                call cuda_transpose_kernel<<<blocks, threads>>>(RHS1_d, RHS2_d, n2msub, n3msub, n1msub)
                nullify(RHS1_d)
            call nvtxEndRange
            call nvtxStartRange("species-TDMA2")
                call cuda_ptdma_core(ptdma_plan_cuda_x1, AMI_d, ACI_d, API_d, RHS2_d, pbc1)
                nullify(AMI_d, ACI_d, API_d)
            call nvtxEndRange
            call nvtxStartRange("species-Transpose2")
                RHS3_d(1:n3msub,1:n1msub,1:n2msub) => RHS_buff1
                blocks  = dim3( block_in_z,  block_in_x,  block_in_y)
                threads = dim3(thread_in_z, thread_in_x, thread_in_y)
                call cuda_transpose_kernel<<<blocks, threads>>>(RHS2_d, RHS3_d, n3msub, n1msub, n2msub)
                nullify(RHS2_d)
            call nvtxEndRange
            call nvtxStartRange("species-TDMA3")
                call cuda_ptdma_core(ptdma_plan_cuda_x2, AMJ_d, ACJ_d, APJ_d, RHS3_d, pbc2)
                nullify(AMJ_d, ACJ_d, APJ_d)
            call nvtxEndRange
            call nvtxStartRange("species-Transpose3 & Tupdate")
                blocks  = dim3( block_in_x,  block_in_y,  block_in_z)
                threads = dim3(thread_in_x, thread_in_y, thread_in_z)
                call cuda_species_solution_kernel<<<blocks, threads>>>(RHS3_d, C_ptr, n1msub, n2msub, n3msub)
                nullify(RHS3_d)
            call nvtxEndRange

            nullify(C_ptr)
        enddo

        call cuda_subdomain_ghostcell_update(C_d)

    end subroutine cuda_species_solver

    ! Kernel ==================================================================================================================================!
    attributes(global) subroutine cuda_species_Amatrix_kernel(RHS_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                    C_d, U_d, V_d, W_d, Dm_d, H_d, &
                                                                    XCBC_d, YCBC_d, ZCBC_d, &
                                                                    n1sub, n2sub, n3sub, Cc, dt, n1, n2, n3)

        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iC_BC_d, jC_BC_d, kC_BC_d
        implicit none

        ! 1: Physical data
        real(rp), device, intent(in), dimension( 0:, 0:, 0:) :: C_d, Dm_d
        real(rp), device, intent(in), dimension( 0:, 0:, 0:) :: U_d, V_d, W_d
        integer , device, intent(in), dimension(-1:,-1:,-1:) :: H_d

        real(rp), device, intent(in) :: XCBC_d(0:,0:,1:), YCBC_d(0:,0:,1:), ZCBC_d(0:,0:,1:)
        
        ! 2: Temporatory data
        real(rp), device, intent(out), dimension(:,:,:) :: RHS_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMK_d, ACK_d, APK_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMI_d, ACI_d, API_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMJ_d, ACJ_d, APJ_d

        integer, value, intent(in) :: n1sub, n2sub, n3sub
        real(rp), value, intent(in) :: Cc, dt
        integer,  value, intent(in) :: n1, n2, n3
        
        integer :: im, i, ip, icm, icc, icp, tim, ti, tip
        integer :: jm, j, jp, jcm, jcc, jcp, tjm, tj, tjp
        integer :: km, k, kp, kcm, kcc, kcp, tkm, tk, tkp

        integer :: H

        real(rp) :: e(6), Dm(6), dDm(6)
        real(rp) :: dcdx1,dcdx2,dcdy3,dcdy4,dcdz5,dcdz6
        real(rp) :: convect_c1,convect_c2,convect_c3
        real(rp) :: viscous_c1,viscous_c2,viscous_c3
        real(rp) :: cbc_up,cbc_down
        real(rp) :: cACK,cAPK,cAMK,cACI,cAPI,cAMI,cACJ,cAPJ,cAMJ
        real(rp) :: RHS, M_tilda

        real(rp) :: invRhocCc_half, dinvRhocCc_half
        real(rp) :: CBCxbt, CBCxup, CBCybt, CBCyup, CBCzbt, CBCzup

        real(rp), shared, dimension(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1) :: U, V, W, C, sDm

        i = (blockidx%x-1) * blockdim%x + threadidx%x; im = i-1 ; ip = i+1;
        j = (blockidx%y-1) * blockdim%y + threadidx%y; jm = j-1 ; jp = j+1; 
        k = (blockidx%z-1) * blockdim%z + threadidx%z; km = k-1 ; kp = k+1;

        ti = threadidx%x; tim = ti-1; tip = ti+1; 
        tj = threadidx%y; tjm = tj-1; tjp = tj+1; 
        tk = threadidx%z; tkm = tk-1; tkp = tk+1; 

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            icm = iC_BC_d(im); icc = iC_BC_d(i); icp = iC_BC_d(ip)
            jcm = jC_BC_d(jm); jcc = jC_BC_d(j); jcp = jC_BC_d(jp)
            kcm = kC_BC_d(km); kcc = kC_BC_d(k); kcp = kC_BC_d(kp) 

            C(ti,tj,tk) = C_d(i,j,k)
            if( ti.eq.1         )                  C(tim,tj,tk) = C_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) C(tip,tj,tk) = C_d(ip,j,k)
            if( tj.eq.1         )                  C(ti,tjm,tk) = C_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) C(ti,tjp,tk) = C_d(i,jp,k)
            if( tk.eq.1         )                  C(ti,tj,tkm) = C_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) C(ti,tj,tkp) = C_d(i,j,kp)

            U(ti,tj,tk) = U_d(i,j,k)
            if( ti.eq.1         )                  U(tim,tj,tk) = u_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) U(tip,tj,tk) = u_d(ip,j,k)
            if( tj.eq.1         )                  U(ti,tjm,tk) = u_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) U(ti,tjp,tk) = u_d(i,jp,k)
            if( tk.eq.1         )                  U(ti,tj,tkm) = u_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) U(ti,tj,tkp) = u_d(i,j,kp)
            
            V(ti,tj,tk) = V_d(i,j,k)
            if( ti.eq.1         )                  V(tim,tj,tk) = V_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) V(tip,tj,tk) = V_d(ip,j,k)
            if( tj.eq.1         )                  V(ti,tjm,tk) = V_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) V(ti,tjp,tk) = V_d(i,jp,k)
            if( tk.eq.1         )                  V(ti,tj,tkm) = V_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) V(ti,tj,tkp) = V_d(i,j,kp)
            
            W(ti,tj,tk) = W_d(i,j,k)
            if( ti.eq.1         )                  W(tim,tj,tk) = W_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) W(tip,tj,tk) = W_d(ip,j,k)
            if( tj.eq.1         )                  W(ti,tjm,tk) = W_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) W(ti,tjp,tk) = W_d(i,jp,k)
            if( tk.eq.1         )                  W(ti,tj,tkm) = W_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) W(ti,tj,tkp) = W_d(i,j,kp)
            
            sDm(ti,tj,tk) = Dm_d(i,j,k)
            if( ti.eq.1         )                  sDm(tim,tj,tk) = Dm_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) sDm(tip,tj,tk) = Dm_d(ip,j,k)
            if( tj.eq.1         )                  sDm(ti,tjm,tk) = Dm_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) sDm(ti,tjp,tk) = Dm_d(i,jp,k)
            if( tk.eq.1         )                  sDm(ti,tj,tkm) = Dm_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) sDm(ti,tj,tkp) = Dm_d(i,j,kp)

            call syncthreads()
            
            CBCxbt=XCBC_d(j,k,1); CBCybt=YCBC_d(i,k,1); CBCzbt=ZCBC_d(i,j,1)
            CBCxup=XCBC_d(j,k,2); CBCyup=YCBC_d(i,k,2); CBCzup=ZCBC_d(i,j,2)

            invRhocCc_half = real(0.5,rp) * Cc
            dinvRhocCc_half = real(0.5,rp) * Cc

            ! Convection term
            e(1) = (dx1_d(i)*C(tim,tj,tk) + dx1_d(im)*C(ti,tj,tk))*(real(0.5,rp)/dmx1_d(i ))
            e(2) = (dx1_d(i)*C(tip,tj,tk) + dx1_d(ip)*C(ti,tj,tk))*(real(0.5,rp)/dmx1_d(ip))
            e(3) = (dx2_d(j)*C(ti,tjm,tk) + dx2_d(jm)*C(ti,tj,tk))*(real(0.5,rp)/dmx2_d(j ))
            e(4) = (dx2_d(j)*C(ti,tjp,tk) + dx2_d(jp)*C(ti,tj,tk))*(real(0.5,rp)/dmx2_d(jp))  
            e(5) = (dx3_d(k)*C(ti,tj,tkm) + dx3_d(km)*C(ti,tj,tk))*(real(0.5,rp)/dmx3_d(k ))
            e(6) = (dx3_d(k)*C(ti,tj,tkp) + dx3_d(kp)*C(ti,tj,tk))*(real(0.5,rp)/dmx3_d(kp))

            dcdx1 = (C(ti ,tj,tk) - C(tim,tj,tk))/dmx1_d(i )
            dcdx2 = (C(tip,tj,tk) - C(ti ,tj,tk))/dmx1_d(ip)                      
            dcdy3 = (C(ti,tj ,tk) - C(ti,tjm,tk))/dmx2_d(j )
            dcdy4 = (C(ti,tjp,tk) - C(ti,tj ,tk))/dmx2_d(jp)
            dcdz5 = (C(ti,tj,tk ) - C(ti,tj,tkm))/dmx3_d(k )
            dcdz6 = (C(ti,tj,tkp) - C(ti,tj,tk ))/dmx3_d(kp) 

            ! Diffusion term
            Dm(1) = real(0.5,rp)/dmx1_d(i )*(dx1_d(i )* sDm(tim,tj,tk) + dx1_d(im)* sDm(ti ,tj,tk))
            Dm(2) = real(0.5,rp)/dmx1_d(ip)*(dx1_d(ip)* sDm(ti ,tj,tk) + dx1_d(i )* sDm(tip,tj,tk)) 
            Dm(3) = real(0.5,rp)/dmx2_d(j )*(dx2_d(j )* sDm(ti,tjm,tk) + dx2_d(jm)* sDm(ti,tj ,tk))
            Dm(4) = real(0.5,rp)/dmx2_d(jp)*(dx2_d(jp)* sDm(ti,tj ,tk) + dx2_d(j )* sDm(ti,tjp,tk)) 
            Dm(5) = real(0.5,rp)/dmx3_d(k )*(dx3_d(k )* sDm(ti,tj,tkm) + dx3_d(km)* sDm(ti,tj,tk ))
            Dm(6) = real(0.5,rp)/dmx3_d(kp)*(dx3_d(kp)* sDm(ti,tj,tk ) + dx3_d(k )* sDm(ti,tj,tkp))
            
            dDm(1) = real(1.0,rp)
            dDm(2) = real(1.0,rp)
            dDm(3) = real(1.0,rp)
            dDm(4) = real(1.0,rp)
            dDm(5) = real(1.0,rp)
            dDm(6) = real(1.0,rp)

            !MTn--------------------------------------------------------------------------------------------
            !1   : X-direction
            !1-1 : Viscous
            cAMI = - invRhocCc_half /dx1_d(i)*(                      Dm(1)/dmx1_d(i)                                                    - dx1_d(i )*(real(0.5,rp)/dmx1_d(i))*dDm(1)*dcdx1 )
            cACI = - invRhocCc_half /dx1_d(i)*( - Dm(2)/dmx1_d(ip) - Dm(1)/dmx1_d(i) + dx1_d(ip)*(real(0.5,rp)/dmx1_d(ip))*dDm(2)*dcdx2 - dx1_d(im)*(real(0.5,rp)/dmx1_d(i))*dDm(1)*dcdx1 )
            cAPI = - invRhocCc_half /dx1_d(i)*(   Dm(2)/dmx1_d(ip)                   + dx1_d(i )*(real(0.5,rp)/dmx1_d(ip))*dDm(2)*dcdx2                                                   )
            !1-2 : Convection  
            cAMI = cAMI + (                                         - real(0.25,rp)*U(ti,tj,tk)/dmx1_d(i) )
            cACI = cACI + ( - real(0.25,rp)*U(tip,tj,tk)/dmx1_d(ip) + real(0.25,rp)*U(ti,tj,tk)/dmx1_d(i) )
            cAPI = cAPI + ( + real(0.25,rp)*U(tip,tj,tk)/dmx1_d(ip)                                       )
            
            !2   : Y-direction
            !2-1 : Viscous 
            cAMJ = - invRhocCc_half /dx2_d(j)*(                      Dm(3)/dmx2_d(j)                                                    - dx2_d(j )*(real(0.5,rp)/dmx2_d(j))*dDm(3)*dcdy3 )
            cACJ = - invRhocCc_half /dx2_d(j)*( - Dm(4)/dmx2_d(jp) - Dm(3)/dmx2_d(j) + dx2_d(jp)*(real(0.5,rp)/dmx2_d(jp))*dDm(4)*dcdy4 - dx2_d(jm)*(real(0.5,rp)/dmx2_d(j))*dDm(3)*dcdy3 )
            cAPJ = - invRhocCc_half /dx2_d(j)*(   Dm(4)/dmx2_d(jp)                   + dx2_d(j )*(real(0.5,rp)/dmx2_d(jp))*dDm(4)*dcdy4                                                   )
            !2-2 : Convection 
            cAMJ = cAMJ + (                                         - real(0.25,rp)*V(ti,tj,tk)/dmx2_d(j)  )
            cACJ = cACJ + ( - real(0.25,rp)*V(ti,tjp,tk)/dmx2_d(jp) + real(0.25,rp)*V(ti,tj,tk)/dmx2_d(j)  )
            cAPJ = cAPJ + ( + real(0.25,rp)*V(ti,tjp,tk)/dmx2_d(jp)                                        )

            !3   : Z-direction
            !3-1 : Viscous
            cAMK = - invRhocCc_half /dx3_d(k)*(                      Dm(5)/dmx3_d(k)                                                    - dx3_d(k )*(real(0.5,rp)/dmx3_d(k))*dDm(5)*dcdz5 )
            cACK = - invRhocCc_half /dx3_d(k)*( - Dm(6)/dmx3_d(kp) - Dm(5)/dmx3_d(k) + dx3_d(kp)*(real(0.5,rp)/dmx3_d(kp))*dDm(6)*dcdz6 - dx3_d(km)*(real(0.5,rp)/dmx3_d(k))*dDm(5)*dcdz5 )
            cAPK = - invRhocCc_half /dx3_d(k)*(   Dm(6)/dmx3_d(kp)                   + dx3_d(k )*(real(0.5,rp)/dmx3_d(kp))*dDm(6)*dcdz6                                                   )
            !3-2 : Convection
            cAMK = cAMK + (                                         - real(0.25,rp)*W(ti,tj,tk)/dmx3_d(k) )
            cACK = cACK + ( - real(0.25,rp)*W(ti,tj,tkp)/dmx3_d(kp) + real(0.25,rp)*W(ti,tj,tk)/dmx3_d(k) )
            cAPK = cAPK + ( + real(0.25,rp)*W(ti,tj,tkp)/dmx3_d(kp)                                       )
            
            !4   : RHS (RHS_dijk = -convect + viscous + cbc -RHS_e)
            convect_c1 = (U(ti,tj,tk)*dcdx1 + U(tip,tj,tk)*dcdx2)*real(0.5,rp)
            convect_c2 = (V(ti,tj,tk)*dcdy3 + V(ti,tjp,tk)*dcdy4)*real(0.5,rp) 
            convect_c3 = (W(ti,tj,tk)*dcdz5 + W(ti,tj,tkp)*dcdz6)*real(0.5,rp)
            !4-1 : rn (* 1/dt*un are offseted in Au^n term.)
            RHS  = - real(0.5,rp) * (convect_c1 + convect_c2 + convect_c3)
            
            viscous_c1 = (Dm(2)*dcdx2 - Dm(1)*dcdx1 - e(2)*dDm(2)*dcdx2 + e(1)*dDm(1)*dcdx1)/dx1_d(i)
            viscous_c2 = (Dm(4)*dcdy4 - Dm(3)*dcdy3 - e(4)*dDm(4)*dcdy4 + e(3)*dDm(3)*dcdy3)/dx2_d(j)
            viscous_c3 = (Dm(6)*dcdz6 - Dm(5)*dcdz5 - e(6)*dDm(6)*dcdz6 + e(5)*dDm(5)*dcdz5)/dx3_d(k)
            
            !4-1 : rn (* 1/dt*un are offseted in Au^n term.)
            RHS  = RHS + invRhocCc_half * ( viscous_c1 + viscous_c2 + viscous_c3 ) 
            
            !4-2A:       ! MTn
            RHS  = RHS - ( + cAMI * real(icm,rp) * C(tim,tj,tk) + cAMJ *  real(jcm,rp) * C(ti,tjm,tk) + cAMK * real(kcm,rp) * C(ti,tj,tkm)  &
                        +(cACI                               + cACJ                                + cACK              ) * C(ti,tj,tk )  &
                        + cAPI * real(icp,rp) * C(tip,tj,tk) + cAPJ *  real(jcp,rp) * C(ti,tjp,tk) + cAPK * real(kcp,rp) * C(ti,tj,tkp)  ) 
                        
            !4-3 : BC
            ! X-direction
            ! From Convection Terms
            cbc_up   = -real(0.25,rp)*U(tip,tj,tk) /dmx1_d(ip)*CBCxup
            cbc_down = +real(0.25,rp)*U(ti ,tj,tk) /dmx1_d(i )*CBCxbt
            
            ! From Diffusion Terms
            cbc_up   = cbc_up                                                & 
                    + invRhocCc_half/dx1_d(i)  * Dm(2)/dmx1_d(ip)*CBCxup  & 
                    + invRhocCc_half/dmx1_d(ip)*dDm(2)*real(0.5,rp)*dcdx2    *CBCxup   
            cbc_down = cbc_down                                              &
                    + invRhocCc_half/dx1_d(i) * Dm(1)/dmx1_d(i )*CBCxbt   &
                    - invRhocCc_half/dmx1_d(i)*dDm(1)*real(0.5,rp)*dcdx1     *CBCxbt
            
            ! cbc For X-direction
            ! RHS_dijk = -convect + viscous + cbc -RHS_e
            RHS  = RHS + ( real(1-icm,rp) ) *cbc_down   &
                    + ( real(1-icp,rp) ) *cbc_up

            ! Y-direction
            ! From Convection Terms
            cbc_up   = -real(0.25,rp)*V(ti,tjp,tk) /dmx2_d(jp)*CBCyup
            cbc_down = +real(0.25,rp)*V(ti,tj ,tk) /dmx2_d(j )*CBCybt
            
            ! From Diffusion Terms
            cbc_up   = cbc_up                                                & 
                    + invRhocCc_half/ dx2_d(j )* Dm(4)/dmx2_d(jp)*CBCyup  & 
                    + invRhocCc_half/dmx2_d(jp)*dDm(4)*real(0.5,rp)*dcdy4     *CBCyup   
            cbc_down = cbc_down                                              &
                    + invRhocCc_half/ dx2_d(j )* Dm(3)/dmx2_d(j )*CBCybt  &
                    - invRhocCc_half/dmx2_d(j )*dDm(3)*real(0.5,rp)*dcdy3     *CBCybt

            ! cbc For Y-direction
            ! RHS_dijk = -convect + viscous + cbc -RHS_e
            RHS  = RHS + ( real(1-jcm,rp) ) *cbc_down   &
                    + ( real(1-jcp,rp) ) *cbc_up

            ! Z-direction
            ! From Convection Terms
            cbc_up   = -real(0.25,rp)*W(ti,tj,tkp) /dmx3_d(kp)*CBCzup
            cbc_down = +real(0.25,rp)*W(ti,tj,tk ) /dmx3_d(k )*CBCzbt
            
            ! From Diffusion Terms
            cbc_up   = cbc_up                                               & 
                    + invRhocCc_half/ dx3_d(k )* Dm(6)/dmx3_d(kp)*CBCzup & 
                    + invRhocCc_half/dmx3_d(kp)*dDm(6)*real(0.5,rp)*dcdz6    *CBCzup   
            cbc_down = cbc_down                                            &
                    + invRhocCc_half/ dx3_d(k)* Dm(5)/dmx3_d(k )*CBCzbt &
                    - invRhocCc_half/dmx3_d(k)*dDm(5)*real(0.5,rp)*dcdz5     *CBCzbt
            
            ! cbc For Z-direction
            ! RHS_dijk = -convect + viscous + cbc -RHS_e
            RHS  = RHS + ( real(1-kcm,rp) ) *cbc_down   &
                    + ( real(1-kcp,rp) ) *cbc_up
            
            ! Note that eAC in RHS and AC are different.
            M_tilda = real(1./3.,rp)*dinvRhocCc_half*( +(Dm(2)*dcdx2 - Dm(1)*dcdx1)/dx1_d(i) +(Dm(4)*dcdy4 - Dm(3)*dcdy3)/dx2_d(j) +(Dm(6)*dcdz6 - Dm(5)*dcdz5)/dx3_d(k))
            cACI = cACI - M_tilda
            cACJ = cACJ - M_tilda
            cACK = cACK - M_tilda

            ! MTn: Z-direction
            AMK_d(i,j,k) = ( cAMK * real(kcm,rp) * dt )
            ACK_d(i,j,k) = ( cACK                * dt ) + real(1.0,rp)
            APK_d(i,j,k) = ( cAPK * real(kcp,rp) * dt )
            ! MTn: X-direction
            AMI_d(j,k,i) = ( cAMI * real(icm,rp) * dt )
            ACI_d(j,k,i) = ( cACI                * dt ) + real(1.0,rp)
            API_d(j,k,i) = ( cAPI * real(icp,rp) * dt )
            ! MTn: Y-direction
            AMJ_d(k,i,j) = ( cAMJ * real(jcm,rp) * dt )
            ACJ_d(k,i,j) = ( cACJ                * dt ) + real(1.0,rp)
            APJ_d(k,i,j) = ( cAPJ * real(jcp,rp) * dt )

            RHS_d(i,j,k) = RHS * dt +  &
                        source_d(i,j,k)*dt  
            
            ! IB treatment
            H = H_d(i,j,k) + H_d(ip,j,k) + H_d(i,jp,k) + H_d(i,j,kp) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)

            if(  Mod(H,10).le.4  ) then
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

    end subroutine cuda_species_Amatrix_kernel

    attributes(global) subroutine cuda_species_solution_kernel(idata, odata, n1, n2, n3)
        implicit none

        real(rp), device, intent(in)   , dimension(1:,1:,1:) :: idata
        real(rp), device, intent(inout), dimension(0:,0:,0:) :: odata
        integer ,  value, intent(in   )                      :: n1, n2, n3
        integer :: i,j,k
        
        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            odata(i,j,k) = odata(i,j,k) + idata(k,i,j)

        endif  

    end subroutine cuda_species_solution_kernel

end module core_species