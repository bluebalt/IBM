module core_energy
    ! use debug
    use global
    use nvtx
    use cudafor
    use openacc
    use mpi_subdomain    
    use cuda_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    implicit none

    ! variables
    real(rp), allocatable,         dimension(:,:,:) :: T
    real(rp), allocatable, device, dimension(:,:,:) :: T_d

    ! coefficient
    real(rp), allocatable, device, dimension(:,:,:) :: KPP_d, dKPP_d, invRhoCp_d, dinvRhoCp_d  

contains

    subroutine cuda_energy_init
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none

        call cuda_energy_variables_memory('allocate')
        call cuda_energy_coeffi_memory('allocate')

        call cuda_energy_init_IBM()
        
        call cuda_subdomain_ghostcell_update(T_d)

    end subroutine cuda_energy_init

    subroutine cuda_energy_clear
        implicit none

        call cuda_energy_coeffi_memory('clear')
        call cuda_energy_variables_memory('clear')

    end subroutine cuda_energy_clear

    subroutine cuda_energy_variables_memory(action)
        use interface    , only : allocate_and_init
        implicit none

        character(len=*), intent(in) :: action

        selectcase(action)
        case('allocate')
            call allocate_and_init(T, n1sub, n2sub, n3sub)
            allocate(T_d(0:n1sub,0:n2sub,0:n3sub))
            T_d = T
        case('clear')
            deallocate(T)
            deallocate(T_d)
        endselect
    end subroutine cuda_energy_variables_memory

    subroutine cuda_energy_coeffi_memory(action)
        implicit none

        character(len=*), intent(in) :: action
        integer :: i, j, k

        selectcase(action)
        case('allocate')
            allocate(      KPP_d(0:n1sub,0:n2sub,0:n3sub))
            allocate(     dKPP_d(0:n1sub,0:n2sub,0:n3sub))
            allocate( invRhoCp_d(0:n1sub,0:n2sub,0:n3sub))
            allocate(dinvRhoCp_d(0:n1sub,0:n2sub,0:n3sub))

            !$acc parallel loop collapse(3)
            do k=0,n3sub
            do j=0,n2sub
            do i=0,n1sub
                      KPP_d(i,j,k) = real(1.0,rp)
                     dKPP_d(i,j,k) = real(0.0,rp)
                 invRhoCp_d(i,j,k) = real(1.0,rp)
                dinvRhoCp_d(i,j,k) = real(0.0,rp)
            enddo               
            enddo
            enddo
            !$acc end parallel
        case('clear')
            deallocate(KPP_d,dKPP_d,invRhoCp_d,dinvRhoCp_d)
        endselect
        
    end subroutine cuda_energy_coeffi_memory

    subroutine cuda_energy_init_IBM()
        use core_IBM       , only : H_d
        use cuda_subdomain,  only : x1_d, x2_d, x3_d
        implicit none

        integer :: H
        integer :: i, j, k, ip, jp, kp

        !$acc parallel loop collapse(3) private(ip,jp,kp,H)
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            ip = i+1
            jp = j+1
            kp = k+1
            H = H_d(i,j,k) + H_d(ip,j,k) + H_d(i,jp,k) + H_d(i,j,kp) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)

            T_d(i,j,k)=Ground_T
        enddo
        enddo
        enddo

    end subroutine cuda_energy_init_IBM

    subroutine cuda_energy_coeffi()
        implicit none
        integer :: i,j,k, ierr
        
        !$acc parallel loop collapse(3)
        do k=0,n3sub
        do j=0,n2sub
        do i=0,n1sub
                 KPP_d(i,j,k) = real(1.0,rp)
                dKPP_d(i,j,k) = real(0.0,rp)
            invRhoCp_d(i,j,k) = real(1.0,rp)
           dinvRhoCp_d(i,j,k) = real(0.0,rp)
        enddo               
        enddo
        enddo
        !$acc end parallel
        
    end subroutine cuda_energy_coeffi

    ! Energy solver=============================================================================================================================!
    subroutine cuda_energy_solver(U_d,V_d,W_d,H_d)
        use core_boundary   , only : XTBC_d, YTBC_d, ZTBC_d
        use cuda_subdomain  , only : RHS_buff1, RHS_buff2, AMK_ptr, ACK_ptr, APK_ptr, AMI_ptr, ACI_ptr, API_ptr, AMJ_ptr, ACJ_ptr, APJ_ptr
        use cuda_subdomain  , only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks, share_size
        use cuda_subdomain  , only : cuda_subdomain_ghostcell_update, cuda_transpose_kernel
        use cuda_PaScaL_TDMA_wrapper, only : cuda_ptdma_core, ptdma_plan_cuda_x1, ptdma_plan_cuda_x2, ptdma_plan_cuda_x3
        implicit none

        ! 1: Physical data
        real(rp), device, intent(in), dimension( 0:, 0:, 0:) :: U_d, V_d, W_d
        integer , device, intent(in), dimension(-1:,-1:,-1:) :: H_d

        ! 2: Temporatory data
        real(rp), device, pointer, dimension(:,:,:) ::  API_d,  ACI_d,  AMI_d, &
                                                        APJ_d,  ACJ_d,  AMJ_d, &
                                                        APK_d,  ACK_d,  AMK_d, &
                                                        RHS1_d, RHS2_d, RHS3_d

        ! 3: Integer data
        integer :: i, j, k
        integer :: ierr, istat

        APK_d(1:n1msub,1:n2msub,1:n3msub) => APK_ptr; ACK_d(1:n1msub,1:n2msub,1:n3msub) => ACK_ptr; AMK_d(1:n1msub,1:n2msub,1:n3msub) => AMK_ptr
        API_d(1:n2msub,1:n3msub,1:n1msub) => API_ptr; ACI_d(1:n2msub,1:n3msub,1:n1msub) => ACI_ptr; AMI_d(1:n2msub,1:n3msub,1:n1msub) => AMI_ptr
        APJ_d(1:n3msub,1:n1msub,1:n2msub) => APJ_ptr; ACJ_d(1:n3msub,1:n1msub,1:n2msub) => ACJ_ptr; AMJ_d(1:n3msub,1:n1msub,1:n2msub) => AMJ_ptr

        call nvtxStartRange("Energy-Amatrix")
            RHS1_d(1:n1msub,1:n2msub,1:n3msub) => RHS_buff1
            blocks  = dim3( block_in_x,  block_in_y,  block_in_z)
            threads = dim3(thread_in_x, thread_in_y, thread_in_z)
            call cuda_energy_Amatrix_kernel<<<blocks, threads, 6*share_size>>>(RHS1_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d,      &
                                                                            T_d, U_d, V_d, W_d, KPP_d, dKPP_d, invRhoCp_d, dinvRhoCp_d, H_d,            &
                                                                            XTBC_d, YTBC_d, ZTBC_d,  &
                                                                            n1sub, n2sub, n3sub, Ct, dt, n1msub, n2msub, n3msub)
            
        call nvtxEndRange
        call nvtxStartRange("Energy-TDMA1")
            call cuda_ptdma_core(ptdma_plan_cuda_x3, AMK_d, ACK_d, APK_d, RHS1_d, pbc3)
            nullify(AMK_d, ACK_d, APK_d)
        call nvtxEndRange
        call nvtxStartRange("Energy-Transpose1")  
            RHS2_d(1:n2msub,1:n3msub,1:n1msub) => RHS_buff2
            blocks  = dim3( block_in_y,  block_in_z,  block_in_x)
            threads = dim3(thread_in_y, thread_in_z, thread_in_x)
            call cuda_transpose_kernel<<<blocks, threads>>>(RHS1_d, RHS2_d, n2msub, n3msub, n1msub)
            nullify(RHS1_d)
        call nvtxEndRange
        call nvtxStartRange("Energy-TDMA2")
            call cuda_ptdma_core(ptdma_plan_cuda_x1, AMI_d, ACI_d, API_d, RHS2_d, pbc1)
            nullify(AMI_d, ACI_d, API_d)
        call nvtxEndRange
        call nvtxStartRange("Energy-Transpose2")
            RHS3_d(1:n3msub,1:n1msub,1:n2msub) => RHS_buff1
            blocks  = dim3( block_in_z,  block_in_x,  block_in_y)
            threads = dim3(thread_in_z, thread_in_x, thread_in_y)
            call cuda_transpose_kernel<<<blocks, threads>>>(RHS2_d, RHS3_d, n3msub, n1msub, n2msub)
            nullify(RHS2_d)
        call nvtxEndRange
        call nvtxStartRange("Energy-TDMA3")
            call cuda_ptdma_core(ptdma_plan_cuda_x2, AMJ_d, ACJ_d, APJ_d, RHS3_d, pbc2)
            nullify(AMJ_d, ACJ_d, APJ_d)
        call nvtxEndRange
        call nvtxStartRange("Energy-Transpose3 & Tupdate")
            blocks  = dim3( block_in_x,  block_in_y,  block_in_z)
            threads = dim3(thread_in_x, thread_in_y, thread_in_z)
            call cuda_energy_solution_kernel<<<blocks, threads>>>(RHS3_d, T_d, n1msub, n2msub, n3msub)
            nullify(RHS3_d)
            call cuda_subdomain_ghostcell_update(T_d)
        call nvtxEndRange

    end subroutine cuda_energy_solver

    ! Kernel ==================================================================================================================================!
    attributes(global) subroutine cuda_energy_Amatrix_kernel(RHS_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d, &
                                                                    T_d, U_d, V_d, W_d, KPP_d, dKPP_d, invRhoCp_d, dinvRhoCp_d, H_d, &
                                                                    XTBC_d, YTBC_d, ZTBC_d, &
                                                                    n1sub, n2sub, n3sub, Ct, dt, n1, n2, n3)

        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain,  only : iC_BC_d, jC_BC_d, kC_BC_d
        use core_IBM      ,  only : is_band_center, is_fluid_center, is_solid_center
        implicit none

        ! 1: Physical data
        real(rp), device, intent(in), dimension( 0:, 0:, 0:) :: T_d, U_d, V_d, W_d, KPP_d, dKPP_d, invRhoCp_d, dinvRhoCp_d
        integer , device, intent(in), dimension(-1:,-1:,-1:) :: H_d

        real(rp), device, intent(in) :: XTBC_d(0:,0:,1:), YTBC_d(0:,0:,1:), ZTBC_d(0:,0:,1:)
        
        ! 2: Temporatory data
        real(rp), device, intent(out), dimension(:,:,:) :: RHS_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMK_d, ACK_d, APK_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMI_d, ACI_d, API_d
        real(rp), device, intent(out), dimension(:,:,:) :: AMJ_d, ACJ_d, APJ_d

        integer,  value, intent(in) :: n1sub, n2sub, n3sub
        real(rp), value, intent(in) :: Ct, dt
        integer,  value, intent(in) :: n1, n2, n3
        
        integer :: im, i, ip, iem, iec, iep, tim, ti, tip
        integer :: jm, j, jp, jem, jec, jep, tjm, tj, tjp
        integer :: km, k, kp, kem, kec, kep, tkm, tk, tkp

        integer :: H_c, HAPK, HAMK, HAPI, HAMI, HAPJ, HAMJ

        real(rp) :: e(6), KPP(6), dKPP(6)
        real(rp) :: dedx1,dedx2,dedy3,dedy4,dedz5,dedz6
        real(rp) :: convect_e1,convect_e2,convect_e3
        real(rp) :: viscous_e1,viscous_e2,viscous_e3
        real(rp) :: ebc_up,ebc_down
        real(rp) :: eACK,eAPK,eAMK,eACI,eAPI,eAMI,eACJ,eAPJ,eAMJ
        real(rp) :: RHS, M_tilda

        real(rp) :: invRhocCpCt_half, dinvRhocCpCt_half
        real(rp) :: TBCxbt, TBCxup, TBCybt, TBCyup, TBCzbt, TBCzup

        real(rp), shared, dimension(0:blockdim%x+1, 0:blockdim%y+1, 0:blockdim%z+1) :: U, V, W, T, sKPP, sdKPP

        i = (blockidx%x-1) * blockdim%x + threadidx%x; im = i-1 ; ip = i+1;
        j = (blockidx%y-1) * blockdim%y + threadidx%y; jm = j-1 ; jp = j+1; 
        k = (blockidx%z-1) * blockdim%z + threadidx%z; km = k-1 ; kp = k+1;

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            ti = threadidx%x; tim = ti-1; tip = ti+1; 
            tj = threadidx%y; tjm = tj-1; tjp = tj+1; 
            tk = threadidx%z; tkm = tk-1; tkp = tk+1; 

            iem = iC_BC_d(im); iec = iC_BC_d(i); iep = iC_BC_d(ip)
            jem = jC_BC_d(jm); jec = jC_BC_d(j); jep = jC_BC_d(jp)
            kem = kC_BC_d(km); kec = kC_BC_d(k); kep = kC_BC_d(kp) 

            T(ti,tj,tk) = T_d(i,j,k)
            if( ti.eq.1         )                  T(tim,tj,tk) = T_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) T(tip,tj,tk) = T_d(ip,j,k)
            if( tj.eq.1         )                  T(ti,tjm,tk) = T_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) T(ti,tjp,tk) = T_d(i,jp,k)
            if( tk.eq.1         )                  T(ti,tj,tkm) = T_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) T(ti,tj,tkp) = T_d(i,j,kp)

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
            
            sKPP(ti,tj,tk) = KPP_d(i,j,k)
            if( ti.eq.1         )                  sKPP(tim,tj,tk) = KPP_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) sKPP(tip,tj,tk) = KPP_d(ip,j,k)
            if( tj.eq.1         )                  sKPP(ti,tjm,tk) = KPP_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) sKPP(ti,tjp,tk) = KPP_d(i,jp,k)
            if( tk.eq.1         )                  sKPP(ti,tj,tkm) = KPP_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) sKPP(ti,tj,tkp) = KPP_d(i,j,kp)
            
            sdKPP(ti,tj,tk) = dKPP_d(i,j,k)
            if( ti.eq.1         )                  sdKPP(tim,tj,tk) = dKPP_d(im,j,k)
            if((ti.eq.blockdim%x) .or. (i.eq.n1) ) sdKPP(tip,tj,tk) = dKPP_d(ip,j,k)
            if( tj.eq.1         )                  sdKPP(ti,tjm,tk) = dKPP_d(i,jm,k)
            if((tj.eq.blockdim%y) .or. (j.eq.n2) ) sdKPP(ti,tjp,tk) = dKPP_d(i,jp,k)
            if( tk.eq.1         )                  sdKPP(ti,tj,tkm) = dKPP_d(i,j,km)
            if((tk.eq.blockdim%z) .or. (k.eq.n3) ) sdKPP(ti,tj,tkp) = dKPP_d(i,j,kp)

            call syncthreads()
            
            TBCxbt=XTBC_d(j,k,1); TBCybt=YTBC_d(i,k,1); TBCzbt=ZTBC_d(i,j,1)
            TBCxup=XTBC_d(j,k,2); TBCyup=YTBC_d(i,k,2); TBCzup=ZTBC_d(i,j,2)

            invRhocCpCt_half  = real(0.5,rp)*( Ct * invRhoCp_d(i,j,k) )
            dinvRhocCpCt_half = real(0.5,rp)*( Ct *dinvRhoCp_d(i,j,k) ) 

            ! Convection term
            e(1) = (dx1_d(i)*T(tim,tj,tk) + dx1_d(im)*T(ti,tj,tk))*(real(0.5,rp)/dmx1_d(i ))
            e(2) = (dx1_d(i)*T(tip,tj,tk) + dx1_d(ip)*T(ti,tj,tk))*(real(0.5,rp)/dmx1_d(ip))
            e(3) = (dx2_d(j)*T(ti,tjm,tk) + dx2_d(jm)*T(ti,tj,tk))*(real(0.5,rp)/dmx2_d(j ))
            e(4) = (dx2_d(j)*T(ti,tjp,tk) + dx2_d(jp)*T(ti,tj,tk))*(real(0.5,rp)/dmx2_d(jp))  
            e(5) = (dx3_d(k)*T(ti,tj,tkm) + dx3_d(km)*T(ti,tj,tk))*(real(0.5,rp)/dmx3_d(k ))
            e(6) = (dx3_d(k)*T(ti,tj,tkp) + dx3_d(kp)*T(ti,tj,tk))*(real(0.5,rp)/dmx3_d(kp))

            dedx1 = (T(ti ,tj,tk) - T(tim,tj,tk))/dmx1_d(i )
            dedx2 = (T(tip,tj,tk) - T(ti ,tj,tk))/dmx1_d(ip)                      
            dedy3 = (T(ti,tj ,tk) - T(ti,tjm,tk))/dmx2_d(j )
            dedy4 = (T(ti,tjp,tk) - T(ti,tj ,tk))/dmx2_d(jp)
            dedz5 = (T(ti,tj,tk ) - T(ti,tj,tkm))/dmx3_d(k )
            dedz6 = (T(ti,tj,tkp) - T(ti,tj,tk ))/dmx3_d(kp) 

            ! Diffusion term
            KPP(1) = real(0.5,rp)/dmx1_d(i )*(dx1_d(i )* sKPP(tim,tj,tk) + dx1_d(im)* sKPP(ti ,tj,tk))
            KPP(2) = real(0.5,rp)/dmx1_d(ip)*(dx1_d(ip)* sKPP(ti ,tj,tk) + dx1_d(i )* sKPP(tip,tj,tk)) 
            KPP(3) = real(0.5,rp)/dmx2_d(j )*(dx2_d(j )* sKPP(ti,tjm,tk) + dx2_d(jm)* sKPP(ti,tj ,tk))
            KPP(4) = real(0.5,rp)/dmx2_d(jp)*(dx2_d(jp)* sKPP(ti,tj ,tk) + dx2_d(j )* sKPP(ti,tjp,tk)) 
            KPP(5) = real(0.5,rp)/dmx3_d(k )*(dx3_d(k )* sKPP(ti,tj,tkm) + dx3_d(km)* sKPP(ti,tj,tk ))
            KPP(6) = real(0.5,rp)/dmx3_d(kp)*(dx3_d(kp)* sKPP(ti,tj,tk ) + dx3_d(k )* sKPP(ti,tj,tkp))
            
            dKPP(1) = real(0.5,rp)/dmx1_d(i )*(dx1_d(i )*sdKPP(tim,tj,tk) + dx1_d(im)*sdKPP(ti ,tj,tk))
            dKPP(2) = real(0.5,rp)/dmx1_d(ip)*(dx1_d(ip)*sdKPP(ti ,tj,tk) + dx1_d(i )*sdKPP(tip,tj,tk))
            dKPP(3) = real(0.5,rp)/dmx2_d(j )*(dx2_d(j )*sdKPP(ti,tjm,tk) + dx2_d(jm)*sdKPP(ti,tj ,tk))
            dKPP(4) = real(0.5,rp)/dmx2_d(jp)*(dx2_d(jp)*sdKPP(ti,tj ,tk) + dx2_d(j )*sdKPP(ti,tjp,tk))
            dKPP(5) = real(0.5,rp)/dmx3_d(k )*(dx3_d(k )*sdKPP(ti,tj,tkm) + dx3_d(km)*sdKPP(ti,tj,tk ))
            dKPP(6) = real(0.5,rp)/dmx3_d(kp)*(dx3_d(kp)*sdKPP(ti,tj,tk ) + dx3_d(k )*sdKPP(ti,tj,tkp))

            !MTn--------------------------------------------------------------------------------------------
            !1   : X-direction
            !1-1 : Viscous
            eAMI = - invRhocCpCt_half /dx1_d(i)*(                       KPP(1)/dmx1_d(i)                                                     - dx1_d(i )*(real(0.5,rp)/dmx1_d(i))*dKPP(1)*dedx1 )
            eACI = - invRhocCpCt_half /dx1_d(i)*( - KPP(2)/dmx1_d(ip) - KPP(1)/dmx1_d(i) + dx1_d(ip)*(real(0.5,rp)/dmx1_d(ip))*dKPP(2)*dedx2 - dx1_d(im)*(real(0.5,rp)/dmx1_d(i))*dKPP(1)*dedx1 )
            eAPI = - invRhocCpCt_half /dx1_d(i)*(   KPP(2)/dmx1_d(ip)                    + dx1_d(i )*(real(0.5,rp)/dmx1_d(ip))*dKPP(2)*dedx2                                                    )
            !1-2 : Convection  
            eAMI = eAMI + real(0.25,rp)* (                           - U(ti,tj,tk)/dmx1_d(i) )
            eACI = eACI + real(0.25,rp)* ( - U(tip,tj,tk)/dmx1_d(ip) + U(ti,tj,tk)/dmx1_d(i) )
            eAPI = eAPI + real(0.25,rp)* ( + U(tip,tj,tk)/dmx1_d(ip)                         )
            
            !2   : Y-direction
            !2-1 : Viscous 
            eAMJ = - invRhocCpCt_half /dx2_d(j)*(                       KPP(3)/dmx2_d(j)                                                     - dx2_d(j )*(real(0.5,rp)/dmx2_d(j))*dKPP(3)*dedy3 )
            eACJ = - invRhocCpCt_half /dx2_d(j)*( - KPP(4)/dmx2_d(jp) - KPP(3)/dmx2_d(j) + dx2_d(jp)*(real(0.5,rp)/dmx2_d(jp))*dKPP(4)*dedy4 - dx2_d(jm)*(real(0.5,rp)/dmx2_d(j))*dKPP(3)*dedy3 )
            eAPJ = - invRhocCpCt_half /dx2_d(j)*(   KPP(4)/dmx2_d(jp)                    + dx2_d(j )*(real(0.5,rp)/dmx2_d(jp))*dKPP(4)*dedy4                                                    )
            !2-2 : Convection 
            eAMJ = eAMJ + real(0.25,rp)* (                           - V(ti,tj,tk)/dmx2_d(j) )
            eACJ = eACJ + real(0.25,rp)* ( - V(ti,tjp,tk)/dmx2_d(jp) + V(ti,tj,tk)/dmx2_d(j) )
            eAPJ = eAPJ + real(0.25,rp)* ( + V(ti,tjp,tk)/dmx2_d(jp)                         )

            !3   : Z-direction
            !3-1 : Viscous
            eAMK = - invRhocCpCt_half /dx3_d(k)*(                       KPP(5)/dmx3_d(k)                                                     - dx3_d(k )*(real(0.5,rp)/dmx3_d(k))*dKPP(5)*dedz5 )
            eACK = - invRhocCpCt_half /dx3_d(k)*( - KPP(6)/dmx3_d(kp) - KPP(5)/dmx3_d(k) + dx3_d(kp)*(real(0.5,rp)/dmx3_d(kp))*dKPP(6)*dedz6 - dx3_d(km)*(real(0.5,rp)/dmx3_d(k))*dKPP(5)*dedz5 )
            eAPK = - invRhocCpCt_half /dx3_d(k)*(   KPP(6)/dmx3_d(kp)                    + dx3_d(k )*(real(0.5,rp)/dmx3_d(kp))*dKPP(6)*dedz6                                                    )
            !3-2 : Convection
            eAMK = eAMK + real(0.25,rp)* (                           - W(ti,tj,tk)/dmx3_d(k) )
            eACK = eACK + real(0.25,rp)* ( - W(ti,tj,tkp)/dmx3_d(kp) + W(ti,tj,tk)/dmx3_d(k) )
            eAPK = eAPK + real(0.25,rp)* ( + W(ti,tj,tkp)/dmx3_d(kp)                         )
            
            !4   : RHS (RHS_dijk = -convect + viscous + ebc -RHS_e)
            convect_e1 = (U(ti,tj,tk)*dedx1 + U(tip,tj,tk)*dedx2)*real(0.5,rp)
            convect_e2 = (V(ti,tj,tk)*dedy3 + V(ti,tjp,tk)*dedy4)*real(0.5,rp) 
            convect_e3 = (W(ti,tj,tk)*dedz5 + W(ti,tj,tkp)*dedz6)*real(0.5,rp)

            !4-1 : rn (* 1/dt*un are offseted in Au^n term.)
            RHS  = - real(0.5,rp) * (convect_e1 + convect_e2 + convect_e3)
            
            viscous_e1 = (KPP(2)*dedx2 - KPP(1)*dedx1 - e(2)*dKPP(2)*dedx2 + e(1)*dKPP(1)*dedx1)/dx1_d(i)
            viscous_e2 = (KPP(4)*dedy4 - KPP(3)*dedy3 - e(4)*dKPP(4)*dedy4 + e(3)*dKPP(3)*dedy3)/dx2_d(j)
            viscous_e3 = (KPP(6)*dedz6 - KPP(5)*dedz5 - e(6)*dKPP(6)*dedz6 + e(5)*dKPP(5)*dedz5)/dx3_d(k)
            
            !4-1 : rn (* 1/dt*un are offseted in Au^n term.)
            RHS  = RHS + invRhocCpCt_half * ( viscous_e1 + viscous_e2 + viscous_e3 ) 
            
            !4-2A:       ! MTn
            RHS  = RHS - ( + eAMI * real(iem,rp) * T(tim,tj,tk) + eAMJ *  real(jem,rp) * T(ti,tjm,tk) + eAMK * real(kem,rp) * T(ti,tj,tkm)  &
                           +(eACI                               + eACJ                                + eACK              ) * T(ti,tj,tk )  &
                           + eAPI * real(iep,rp) * T(tip,tj,tk) + eAPJ *  real(jep,rp) * T(ti,tjp,tk) + eAPK * real(kep,rp) * T(ti,tj,tkp)  ) 
                        
            !4-3 : BC
            ! X-direction
            ! From Convection Terms
            ebc_up   = -real(0.25,rp)*U(tip,tj,tk) /dmx1_d(ip)*TBCxup
            ebc_down = +real(0.25,rp)*U(ti ,tj,tk) /dmx1_d(i )*TBCxbt
            
            ! From Diffusion Terms
            ebc_up   = ebc_up                                                 & 
                     + invRhocCpCt_half/dx1_d(i)  * KPP(2)/dmx1_d(ip)*TBCxup  & 
                     + invRhocCpCt_half/dmx1_d(ip)*dKPP(2)*real(0.5,rp)*dedx2    *TBCxup   
            ebc_down = ebc_down                                               &
                     + invRhocCpCt_half/dx1_d(i)  * KPP(1)/dmx1_d(i )*TBCxbt  &
                     - invRhocCpCt_half/dmx1_d(i )*dKPP(1)*real(0.5,rp)*dedx1    *TBCxbt
            
            ! ebc For X-direction
            ! RHS_dijk = -convect + viscous + ebc -RHS_e
            RHS  = RHS + ( real(1-iem,rp) ) *ebc_down   &
                       + ( real(1-iep,rp) ) *ebc_up

            ! Y-direction
            ! From Convection Terms
            ebc_up   = -real(0.25,rp)*V(ti,tjp,tk) /dmx2_d(jp)*TBCyup
            ebc_down = +real(0.25,rp)*V(ti,tj ,tk) /dmx2_d(j )*TBCybt
            
            ! From Diffusion Terms
            ebc_up   = ebc_up                                                & 
                     + invRhocCpCt_half/ dx2_d(j )* KPP(4)/dmx2_d(jp)*TBCyup & 
                     + invRhocCpCt_half/dmx2_d(jp)*dKPP(4)*real(0.5,rp)*dedy4     *TBCyup   
            ebc_down = ebc_down                                              &
                     + invRhocCpCt_half/ dx2_d(j )* KPP(3)/dmx2_d(j )*TBCybt &
                     - invRhocCpCt_half/dmx2_d(j )*dKPP(3)*real(0.5,rp)*dedy3     *TBCybt

            ! ebc For Y-direction
            ! RHS_dijk = -convect + viscous + ebc -RHS_e
            RHS  = RHS + ( real(1-jem,rp) ) *ebc_down   &
                       + ( real(1-jep,rp) ) *ebc_up

            ! Z-direction
            ! From Convection Terms
            ebc_up   = -real(0.25,rp)*W(ti,tj,tkp) /dmx3_d(kp)*TBCzup
            ebc_down = +real(0.25,rp)*W(ti,tj,tk ) /dmx3_d(k )*TBCzbt
            
            ! From Diffusion Terms
            ebc_up   = ebc_up                                              & 
                    + invRhocCpCt_half/dx3_d(k)* KPP(6)/dmx3_d(kp)*TBCzup & 
                    + invRhocCpCt_half/dmx3_d(kp)*dKPP(6)*real(0.5,rp)*dedz6    *TBCzup   
            ebc_down = ebc_down                                            &
                    + invRhocCpCt_half/dx3_d(k)* KPP(5)/dmx3_d(k )*TBCzbt &
                    - invRhocCpCt_half/dmx3_d(k)*dKPP(5)*real(0.5,rp)*dedz5     *TBCzbt
            
            ! ebc For Z-direction
            ! RHS_dijk = -convect + viscous + ebc -RHS_e
            RHS  = RHS + ( real(1-kem,rp) ) * ebc_down   &
                       + ( real(1-kep,rp) ) * ebc_up
            
            ! Note that eAC in RHS and AC are different.
            M_tilda = real(1./3.,rp)*dinvRhocCpCt_half*( +(KPP(2)*dedx2 - KPP(1)*dedx1)/dx1_d(i) +(KPP(4)*dedy4 - KPP(3)*dedy3)/dx2_d(j) +(KPP(6)*dedz6 - KPP(5)*dedz5)/dx3_d(k))
            eACI = eACI - M_tilda
            eACJ = eACJ - M_tilda
            eACK = eACK - M_tilda

            ! MTn: Z-direction
            AMK_d(i,j,k) = ( eAMK * real(kem,rp) * dt )
            ACK_d(i,j,k) = ( eACK                * dt ) + real(1.0,rp)
            APK_d(i,j,k) = ( eAPK * real(kep,rp) * dt )
            ! MTn: X-direction
            AMI_d(j,k,i) = ( eAMI * real(iem,rp) * dt )
            ACI_d(j,k,i) = ( eACI                * dt ) + real(1.0,rp)
            API_d(j,k,i) = ( eAPI * real(iep,rp) * dt )
            ! MTn: Y-direction
            AMJ_d(k,i,j) = ( eAMJ * real(jem,rp) * dt )
            ACJ_d(k,i,j) = ( eACJ                * dt ) + real(1.0,rp)
            APJ_d(k,i,j) = ( eAPJ * real(jep,rp) * dt )

            RHS_d(i,j,k) = RHS * dt

            ! IB treatment
            H_c = H_d(i,j,k) + H_d(ip,j,k) + H_d(i,jp,k) + H_d(i,j,kp) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)

            !if(   is_solid_center(H_c) .or. is_band_center(H_c)  ) then
            if( is_solid_center(H_c) ) then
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

    end subroutine cuda_energy_Amatrix_kernel

    attributes(global) subroutine cuda_energy_solution_kernel(idata, odata, n1, n2, n3)
        implicit none

        real(rp), device, intent(in   ), dimension(1:,1:,1:) :: idata
        real(rp), device, intent(inout), dimension(0:,0:,0:) :: odata
        integer ,  value, intent(in   )                      :: n1, n2, n3
                
        integer :: i,j,k
        
        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then
            odata(i,j,k) = odata(i,j,k) + idata(k,i,j)
        endif  

    end subroutine cuda_energy_solution_kernel

end module core_energy