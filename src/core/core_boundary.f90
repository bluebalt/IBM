module core_boundary
    use global
    use nvtx
    use cudafor
    use openacc
    use mpi_subdomain    
    use cuda_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    implicit none

    ! Momentum
    real(rp), allocatable, device, dimension(:,:,:,:) :: XMBC_d, YMBC_d, ZMBC_d ! 3: 1,2(bt,up)   4: 1,2,3(U,V,W) 
    ! Energy
    real(rp), allocatable, device, dimension(:,:,:  ) :: XTBC_d, YTBC_d, ZTBC_d !                 3: 1,2(bt,up)
    ! Species
    real(rp), allocatable, device, dimension(:,:,:,:) :: XCBC_d, YCBC_d, ZCBC_d ! 3: 1,2(bt,up)   4: species

    real(rp), device, allocatable, dimension(:,:)     :: buff_xy_b, buff_xy_a, buff_z_b, buff_z_a
    integer,          allocatable, dimension(:)       :: sendcounts_xy, sendcounts_z, displs_xy, displs_z

    real(rp) :: Um_total, U_MF_rate, Vm_total, V_MF_rate

contains    

subroutine cuda_boundary_init
    implicit none

    if(trim(Inflow_model).ne.'OFF') call cuda_momentum_spread_memory('allocate') ! This memory is shared.
    if(momentum.eqv..true.)         call cuda_momentum_boundary_memory('allocate')
    if(energy  .eqv..true.)         call cuda_energy_boundary_memory('allocate')
    if(species .eqv..true.)         call cuda_species_boundary_memory('allocate')

end subroutine cuda_boundary_init

subroutine cuda_boundary_clear
    implicit none

    if(trim(Inflow_model).ne.'OFF') call cuda_momentum_spread_memory('clear')
    if(momentum.eqv..true.)         call cuda_momentum_boundary_memory('clear')
    if(energy  .eqv..true.)         call cuda_energy_boundary_memory('clear')
    if(species .eqv..true.)         call cuda_species_boundary_memory('clear')

end subroutine cuda_boundary_clear

subroutine cuda_momentum_spread_memory(action)
    use mpi_topology, only : comm_1d_x1, comm_1d_x2, comm_1d_x3
    use core_inflow_XSEM,     only : direction
    implicit none
    character(len=*), intent(in) :: action
    
    selectcase(action)
    case('allocate')
        selectcase (direction)
        case(1)
            allocate(buff_xy_b(0:n3,0:n2  ))
            allocate(buff_xy_a(0:n3,0:n2sub))
        
            allocate(buff_z_b(0:n2sub,0:n3  ))
            allocate(buff_z_a(0:n2sub,0:n3sub))

            allocate(sendcounts_xy(comm_1d_x2%nprocs), displs_xy(comm_1d_x2%nprocs))
        case(2)
            allocate(buff_xy_b(0:n3,0:n1  ))
            allocate(buff_xy_a(0:n3,0:n1sub))
        
            allocate(buff_z_b(0:n1sub,0:n3  ))
            allocate(buff_z_a(0:n1sub,0:n3sub))

            allocate(sendcounts_xy(comm_1d_x1%nprocs), displs_xy(comm_1d_x1%nprocs))
        end select
        
        allocate(sendcounts_z (comm_1d_x3%nprocs), displs_z (comm_1d_x3%nprocs))

        buff_xy_b = real(0.0, rp)
        buff_xy_a = real(0.0, rp)
        buff_z_b = real(0.0, rp)
        buff_z_a = real(0.0, rp)
        sendcounts_xy = int(0)
        sendcounts_z = int(0)
        displs_xy = int(0)
        displs_z = int(0)
    case('clear')
        deallocate(buff_xy_b, buff_xy_a, buff_z_b, buff_z_a)
        deallocate(sendcounts_xy, sendcounts_z, displs_xy, displs_z)
    endselect
end subroutine cuda_momentum_spread_memory

subroutine cuda_momentum_boundary_memory(action)
    implicit none
    character(len=*), intent(in) :: action

    selectcase(action)
    case('allocate')
        allocate(XMBC_d(0:n2sub,0:n3sub, 1:2, 1:3), YMBC_d(0:n1sub,0:n3sub, 1:2, 1:3), ZMBC_d(0:n1sub,0:n2sub, 1:2, 1:3))

        XMBC_d=real(0.0,rp)
        YMBC_d=real(0.0,rp)
        ZMBC_d=real(0.0,rp)
    case('clear')
        deallocate(XMBC_d,YMBC_d,ZMBC_d)
    endselect
end subroutine cuda_momentum_boundary_memory

subroutine cuda_energy_boundary_memory(action)
    implicit none
    character(len=*), intent(in) :: action

    selectcase(action)
    case('allocate')
        allocate(XTBC_d(0:n2sub,0:n3sub, 1:2), YTBC_d(0:n1sub,0:n3sub, 1:2), ZTBC_d(0:n1sub,0:n2sub, 1:2))
        XTBC_d=real(0.0,rp)
        YTBC_d=real(0.0,rp)
        ZTBC_d=real(0.0,rp)
    case('clear')
        deallocate(XTBC_d, YTBC_d, ZTBC_d)
    endselect
end subroutine cuda_energy_boundary_memory

subroutine cuda_species_boundary_memory(action)
    implicit none
    character(len=*), intent(in) :: action

    selectcase(action)
    case('allocate')
        allocate(XCBC_d(0:n2sub,0:n3sub, 1:2, 1:Nps), YCBC_d(0:n1sub,0:n3sub, 1:2, 1:Nps), ZCBC_d(0:n1sub,0:n2sub, 1:2, 1:Nps))
        XCBC_d=real(0.0,rp)
        YCBC_d=real(0.0,rp)
        ZCBC_d=real(0.0,rp)
    case('clear')
        deallocate(XCBC_d, YCBC_d, ZCBC_d)
    endselect
end subroutine cuda_species_boundary_memory

subroutine core_boundary(U_d, V_d, W_d, T_d, C_d)
    implicit none
    real(rp), device, dimension(0:, 0:, 0:   ), intent(inout) :: U_d, V_d, W_d, T_d
    real(rp), device, dimension(0:, 0:, 0:, :), intent(inout) :: C_d

    if(momentum.eqv..true.) call cuda_momentum_boundary(U_d, V_d, W_d)
    if(energy  .eqv..true.) call cuda_energy_boundary(T_d, U_d, V_d)
    if(Species .eqv..true.) call cuda_species_boundary(C_d, U_d, V_d)

end subroutine core_boundary

! Momentum ============================================================================================================================!
subroutine cuda_momentum_boundary(U_d, V_d, W_d)
    implicit none
    real(rp), device, dimension(0:, 0:, 0:), intent(inout) :: U_d, V_d, W_d

    selectcase(trim(problem))
    case('RBC')
        call cuda_momentum_boundary_plate(U_d, V_d, W_d)
    case('Channel-periodic')
        call cuda_momentum_boundary_plate(U_d, V_d, W_d)
    case('UBL')
        call cuda_momentum_boundary_convective(U_d, V_d, W_d)
    case('Channel-XSEM')
        call cuda_momentum_boundary_channel_XSEM(U_d, V_d, W_d)
    case('Manual')
        call cuda_momentum_boundary_manual(U_d, V_d, W_d)
    end select

    call cuda_momentum_boundary_MBC2U(U_d, V_d, W_d)

end subroutine cuda_momentum_boundary

subroutine cuda_momentum_boundary_plate(U_d, V_d, W_d)
    use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
    implicit none
    real(rp), device, dimension(0:, 0:, 0:), intent(inout) :: U_d, V_d, W_d

    call cuda_momentum_boundary_XBC('Periodic' , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))
    call cuda_momentum_boundary_YBC('Periodic' , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    call cuda_momentum_boundary_ZBC('Dirichlet', U_d, V_d, W_d,          Uup,          Ubt, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.

end subroutine cuda_momentum_boundary_plate

subroutine cuda_momentum_boundary_convective(U_d, V_d, W_d)
    use core_inflow_XSEM, only : direction, Top_U, Top_V
    implicit none

    real(rp), device, dimension(0:, 0:, 0:), intent(inout) :: U_d, V_d, W_d

    selectcase (direction)
    case(1)
        call cuda_momentum_boundary_XBC('Convective', U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))
        call cuda_momentum_boundary_YBC('Periodic'  , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    case(2)
        call cuda_momentum_boundary_XBC('Periodic'  , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_momentum_boundary_YBC('Convective', U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))
    end select

    call cuda_momentum_boundary_ZBC('Neumann' , U_d, V_d, W_d, Top_U, Top_V, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))

end subroutine cuda_momentum_boundary_convective

subroutine cuda_momentum_boundary_channel_XSEM(U_d, V_d, W_d)
    use core_inflow_XSEM, only : direction, Top_U, Top_V
    implicit none

    real(rp), device, dimension(0:, 0:, 0:), intent(inout) :: U_d, V_d, W_d

    selectcase (direction)
    case(1)
        call cuda_momentum_boundary_XBC('Convective', U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))
        call cuda_momentum_boundary_YBC('Periodic'  , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    case(2)
        call cuda_momentum_boundary_XBC('Periodic'  , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_momentum_boundary_YBC('Convective', U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))
    end select

    call cuda_momentum_boundary_ZBC('Dirichlet' , U_d, V_d, W_d, Uup, Ubt, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))

end subroutine cuda_momentum_boundary_channel_XSEM

subroutine cuda_momentum_boundary_manual(U_d, V_d, W_d)
    use cuda_subdomain,   only : dx1_d, dmx1_d
    use core_inflow_XSEM, only : XMBC_g_d, direction, inlet, outlet
    use core_IBM,         only : H_d
    implicit none
    real(rp), device, intent(inout), dimension( 0:, 0:, 0:) :: U_d, V_d, W_d
    integer :: i, j, k, vector

    ! !$cuf kernel do(3) <<<*,*>>>
    ! do vector=1,3
    ! do k=0,n3sub
    ! do j=0,n2sub
    !     XMBC_d(j,k,inlet,vector)=real(0.0,rp)
    ! enddo
    ! enddo
    ! enddo

    ! do k=0,n3sub
    ! do j=0,n2sub
    !     XMBC_d(j,k,inlet,1)=real(1.0,rp)
    ! enddo
    ! enddo

    ! selectcase (timestep)
    ! case(1)
    !     call cuda_momentum_boundary_convective_mean_inlet(U_d, Um_total, direction, inlet)
    !     !$acc parallel loop collapse(3)
    !     do k=1,n3msub
    !     do j=1,n2msub
    !     do i=1,n1sub
    !         if(  Mod(H_d(i,j ,k )+H_d(i,j+1,k )+H_d(i,j ,k+1)+H_d(i,j+1,k+1),10) .ge. 2  )  u_d(i,j,k) = Um_total
    !     enddo
    !     enddo
    !     enddo
    ! end select

    ! call cuda_momentum_boundary_convective_mean_outlet(U_d, Um_total, direction, outlet)

    ! selectcase (outlet)
    ! case(1)
    !     !$cuf kernel do(2) <<<*,*>>> 
    !     do k=0,n3sub
    !     do j=0,n2sub
    !         XMBC_d(j,k,outlet,1) = u_d(1,j,k) - dt * Um_total * (u_d(2,j,k)-u_d(1,j,k)) /  dx1_d(1)
    !         XMBC_d(j,k,outlet,2) = v_d(0,j,k) - dt * Um_total * (v_d(1,j,k)-v_d(0,j,k)) / dmx1_d(1)
    !         XMBC_d(j,k,outlet,3) = w_d(0,j,k) - dt * Um_total * (w_d(1,j,k)-w_d(0,j,k)) / dmx1_d(1)
    !     enddo
    !     enddo

    !     ! Protection of reverse flow
    !     !$cuf kernel do(2) <<<*,*>>> 
    !     do k=0,n3sub
    !     do j=0,n2sub
    !         if(XMBC_d(j,k,outlet,1).ge.real(0.0,rp)) XMBC_d(j,k,outlet,1) = real(0.0,rp)
    !     enddo
    !     enddo

    ! case(2)
    !     !$cuf kernel do(2) <<<*,*>>> 
    !     do k=0,n3sub
    !     do j=0,n2sub
    !         XMBC_d(j,k,outlet,1) = u_d(n1sub,j,k) - dt * Um_total * (u_d(n1sub,j,k)-u_d(n1msub,j,k)) /  dx1_d(n1msub)
    !         XMBC_d(j,k,outlet,2) = v_d(n1sub,j,k) - dt * Um_total * (v_d(n1sub,j,k)-v_d(n1msub,j,k)) / dmx1_d(n1sub )
    !         XMBC_d(j,k,outlet,3) = w_d(n1sub,j,k) - dt * Um_total * (w_d(n1sub,j,k)-w_d(n1msub,j,k)) / dmx1_d(n1sub )
    !     enddo
    !     enddo

    !     ! Protection of reverse flow
    !     !$cuf kernel do(2) <<<*,*>>> 
    !     do k=0,n3sub
    !     do j=0,n2sub
    !         if(XMBC_d(j,k,outlet,1).le.real(0.0,rp)) XMBC_d(j,k,outlet,1) = real(0.0,rp)
    !     enddo
    !     enddo
    ! end select         
    
    ! call cuda_momentum_boundary_convective_flowrate_compensation(U_MF_rate, direction, inlet, outlet)
    ! !Constraining mass correction : Check needed
    ! !$cuf kernel do(2) <<<*,*>>> 
    ! do k=0,n3sub
    ! do j=0,n2sub
    !     XMBC_d(j,k,outlet,1) = XMBC_d(j,k,outlet,1) * U_MF_rate
    !     XMBC_d(j,k,outlet,2) = XMBC_d(j,k,outlet,2) * U_MF_rate
    !     XMBC_d(j,k,outlet,3) = XMBC_d(j,k,outlet,3) * U_MF_rate
    ! enddo
    ! enddo
        !$cuf kernel do(2) <<<*,*>>> 
    do k=0,n3sub
    do j=0,n2sub
        XMBC_d(j,k,2,1)=U_d(n1msub,j,k)
        XMBC_d(j,k,2,2)=V_d(n1msub,j,k)
        XMBC_d(j,k,2,3)=W_d(n1msub,j,k)
        
        XMBC_d(j,k,1,1)=real(1.0,rp)
        XMBC_d(j,k,1,2)=real(0.0,rp)
        XMBC_d(j,k,1,3)=real(0.0,rp)
    enddo
    enddo
    call cuda_momentum_boundary_YBC('Periodic'    , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))
    call cuda_momentum_boundary_ZBC('Neumann_all' , U_d, V_d, W_d, real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp), real(0.0,rp))

end subroutine cuda_momentum_boundary_manual

subroutine cuda_momentum_boundary_XBC(action, U_d, V_d, W_d, Uup, Vup, Wup, Ubt, Vbt, Wbt)
    use cuda_subdomain,   only : dx1_d, dmx1_d
    use core_inflow_XSEM, only : XMBC_g_d, direction, inlet, outlet
    use core_IBM,         only : H_d
    implicit none
    real(rp), device, intent(inout), dimension( 0:, 0:, 0:) :: U_d, V_d, W_d
    character(len=*), intent(in) :: action
    real(rp)        , intent(in) :: Uup, Vup, Wup, Ubt, Vbt, Wbt
    integer :: i, j, k, vector

    selectcase(action)
    case('Dirichlet')
        !$cuf kernel do(2) <<<*,*>>> 
        do k=0,n3sub
        do j=0,n2sub
            XMBC_d(j,k,2,1)=Uup
            XMBC_d(j,k,2,2)=Vup
            XMBC_d(j,k,2,3)=Wup
            
            XMBC_d(j,k,1,1)=Ubt
            XMBC_d(j,k,1,2)=Vbt
            XMBC_d(j,k,1,3)=Wbt
        enddo
        enddo
    case('Neumann')

    case('Periodic')

    case('Convective')
         !$cuf kernel do(3) <<<*,*>>>
        do vector=1,3
        do k=0,n3sub
        do j=0,n2sub
            XMBC_d(j,k,inlet,vector)=real(0.0,rp)
        enddo
        enddo
        enddo

        call cuda_momentum_boundary_global_spread(XMBC_g_d, XMBC_d, 1, direction, inlet)
        call cuda_momentum_boundary_global_spread(XMBC_g_d, XMBC_d, 2, direction, inlet)
        call cuda_momentum_boundary_global_spread(XMBC_g_d, XMBC_d, 3, direction, inlet)
    
        selectcase (outlet)
        case(1)
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do j=0,n2sub
                XMBC_d(j,k,outlet,1) = u_d(1,j,k) - dt*min(u_d(1,j,k),real(0.0,rp))*(u_d(2,j,k)-u_d(1,j,k))/ dx1_d(1)
                XMBC_d(j,k,outlet,2) = v_d(0,j,k) - dt*min(u_d(1,j,k),real(0.0,rp))*(v_d(1,j,k)-v_d(0,j,k))/dmx1_d(1)
                XMBC_d(j,k,outlet,3) = w_d(0,j,k) - dt*min(u_d(1,j,k),real(0.0,rp))*(w_d(1,j,k)-w_d(0,j,k))/dmx1_d(1)
            enddo
            enddo

            ! Protection of reverse flow
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do j=0,n2sub
                if(XMBC_d(j,k,outlet,1).ge.real(0.0,rp)) XMBC_d(j,k,outlet,1) = real(0.0,rp)
            enddo
            enddo

        case(2)
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do j=0,n2sub
                XMBC_d(j,k,outlet,1) = u_d(n1sub,j,k) - dt*max(u_d(n1sub,j,k),real(0.0,rp))*(u_d(n1sub,j,k)-u_d(n1msub,j,k)) / dx1_d(n1msub)
                XMBC_d(j,k,outlet,2) = v_d(n1sub,j,k) - dt*max(u_d(n1sub,j,k),real(0.0,rp))*(v_d(n1sub,j,k)-v_d(n1msub,j,k)) /dmx1_d(n1sub)
                XMBC_d(j,k,outlet,3) = w_d(n1sub,j,k) - dt*max(u_d(n1sub,j,k),real(0.0,rp))*(w_d(n1sub,j,k)-w_d(n1msub,j,k)) /dmx1_d(n1sub)
            enddo
            enddo

            ! Protection of reverse flow
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do j=0,n2sub
                if(XMBC_d(j,k,outlet,1).le.real(0.0,rp)) XMBC_d(j,k,outlet,1) = real(0.0,rp)
            enddo
            enddo
        end select         
        
        call cuda_momentum_boundary_convective_flowrate_compensation(U_MF_rate, direction, inlet, outlet)
        !$cuf kernel do(2) <<<*,*>>> 
        do k=0,n3sub
        do j=0,n2sub
            XMBC_d(j,k,outlet,1) = XMBC_d(j,k,outlet,1) + U_MF_rate
        enddo
        enddo
    end select
end subroutine cuda_momentum_boundary_XBC

subroutine cuda_momentum_boundary_YBC(action, U_d, V_d, W_d, Uup, Vup, Wup, Ubt, Vbt, Wbt)
    use cuda_subdomain,   only : dx2_d, dmx2_d
    use core_inflow_XSEM, only : YMBC_g_d, direction, inlet, outlet
    use core_IBM,         only : H_d
    implicit none
    real(rp), device, intent(inout), dimension( 0:, 0:, 0:) :: U_d, V_d, W_d
    character(len=*), intent(in) :: action
    real(rp)        , intent(in) :: Uup, Vup, Wup, Ubt, Vbt, Wbt
    integer :: i,j,k,vector

    selectcase(action)
    case('Dirichlet')
        !$cuf kernel do(2) <<<*,*>>> 
        do k=0,n3sub
        do i=0,n1sub
            YMBC_d(i,k,2,1)=Uup
            YMBC_d(i,k,2,2)=Vup
            YMBC_d(i,k,2,3)=Wup
            
            YMBC_d(i,k,1,1)=Ubt
            YMBC_d(i,k,1,2)=Vbt
            YMBC_d(i,k,1,3)=Wbt
        enddo
        enddo
    case('Neumann')

    case('Periodic')

    case('Convective')
        !$cuf kernel do(3) <<<*,*>>>
        do vector=1,3
        do k=0,n3sub
        do i=0,n1sub
            YMBC_d(i,k,inlet,vector)=real(0.0,rp)
        enddo
        enddo
        enddo

        call cuda_momentum_boundary_global_spread(YMBC_g_d, YMBC_d, 1, direction, inlet)
        call cuda_momentum_boundary_global_spread(YMBC_g_d, YMBC_d, 2, direction, inlet)
        call cuda_momentum_boundary_global_spread(YMBC_g_d, YMBC_d, 3, direction, inlet)

        selectcase (outlet)
        case(1)
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do i=0,n1sub
                YMBC_d(i,k,outlet,1) = u_d(i,0,k)      - dt*min(v_d(i,1,k),real(0.0,rp))*(u_d(i,1,k)-u_d(i,0,k)) / dmx2_d(1)
                YMBC_d(i,k,outlet,2) = v_d(i,1,k)      - dt*min(v_d(i,1,k),real(0.0,rp))*(v_d(i,2,k)-v_d(i,1,k)) /  dx2_d(1)
                YMBC_d(i,k,outlet,3) = w_d(i,0,k)      - dt*min(v_d(i,1,k),real(0.0,rp))*(w_d(i,1,k)-w_d(i,0,k)) / dmx2_d(1)
            enddo
            enddo

            ! Protection of reverse flow
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do i=0,n1sub
                if(YMBC_d(i,k,outlet,2).ge.real(0.0,rp)) YMBC_d(i,k,outlet,2) = real(0.0,rp)
            enddo
            enddo

        case(2)
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do i=0,n1sub
                YMBC_d(i,k,outlet,1) = u_d(i,n2sub,k) - dt*max(v_d(i,n2sub,k),real(0.0,rp))*(u_d(i,n2sub,k)-u_d(i,n2msub,k)) / dmx2_d(n2sub)
                YMBC_d(i,k,outlet,2) = v_d(i,n2sub,k) - dt*max(v_d(i,n2sub,k),real(0.0,rp))*(v_d(i,n2sub,k)-v_d(i,n2msub,k)) /  dx2_d(n2msub)
                YMBC_d(i,k,outlet,3) = w_d(i,n2sub,k) - dt*max(v_d(i,n2sub,k),real(0.0,rp))*(w_d(i,n2sub,k)-w_d(i,n2msub,k)) / dmx2_d(n2sub)
            enddo
            enddo

            ! Protection of reverse flow
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0,n3sub
            do i=0,n1sub
                if(YMBC_d(i,k,outlet,2).le.real(0.0,rp)) YMBC_d(i,k,outlet,2) = real(0.0,rp)
            enddo
            enddo
        end select

        call cuda_momentum_boundary_convective_flowrate_compensation(U_MF_rate, direction, inlet, outlet)
        !$cuf kernel do(2) <<<*,*>>> 
        do k=0,n3sub
        do i=0,n1sub
            YMBC_d(i,k,outlet,2) = YMBC_d(i,k,outlet,2) + U_MF_rate
        enddo
        enddo
    endselect
end subroutine cuda_momentum_boundary_YBC

subroutine cuda_momentum_boundary_ZBC(action, U_d, V_d, W_d, Uup, Vup, Wup, Ubt, Vbt, Wbt)
    implicit none
    real(rp), device, intent(in), dimension( 0:, 0:, 0:) :: U_d, V_d, W_d
    character(len=*), intent(in) :: action
    real(rp), intent(in)         :: Uup, Vup, Wup, Ubt, Vbt, Wbt
    integer :: i,j

    selectcase(action)
    case('Dirichlet')
        !$cuf kernel do(2) <<<*,*>>> 
        do j=0,n2sub
        do i=0,n1sub
            ZMBC_d(i,j,2,1)=Uup
            ZMBC_d(i,j,2,2)=Vup
            ZMBC_d(i,j,2,3)=Wup
            
            ZMBC_d(i,j,1,1)=Ubt
            ZMBC_d(i,j,1,2)=Vbt
            ZMBC_d(i,j,1,3)=Wbt
        enddo
        enddo
    case('Neumann')
        !$cuf kernel do(2) <<<*,*>>> 
        do j=0,n2sub
        do i=0,n1sub
            ZMBC_d(i,j,2,1)=U_d(i,j,n3msub)
            ZMBC_d(i,j,2,2)=V_d(i,j,n3msub)
            ZMBC_d(i,j,2,3)=Wup
            
            ZMBC_d(i,j,1,1)=Ubt
            ZMBC_d(i,j,1,2)=Vbt
            ZMBC_d(i,j,1,3)=Wbt
        enddo
        enddo
    case('Neumann_all')
        !$cuf kernel do(2) <<<*,*>>> 
        do j=0,n2sub
        do i=0,n1sub
            ZMBC_d(i,j,2,1)=U_d(i,j,n3msub)
            ZMBC_d(i,j,2,2)=V_d(i,j,n3msub)
            ZMBC_d(i,j,2,3)=real(0.0,rp)!W_d(i,j,n3msub)
            
            ZMBC_d(i,j,1,1)=U_d(i,j,1)
            ZMBC_d(i,j,1,2)=V_d(i,j,1)
            ZMBC_d(i,j,1,3)=real(0.0,rp)!W_d(i,j,2)
        enddo
        enddo
    case('Periodic')

    endselect
end subroutine cuda_momentum_boundary_ZBC

subroutine cuda_momentum_boundary_convective_flowrate_compensation(corr_u, direction, inlet, outlet)
    use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3
    use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
    implicit none

    real(rp), intent(out) :: corr_u
    integer  :: direction, inlet, outlet

    integer  :: i, j, k, ierr
    real(rp) :: Um, Um_temp
    real(rp) :: MF_inlet, MF_outlet, area_out

    ! Inlet mass flow rate
    Um=real(0.0,rp); Um_temp=real(0.0,rp); MF_inlet=real(0.0,rp)
    
    selectcase(direction)
    case(1)

        if(comm_1d_x1%myrank==0) then
            !$acc parallel loop collapse(2) reduction(+:Um) copy(Um)
            do k=1,n3msub
            do j=1,n2msub
                Um = Um + XMBC_d(j,k,inlet,1) * dx2_d(j) * dx3_d(k)
            enddo
            enddo
            !$acc end parallel  
        endif
        ierr = cudaStreamSynchronize()
        call MPI_ALLREDUCE(Um     , Um_temp , 1, MPI_real_type, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(Um_temp, MF_inlet, 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)

    case(2)

        if(comm_1d_x2%myrank==0) then
            !$acc parallel loop collapse(2) reduction(+:Um) copy(Um)
            do k=1,n3msub
            do i=1,n1msub
                Um = Um + YMBC_d(i,k,inlet,2) * dx1_d(i) * dx3_d(k)
            enddo
            enddo
            !$acc end parallel
        endif
        ierr = cudaStreamSynchronize()
        call MPI_ALLREDUCE(Um     , Um_temp , 1, MPI_real_type, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(Um_temp, MF_inlet, 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)

    end select

    ! Outlet mass flow rate
    Um=real(0.0,rp); Um_temp=real(0.0,rp); MF_outlet=real(0.0,rp)

    selectcase(direction)
    case(1)

        if(comm_1d_x1%myrank==comm_1d_x1%nprocs-1) then
            !$acc parallel loop collapse(2) reduction(+:Um) copy(Um)
            do k=1,n3msub
            do j=1,n2msub
                Um = Um + XMBC_d(j,k,outlet,1) * dx2_d(j) * dx3_d(k)
            enddo
            enddo
            !$acc end parallel  
        endif
        ierr = cudaStreamSynchronize()
        call MPI_ALLREDUCE(Um     , Um_temp  , 1, MPI_real_type, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        call MPI_ALLREDUCE(Um_temp, MF_outlet, 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)

        area_out = L2*L3

    case(2)

        if(comm_1d_x2%myrank==comm_1d_x2%nprocs-1) then
            !$acc parallel loop collapse(2) reduction(+:Um) copy(Um)
            do k=1,n3msub
            do i=1,n1msub
                Um = Um + YMBC_d(i,k,outlet,2) * dx1_d(i) * dx3_d(k)
            enddo
            enddo
            !$acc end parallel
        endif
        ierr = cudaStreamSynchronize()
        call MPI_ALLREDUCE(Um     , Um_temp  , 1, MPI_real_type, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
        call MPI_ALLREDUCE(Um_temp, MF_outlet, 1, MPI_real_type, MPI_SUM, comm_1d_x3%mpi_comm, ierr)

        area_out = L1*L3

    end select

    corr_u = (MF_inlet - MF_outlet) / area_out

end subroutine cuda_momentum_boundary_convective_flowrate_compensation

subroutine cuda_momentum_boundary_global_spread(MBC_g_d, MBC_d, vector, direction, inlet)
    use cuda_subdomain, only : x1_d, x2_d, x3_d, dx2_d, dx3_d
    use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
    implicit none

    real(rp), device, dimension(0:,0:,1:)   , intent(in   ) :: MBC_g_d
    real(rp), device, dimension(0:,0:,1:,1:), intent(inout) :: MBC_d 
    integer :: direction, inlet
    integer :: vector, idx, k
    integer :: idx_size, idx_sub
    integer :: ierr, rank, size
    integer :: scatter_communicator, scatter_nprocs, communicator_rank

    selectcase(direction)
    case(1)
        idx_size = n2
        idx_sub  = n2sub
        scatter_communicator = comm_1d_x2%mpi_comm
        scatter_nprocs       = comm_1d_x2%nprocs
        communicator_rank    = comm_1d_x1%myrank
    case(2)
        idx_size = n1
        idx_sub  = n1sub
        scatter_communicator = comm_1d_x1%mpi_comm
        scatter_nprocs       = comm_1d_x1%nprocs
        communicator_rank    = comm_1d_x2%myrank
    end select


    if (comm_1d_x1%myrank == 0 .and. comm_1d_x2%myrank == 0 .and. comm_1d_x3%myrank == 0) then
        ! Transpose
        !$cuf kernel do(2) <<< *,* >>>
        do idx = 0, idx_size
        do k  = 0, n3
            buff_xy_b(k,idx) = MBC_g_d(idx,k, Vector)
        end do
        end do
    end if

    if (communicator_rank == 0 .and. comm_1d_x3%myrank == 0) then
        ! Calculate send counts and displacements for scatterv operation
        do idx = 1, scatter_nprocs
            sendcounts_xy(idx) =         (idx_sub+1)*(n3+1)
                displs_xy(idx) = (idx-1)*(idx_sub-1)*(n3+1) ! Considering ghostcell
        end do
    
        ! Distribute the velocity profiles to all processes using scatterv operation
        call MPI_Scatterv(buff_xy_b, sendcounts_xy, displs_xy, MPI_REAL_TYPE, buff_xy_a, (idx_sub+1)*(n3+1), MPI_REAL_TYPE, 0, scatter_communicator, ierr)

        ! Transpose
        !$cuf kernel do(2) <<< *,* >>>
        do k  = 0, n3
        do idx = 0, idx_sub
            buff_z_b(idx,k) = buff_xy_a(k,idx)
        end do
        end do       
    endif

    if (communicator_rank == 0) then
        ! Calculate send counts and displacements for scatterv operation
        do idx = 1, comm_1d_x3%nprocs
            sendcounts_z(idx) =         (idx_sub+1)*(n3sub+1)
                displs_z(idx) = (idx-1)*(idx_sub+1)*n3msub ! Considering ghostcell
        end do

        ! Distribute the velocity profiles to all processes using scatterv operation
        call MPI_Scatterv(buff_z_b, sendcounts_z, displs_z, MPI_REAL_TYPE, buff_z_a, (idx_sub+1)*(n3sub+1), MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm,ierr)

        ! Transpose
        !$cuf kernel do(2) <<< *,* >>>
        do k = 0, n3sub
        do idx = 0, idx_sub
            MBC_d(idx,k,inlet,Vector) = buff_z_a(idx,k)
        end do
        end do       
    endif
    
end subroutine cuda_momentum_boundary_global_spread

! Energy ==============================================================================================================================!
subroutine cuda_energy_boundary(T_d, U_d, V_d)
    implicit none
    real(rp), device, intent(inout), dimension(0:, 0:, 0:) :: T_d, U_d, V_d
    selectcase(trim(problem))
    case('RBC')
        call cuda_energy_boundary_plate(T_d, U_d, V_d)
    case('Channel-periodic')
        call cuda_energy_boundary_plate(T_d, U_d, V_d)
    case('UBL')
        call cuda_energy_boundary_convective(T_d, U_d, V_d)
    case('Channel-XSEM')
        call cuda_energy_boundary_channel_XSEM(T_d, U_d, V_d)
    case('Manual')
        call cuda_energy_boundary_manual(T_d, U_d, V_d)
    end select

    call cuda_energy_boundary_TBC2T(T_d)

end subroutine cuda_energy_boundary

subroutine cuda_energy_boundary_plate(T_d, U_d, V_d)
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d
    implicit none
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: T_d, U_d, V_d
    
    call cuda_scalar_boundary_XBC('Periodic' , T_d, U_d, XTBC_g_d, XTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    call cuda_scalar_boundary_YBC('Periodic' , T_d, V_d, YTBC_g_d, YTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    call cuda_scalar_boundary_ZBC('Dirichlet', T_d,           ZTBC_d,          Tup,          Tbt)

end subroutine cuda_energy_boundary_plate

subroutine cuda_energy_boundary_convective(T_d, U_d, V_d)
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d
    use core_inflow_XSEM, only : direction, Top_T
    implicit none
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: T_d, U_d, V_d

    selectcase (direction)
    case(1)
        call cuda_scalar_boundary_XBC('Convective', T_d, U_d, XTBC_g_d, XTBC_d, real(0.0,rp), real(0.0,rp))
        call cuda_scalar_boundary_YBC('Periodic'  , T_d, V_d, YTBC_g_d, YTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    case(2)
        call cuda_scalar_boundary_XBC('Periodic'  , T_d, U_d, XTBC_g_d, XTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_scalar_boundary_YBC('Convective', T_d, V_d, YTBC_g_d, YTBC_d, real(0.0,rp), real(0.0,rp))
    end select
    call cuda_scalar_boundary_ZBC('Dirichlet', T_d, ZTBC_d, Top_T, Tbt)

end subroutine cuda_energy_boundary_convective

subroutine cuda_energy_boundary_channel_XSEM(T_d, U_d, V_d)
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d
    use core_inflow_XSEM, only : direction, Top_T
    implicit none
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: T_d, U_d, V_d

    selectcase (direction)
    case(1)
        call cuda_scalar_boundary_XBC('Convective', T_d, U_d, XTBC_g_d, XTBC_d, real(0.0,rp), real(0.0,rp))
        call cuda_scalar_boundary_YBC('Periodic'  , T_d, V_d, YTBC_g_d, YTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    case(2)
        call cuda_scalar_boundary_XBC('Periodic'  , T_d, U_d, XTBC_g_d, XTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_scalar_boundary_YBC('Convective', T_d, V_d, YTBC_g_d, YTBC_d, real(0.0,rp), real(0.0,rp))
    end select
    call cuda_scalar_boundary_ZBC('Dirichlet', T_d, ZTBC_d, Tup, Tbt)

end subroutine cuda_energy_boundary_channel_XSEM

subroutine cuda_energy_boundary_manual(T_d, U_d, V_d)
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d
    implicit none
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: T_d, U_d, V_d
    
    call cuda_scalar_boundary_XBC('Periodic' , T_d, U_d, XTBC_g_d, XTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    call cuda_scalar_boundary_YBC('Periodic' , T_d, V_d, YTBC_g_d, YTBC_d, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
    call cuda_scalar_boundary_ZBC('Dirichlet', T_d,           ZTBC_d,          Tup,          Tbt)

end subroutine cuda_energy_boundary_manual

! Species =============================================================================================================================!
subroutine cuda_species_boundary(C_d, U_d, V_d)
    implicit none
    real(rp), device, intent(inout), dimension(0:, 0:, 0:, :) :: C_d
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: U_d, V_d

    selectcase(trim(problem))
    case('RBC')
        call cuda_species_boundary_plate(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    case('Channel-periodic')
        call cuda_species_boundary_plate(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    case('UBL')
        call cuda_species_boundary_convective(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    case('Channel-XSEM')
        call cuda_species_boundary_convective(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    case('Manual')
        call cuda_species_boundary_manual(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    end select
        
    call cuda_species_boundary_CBC2C(C_d, XCBC_d, YCBC_d, ZCBC_d)
end subroutine cuda_species_boundary

subroutine cuda_species_boundary_plate(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d !! NOTE!!! It is for validation!! You should change to XCBC_g_d, and YCBC_g_d and below section!
    implicit none
    real(rp), device,  target, intent(in   ), dimension(0:n1sub,0:n2sub, 0:n3sub, 1:NPs) :: C_d
    real(rp), device,  target, intent(inout), dimension(0:n2sub,0:n3sub,     1:2, 1:Nps) :: XCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n3sub,     1:2, 1:Nps) :: YCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n2sub,     1:2, 1:Nps) :: ZCBC_d
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: U_d, V_d

    real(rp), device, pointer           , dimension(:,:,:)         :: X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr
    integer :: l

    do l = 1, NPs
        X_ptr(0:n1sub,0:n2sub,0:n3sub) =>    C_d(0:,0:,0:,l)
        XBC_ptr(0:n2sub,0:n3sub, 1:2)  => XCBC_d(0:,0:, :,l)
        YBC_ptr(0:n1sub,0:n3sub, 1:2)  => YCBC_d(0:,0:, :,l)
        ZBC_ptr(0:n1sub,0:n2sub, 1:2)  => ZCBC_d(0:,0:, :,l)
        call cuda_scalar_boundary_XBC('Periodic' , X_ptr, U_d, XTBC_g_d, XBC_ptr, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_scalar_boundary_YBC('Periodic' , X_ptr, V_d, YTBC_g_d, YBC_ptr, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_scalar_boundary_ZBC('Dirichlet', X_ptr,           ZBC_ptr,          Cup,          Cbt)
        nullify(X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr)
    enddo  

end subroutine cuda_species_boundary_plate

subroutine cuda_species_boundary_convective(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    use mpi_topology,     only : comm_1d_x1, comm_1d_x2, comm_1d_x3
    use cuda_subdomain,   only : x1_d, x2_d, x3_d, dmx1_d
    use core_inflow_XSEM, only : Top_T
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d !! NOTE!!! It is for validation!! You should change to XCBC_g_d, and YCBC_g_d and below section!
    use core_inflow_XSEM, only : direction, Top_T
    implicit none
    
    real(rp), device,  target, intent(in   ), dimension(0:n1sub,0:n2sub, 0:n3sub, 1:NPs) :: C_d
    real(rp), device,  target, intent(inout), dimension(0:n2sub,0:n3sub,     1:2, 1:Nps) :: XCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n3sub,     1:2, 1:Nps) :: YCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n2sub,     1:2, 1:Nps) :: ZCBC_d
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: U_d, V_d

    real(rp), device, pointer           , dimension(:,:,:)         :: X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr

    integer :: l

    do l=1,Nps
        X_ptr(0:n1sub,0:n2sub,0:n3sub) =>    C_d(0:,0:,0:,l)
        XBC_ptr(0:n2sub,0:n3sub, 1:2)  => XCBC_d(0:,0:,1:,l)
        YBC_ptr(0:n1sub,0:n3sub, 1:2)  => YCBC_d(0:,0:,1:,l)
        ZBC_ptr(0:n1sub,0:n2sub, 1:2)  => ZCBC_d(0:,0:,1:,l)

        selectcase (direction)
        case(1)
            call cuda_scalar_boundary_XBC('Convective', X_ptr, U_d, XTBC_g_d, XBC_ptr, real(0.0,rp), real(0.0,rp))
            call cuda_scalar_boundary_YBC('Periodic'  , X_ptr, V_d, YTBC_g_d, YBC_ptr, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        case(2)
            call cuda_scalar_boundary_XBC('Periodic'  , X_ptr, U_d, XTBC_g_d, XBC_ptr, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
            call cuda_scalar_boundary_YBC('Convective', X_ptr, V_d, YTBC_g_d, YBC_ptr, real(0.0,rp), real(0.0,rp))
        end select
        call cuda_scalar_boundary_ZBC('Dirichlet', X_ptr, ZBC_ptr, Top_T, Cbt)
        nullify(X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr)
    enddo

end subroutine cuda_species_boundary_convective

subroutine cuda_species_boundary_manual(C_d, U_d, V_d, XCBC_d, YCBC_d, ZCBC_d)
    use core_inflow_XSEM, only : XTBC_g_d, YTBC_g_d !! NOTE!!! It is for validation!! You should change to XCBC_g_d, and YCBC_g_d and below section!
    implicit none
    real(rp), device,  target, intent(in   ), dimension(0:n1sub,0:n2sub, 0:n3sub, 1:NPs) :: C_d
    real(rp), device,  target, intent(inout), dimension(0:n2sub,0:n3sub,     1:2, 1:Nps) :: XCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n3sub,     1:2, 1:Nps) :: YCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n2sub,     1:2, 1:Nps) :: ZCBC_d
    real(rp), device, intent(in), dimension(0:, 0:, 0:) :: U_d, V_d

    real(rp), device, pointer           , dimension(:,:,:)         :: X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr
    integer :: l

    do l = 1, NPs
        X_ptr(0:n1sub,0:n2sub,0:n3sub) =>    C_d(0:,0:,0:,l)
        XBC_ptr(0:n2sub,0:n3sub, 1:2)  => XCBC_d(0:,0:, :,l)
        YBC_ptr(0:n1sub,0:n3sub, 1:2)  => YCBC_d(0:,0:, :,l)
        ZBC_ptr(0:n1sub,0:n2sub, 1:2)  => ZCBC_d(0:,0:, :,l)
        call cuda_scalar_boundary_XBC('Periodic' , X_ptr, U_d, XTBC_g_d, XBC_ptr, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_scalar_boundary_YBC('Periodic' , X_ptr, V_d, YTBC_g_d, YBC_ptr, real(0.0,rp), real(0.0,rp)) ! Because it is PBC..So it has NO meaning.
        call cuda_scalar_boundary_ZBC('Dirichlet', X_ptr,           ZBC_ptr,          Cup,          Cbt)
        nullify(X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr)
    enddo  

end subroutine cuda_species_boundary_manual

subroutine cuda_scalar_boundary_XBC(action, X_d, U_d, XBC_g_d, XBC_d, Xup, Xbt)
    use cuda_subdomain  , only : dmx1_d
    use core_inflow_XSEM, only : direction, inlet, outlet
    implicit none
    real(rp), device, intent(in ), dimension(0:, 0:, 0:) :: X_d, U_d
    real(rp), device, intent(out), dimension(0:, 0:, 1:) :: XBC_d
    real(rp), device, intent(in ), dimension(0:, 0:    ) :: XBC_g_d 
    character(len=*), intent(in) :: action
    real(rp), intent(in)         :: Xup, Xbt
    integer :: j,k

    selectcase(action)
    case('Dirichlet')
        !$acc parallel loop collapse(2)
        do k=0, n3sub
        do j=0, n2sub
            XBC_d(j,k,2) = Xup
            XBC_d(j,k,1) = Xbt
        enddo
        enddo
    case('Neumann')
        !$acc parallel loop collapse(2)
        do k=0,n3sub
        do j=0,n2sub
            XBC_d(j,k,2) = X_d(n1msub,j,k)
            XBC_d(j,k,1) = X_d(1,     j,k)
        enddo
        enddo
    case('Periodic')
        ! Periodic condition is handled by ghost cell updates, not here.
        return

    case('Convective')
        call cuda_boundary_global_spread(XBC_g_d, XBC_d, direction, inlet)
        ! This block implements a convective (Orlanski-type radiation) outlet condition.
        ! The governing equation is: d(phi)/dt + U_c * d(phi)/dx = 0
        ! Discretized form: phi_out_new = phi_out_old - dt * U_c * (d(phi)/dx)_upwind
        ! Here, U_c is the local convection velocity at the outlet face.
        select case (outlet)
        case(1) ! Outlet at X- (x_min boundary)
            !$acc parallel loop collapse(2)
            do k = 0, n3sub
            do j = 0, n2sub
                ! Use the pre-calculated, reverse-flow-protected velocity from the momentum BC.
                ! Use the robust upwind scheme based on interior points.
                XBC_d(j, k, 1) = X_d(0, j, k) - dt * XMBC_d(j,k,1,1) * (X_d(1, j, k) - X_d(0, j, k)) / dmx1_d(1)
            end do
            end do
            !$acc end parallel
  
        case(2) ! Outlet at X+ (x_max boundary)
            !$acc parallel loop collapse(2)
            do k = 0, n3sub
            do j = 0, n2sub
                ! Use the pre-calculated, reverse-flow-protected velocity from the momentum BC.
                ! Use the robust upwind scheme based on interior points.
                XBC_d(j, k, 2) = X_d(n1sub, j, k) - dt * XMBC_d(j,k,2,1) * (X_d(n1sub, j, k) - X_d(n1msub, j, k)) / dmx1_d(n1sub)
            end do
            end do
            !$acc end parallel
        end select

    end select
end subroutine cuda_scalar_boundary_XBC

subroutine cuda_scalar_boundary_YBC(action, X_d, V_d, YBC_g_d, YBC_d, Xup, Xbt)
    use cuda_subdomain  , only : dmx2_d
    use core_inflow_XSEM, only : direction, inlet, outlet
    implicit none
    real(rp), device, intent(in) , dimension(0:, 0:, 0:) :: X_d, V_d
    real(rp), device, intent(out), dimension(0:, 0:, 1:) :: YBC_d
    real(rp), device, intent(out), dimension(0:, 0:    ) :: YBC_g_d 
    character(len=*), intent(in) :: action
    real(rp), intent(in)         :: Xup, Xbt
    integer :: i,k

    selectcase(action)
    case('Dirichlet')
        !$acc parallel loop collapse(2)
        do k=0,n3sub
        do i=0,n1sub
            YBC_d(i,k,2)=Xup
            YBC_d(i,k,1)=Xbt
        enddo
        enddo
    case('Neumann')
        !$acc parallel loop collapse(2)
        do k=0,n3sub
        do i=0,n1sub
            YBC_d(i,k,2) = X_d(i,n2msub,k)
            YBC_d(i,k,1) = X_d(i,     1,k)
        enddo
        enddo 
    case('Periodic')
        ! Periodic condition is handled by ghost cell updates, not here.
        return

    case('Convective')
        call cuda_boundary_global_spread(YBC_g_d, YBC_d, direction, inlet)
        ! This block implements a convective (Orlanski-type radiation) outlet condition.
        ! The governing equation is: d(phi)/dt + U_c * d(phi)/dx = 0
        ! Discretized form: phi_out_new = phi_out_old - dt * U_c * (d(phi)/dx)_upwind
        ! Here, U_c is the local convection velocity at the outlet face.
        select case (outlet)
        case(1) ! Outlet at Y- (y_min boundary)
            !$acc parallel loop collapse(2)
            do k = 0, n3sub
            do i = 0, n1sub
                ! CORRECTED: Use 'i' for YMBC_d index.
                YBC_d(i, k, 1) = X_d(i, 0, k) - dt * YMBC_d(i,k,1,2) * (X_d(i, 1, k) - X_d(i, 0, k)) / dmx2_d(1)
            end do
            end do
            !$acc end parallel
  
        case(2) ! Outlet at Y+ (y_max boundary)
            !$acc parallel loop collapse(2)
            do k = 0, n3sub
            do i = 0, n1sub
                ! CORRECTED: Use 'i' for YMBC_d index.
                YBC_d(i, k, 2) = X_d(i, n2sub, k) - dt * YMBC_d(i,k,2,2) * (X_d(i, n2sub, k) - X_d(i, n2msub, k)) / dmx2_d(n2sub)
            end do
            end do
            !$acc end parallel
        end select

    endselect
end subroutine cuda_scalar_boundary_YBC

subroutine cuda_scalar_boundary_ZBC(action, X_d, ZBC_d, Xup, Xbt)
    implicit none
    real(rp), device, intent(in ), dimension(0:, 0:, 0:) :: X_d
    real(rp), device, intent(out), dimension(0:, 0:, 1:) :: ZBC_d 
    character(len=*), intent(in) :: action
    real(rp), intent(in)         :: Xup, Xbt
    integer :: i,j

    selectcase(action)
    case('Dirichlet')
        !$acc parallel loop collapse(2)
        do j=0,n2sub
        do i=0,n1sub
            ZBC_d(i,j,2) = Xup
            ZBC_d(i,j,1) = Xbt
        enddo
        enddo
    case('Neumann')
        !$acc parallel loop collapse(2)
        do j=0,n2sub
        do i=0,n1sub
            ZBC_d(i,j,2) = X_d(i,j,n3msub)
            ZBC_d(i,j,1) = X_d(i,j,     1)
        enddo
        enddo 
    case('Periodic')

    endselect
end subroutine cuda_scalar_boundary_ZBC

! BC2X =============================================================================================================================!
subroutine cuda_momentum_boundary_MBC2U(U_d, V_d, W_d)
    use cuda_subdomain, only : x1_d, x2_d, x3_d
    use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
    implicit none

    real(rp), device, dimension(0:, 0:, 0:), intent(out) :: U_d, V_d, W_d
    integer :: i,j,k

    if(pbc1==.False.) then
        if(comm_1d_x1%myrank==0) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do j=0, n2sub
                u_d(0,j,k)=XMBC_d(j,k,1,1)
                u_d(1,j,k)=XMBC_d(j,k,1,1)
                v_d(0,j,k)=XMBC_d(j,k,1,2)
                w_d(0,j,k)=XMBC_d(j,k,1,3)
            enddo
            enddo
        endif 
        if(comm_1d_x1%myrank==comm_1d_x1%nprocs-1) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do j=0, n2sub
                u_d(n1sub,j,k)=XMBC_d(j,k,2,1)
                v_d(n1sub,j,k)=XMBC_d(j,k,2,2)
                w_d(n1sub,j,k)=XMBC_d(j,k,2,3)   
            enddo
            enddo
        endif
    endif
    if(pbc2==.False.) then
        if(comm_1d_x2%myrank==0) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do i=0, n1sub
                u_d(i,0,k)=YMBC_d(i,k,1,1)
                v_d(i,0,k)=YMBC_d(i,k,1,2)
                v_d(i,1,k)=YMBC_d(i,k,1,2)
                w_d(i,0,k)=YMBC_d(i,k,1,3)   
            enddo
            enddo
        endif 
        if(comm_1d_x2%myrank==comm_1d_x2%nprocs-1) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do i=0, n1sub
                u_d(i,n2sub,k)=YMBC_d(i,k,2,1)
                v_d(i,n2sub,k)=YMBC_d(i,k,2,2)
                w_d(i,n2sub,k)=YMBC_d(i,k,2,3)   
            enddo
            enddo
        endif    
    endif
    if(pbc3==.False.) then
        if(comm_1d_x3%myrank==0) then   !No i,j Dirichlet 
            !$cuf kernel do(2) <<<*,*>>> 
            do j=0, n2sub
            do i=0, n1sub
                u_d(i,j,0)=ZMBC_d(i,j,1,1)
                v_d(i,j,0)=ZMBC_d(i,j,1,2)
                w_d(i,j,0)=ZMBC_d(i,j,1,3)
                w_d(i,j,1)=ZMBC_d(i,j,1,3)   
            enddo
            enddo
        endif 
        if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1) then
            !$cuf kernel do(2) <<<*,*>>> 
            do j=0, n2sub
            do i=0, n1sub
                u_d(i,j,n3sub)=ZMBC_d(i,j,2,1)
                v_d(i,j,n3sub)=ZMBC_d(i,j,2,2)
                w_d(i,j,n3sub)=ZMBC_d(i,j,2,3)   
            enddo
            enddo
        endif    
    endif

end subroutine cuda_momentum_boundary_MBC2U

subroutine cuda_energy_boundary_TBC2T(T_d)
    implicit none
    real(rp), device, intent(out), dimension( 0:, 0:, 0:) :: T_d

    call cuda_boundary_BC2X(T_d, XTBC_d, YTBC_d, ZTBC_d)
end subroutine cuda_energy_boundary_TBC2T

subroutine cuda_species_boundary_CBC2C(C_d, XCBC_d, YCBC_d, ZCBC_d)
    use cuda_subdomain, only : x1_d, x2_d, x3_d
    use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
    implicit none

    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n2sub, 0:n3sub, 1:NPs) :: C_d
    real(rp), device,  target, intent(inout), dimension(0:n2sub,0:n3sub,     1:2, 1:Nps) :: XCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n3sub,     1:2, 1:Nps) :: YCBC_d
    real(rp), device,  target, intent(inout), dimension(0:n1sub,0:n2sub,     1:2, 1:Nps) :: ZCBC_d

    real(rp), device, pointer               , dimension(:,:,:)         :: X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr
    integer :: l

    do l = 1, NPs
        X_ptr(0:n1sub,0:n2sub,0:n3sub) =>    C_d(0:,0:,0:,l)
        XBC_ptr(0:n2sub,0:n3sub, 1:2)  => XCBC_d(0:,0:,1:,l)
        YBC_ptr(0:n1sub,0:n3sub, 1:2)  => YCBC_d(0:,0:,1:,l)
        ZBC_ptr(0:n1sub,0:n2sub, 1:2)  => ZCBC_d(0:,0:,1:,l)
        call cuda_boundary_BC2X(X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr)
        nullify(X_ptr, XBC_ptr, YBC_ptr, ZBC_ptr)
    enddo

end subroutine cuda_species_boundary_CBC2C

! ETC  =============================================================================================================================!
subroutine cuda_boundary_global_spread(BC_g_d, BC_d, direction, inlet)
    use cuda_subdomain, only : x1_d, x2_d, x3_d, dx2_d, dx3_d
    use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
    implicit none

    real(rp), device, dimension(0:,0:)   , intent(in )   :: BC_g_d
    real(rp), device, dimension(0:,0:,1:), intent(inout) :: BC_d 

    integer :: direction, inlet
    integer :: idx,k
    integer :: idx_size, idx_sub
    integer :: ierr, rank, size
    integer :: scatter_communicator, scatter_nprocs, communicator_rank

    selectcase(direction)
    case(1)
        idx_size = n2
        idx_sub  = n2sub
        scatter_communicator = comm_1d_x2%mpi_comm
        scatter_nprocs       = comm_1d_x2%nprocs
        communicator_rank    = comm_1d_x1%myrank
    case(2)
        idx_size = n1
        idx_sub  = n1sub
        scatter_communicator = comm_1d_x1%mpi_comm
        scatter_nprocs       = comm_1d_x1%nprocs
        communicator_rank    = comm_1d_x2%myrank
    end select

    if (comm_1d_x1%myrank == 0 .and. comm_1d_x2%myrank == 0 .and. comm_1d_x3%myrank == 0) then
        ! Transpose
        !$cuf kernel do(2) <<< *,* >>>
        do idx = 0, idx_size
        do k   = 0, n3
            buff_xy_b(k,idx) = BC_g_d(idx,k)
        end do
        end do
    end if

    if (communicator_rank == 0 .and. comm_1d_x3%myrank == 0) then
        ! Calculate send counts and displacements for scatterv operation
        do idx = 1, scatter_nprocs
            sendcounts_xy(idx) =         (idx_sub+1)*(n3+1)
                displs_xy(idx) = (idx-1)*(idx_sub-1)*(n3+1) ! Considering ghostcell
        end do
    
        ! Distribute the velocity profiles to all processes using scatterv operation
        call MPI_Scatterv(buff_xy_b, sendcounts_xy, displs_xy, MPI_REAL_TYPE, & 
                          buff_xy_a, (idx_sub+1)*(n3+1),       MPI_REAL_TYPE, & 
                          0,scatter_communicator, ierr)
        ! Transpose
        !$cuf kernel do(2) <<< *,* >>>
        do k   = 0, n3
        do idx = 0, idx_sub
            buff_z_b(idx,k) = buff_xy_a(k,idx)
        end do
        end do       
    endif

    if (communicator_rank == 0) then
        ! Calculate send counts and displacements for scatterv operation
        do idx = 1, comm_1d_x3%nprocs
            sendcounts_z(idx) =         (idx_sub+1)*(n3sub+1)
                displs_z(idx) = (idx-1)*(idx_sub+1)*(n3msub) ! Considering ghostcell
        end do
    
        ! Distribute the velocity profiles to all processes using scatterv operation
        call MPI_Scatterv(buff_z_b, sendcounts_z, displs_z, MPI_REAL_TYPE, & 
                          buff_z_a, (idx_sub+1)*(n3sub+1),  MPI_REAL_TYPE, & 
                          0, comm_1d_x3%mpi_comm, ierr)

        ! Transpose
        !$cuf kernel do(2) <<< *,* >>>
        do k   = 0, n3sub
        do idx = 0, idx_sub
            BC_d(idx,k,inlet) = buff_z_a(idx,k)
        end do
        end do       
    endif
    
end subroutine cuda_boundary_global_spread
 
subroutine cuda_boundary_BC2X(X_d, XBC_d, YBC_d, ZBC_d)
    use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
    implicit none

    real(rp), device, intent(out), dimension(0:,0:,0:) :: X_d
    real(rp), device, intent(out), dimension(0:,0:,1:) :: XBC_d, YBC_d, ZBC_d
    integer :: i,j,k
        
    if(pbc1==.False.) then
        if(comm_1d_x1%myrank==0) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do j=0, n2sub
                X_d(0    ,j,k) = XBC_d(j,k,1)
            enddo
            enddo
        endif 
        if(comm_1d_x1%myrank==comm_1d_x1%nprocs-1) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do j=0, n2sub
                X_d(n1sub,j,k) = XBC_d(j,k,2)  
            enddo
            enddo
        endif
    endif
    if(pbc2==.False.) then
        if(comm_1d_x2%myrank==0) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do i=0, n1sub
                X_d(i,0   ,k) = YBC_d(i,k,1)
            enddo
            enddo
        endif 
        if(comm_1d_x2%myrank==comm_1d_x2%nprocs-1) then
            !$cuf kernel do(2) <<<*,*>>> 
            do k=0, n3sub
            do i=0, n1sub
                X_d(i,n2sub,k) = YBC_d(i,k,2)
            enddo
            enddo
        endif    
    endif
    if(pbc3==.False.) then
        if(comm_1d_x3%myrank==0) then   !No i,j Dirichlet 
            !$cuf kernel do(2) <<<*,*>>> 
            do j=0, n2sub
            do i=0, n1sub
                X_d(i,j,0    ) = ZBC_d(i,j,1) 
            enddo
            enddo
        endif 
        if(comm_1d_x3%myrank==comm_1d_x3%nprocs-1) then
            !$cuf kernel do(2) <<<*,*>>> 
            do j=0, n2sub
            do i=0, n1sub
                X_d(i,j,n3sub) = ZBC_d(i,j,2)  
            enddo
            enddo
        endif    
    endif

end subroutine cuda_boundary_BC2X

end module core_boundary