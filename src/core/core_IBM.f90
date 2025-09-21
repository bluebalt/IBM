module core_IBM
    ! use debug
    use global
    use nvtx
    use mpi
    use cuda_subdomain
    use mpi_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub, n1psub, n2psub, n3psub, print_message
    implicit none
    
    integer, allocatable,         dimension(:,:,:) :: H  , H_terr
    integer, allocatable, device, dimension(:,:,:) :: H_d, H_terr_d
    integer, allocatable,         dimension(:,:,:) :: H_terr_g
    integer, allocatable,         dimension(:,:,:) :: H_g

    real(rp), device, target, allocatable, dimension(:) :: IBM_buff

    contains

    subroutine cuda_IBM_init
        implicit none

        if(ib_model.ne.0) then
            call cuda_IBM_memory('allocate')
            call cuda_IBM_geometry
        endif

    end subroutine cuda_IBM_init

    subroutine cuda_IBM_clear()
        implicit none
        
        if(ib_model.ne.0) then
            call cuda_IBM_memory('clear')
        endif

    end subroutine cuda_IBM_clear

    subroutine cuda_IBM_memory(action)
        implicit none
        character(len=*), intent(in) :: action

        selectcase(action)
        case('allocate')
            allocate(H       (-1:n1psub,-1:n2psub,-1:n3psub)); H        = 1
            allocate(H_d     (-1:n1psub,-1:n2psub,-1:n3psub)); H_d      = 1
            allocate(H_terr  (-1:n1psub,-1:n2psub,-1:n3psub)); H_terr   = 1
            allocate(H_terr_d(-1:n1psub,-1:n2psub,-1:n3psub)); H_terr_d = 1
            allocate(H_terr_g(-1:n1p   ,-1:n2p   ,-1:n3p   )); H_terr_g = 1
            allocate(H_g     (-1:n1p   ,-1:n2p   ,-1:n3p   )); H_g      = 1

            ! Buff memory for IBM reconstruction
            allocate(IBM_buff(n1psub*n2psub*n3psub))

        case('clear')
            deallocate(H, H_d)
            deallocate(H_terr, H_terr_d)
            deallocate(H_terr_g)
            deallocate(H_g)

            deallocate(IBM_buff)
        end select
        
    end subroutine cuda_IBM_memory

    subroutine cuda_IBM_geometry()
        use mpi_topology  , only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank, nprocs
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none

       ! Solid part is 0, Fluid part is 1 and Band point is 10 at cell Node.
        if(ib_model.eq.1) then

            selectcase(geometry_name)
                case('Square_cylinder')
                    call print_message("IBM: Square cylinder Activated.")
                    call cuda_IBM_square_cylinder()
                case('AIJ_CaseH')
                    call print_message("IBM: AIJ_CaseH Activated.")
                    call cuda_IBM_AIJ_CaseH()
                case('AIJ_CaseL')
                    call print_message("IBM: AIJ_CaseL activated.")
                    call cuda_IBM_AIJ_caseL()
                case('Cubic_Array')
                    call print_message("IBM: Cubic array activated.")
                    call cuda_IBM_cubic_array()
                case('Arbitary')
                    call print_message("IBM: Arbitary domain activated.")
                    call cuda_IBM_arbitrary_domain()
            end select

            call cuda_subdomain_ghostcell_update(H_d)
            call cuda_IBM_processing_whole()
            call cuda_IBM_processing_surface()
            H=H_d

        endif

        if(ib_cell_check_plt.eq..true.) then
            call cuda_IBM_cell_output(myrank, H)
            call cuda_IBM_cell_output(myrank, H_terr)
        endif

    end subroutine cuda_IBM_geometry

    subroutine cuda_IBM_square_cylinder()
        use mpi_topology , only : comm_1d_x3
        implicit none
        integer :: start_i, start_j, start_k, end_i, end_j, end_k, k_H, i, j, k, k_g

        start_i = 1 + int(real(10.0,rp)*resolution_x) ; end_i = int(real(11.0,rp)*resolution_x) + 1
        start_j = 1 + int(real( 0.0,rp)*resolution_y) ; end_j = int(real(  L2,rp)*resolution_y) + 1
        start_k = 1 + int(real( 8.5,rp)*resolution_z) ; end_k = int(real( 9.5,rp)*resolution_z) + 1   
    
        !$acc parallel loop collapse(3) private(k_g)
        do k= 1, n3msub
        do j= start_j, end_j
        do i= start_i, end_i
            k_g = k+comm_1d_x3%myrank*n3msub
            if ((k_g .le. end_k) .and. (k_g .ge. start_k)) then
                H_d(i,j,k) = 0
            endif
        enddo
        enddo
        enddo
        !$acc end parallel
    end subroutine cuda_IBM_square_cylinder

    subroutine cuda_IBM_AIJ_CaseH() ! 1:1:2 isolated building
        use mpi_topology , only : comm_1d_x3
        implicit none
        integer :: start_i, start_j, start_k, area_i, area_j, area_k, k_H, i, j, k, k_g
    
        k_H = n3cut
    
        start_i = 1 + int((8+2.5)*resolution_x)  ; area_i = int(resolution_x/2)
        start_j = 1 + int((3-0.25)*resolution_y)  ; area_j = int(resolution_y/2)
        start_k = 1                          ; area_k = k_H      
    
        !$acc parallel loop collapse(3) private(k_g)
        do k= 1, n3msub
        do j= start_j, start_j+area_j
        do i= start_i, start_i+area_i
            k_g = k+comm_1d_x3%myrank*n3msub
            if (k_g .le. k_H+start_k) then
                H_d(i,j,k) = 0
            endif
        enddo
        enddo
        enddo
        !$acc end parallel
    end subroutine cuda_IBM_AIJ_CaseH

    subroutine cuda_IBM_AIJ_caseL() ! Cubic array
        use mpi_topology , only : comm_1d_x3
        implicit none
        integer :: divisioni, divisionj, divisionk
        integer :: start_i, start_j, start_k, area_i, area_j, area_k, k_H, i, j, k, iteri, iterj, iterk, k_g
    
        divisioni=14
        divisionj=9
        divisionk=1
    
        k_H = n3cut
    
        start_i = 1 + int(4.0*real(resolution_x))  ; area_i = 2 * divisioni * resolution_x
        start_j = 1 + int(1.0*real(resolution_y))  ; area_j = 2 * divisionj * resolution_y
        start_k = 1                                ; area_k = k_H
    
            
        do iterk= 1, divisionk
        do iterj= 1, divisionj
        do iteri= 1, divisioni
        !$acc parallel loop collapse(3) private(k_g)
        do k= 1, n3sub
        do j= (iterj - 1) * ((area_j)/divisionj) + ((area_j)/divisionj/4) + start_j , (iterj - 1) * ((area_j)/divisionj) + 3*((area_j)/divisionj/4) + start_j
        do i= (iteri - 1) * ((area_i)/divisioni) + ((area_i)/divisioni/4) + start_i , (iteri - 1) * ((area_i)/divisioni) + 3*((area_i)/divisioni/4) + start_i
            k_g = k+comm_1d_x3%myrank*n3msub
            if ( k_g .le. k_H+start_k) then
                H_d(i,j,k) = 0
            endif
        enddo
        enddo
        enddo
        !$acc end parallel
        enddo
        enddo
        enddo
    
    end subroutine cuda_IBM_AIJ_caseL
    
    subroutine cuda_IBM_cubic_array()
        use mpi_topology , only : comm_1d_x3
        implicit none
        integer :: divisioni, divisionj, divisionk
        integer :: start_i, start_j, start_k, area_i, area_j, area_k, k_H, i, j, k, iteri, iterj, iterk
    
        k_H = n3cut
    
        start_i = 1 + int(0.0*real(resolution_x))  ; area_i = 2 * int(divisioni * resolution_x)
        start_j = 1 + int(0.0*real(resolution_y))  ; area_j = 2 * int(divisionj * resolution_y)
        start_k = 1                                ; area_k = k_H
    
        do iterk= 1, divisionk
        do iterj= 1, divisionj
        do iteri= 1, divisioni
        !$acc parallel loop collapse(3)
        do k= 1, n3sub
        do j= (iterj - 1) * ((area_j)/divisionj) + ((area_j)/divisionj/4) + start_j , (iterj - 1) * ((area_j)/divisionj) + 3*((area_j)/divisionj/4) + start_j
        do i= (iteri - 1) * ((area_i)/divisioni) + ((area_i)/divisioni/4) + start_i , (iteri - 1) * ((area_i)/divisioni) + 3*((area_i)/divisioni/4) + start_i
            if (k+comm_1d_x3%myrank*n3msub .le. k_H+start_k) then
                H_d(i,j,k) = 0
            endif
        enddo
        enddo
        enddo
        !$acc end parallel
        enddo
        enddo
        enddo
    
    end subroutine cuda_IBM_cubic_array

    subroutine cuda_IBM_arbitrary_domain()
        call cuda_IBM_read_whole_domain(dir_IBM, H_d, H, n3cut, 5)
        if(terr.eq..true.)  call cuda_IBM_read_terrain(dir_IBM_terr, H_terr_d, H_terr, n3cut_terr, -1)
    end subroutine cuda_IBM_arbitrary_domain

    subroutine cuda_IBM_processing_whole()
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none
        integer, allocatable, device, dimension(:,:,:) :: H_temp
        integer :: i, j, k
        integer :: Hg, Him, Hjm, Hkm, Hip, Hjp, Hkp, count, iter
    
        allocate(H_temp  (-1:n1psub,-1:n2psub,-1:n3psub))
        do iter = 1,10
            H_temp=H_d

            count = 0
            !$acc parallel loop collapse(3) private(Hg, Him, Hjm, Hkm, Hip, Hjp, Hkp)  reduction(+:count)
            do k=1,n3msub
            do j=1,n2msub
            do i=1,n1msub
                Hg =H_d(i,j,k)

                if(Hg .eq. 1) then
                    Him=H_d(i-1,j,k)
                    Hjm=H_d(i,j-1,k)
                    Hkm=H_d(i,j,k-1)
                    Hip=H_d(i+1,j,k)
                    Hjp=H_d(i,j+1,k)
                    Hkp=H_d(i,j,k+1)
                    if ( (mod(Him,10) == 0 .and. mod(Hip,10) == 0) .or. &
                         (mod(Hjm,10) == 0 .and. mod(Hjp,10) == 0) .or. &
                         (mod(Hkm,10) == 0 .and. mod(Hkp,10) == 0) ) then
                        H_temp(i,j,k) = 0
                        count = count + 1
                    endif
                endif
            enddo
            enddo
            enddo
            !$acc end parallel
        
            H_d=H_temp

            write(*, '(A, I2, A, I10, A)') "[H Preprocessing] Iteration #", iter, " -> ", count, " nodes changed to solid."
            if (count == 0) exit
        enddo
        deallocate(H_temp)
        call cuda_subdomain_ghostcell_update(H_d)
    
    end subroutine cuda_IBM_processing_whole

    subroutine cuda_IBM_processing_surface()
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none
        integer, allocatable, device, dimension(:,:,:) :: H_temp
        integer :: i, j, k, ii, jj, kk
        logical :: is_fluid_neighbor_found
    
        allocate(H_temp(-1:n1psub,-1:n2psub,-1:n3psub))
        H_temp=H_d
    
        !$acc parallel loop collapse(3) private(is_fluid_neighbor_found, ii, jj, kk)
        do k=1, n3msub
        do j=1, n2msub
        do i=1, n1msub
            ! Target only solid (0) nodes
            if (H_d(i,j,k) == 0) then
                is_fluid_neighbor_found = .false.
                ! Check all 26 neighbors (including diagonals)
                do kk = -1, 1
                do jj = -1, 1
                do ii = -1, 1
                    if (ii == 0 .and. jj == 0 .and. kk == 0) cycle ! Skip self
                    
                    ! Check if any neighbor is a fluid (1)
                    ! Use mod(..., 10) == 1 logic to identify a fluid node
                    if (mod(H_d(i+ii, j+jj, k+kk), 10) == 1) then
                        is_fluid_neighbor_found = .true.
                        exit ! If a fluid neighbor is found, no need to check further
                    endif
                enddo
                if (is_fluid_neighbor_found) exit
                enddo
                if (is_fluid_neighbor_found) exit
                enddo
    
                ! If a solid node has a fluid neighbor, it's a boundary (10) node.
                if (is_fluid_neighbor_found) then
                    H_temp(i,j,k) = 10
                endif
            endif
        enddo
        enddo
        enddo
        !$acc end parallel

        H_d=H_temp
        deallocate(H_temp)
    
        call cuda_subdomain_ghostcell_update(H_d)

    end subroutine cuda_IBM_processing_surface
   
    subroutine cuda_IBM_cell_reconstruction(U_d,V_d,W_d,T_d,C_d,H_d)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none
        
        real(rp), device,         dimension( 0:n1sub , 0:n2sub , 0:n3sub        ), intent(inout)  :: U_d, V_d, W_d, T_d
        real(rp), device, target, dimension( 0:n1sub , 0:n2sub , 0:n3sub , 1:NPs), intent(inout)  :: C_d        
        integer , device,         dimension(-1:n1psub,-1:n2psub,-1:n3psub       ), intent(in   )  :: H_d

        real(rp), device, dimension(:,:,:), pointer :: X_ptr

        integer :: l

        if(momentum.eqv..true.) then
            call cuda_IBM_cell_reconstruction_U(U_d)
            call cuda_subdomain_ghostcell_update(U_d)

            call cuda_IBM_cell_reconstruction_V(V_d)
            call cuda_subdomain_ghostcell_update(V_d)

            call cuda_IBM_cell_reconstruction_W(W_d)
            call cuda_subdomain_ghostcell_update(W_d)
        endif

        if(energy.eqv..true.) then
            call cuda_IBM_cell_reconstruction_scalar(T_d, T_building)
            call cuda_subdomain_ghostcell_update(T_d)
        endif

        if(species.eqv..true.)  then
            do l = 1, NPs
                X_ptr(0:n1sub,0:n2sub,0:n3sub) => C_d(0:,0:,0:,l)
                call cuda_IBM_cell_reconstruction_scalar(X_ptr, C_building)
                nullify(X_ptr)
            enddo
            call cuda_subdomain_ghostcell_update(C_d)
        endif
               
    end subroutine cuda_IBM_cell_reconstruction

    subroutine cuda_IBM_solid_0(U_d,V_d,W_d,T_d,H_d,P_d,dP_d)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none
        
        real(rp), device,         dimension( 0:n1sub , 0:n2sub , 0:n3sub        ), intent(inout)  :: U_d, V_d, W_d, T_d, P_d, dP_d
        integer , device,         dimension(-1:n1psub,-1:n2psub,-1:n3psub       ), intent(in   )  :: H_d

        real(rp), allocatable, device, dimension(:,:,:) :: P_temp, dP_temp

        integer :: i, j, k, im, ip, jm, jp, km, kp
        integer :: H, H_x, H_y, H_z, Him, Hip, Hjm, Hjp, Hkm, Hkp

        real(rp) :: p_sum, dp_sum, neighbor_count

        ! allocate(P_temp(0:n1sub, 0:n2sub, 0:n3sub))
        ! allocate(dP_temp(0:n1sub, 0:n2sub, 0:n3sub))
        ! P_temp = P_d
        ! dP_temp = dP_d
    
        ! !$acc parallel loop collapse(3) &
        ! !$acc& private(im, ip, jm, jp, km, kp) &
        ! !$acc& private(H, H_x, H_y, H_z, Him, Hip, Hjm, Hjp, Hkm, Hkp) &
        ! !$acc& private(p_sum,dp_sum,neighbor_count)
        ! do k = 1, n3msub
        ! do j = 1, n2msub
        ! do i = 1, n1msub
        !     kp = k+1; km = k-1
        !     jp = j+1; jm = j-1
        !     ip = i+1; im = i-1

        !     H  = H_d(i ,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp) + &
        !          H_d(ip,j,k)+H_d(ip,jp,k)+H_d(ip,j,kp)+H_d(ip,jp,kp)
        !     H_x = H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)
        !     H_y = H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,j ,kp)+H_d(ip,j ,kp)
        !     H_z = H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,jp,k )+H_d(ip,jp,k )

        !     Him = H_d(i ,j,k) + H_d(i ,jp,k) + H_d(i ,j,kp) + H_d(i ,jp,kp)
        !     Hip = H_d(ip,j,k) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(ip,jp,kp)
        !     Hjm = H_d(i,j ,k) + H_d(ip,j ,k) + H_d(i,j ,kp) + H_d(ip,j ,kp)
        !     Hjp = H_d(i,jp,k) + H_d(ip,jp,k) + H_d(i,jp,kp) + H_d(ip,jp,kp)
        !     Hkm = H_d(i,j,k ) + H_d(ip,j,k ) + H_d(i,jp,k ) + H_d(ip,jp,k )
        !     Hkp = H_d(i,j,kp) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)

        !     if ( .not. is_fluid_center(H) ) then
        !         p_sum = real(0.0,rp)
        !         dp_sum = real(0.0,rp)
        !         neighbor_count = real(0.0,rp)

        !         if(  is_solid_center(H)) P_d(i,j,k) = real(0.0,rp)
                
        !         ! --- 6방향 이웃 셀이 유체인지 확인하고 값 누적 ---
        !         if (is_fluid_center_of(H_d,im,j,k)) then
        !             p_sum = p_sum + P_temp(im,j,k)
        !             dp_sum = dp_sum + dP_temp(im,j,k)
        !             neighbor_count = neighbor_count + real(1.0,rp)
        !         endif
        !         if (is_fluid_center_of(H_d,ip,j,k)) then
        !             p_sum = p_sum + P_temp(ip,j,k)
        !             dp_sum = dp_sum + dP_temp(ip,j,k)
        !             neighbor_count = neighbor_count + real(1.0,rp)
        !         endif
        !         if (is_fluid_center_of(H_d,i,jm,k)) then
        !             p_sum = p_sum + P_temp(i,jm,k)
        !             dp_sum = dp_sum + dP_temp(i,jm,k)
        !             neighbor_count = neighbor_count + real(1.0,rp)
        !         endif
        !         if (is_fluid_center_of(H_d,i,jp,k)) then
        !             p_sum = p_sum + P_temp(i,jp,k)
        !             dp_sum = dp_sum + dP_temp(i,jp,k)
        !             neighbor_count = neighbor_count + real(1.0,rp)
        !         endif
        !         if (is_fluid_center_of(H_d,i,j,km)) then
        !             p_sum = p_sum + P_temp(i,j,km)
        !             dp_sum = dp_sum + dP_temp(i,j,km)
        !             neighbor_count = neighbor_count + real(1.0,rp)
        !         endif
        !         if (is_fluid_center_of(H_d,i,j,kp)) then
        !             p_sum = p_sum + P_temp(i,j,kp)
        !             dp_sum = dp_sum + dP_temp(i,j,kp)
        !             neighbor_count = neighbor_count + real(1.0,rp)
        !         endif
                
        !         ! 유체 이웃이 하나라도 있으면, 그 값들의 평균으로 현재 고체/경계 셀 값을 덮어씀
        !         if (neighbor_count > real(0.0,rp)) then
        !           !  P_d(i,j,k)  = p_sum  / neighbor_count
        !           !  dP_d(i,j,k) = dp_sum / neighbor_count
        !         endif
        !     endif
        !     !if(  is_solid_face(H_x) ) U_d(i,j,k) = real(0.0,rp)
        !     !if(  is_solid_face(H_y) ) V_d(i,j,k) = real(0.0,rp)
        !     !if(  is_solid_face(H_z) ) W_d(i,j,k) = real(0.0,rp)
        ! enddo
        ! enddo
        ! enddo
        ! !$acc end parallel

        !deallocate(P_temp, dP_temp)

        call cuda_subdomain_ghostcell_update(U_d)
        call cuda_subdomain_ghostcell_update(V_d)
        call cuda_subdomain_ghostcell_update(W_d)
        call cuda_subdomain_ghostcell_update(T_d)
               
    end subroutine cuda_IBM_solid_0

    subroutine cuda_IBM_cell_reconstruction_U(U_d)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        real(rp), device, dimension(0:, 0:, 0:), intent(inout)  :: U_d
        integer :: i, j, k, im, ip, jm, jp, km, kp
        integer :: H_x, Hg, Hjp, Hkp, Hjkp
        real(rp), device, pointer, dimension(:,:,:) :: U_temp

        U_temp(0:n1sub, 0:n2sub, 0:n3sub) => IBM_buff
        U_temp = U_d
    
        !$acc parallel loop collapse(3) &
        !$acc& private(im, ip, jm, jp, km, kp) &
        !$acc& private(H_x, Hg, Hjp, Hkp, Hjkp)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k+1; km = k-1
            jp = j+1; jm = j-1
            ip = i+1; im = i-1
            Hg  = H_d(i ,j ,k )
            Hjp = H_d(i ,jp,k )
            Hkp = H_d(i ,j ,kp)
            Hjkp= H_d(i ,jp,kp)
            H_x   = Hg+Hjp+Hkp+Hjkp

            !if( .not. is_fluid_face(H_x) ) U_d(i,j,k) = real(0.0,rp)
            if( is_solid_face(H_x) ) U_d(i,j,k) = real(0.0,rp)
    
            !For U reconstruction
            if( mod(H_x, 10) .eq. 2  ) then
                if( (Hg .eq.10) .and. (Hkp .eq.10) ) then
                    U_d(i,j,k) = U_temp(i,jp,k) * real(0.5, rp) * dx2_d(j) / ( dx2_d(j) + ( real(0.5, rp)* dx2_d(jp) ))
                endif
                if( (Hjp.eq.10) .and. (Hjkp.eq.10) ) then
                    U_d(i,j,k) = U_temp(i,jm,k) * real(0.5, rp) * dx2_d(j) / ( dx2_d(j) + ( real(0.5, rp)* dx2_d(jm) ))
                endif
                if( (Hg .eq.10) .and. (Hjp .eq.10) ) then
                    U_d(i,j,k) = U_temp(i,j,kp) * real(0.5, rp) * dx3_d(k) / ( dx3_d(k) + ( real(0.5, rp)* dx3_d(kp) ))  
                endif
                if( (Hkp.eq.10) .and. (Hjkp.eq.10) ) then
                    U_d(i,j,k) = U_temp(i,j,km) * real(0.5, rp) * dx3_d(k) / ( dx3_d(k) + ( real(0.5, rp)* dx3_d(km) ))
                endif
            endif

            if( mod(H_x, 10) .eq. 3  ) then
                if( Hg .eq.10 ) then
                    U_d(i,j,k) = U_temp(i,jp,kp) * sqrt(              (real(0.5, rp) * dx2_d(j)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx2_d(j) +( real(0.5, rp) * dx2_d(jp)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(kp) ))**real(2.0,rp) )
                endif
                if( Hjp.eq.10 ) then
                    U_d(i,j,k) = U_temp(i,jm,kp) * sqrt(              (real(0.5, rp) * dx2_d(j)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                / sqrt( ( dx2_d(j) +( real(0.5, rp) * dx2_d(jm)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(kp) ))**real(2.0,rp) )
                endif
                if( Hkp.eq.10 ) then
                    U_d(i,j,k) = U_temp(i,jp,km) * sqrt(              (real(0.5, rp) * dx2_d(j)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                / sqrt( ( dx2_d(j) +( real(0.5, rp) * dx2_d(jp)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(km) ))**real(2.0,rp) )
                endif
                if( Hjkp.eq.10 ) then
                    U_d(i,j,k) = U_temp(i,jm,km) * sqrt(              (real(0.5, rp) * dx2_d(j)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                / sqrt( ( dx2_d(j) +( real(0.5, rp) * dx2_d(jm)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(km) ))**real(2.0,rp) )
                endif
            endif
            
        enddo
        enddo
        enddo
        !$acc end parallel

        nullify(U_temp)
    
    end subroutine cuda_IBM_cell_reconstruction_U
    
    subroutine cuda_IBM_cell_reconstruction_V(V_d)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        real(rp), device, dimension(0:, 0:, 0:), intent(inout)  :: V_d
        integer :: i, j, k, im, ip, jm, jp, km, kp
        integer :: H_y, Hg, Hkp, Hip, Hikp
        real(rp), device, pointer, dimension(:,:,:) :: V_temp

        V_temp(0:n1sub, 0:n2sub, 0:n3sub) => IBM_buff
        V_temp = V_d
    
        !$acc parallel loop collapse(3) &
        !$acc& private(im, ip, jm, jp, km, kp) &
        !$acc& private(H_y, Hg, Hkp, Hip, Hikp)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k+1; km = k-1
            jp = j+1; jm = j-1
            ip = i+1; im = i-1
            Hg  = H_d(i ,j ,k )
            Hkp = H_d(i ,j ,kp)
            Hip = H_d(ip,j ,k )
            Hikp= H_d(ip,j ,kp)
            H_y   = Hg+Hip+Hkp+Hikp

           ! if( .not. is_fluid_face(H_y) ) V_d(i,j,k) = real(0.0,rp)
            if( is_solid_face(H_y) ) V_d(i,j,k) = real(0.0,rp)
    
            !For V reconstruction
            if( mod(H_y, 10) .eq. 2 ) then
                if( (Hg .eq.10) .and. (Hip .eq.10) ) then
                    V_d(i,j,k) = V_temp(i,j,kp) * real(0.5, rp) * dx3_d(k) / ( dx3_d(k) + ( real(0.5, rp)* dx3_d(kp) ))
                endif
                if( (Hkp.eq.10) .and. (Hikp.eq.10) ) then
                    V_d(i,j,k) = V_temp(i,j,km) * real(0.5, rp) * dx3_d(k) / ( dx3_d(k) + ( real(0.5, rp)* dx3_d(km) ))
                endif
                if( (Hg .eq.10) .and. (Hkp .eq.10) ) then
                    V_d(i,j,k) = V_temp(ip,j,k) * real(0.5, rp) * dx1_d(i) / ( dx1_d(i) + ( real(0.5, rp)* dx1_d(ip) ))
                endif
                if( (Hip.eq.10) .and. (Hikp.eq.10) ) then
                    V_d(i,j,k) = V_temp(im,j,k) * real(0.5, rp) * dx1_d(i) / ( dx1_d(i) + ( real(0.5, rp)* dx1_d(im) ))
                endif
            endif

            if( mod(H_y, 10) .eq. 3  ) then
                if( Hg .eq.10 ) then
                    V_d(i,j,k) = V_temp(ip,j,kp) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(ip)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(kp) ))**real(2.0,rp) )
                endif
                if( Hip.eq.10 ) then
                    V_d(i,j,k) = V_temp(im,j,kp) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(im)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(kp) ))**real(2.0,rp) )
                endif
                if( Hkp.eq.10 ) then
                    V_d(i,j,k) = V_temp(ip,j,km) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(ip)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(km) ))**real(2.0,rp) )
                endif
                if( Hikp.eq.10 ) then
                    V_d(i,j,k) = V_temp(im,j,km) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx3_d(k)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(im)))**real(2.0,rp) + ( dx3_d(k) +( real(0.5, rp) * dx3_d(km) ))**real(2.0,rp) )
                endif
            endif

        enddo
        enddo
        enddo
        !$acc end parallel

        nullify(V_temp)
    
    end subroutine cuda_IBM_cell_reconstruction_V
    
    subroutine cuda_IBM_cell_reconstruction_W(W_d)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        real(rp), device, dimension(0:, 0:, 0:), intent(inout)  :: W_d
        integer :: i, j, k, im, ip, jm, jp, km, kp
        integer :: H_z, Hg, Hip, Hjp, Hijp
        real(rp), device, pointer, dimension(:,:,:) :: W_temp

        W_temp(0:n1sub, 0:n2sub, 0:n3sub) => IBM_buff
        W_temp = W_d
    
        !$acc parallel loop collapse(3) &
        !$acc& private(im, ip, jm, jp, km, kp) &
        !$acc& private(H_z, Hg, Hip, Hjp, Hijp)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k+1; km = k-1
            jp = j+1; jm = j-1
            ip = i+1; im = i-1
            Hg  = H_d(i ,j ,k )
            Hip = H_d(ip,j ,k )
            Hjp = H_d(i ,jp,k )
            Hijp= H_d(ip,jp,k )
            H_z   = Hg+Hip+Hjp+Hijp

           ! if( .not. is_fluid_face(H_z) ) W_d(i,j,k) = real(0.0,rp)
            if( is_solid_face(H_z) ) W_d(i,j,k) = real(0.0,rp)
    
            ! For W reconstruction
            if( mod(H_z, 10) .eq. 2 ) then
                if( (Hg .eq.10) .and. (Hjp .eq.10) ) then
                    W_d(i,j,k) = W_temp(ip,j,k) * real(0.5, rp) * dx1_d(i) / ( dx1_d(i) + ( real(0.5, rp)* dx1_d(ip) ))
                endif
                if( (Hip.eq.10) .and. (Hijp.eq.10) ) then
                    W_d(i,j,k) = W_temp(im,j,k) * real(0.5, rp) * dx1_d(i) / ( dx1_d(i) + ( real(0.5, rp)* dx1_d(im) ))
                endif
                if( (Hg .eq.10) .and. (Hip .eq.10) ) then
                    W_d(i,j,k) = W_temp(i,jp,k) * real(0.5, rp) * dx2_d(j) / ( dx2_d(j) + ( real(0.5, rp)* dx2_d(jp) ))
                endif
                if( (Hjp.eq.10) .and. (Hijp.eq.10) ) then
                    W_d(i,j,k) = W_temp(i,jm,k) * real(0.5, rp) * dx2_d(j) / ( dx2_d(j) + ( real(0.5, rp)* dx2_d(jm) ))
                endif
            endif

            if( mod(H_z, 10) .eq. 3  ) then
                if( Hg .eq.10 ) then
                    W_d(i,j,k) = W_temp(ip,jp,k) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx2_d(j)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(ip)))**real(2.0,rp) + ( dx2_d(j) +( real(0.5, rp) * dx2_d(jp) ))**real(2.0,rp) )
                endif
                if( Hip.eq.10 ) then
                    W_d(i,j,k) = W_temp(im,jp,k) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx2_d(j)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(im)))**real(2.0,rp) + ( dx2_d(j) +( real(0.5, rp) * dx2_d(jp) ))**real(2.0,rp) )
                endif
                if( Hjp.eq.10 ) then
                    W_d(i,j,k) = W_temp(ip,jm,k) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx2_d(j)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(ip)))**real(2.0,rp) + ( dx2_d(j) +( real(0.5, rp) * dx2_d(jm) ))**real(2.0,rp) )
                endif
                if( Hijp.eq.10 ) then
                    W_d(i,j,k) = W_temp(im,jm,k) * sqrt(              (real(0.5, rp) * dx1_d(i)  )**real(2.0,rp) +              (real(0.5, rp) * dx2_d(j)   )**real(2.0,rp) ) &
                                                 / sqrt( ( dx1_d(i) +( real(0.5, rp) * dx1_d(im)))**real(2.0,rp) + ( dx2_d(j) +( real(0.5, rp) * dx2_d(jm) ))**real(2.0,rp) )
                endif
            endif

        enddo
        enddo
        enddo
        !$acc end parallel

        nullify(W_temp)

    end subroutine cuda_IBM_cell_reconstruction_W

    subroutine cuda_IBM_cell_reconstruction_scalar(Scalar_d, Scalar_building)
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        real(rp), device, dimension( 0:n1sub, 0:n2sub, 0:n3sub ), intent(inout) :: Scalar_d
        real(rp), value, intent(in) :: Scalar_building
    
        real(rp), allocatable, device, dimension(:,:,:) :: Scalar_temp
        integer :: i, j, k, im, ip, jm, jp, km, kp
        integer :: H, Him, Hip, Hjm, Hjp, Hkm, Hkp
        real(rp) :: interp_sum, interp_count
    
        allocate(Scalar_temp(0:n1sub, 0:n2sub, 0:n3sub))
        Scalar_temp = Scalar_d

        !$acc parallel loop collapse(3) &
        !$acc& private(i, j, k, im, ip, jm, jp, km, kp, H, Him, Hip, Hjm, Hjp, Hkm, Hkp, interp_sum, interp_count)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k+1; km = k-1
            jp = j+1; jm = j-1
            ip = i+1; im = i-1
            
            Him = H_d(i ,j,k) + H_d(i ,jp,k) + H_d(i ,j,kp) + H_d(i ,jp,kp)
            Hip = H_d(ip,j,k) + H_d(ip,jp,k) + H_d(ip,j,kp) + H_d(ip,jp,kp)
            Hjm = H_d(i,j ,k) + H_d(ip,j ,k) + H_d(i,j ,kp) + H_d(ip,j ,kp)
            Hjp = H_d(i,jp,k) + H_d(ip,jp,k) + H_d(i,jp,kp) + H_d(ip,jp,kp)
            Hkm = H_d(i,j,k ) + H_d(ip,j,k ) + H_d(i,jp,k ) + H_d(ip,jp,k )
            Hkp = H_d(i,j,kp) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)
            H   = Him + Hip
    
            if ( is_band_center(H) ) then
                
                interp_sum = real(0.0,rp)
                interp_count = real(0.0,rp)

                if( Hip .eq. 40 ) then ! IP(i+1/2) 면이 벽이면, IM(i-1) 셀에서 값을 가져옴
                    interp_sum = interp_sum + ( ( Scalar_temp(im,j,k) * real(0.5,rp) * dx1_d(i) ) + ( Scalar_building * dmx1_d(i ) ) ) / ( real(0.5,rp) * dx1_d(i) + dmx1_d(i ) )
                    interp_count = interp_count + real(1.0,rp)
                endif
                if( Him .eq. 40 ) then ! IM(i-1/2) 면이 벽이면, IP(i+1) 셀에서 값을 가져옴
                    interp_sum = interp_sum + ( ( Scalar_temp(ip,j,k) * real(0.5,rp) * dx1_d(i) ) + ( Scalar_building * dmx1_d(ip) ) ) / ( real(0.5,rp) * dx1_d(i) + dmx1_d(ip) )
                    interp_count = interp_count + real(1.0,rp)
                endif
                if( Hjp .eq. 40 ) then ! JP(j+1/2) 면이 벽이면, JM(j-1) 셀에서 값을 가져옴
                    interp_sum = interp_sum + ( ( Scalar_temp(i,jm,k) * real(0.5,rp) * dx2_d(j) ) + ( Scalar_building * dmx2_d(j ) ) ) / ( real(0.5,rp) * dx2_d(j) + dmx2_d(j ) )
                    interp_count = interp_count + real(1.0,rp)
                endif
                if( Hjm .eq. 40 ) then ! JM(j-1/2) 면이 벽이면, JP(j+1) 셀에서 값을 가져옴
                    interp_sum = interp_sum + ( ( Scalar_temp(i,jp,k) * real(0.5,rp) * dx2_d(j) ) + ( Scalar_building * dmx2_d(jp) ) ) / ( real(0.5,rp) * dx2_d(j) + dmx2_d(jp) )
                    interp_count = interp_count + real(1.0,rp)
                endif
                if( Hkp .eq. 40 ) then ! KP(k+1/2) 면이 벽이면, KM(k-1) 셀에서 값을 가져옴
                    interp_sum = interp_sum + ( ( Scalar_temp(i,j,km) * real(0.5,rp) * dx3_d(k) ) + ( Scalar_building * dmx3_d(k ) ) ) / ( real(0.5,rp) * dx3_d(k) + dmx3_d(k ) )
                    interp_count = interp_count + real(1.0,rp)
                endif
                if( Hkm .eq. 40 ) then ! KM(k-1/2) 면이 벽이면, KP(k+1) 셀에서 값을 가져옴
                    interp_sum = interp_sum + ( ( Scalar_temp(i,j,kp) * real(0.5,rp) * dx3_d(k) ) + ( Scalar_building * dmx3_d(kp) ) ) / ( real(0.5,rp) * dx3_d(k) + dmx3_d(kp) )
                    interp_count = interp_count + real(1.0,rp)
                endif
    
            endif
            if ( is_solid_center(H) ) Scalar_d(i,j,k) = Scalar_building
        enddo
        enddo
        enddo
        !$acc end parallel
    
        deallocate(Scalar_temp)

        !write(*,'(A,I10)') "Number of reconstructed band cells : ", count
    
    end subroutine cuda_IBM_cell_reconstruction_scalar

    subroutine cuda_IBM_cell_output(myrank, H)
        use mpi_subdomain, only : x1, x2, x3
        implicit none
        integer :: myrank
        integer, dimension(-1:,-1:,-1:) :: H
        character(len=512) :: filename_instantfield3D
    
        integer :: i, j, k
        character(len=5) :: myrank_str
    
        filename_instantfield3D = 'IB_cell'
        write(myrank_str, '(I0)') myrank
    
        open(unit=myrank, file=trim(dir_instantfield)//trim(filename_instantfield3D)//'_'//trim(myrank_str)//'.plt', position='append')
        write(myrank,*) 'VARIABLES="X","Y","Z","H"'
        write(myrank,*) 'ZONE   i=',n1msub,', j=',n2msub,', k=',n3msub
    
        do k=1,n3msub
        do j=1,n2msub
        do i=1,n1msub
            write(myrank,'(3E12.4,1x,I2)') x1(i), x2(j), x3(k), H(i,j,k)
        enddo
        enddo
        enddo
    
        close(myrank)
    end subroutine cuda_IBM_cell_output

    subroutine cuda_IBM_read_whole_domain(dir_IBM_file, H_device, H_host, n3cut, barrier)
        use mpi_topology, only : myrank
        implicit none
        character(len=*),                 intent(in) :: dir_IBM_file
        integer, device,      dimension(-1:,-1:,-1:) :: H_device
        integer,              dimension(-1:,-1:,-1:) :: H_host
        integer, allocatable, dimension(  :,  :,  :) :: H_global
        integer,                          intent(in) :: n3cut, barrier
        character(len=512) :: filename_buffer
        integer            :: i, j, k, ierr
  
        filename_buffer='./temp/temp.plt'
        if (myrank == 0) then
            call system('mkdir -p ./temp')
            allocate(H_global(-1:n1p, -1:n2p, -1:n3p))
            call read_whole_domain_with_n3cut(dir_IBM_file, H_global, n3cut)
            call apply_global_blanking(H_global, barrier)
            call write_global_temp(filename_buffer, H_global)
            !$acc parallel loop collapse(3)
                do k = -1, n3p
                do j = -1, n2p
                do i = -1, n1p
                    H_g(i,j,k) = H_global(i,j,k)
                end do
                end do
                end do
            !$acc end parallel
            deallocate(H_global)
        endif
        call MPI_Barrier(MPI_COMM_WORLD, ierr)

        call read_subdomain_data(filename_buffer, H_host)
  
        !$acc parallel loop collapse(3)
        do k = -1, n3psub
        do j = -1, n2psub
        do i = -1, n1psub
            H_device(i,j,k) = H_host(i,j,k)
        end do
        end do
        end do
        !$acc end parallel

        if (myrank == 0) call system('rm -rf ./temp')

    end subroutine cuda_IBM_read_whole_domain

    subroutine cuda_IBM_read_terrain(dir_IBM_file, H_device, H_host, n3cut, barrier)
        use mpi_topology, only : myrank
        implicit none
        character(len=*),                 intent(in) :: dir_IBM_file
        integer, device,      dimension(-1:,-1:,-1:) :: H_device
        integer,              dimension(-1:,-1:,-1:) :: H_host
        integer, allocatable, dimension(  :,  :,  :) :: H_global
        integer,                          intent(in) :: n3cut, barrier
        character(len=512) :: filename_buffer
        integer            :: i, j, k, ierr
  
        filename_buffer='./temp/temp.plt'
        if (myrank == 0) then
            call system('mkdir -p ./temp')
            allocate(H_global(-1:n1p, -1:n2p, -1:n3p))
            call read_whole_domain_with_n3cut(dir_IBM_file, H_global, n3cut)
            call apply_global_blanking(H_global, barrier)
            call write_global_temp(filename_buffer, H_global)

            !$acc parallel loop collapse(3)
                do k = -1, n3p
                do j = -1, n2p
                do i = -1, n1p
                    H_terr_g(i,j,k) = H_global(i,j,k)
                end do
                end do
                end do
            !$acc end parallel
            deallocate(H_global)
        endif
        call MPI_Barrier(MPI_COMM_WORLD, ierr)

        call read_subdomain_data(filename_buffer, H_host)
  
        !$acc parallel loop collapse(3)
        do k = -1, n3psub
        do j = -1, n2psub
        do i = -1, n1psub
            H_device(i,j,k) = H_host(i,j,k)
        end do
        end do
        end do
        !$acc end parallel

        if (myrank == 0) call system('rm -rf ./temp')

    end subroutine cuda_IBM_read_terrain

    subroutine read_subdomain_data(filename, H_host)
        use mpi_topology,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank, nprocs
        implicit none
        integer, dimension(-1:,-1:,-1:) :: H_host
        character(len=*), intent(in) :: filename
        integer :: i_g, j_g, k_g, i_start_g, i_end_g, j_start_g, j_end_g, k_start_g, k_end_g, rank, ierr, iounit
        
        character(len=100) :: temp_char
        real :: dummy
    
        ! Calculate the global indices range that this process needs to read
        i_start_g = n1msub * (comm_1d_x1%myrank) + 1
        i_end_g   = n1msub * (comm_1d_x1%myrank) + n1sub
        j_start_g = n2msub * (comm_1d_x2%myrank) + 1
        j_end_g   = n2msub * (comm_1d_x2%myrank) + n2sub
        k_start_g = n3msub * (comm_1d_x3%myrank) + 1
        k_end_g   = n3msub * (comm_1d_x3%myrank) + n3sub

        do rank = 0, nprocs - 1
            if (myrank == rank) then
                open(newunit=iounit, file=trim(filename), status='old', iostat=ierr)
                if (ierr /= 0) then
                    print *, 'Error opening file:', trim(filename)
                    call MPI_Abort(MPI_COMM_WORLD, ierr, ierr)
                endif
                ! Read only the necessary data
                do k_g= 1, n3
                do j_g= 1, n2
                do i_g= 1, n1
                    if (i_g >= i_start_g .and. i_g <= i_end_g .and. &
                        j_g >= j_start_g .and. j_g <= j_end_g .and. &
                        k_g >= k_start_g .and. k_g <= k_end_g) then
                        read(iounit,*) H_host(i_g-i_start_g+1,j_g-j_start_g+1,k_g-k_start_g+1)
                    else
                        read(iounit,*) dummy
                    end if
                enddo
                enddo
                enddo
                close(iounit)
            endif
            call MPI_Barrier(MPI_COMM_WORLD, ierr)
        enddo
        call MPI_Barrier(MPI_COMM_WORLD, ierr)

    end subroutine read_subdomain_data

    subroutine read_whole_domain_with_n3cut(dir_IBM_file, H_global, n3cut)
        implicit none
        character(len=*), intent(in) :: dir_IBM_file
        integer, intent(out), dimension(-1:,-1:,-1:) :: H_global
        integer, intent(in )                         :: n3cut
                
        integer :: io_unit, iostat_flag
        integer :: i, j, k
        real(rp) :: x, y, z
        integer :: val_read
        character(len=256) :: dummy_header

        ! Open the file for reading
        open(newunit=io_unit, file=trim(dir_IBM_file), status='old', action='read', iostat=iostat_flag)
        if (iostat_flag /= 0) then
            print *, 'Error opening file:', trim(dir_IBM_file)
            call MPI_Abort(MPI_COMM_WORLD, iostat_flag, iostat_flag)
        end if

        read(io_unit,*,iostat=iostat_flag) dummy_header
        read(io_unit,*,iostat=iostat_flag) dummy_header

        do k = 1, n3cut
            do j = 1, n2
                do i = 1, n1
                    read(io_unit,*,iostat=iostat_flag) x, y, z, val_read
                    if (iostat_flag /= 0) then
                    print *, 'File read error at (', i, j, k, ')'
                    call MPI_Abort(MPI_COMM_WORLD, iostat_flag, iostat_flag)
                    end if
                    H_global(i,j,k) = val_read
                end do
            end do
        end do
        do k = n3cut+1, n3
            do j = 1, n2
                do i = 1, n1
                    H_global(i,j,k) = 1
                end do
            end do
        end do
        close(io_unit)                  
        
    end subroutine read_whole_domain_with_n3cut
  
    subroutine apply_global_blanking(H_global, barrier)
        implicit none
        integer, intent(inout) :: H_global(-1:,-1:,-1:)
        integer, intent(in)    :: barrier
        integer :: i, j, k
  
        do k = -1, n3p
        do i = -1, n1p
           do j = -1, barrier
              H_global(i,j,k) = 1
           end do
           do j = n2-barrier, n2p
              H_global(i,j,k) = 1
           end do
        end do
  
        do j = -1, n2p
           do i = -1, barrier
              H_global(i,j,k) = 1
           end do
           do i = n1-barrier, n1p
              H_global(i,j,k) = 1
           end do
        end do
        end do
  
    end subroutine apply_global_blanking

    subroutine write_global_temp(filename_buffer, H_global)
        implicit none
        integer, intent(inout) :: H_global(-1:,-1:,-1:)
        character(len=512) :: filename_buffer
        integer :: i, j, k
        integer :: io_unit

        ! Open the file for writing
        open(unit=io_unit, file=trim(filename_buffer), status='replace')
        do k = 1, n3
        do j = 1, n2
        do i = 1, n1
            write(io_unit, '(I3)')  H_global(i,j,k)
        enddo
        enddo
        enddo
        close(io_unit)  

    end subroutine write_global_temp

    attributes(device) pure elemental logical function is_solid_center(hsum) result(sol)
        integer,value :: hsum
        sol = (Mod(hsum,10) == 0)
    end function is_solid_center
    !-------- Fluid 판정 -------------------------------------------------
    attributes(device) pure elemental logical function is_fluid_center(hsum) result(fld)
        integer,value :: hsum
        fld = (Mod(hsum,10) .ge. 8)
    end function is_fluid_center
    !-------- Band 판정 --------------------------------------------------
    attributes(device) pure elemental logical function is_band_center(hsum) result(bnd)
        integer,value :: hsum
        bnd = (Mod(hsum,10) .gt. 0 .and. Mod(hsum,10) .le. 4)
    end function is_band_center
    
    attributes(device) pure elemental logical function is_solid_face(hsum) result(sol)
        integer,value :: hsum
        sol = (Mod(hsum,10) == 0)
    end function is_solid_face
    !-------- Fluid 판정 -------------------------------------------------
    attributes(device) pure elemental logical function is_fluid_face(hsum) result(fld)
        integer,value :: hsum
        fld = (Mod(hsum,10) == 4)
    end function is_fluid_face
    !-------- Band 판정 --------------------------------------------------
    attributes(device) pure elemental logical function is_band_face(hsum) result(bnd)
        integer,value :: hsum
        bnd = (Mod(hsum,10) .gt. 0 .and. Mod(hsum,10) .le. 3)
    end function is_band_face

    attributes(device) logical function is_fluid_center_of(H_d, i, j, k) result(is_fld)
        implicit none
        integer,  device, dimension(-1:,-1:,-1:), intent(in) :: H_d
        integer,  value, intent(in) :: i, j, k

        integer :: hsum
        integer :: ip, jp, kp
        logical :: is_fld
        ip = i+1; jp = j+1; kp = k+1

        hsum = H_d(i ,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp) + &
               H_d(ip,j,k)+H_d(ip,jp,k)+H_d(ip,j,kp)+H_d(ip,jp,kp)
        is_fld = is_fluid_center(hsum)
    end function is_fluid_center_of
    
end module core_IBM