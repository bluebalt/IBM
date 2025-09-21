module core_wall
    use global
    use nvtx
    use cudafor
    use mpi_subdomain , only : n1psub, n2psub, n3psub, n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    use ieee_arithmetic

    implicit none

    real(rp), device, allocatable, dimension(:,:,:) :: U_new, V_new, W_new, T_new
    !real(rp), device, target, allocatable, dimension(:) :: wall_buff

    
    contains
  
    subroutine cuda_momentum_wallfunction_init
        implicit none

        if(trim(wall_model).ne.'OFF') call cuda_momentum_wallfunction_memory('allocate')

    end subroutine cuda_momentum_wallfunction_init

    subroutine cuda_momentum_wallfunction_clear
        implicit none

        if(trim(wall_model).ne.'OFF')  call cuda_momentum_wallfunction_memory('clear')
              
    end subroutine cuda_momentum_wallfunction_clear
    
    subroutine cuda_momentum_wallfunction_memory(action)
        use interface    , only : allocate_and_init
        implicit none
        character(len=*), intent(in) :: action

        selectcase(action)
        case('allocate')
            allocate(U_new(0:n1sub, 0:n2sub, 0:n3sub), V_new(0:n1sub, 0:n2sub, 0:n3sub), W_new(0:n1sub, 0:n2sub, 0:n3sub), T_new(0:n1sub, 0:n2sub, 0:n3sub))
            U_new=real(0.0,rp); V_new=real(0.0,rp); W_new=real(0.0,rp); T_new=real(0.0,rp);

            ! Buff memory for reconstruction
            ! allocate(wall_buff(n1psub*n2psub*n3psub))

        case('clear')
            deallocate(U_new, V_new, W_new, T_new)
            !deallocate(wall_buff)
        endselect
    end subroutine cuda_momentum_wallfunction_memory
  
    subroutine cuda_momentum_wallfunction_main(u_d,v_d,w_d,t_d, H_d)
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(inout)  :: U_d, V_d, W_d, T_d
        integer , device, dimension(-1:,-1:,-1:), intent(in   )  :: H_d

        select case(trim(wall_model))
        case('Standard')
            call cuda_momentum_wallfunction_standard(u_d,v_d,w_d,t_d, H_d)
        case('Spalding')
     !       call cuda_momentum_wallfunction_Spalding(u_d,v_d,w_d,t_d, H_d)
        end select

        call cuda_subdomain_ghostcell_update(u_d)
        call cuda_subdomain_ghostcell_update(v_d)
        call cuda_subdomain_ghostcell_update(w_d)
        call cuda_subdomain_ghostcell_update(t_d)

    end subroutine cuda_momentum_wallfunction_main

    subroutine cuda_momentum_wallfunction_standard(u_d,v_d,w_d,t_d, H_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(inout)  :: U_d, V_d, W_d, T_d
        integer , device, dimension(-1:,-1:,-1:), intent(in   )  :: H_d

        integer :: i, im, ip
        integer :: j, jm, jp
        integer :: k, km, kp, istat

        integer :: H, Hup, H_c, H_x, H_y, H_z

        real(rp) :: Uc, Vc, Wc, Tc


        U_new = U_d
        V_new = V_d
        W_new = W_d
        T_new = T_d

        !$acc data copyin(U_d(:,:,:), V_d(:,:,:), W_d(:,:,:), T_d(:,:,:), H_d(:,:,:)) copyout(U_new(:,:,:), V_new(:,:,:), W_new(:,:,:), T_new(:,:,:))
        !$acc parallel loop collapse(3) &
        !$acc& private(im, ip, jm, jp, km, kp) &
        !$acc& private(H, Hup) &
        !$acc& private(Uc, Vc, Wc, Tc) 
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k+1; km = k-1
            jp = j+1; jm = j-1
            ip = i+1; im = i-1

            H   = H_d(i,j,k ) + H_d(ip,j,k ) + H_d(i,jp,k ) + H_d(ip,jp,k )
            Hup = H_d(i,j,kp) + H_d(ip,j,kp) + H_d(i,jp,kp) + H_d(ip,jp,kp)

            if( H .ne. 4 .and. Hup .eq. 4 ) then
                ! Make velocity in cell-centered grid. F: under plate is wall
                if(non_dimensional.eqv..true.) then
                    call standard_wall_cell_center_z(U_d, V_d, W_d, T_d, i, j, k, Uc, Vc, Wc, Tc, .F., kappa, Cmu, E_coeff, Pr, Pr_t, Beta_T, T_building)
                else
                    call standard_wall_cell_center_z(U_d, V_d, W_d, T_d, i, j, k, Uc, Vc, Wc, Tc, .F., kappa, Cmu, E_coeff, Nu/alpha, Pr_t, Beta_T, T_building)
                endif
                
               U_new(i,j,k) = Uc
               V_new(i,j,k) = Vc
               W_new(i,j,k) = Wc
               T_new(i,j,k) = Tc
            endif
        enddo
        enddo
        enddo
        !$acc end parallel
        !$acc end data

        !$acc data copyin(U_new(:,:,:), V_new(:,:,:), W_new(:,:,:), T_new(:,:,:), H_d(:,:,:)) copyout(U_d(:,:,:), V_d(:,:,:), W_d(:,:,:), T_d(:,:,:))
        !$acc parallel loop collapse(3) &
        !$acc& private(im, ip, jm, jp, km, kp) &
        !$acc& private(H_c, H_x, H_y, H_z)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            kp = k+1; km = k-1
            jp = j+1; jm = j-1
            ip = i+1; im = i-1
            
            H_x =H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)
            H_y =H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,j ,kp)+H_d(ip,j ,kp)
            H_z =H_d(i,j,k)+H_d(ip,j ,k)+H_d(i,jp,k )+H_d(ip,jp,k )
            H_c =H_d(i,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp)+H_d(ip,j,k)+H_d(ip,jp,k)+H_d(ip,j,kp)+H_d(ip,jp,kp)

            if(momentum.eq..true.) then
                if( H_x .eq. 22 ) then
                    U_d(i,j,k) =  real(0.5,rp) * ( dx1_d(i)*U_new(im,j,k) + dx1_d(im)*U_new(i,j,k) ) / dmx1_d(i)
                endif
                if( H_y .eq. 22 ) then
                    V_d(i,j,k) =  real(0.5,rp) * ( dx2_d(j)*V_new(i,jm,k) + dx2_d(jm)*V_new(i,j,k) ) / dmx2_d(j)
                endif
            endif

            if(energy.eq..true.) then
                if( H_c .eq. 44 ) then
                    T_d(i,j,k) =  T_new(i,j,k)
                endif
            endif
        enddo
        enddo
        enddo
        !$acc end parallel 
        !$acc end data

    end subroutine cuda_momentum_wallfunction_standard

    subroutine standard_wall_cell_center_z(U_d, V_d, W_d, T_d, i, j, k, Uc, Vc, Wc, Tc, upper, &
        kappa, Cmu, E_coeff, Pr, Pr_t, Beta_T, T_building)
        use cuda_subdomain, only : dx3_d
        implicit none
        !$acc routine seq
    
        real(rp), device, dimension(0:,0:,0:), intent(in)  :: U_d, V_d, W_d, T_d
        integer,                          intent(in)  :: i, j, k
        logical,                          intent(in)  :: upper
        real(rp),                         intent(out) :: Uc, Vc, Wc, Tc
        real(rp),                         intent(in)  :: kappa, Cmu, E_coeff, Pr, Pr_t, Beta_T, T_building
    
        real(rp) :: Uc_k2, Vc_k2, Wc_k2, Tc_k2
        real(rp) :: U1, T1, U2, T2
        real(rp) :: y1, y2
        real(rp) :: u_tau, T_tau
        real(rp) :: y_plus, U_plus
        real(rp), parameter :: rho = real(1.314, rp) ! NOTE: Hardcoded air density
        real(rp)           :: nu
    
        ! === Local Solver/Index Variables ===
        integer  :: iter
        real(rp) :: u_tau_new, residual
        integer  :: ip, jp, kp, kpp, km, kmm
        integer  :: k_fluid_2nd, k_face_3rd
    
        ! NOTE: nu = Cmu is physically questionable.
        nu = Cmu
        ! === Index Initialization ===
        ip = i + 1
        jp = j + 1
        kp = k + 1;  kpp = k + 2
        km = k - 1;  kmm = k - 2

        ! === Determine the 2nd Fluid Cell ===
        if (upper) then
            ! Wall is on top (at k), so the 2nd fluid cell is below (at km)
            k_fluid_2nd = km
            k_face_3rd  = kmm
        else
            ! Wall is at the bottom (at k-1), so the 2nd fluid cell is above (at kp)
            k_fluid_2nd = kp
            k_face_3rd  = kpp
        endif
    
        ! === Calculate Values at the 2nd Fluid Cell Center ===
        Uc_k2 = real(0.5, rp) * (U_d(i, j, k_fluid_2nd) + U_d(ip, j , k_fluid_2nd))
        Vc_k2 = real(0.5, rp) * (V_d(i, j, k_fluid_2nd) + V_d(i , jp, k_fluid_2nd))
        Wc_k2 = real(0.5, rp) * (W_d(i, j, k_fluid_2nd) + W_d(i , j , k_face_3rd))
        Tc_k2 = T_d(i, j, k_fluid_2nd)
    
        U2 = SQRT(Uc_k2**real(2.0, rp) + Vc_k2**real(2.0, rp) + Wc_k2**real(2.0, rp))
        T2 = Tc_k2
        y1 = real(0.5, rp) * dx3_d(k)
        y2 = dx3_d(k) + real(0.5, rp) * dx3_d(k_fluid_2nd)
    
        ! === Iteratively Solve for Friction Velocity (u_tau) ===
        u_tau    = SQRT(real(1.717e-3, rp) / rho)
        residual = real(1.0, rp)
        iter     = 1
        do while (residual.gt.real(1.0e-7, rp) .and. iter .le. 50)
            y_plus = y2 * u_tau / nu
            if (y_plus .le. real(1e-15, rp)) y_plus = real(1e-15, rp)
    
            U_plus    = Log_law_momentum_blending(y_plus, kappa, E_coeff)
            u_tau_new = ABS(U2 / U_plus)
            residual  = ABS(u_tau_new - u_tau) / ABS(u_tau)
            u_tau     = u_tau_new
            iter      = iter + 1
        enddo
    
        ! === Calculate Final Velocity and Temperature at the 1st Cell Center ===
        y_plus = y1 * u_tau / nu
        if (y_plus .le. real(1e-15, rp)) y_plus = real(1e-15, rp)
        U1 = Log_law_momentum_blending(y_plus, kappa, E_coeff) * u_tau
    
        y_plus = y2 * u_tau / nu
        T_tau  = (T2 - T_building) / MAX(Log_law_thermal_blending(y_plus, Pr, Pr_t, kappa, Beta_T), real(1.0e-6, rp))
    
        y_plus = y1 * u_tau / nu
        if (y_plus .le. real(1e-15, rp)) y_plus = real(1e-15, rp)
        T1 = T_tau * Log_law_thermal_blending(y_plus, Pr, Pr_t, kappa, Beta_T) + T_building
        Tc = T1

        if (U2 > real(1.0e-15, rp)) then
            Uc = (Uc_k2 / U2) * U1
            Vc = (Vc_k2 / U2) * U1
            Wc = (Wc_k2 / U2) * U1
        else
            Uc = real(0.0, rp); Vc = real(0.0, rp); Wc = real(0.0, rp)
        endif

    end subroutine standard_wall_cell_center_z
 
    real(rp) function Log_law_momentum_blending(y_plus, kappa, E_coeff) result(U_plus)
        !$acc routine seq
        real(rp), intent(in ) :: y_plus, kappa, E_coeff
        real(rp), intent(out) :: U_plus

        real(rp) :: gamma, Viscous_area, Log_law_area

        gamma = real(0.01,rp)*(y_plus)**real(4.0,rp)/(real(1.0,rp)+real(5.0,rp)*y_plus)
        
        Viscous_area = y_plus
        Log_law_area = real(1.0,rp)/kappa*DLOG(E_coeff*y_plus)

        U_plus = Viscous_area * DEXP(-gamma) + Log_law_area * DEXP(-real(1.0,rp)/gamma)

    end function Log_law_momentum_blending

    real(rp) function Log_law_thermal_blending(y_plus, Pr, Pr_t, kappa, Beta_T) result(T_plus)
        !$acc routine seq
        real(rp), intent(in ) :: y_plus, Pr, Pr_t, kappa, Beta_T
        real(rp), intent(out) :: T_plus

        real(rp) :: gamma, Viscous_area, Log_law_area

        gamma = real(0.01,rp)*(y_plus)**real(4.0,rp)/(real(1.0,rp)+real(5.0,rp)*y_plus)
        
        Viscous_area = Pr*y_plus
        Log_law_area = Pr_t/kappa*DLOG(y_plus)+Beta_T

        T_plus = Viscous_area * DEXP(-gamma) + Log_law_area * DEXP(-real(1.0,rp)/gamma)

    end function Log_law_thermal_blending

  end module
