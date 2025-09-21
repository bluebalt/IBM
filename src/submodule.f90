module submodule
    
    ! use debug
    ! use cuda_debug
    use global
    #ifdef use_nvtx
    use nvtx ! for profiling
    #endif
    ! mpi
    use mpi
    use mpi_subdomain
    ! cuda
    use cudafor
    use openacc
    use cuda_subdomain
    ! physics
    use core_boundary
    use cuda_PaScaL_TDMA_wrapper
    use core_energy
    use core_species
    use core_momentum
    use core_pressure
    use core_LES
    use core_IBM
    use core_inflow_XSEM
    use core_wall
    ! for postprocessing
    use cuda_post 
    use cuda_post_stat
    use cuda_post_instant
    use cuda_post_surrogate

    contains

    subroutine initial
        implicit none
        integer :: ierr
        
        #ifdef use_nvtx
        call nvtxstartrange("initial")
        #endif

        call mpi_subdomain_env
        call cuda_subdomain_env

        call global_input_parameter(myrank)
        call cuda_inflow_XSEM_BC_control

        call mpi_subdomain_init
        call cuda_subdomain_init

        call cuda_PaScaL_TDMA_wrapper_init
        call cuda_IBM_init
        
        call cuda_inflow_XSEM_init
        call cuda_boundary_init
        call cuda_energy_init
        call cuda_momentum_init
        call cuda_species_init
        call cuda_pressure_init
        call cuda_post_stat_init

        call cuda_momentum_wallfunction_init
        call cuda_post_init

        call cuda_subdomain_ghostcell_update_total(U_d, V_d, W_d, P_d, T_d, C_d)
        call cuda_subdomain_dtoh_total(U_d, V_d, W_d, P_d, T_d, C_d, U, V, W, P, T, C)

        call mpi_barrier(mpi_comm_world, ierr)
        ierr = cudadevicesynchronize()

        cfl = maxcfl
        time = tstart 
        dt = dtstart

        #ifdef use_nvtx
        call nvtxendrange
        #endif

        call print_message("[[[============== all setup finished ==============]]]")
        call global_print_settings(myrank)

    end subroutine initial

    subroutine run_simulation
        implicit none

        double precision :: timer(2)

        do timestep = 1, timestepmax
                timer(1)=mpi_wtime()

                call coefficient
                call LES
                call inflow
                call boundary
                call core_energy
                call core_species
                call core_momentum    
                call IBM
                call core_pressure
                call core_projection

                timer(2)=mpi_wtime()
                call post_divergence
                call post_cfl
                call post_monitor(timer(2)-timer(1))

                call post_stat
                call post_instant
        
                time=time+dt
        enddo
        
    end subroutine run_simulation

    subroutine LES    
        implicit none
        integer :: ierr

        #ifdef use_nvtx
        call nvtxstartrange("LES")
        #endif
                if(trim(les_model).ne.'OFF') call LES_select
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine LES

    subroutine inflow 
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("inflow")
        #endif
                if(trim(Inflow_model).ne.'OFF') call cuda_inflow_XSEM_main
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine inflow

    subroutine coefficient
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("Coefficient")
        #endif
                if(momentum.eqv..true.)  call cuda_momentum_coeffi(T_d)
                if(energy  .eqv..true.)  call cuda_energy_coeffi()
                if(Species .eqv..true.)  call cuda_species_coeffi()
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine coefficient

    subroutine boundary    
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("Boundary")
        #endif

        call core_boundary(U_d, V_d, W_d, T_d, C_d)

        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine boundary

    subroutine core_energy   
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("core_energy")
        #endif
                if(energy.eqv..true.)  call cuda_energy_solver(U_d,V_d,W_d,H_d)
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine core_energy

    subroutine core_species       
        implicit none
        integer :: ierr

        #ifdef use_nvtx
        call nvtxstartrange("core_species")
        #endif
                if(Species .eqv..true.)  call cuda_species_solver(C_d,Dm_d,U_d,V_d,W_d,H_d, XCBC_d, YCBC_d, ZCBC_d)
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine core_species

    subroutine core_momentum    
        implicit none

        if(momentum.eqv..true.) then
                #ifdef use_nvtx
                call nvtxstartrange("Momentum-u")
                #endif
                        call cuda_momentum_solvedU(T_d, H_d, 'U')
                #ifdef use_nvtx
                call nvtxendrange
                call nvtxstartrange("Momentum-v")
                #endif
                        call cuda_momentum_solvedU(T_d, H_d, 'V')
                #ifdef use_nvtx
                call nvtxendrange
                call nvtxstartrange("Momentum-w")
                #endif
                        call cuda_momentum_solvedU(T_d, H_d, 'W')
                #ifdef use_nvtx
                call nvtxendrange
                call nvtxstartrange("Block-ldv")
                #endif       
                        call cuda_momentum_blockldU(T_d, H_d,'dV')
                #ifdef use_nvtx
                call nvtxendrange
                call nvtxstartrange("Block-ldu")
                #endif
                        call cuda_momentum_blockldU(T_d, H_d,'dU')
                #ifdef use_nvtx
                call nvtxendrange
                call nvtxstartrange("pseudoupdateuvw")
                #endif
                        call cuda_momentum_pseudoupdateUVW(H_d)
                #ifdef use_nvtx
                call nvtxendrange
                #endif
        endif
    end subroutine core_momentum

    subroutine IBM    
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("IBM")
        #endif
                if(ib_model        .ne.    0) call cuda_IBM_cell_reconstruction(U_d,V_d,W_d,T_d,C_d,H_d)
                if(trim(wall_model).ne.'OFF') call cuda_momentum_wallfunction_main(U_d,V_d,W_d,T_d,H_d)
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine IBM

    subroutine core_pressure     
        implicit none

        if(momentum.eqv..true.) then
                #ifdef use_nvtx
                call nvtxstartrange("core_pressure")
                #endif
                        call cuda_pressure_rhs(invrho_d, U_d,V_d,W_d, H_d) 
                        call cuda_pressure_main()                     
                #ifdef use_nvtx
                call nvtxendrange
                #endif
        endif
    end subroutine core_pressure

    subroutine core_projection   
        implicit none

        if(momentum.eqv..true.) then
                #ifdef use_nvtx
                call nvtxstartrange("core_projection")
                #endif
                        selectcase(trim(problem))
                        case('Channel-periodic')
                                call cuda_momentum_masscorrection(H_d, dp_d, myrank)
                        end select

                        call cuda_subdomain_ghostcell_update(U_d)
                        call cuda_subdomain_ghostcell_update(V_d)
                        call cuda_subdomain_ghostcell_update(W_d)

                        call cuda_pressure_projection(invrho_d,U_d,V_d,W_d,P_d,H_d)
                #ifdef use_nvtx
                call nvtxstartrange("core_projection-ghostcell")
                #endif
                        call cuda_subdomain_ghostcell_update(U_d)
                        call cuda_subdomain_ghostcell_update(V_d)
                        call cuda_subdomain_ghostcell_update(W_d)
                        call cuda_subdomain_ghostcell_update(P_d)
                        call cuda_subdomain_ghostcell_update(dphat_d)
                #ifdef use_nvtx
                call nvtxendrange
                #endif
        endif
        
    end subroutine core_projection

    subroutine post_divergence     
        implicit none
        integer :: ierr, istat

        #ifdef use_nvtx
        call nvtxstartrange("post_divergence")
        #endif
                call cuda_post_div(U_d,V_d,W_d,H_d)

                if(maxdivU>=real(1.0e-5,rp)) then
                        if(myrank==0) write(*,*) 'Blow up', timestep, maxdivU
                        call cuda_subdomain_dtoh_total(U_d, V_d, W_d, P_d, T_d, C_d, U, V, W, P, T, C)
                        call cuda_post_instant_3d_div_fileout(U,V,W,H,timestep)
                        call cuda_post_instant_3d_fileout(U,V,W,P,T,Q,C,H,timestep)
                        call MPI_Abort(MPI_COMM_WORLD, istat, ierr)
                endif

                if(ib_model  .ne.      0) call cuda_IBM_solid_0(U_d,V_d,W_d,T_d,H_d,P_d,dP_d)
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine post_divergence

    subroutine post_cfl    
        implicit none
        
        #ifdef use_nvtx
        call nvtxstartrange("post_cfl")
        #endif 
                if(CFL_option.eq.1) call cuda_post_cfl(U_d,V_d,W_d)
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine post_cfl

    subroutine post_monitor(wall_clock_time)
        implicit none
        double precision :: wall_clock_time

        #ifdef use_nvtx
        call nvtxstartrange("post_monitor")
        #endif
                call cuda_post_shearstress(U_d,V_d,W_d,T_d)
                call cuda_post_monitor(real(wall_clock_time,rp)) 
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine post_monitor

    subroutine post_stat      
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("post_stat")
        #endif
                if(timestep>=print_start_step) then
                        call cuda_post_stat_main(U_d,V_d,W_d,P_d,T_d, Mu_d, H_d, C_d)
                        if(mod(timestep-print_start_step,print_interval_step)==0) then
                                call cuda_post_stat_fileout()
                                call cuda_post_surrogate_portal()
                        endif 
                endif
        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine post_stat

    subroutine post_instant      
        implicit none

        #ifdef use_nvtx
        call nvtxstartrange("post_instant")
        #endif 
                if(timestep>=print_start_step) then
                if(mod(timestep-print_start_step,print_interval_step)==0) then 
                        call cuda_subdomain_dtoh_total(U_d, V_d, W_d, P_d, T_d, C_d, U, V, W, P, T, C)
                        ! call cuda_post_instant_3d_region_fileout(U,V,W,P,T,lambda2,C,H,timestep)
                        call cuda_post_instant_q(U_d, V_d, W_d)
                        call cuda_post_instant_lambda2(U_d, V_d, W_d)
                        if(instant2d==.true.) then
                                call cuda_post_instant_2d_fileout(U,V,W,P,T,lambda2,H,timestep)
                        endif
                        if(instant3d==.true.) then
                                call cuda_post_instant_3d_fileout(U,V,W,P,T,lambda2,C,H,timestep)
                                call cuda_post_instant_3d_div_fileout(u,v,w,H,timestep)
                               ! call cuda_post_instant_3d_vortex_fileout(Q,timestep)
                                call cuda_post_instant_3d_vortex_fileout(lambda2,timestep)
                        endif
                endif
                endif

                if(trim(les_model).ne.'OFF') then
                if(timestep>=59950) then  
                        call cuda_post_instant_3d_nut_fileout(Mu_d,timestep)
                endif
                endif

        #ifdef use_nvtx
        call nvtxendrange
        #endif
    end subroutine post_instant

    subroutine continue_fileIO(action)
        implicit none
        character(len=*), intent(in) :: action

        selectcase(action)
        case('in')
                #ifdef use_nvtx
                call nvtxstartrange("continue_filein")
                #endif
                if (ContinueFilein==.true.) then                                             
                        call cuda_Post_FileIn_Continue_Post_Reassembly_IO(myrank, tStart, dt, U, V, W, P, T)
                        call cuda_subdomain_htod_total(U, V, W, P, T, C, U_d, V_d, W_d, P_d, T_d, C_d)
                        call cuda_post_cfl(U_d, V_d, W_d)
                end if
                #ifdef use_nvtx
                call nvtxendrange
                #endif
        case('out')
                if(ContinueFileout==.true.) call cuda_Post_FileOut_Continue_Post_Reassembly_IO(myrank,time,dt,u,v,w,p,t)
                #ifdef use_nvtx
                call nvtxendrange
                #endif
        endselect
        
    end subroutine continue_fileIO

    subroutine clear       
        implicit none
        integer :: ierr

        call cuda_post_stat_clear
        call cuda_post_clear

        call cuda_inflow_XSEM_clear
        call cuda_momentum_wallfunction_clear
        call cuda_IBM_clear
        call cuda_pressure_clear
        call cuda_species_clear
        call cuda_momentum_clear    
        call cuda_energy_clear
        call cuda_boundary_clear

        call cuda_PaScaL_TDMA_wrapper_clear
        call cuda_subdomain_clear
        call mpi_topology_clear
        call mpi_subdomain_clear
        
        call print_message("[main] The main simulation complete.")
    end subroutine clear

    subroutine poisson_check
        implicit none
        
        integer :: i,j,k
        real(rp):: xx,yy,zz

        !$cuf kernel do(3) <<< *,* >>>
        do k=1, n3msub
        do j=1, n2msub
        do i=1, n1msub
                xx = 0.5d0*(x1_d(i)+x1_d(i+1))
                yy = 0.5d0*(x2_d(j)+x2_d(j+1))
                zz = 0.5d0*(x3_d(k)+x3_d(k+1))
                PRHS_d(i,j,k) = - cos(xx*PI)*cos(yy*PI)*cos(zz*PI)*3.0*PI*PI
        enddo
        enddo
        enddo
        call cuda_pressure_Poisson_FFT_1D(PRHS_d, dp_d)
        P = dp_d
        call cuda_Post_Fileout_error_3D(P)
    end subroutine poisson_check

end module submodule