module global
    use mpi
    implicit none
    
#ifdef SINGLE_PRECISION
    integer, parameter :: rp = kind(0.0), MPI_real_type = MPI_REAL, MPI_complex_type = MPI_COMPLEX
#else
    integer, parameter :: rp = kind(0.0d0), MPI_real_type = MPI_DOUBLE_PRECISION, MPI_complex_type = MPI_DOUBLE_COMPLEX
#endif
    real(rp), parameter :: PI = real(dacos(-1.0d0),rp), Gravity = real(9.80665d0, rp)

    ! 1 - Domain Settings:
    ! 1-1. Size and Volume
    real(rp) :: x1_start, x2_start, x3_start
    real(rp) :: x1_end  , x2_end  , x3_end
    real(rp) :: L1, L2, L3
    real(rp) :: Volume

    ! 1-2. Mesh
    integer  ::  n1,  n2,  n3
    integer  :: n1m, n2m, n3m
    integer  :: n1p, n2p, n3p
    real(rp) :: resolution_x, resolution_y, resolution_z
    
    ! 2. Mesh Settings:
    ! 2-1. Grid Style
    logical  :: pbc1, pbc2, pbc3
    character(len=128) :: grid1, grid2, grid3
    real(rp) :: gamma1, gamma2, gamma3
    real(rp) :: H_base
    integer  :: n3cut
    
    ! 3. Parallel Settings:
    ! 3-1. MPI Procs
    integer  :: np1, np2, np3
    ! 3-2. CUDA Thread
    integer  :: thread_in_x, thread_in_y, thread_in_z
    ! 3-3. CUDA Pascal TDMA Thread
    integer  :: thread_in_x_pascal, thread_in_y_pascal, thread_in_fft_pascal
    
    ! 4 - Physical Settings:
    ! Physical Parameters and Equations
    character(len=128) :: problem
    integer :: problem_num
    logical  :: momentum, energy, buoyancy, species
    real(rp) :: Nu, Alpha, Beta, Ground_T, Diffusivity, q_species
    integer  :: Nps

    ! Non-dimensional form
    logical  :: non_dimensional
    real(rp) :: Re, Pr, Ri, Sc

    ! Additional Parameters for Channel Flow
    real(rp) :: presgrad1, wss, tss
    ! Calculated parameters
    real(rp) :: Cmu, Cmt, Ct, Cmp, Cc
    real(rp) :: DeltaT
    ! Boundary
    real(rp) :: Uup, Vup, Wup, Tup, Cup, T_building, C_building
    real(rp) :: Ubt, Vbt, Wbt, Tbt, Cbt

    ! 4 - Physical Settings:
    ! Time Setting
    integer  :: timestep, timestepmax
    real(rp) :: time, dt, dtStart, tStart, dtMax
    integer  :: CFL_option
    real(rp) :: CFL, maxCFL

    ! 5. Modeling Settings:
    ! 5-1. Turbulence and LES
    real(rp) :: vper
    character(len=128) :: les_model
    real(rp) :: Cs, Pr_t, Sc_t
    ! 5-2. IBM and Poisson Equation
    integer  :: ib_model
    character(len=128) :: geometry_name
    logical  :: ib_cell_check_plt
    logical  :: terr
    integer  :: n3cut_terr
    character(len=128)  :: Poisson_model
    ! 5-3. Inflow and Wall Function
    character(len=128)  :: Inflow_model
    real(rp) :: sigma, eps, angle_COST, Uh_mean, T_0
    character(len=128)  :: wall_model
    real(rp) :: kappa, E_coeff, Spalding_B, Beta_T

    ! 6. Statistical Settings:
    logical  :: instant2d, instant3d
    integer  :: division, stride_3D, monitor_stride

    ! 7. Post Options:
    logical  :: ContinueFilein, ContinueFileout
    integer  :: print_start_step, print_interval_step

    logical  :: stat_1d, stat_2d, stat_3d, surrogate
    
    ! 8. Directories:
    character(len=512) :: dir_cont_filein, dir_cont_fileout, dir_instantfield, dir_statistics, dir_surrogate, dir_Inflow, dir_IBM, dir_IBM_terr

    !integer  :: print_j_index_wall,print_j_index_bulk,print_k_index

    contains
    
    subroutine global_input_parameter(myrank)
        implicit none
        real(rp) :: tttmp(1:3)
        integer :: i, myrank, ierr

        ! Namelist variables for file input
        ! 1 - Domain Settings:
        ! 1-1. Size and Volume
        namelist /domain_size/ L1, L2, L3
        ! 1-2. Mesh
        namelist /mesh/ n1m, n2m, n3m
        
        ! 2 - Mesh Settings:
        ! 2-1. Grid Style
        namelist /grid_style/ pbc1, pbc2, pbc3,             &
                              grid1, grid2, grid3,          &
                              gamma1, gamma2, gamma3,       &
                              H_base, n3cut
        
        ! 3 - Parallel Settings:
        ! 3-1. MPI Procs
        namelist /MPI_procs/ np1, np2, np3
        ! 3-2. CUDA Thread
        namelist /cuda_thread/ thread_in_x, thread_in_y, thread_in_z
        ! 3-3. CUDA Pascal TDMA Thread
        namelist /cuda_pascal_tdma_thread/ thread_in_x_pascal, thread_in_y_pascal, thread_in_fft_pascal

        ! 4 - Physical Settings:
        ! 4-1. Problem Type and Equations
        namelist /flow_style/ problem
        namelist /momentum_eq/ momentum, Nu
        namelist /energy_eq/ energy, Alpha, Buoyancy, Beta, Ground_T
        namelist /species_eq/ Species, Nps, Diffusivity, q_species
        namelist /non_dimensional_form/ non_dimensional, Re, Pr, Ri, Sc
        ! 4-2. Time Setting
        namelist /time_setting/ timestepmax, tStart, dtStart, CFL_option, maxCFL 

        ! 5 - Modeling Settings:
        ! 5-1. Turbulence and LES
        namelist /turbulence/ vper
        namelist /les/ les_model, Cs, Pr_t, Sc_t
        ! 5-2. IBM and Poisson Equation
        namelist /IBM/ ib_model, geometry_name, ib_cell_check_plt, dir_IBM, terr, n3cut_terr, dir_IBM_terr
        namelist /Poisson/ Poisson_model
        ! 5-3. Inflow and Wall Function
        namelist /Inflow/ Inflow_model, sigma, eps, angle_COST, Uh_mean, T_0, dir_Inflow
        namelist /wall_function/ wall_model, kappa, E_coeff, Spalding_B, Beta_T

        ! 7 - Post Options:
        namelist /post_option/ print_start_step, print_interval_step

        ! 7- Instantaneous Settings:
        namelist /instantaneous/ instant2d, instant3d, division, stride_3D, monitor_stride

        ! 6 - Statistical Settings:
        namelist /statistics/ stat_1d, stat_2d, stat_3d, surrogate

        namelist /fileout/ ContinueFilein, ContinueFileout

        ! 8 - Directories:
        namelist /directories/ dir_cont_filein, dir_cont_fileout, dir_instantfield, dir_statistics, dir_surrogate 

        !Using file input
        open(unit = 1, file = "./PARA_INPUT.dat")
            ! 1 - Domain Settings:
            read(1, domain_size)  ! Size and Volume
            read(1, mesh)         ! Mesh
        
            ! 2 - Mesh Settings:
            read(1, grid_style)   ! Grid Style
        
            ! 3 - Parallel Settings:
            read(1, MPI_procs)                ! MPI Procs
            read(1, cuda_thread)              ! CUDA Thread
            read(1, cuda_pascal_tdma_thread)  ! CUDA Pascal TDMA Thread
        
            ! 4 - Physical Settings:
            read(1, flow_style)           ! Problem Type and Equations
            read(1, momentum_eq)          ! Momentum Equation
            read(1, energy_eq)            ! Energy Equation
            read(1, species_eq)           ! Species Equation
            read(1, non_dimensional_form) ! non-dimensioal form
            read(1, time_setting)         ! Time Setting
        
            ! 5 - Modeling Settings:
            read(1, turbulence)   ! Turbulence and LES
            read(1, les)          ! Large-eddy simulation
            read(1, IBM)           ! IBM
            read(1, Poisson)      ! Poisson Equation
            read(1, Inflow)         ! XSEM
            read(1, wall_function)! Wall Function
        
            ! 7 - Post Options:
            read(1, post_option)
   
            ! 6 - Statistical Settings:
            read(1, instantaneous)
            read(1, statistics)
            read(1, fileout)
            
            ! 8 - Directories:
            ! Assuming a new namelist for directories to align with the provided order.
            read(1, directories)
        close(1)

        ! 1-1 --------------------
        x1_start=real(0.0, rp)
        x2_start=real(0.0, rp)
        x3_start=real(0.0, rp)

        x1_end=x1_start+L1
        x2_end=x2_start+L2
        x3_end=x3_start+L3

        volume = L1*L2*L3

        ! 1-2 --------------------
        ! Computational size for the physical domain and time discretization
        n1=n1m+1; n1p=n1+1;
        n2=n2m+1; n2p=n2+1;
        n3=n3m+1; n3p=n3+1;

        resolution_x = n1m/L1
        resolution_y = n2m/L2
        resolution_z = n3m/L3

        timestep = 0

        ! 3-2 --------------------
        !! Cmu: Viscosity / Ct: Thermal conductivity Cmt: Cmp: ??!?
        Cmu = Nu;  Ct  = Alpha; Cc = Diffusivity; Cmp = real(1.0,rp)
        if(buoyancy.eqv..false.) Cmt = real(0.0,rp)  
        if(buoyancy.eqv..true. ) Cmt = -real(1.0,rp) * (-Gravity)*Beta

        if(non_dimensional.eqv..true.) then
            Cmu = real(1.0,rp) / Re
            Ct  = real(1.0,rp) / (Re*Pr)
            Cc  = real(1.0,rp) / (Re*Sc)
            if(buoyancy.eqv..false.) Cmt = real(0.0,rp);  
            if(buoyancy.eqv..true. ) then
                Cmt = -Ri
                Ground_T = real(0.0,rp)
            endif
        endif

        DeltaT  = real(1.0,rp)
        
        ! 3-4 --------------------
        presgrad1=real(0.0, rp)
        wss=real(0.0, rp)
        Tss=real(0.0, rp)

        ! 3-5 --------------------
        ! BC of Velocity
        Uup = real(0.0, rp); Ubt = real(0.0, rp)
        Vup = real(0.0, rp); Vbt = real(0.0, rp)
        Wup = real(0.0, rp); Wbt = real(0.0, rp)

        ! BC of Temperature
        Tup = real(0.0, rp); Tbt = Ground_T
        T_building = Ground_T
        
        ! BC of Scalar
        Cup = real(0.0, rp); Cbt = real(0.0, rp)
        C_building = real(-0.167,rp)

        ! 4-1 --------------------
        tttmp(1)=L1/dble(n1-1)
        tttmp(2)=L2/dble(n2-1)
        tttmp(3)=L3/dble(n3-1)
        
        dtMax=minval(tttmp)*real(100,rp)

        ! Master setting:: WARNING! This setting overrides all setting!
        if(problem.eq.'RBC') then ! RBC
            Tup = real(-0.5,rp)
            Tbt = real(0.5,rp)
            problem_num = 0
        else if(problem.eq.'Channel-periodic') then ! Channel
            problem_num = 1
        else if(problem.eq.'UBL') then  ! Urban : Periodic condition will be adjusted by SEM BC settings.
            problem_num = 2
        else if(problem.eq.'Channel-XSEM') then  ! Channel with XSEM
            problem_num = 3
        else if(problem.eq.'Manual') then

        endif

        ! Grid check for Poisson FFT communication requirements and even number constraint
        if (n1m < (2 * np1 * np3 - 2)) then
            write(*,*) "n1m should be greater than or equal to 2*np1*np3 - 2 for Poisson FFT All-to-All communication. Program will be terminated."
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        elseif (mod(n1m, 2) /= 0 .or. mod(n2m, 2) /= 0 .or. mod(n3m, 2) /= 0) then
            write(*,*) "n1m, n2m, and n3m must all be even numbers. Program will be terminated."
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        endif
        write(*,*)

        ! Folder generation
        ! 폴더 생성 (입력받은 폴더명 이용)
        call system('mkdir -p ' // trim(dir_cont_fileout))
        call system('mkdir -p ' // trim(dir_instantfield))
        call system('mkdir -p ' // trim(dir_statistics))
        call system('mkdir -p ' // trim(dir_surrogate))

       ! call global_print_settings(myrank)

    end subroutine global_input_parameter

    subroutine global_print_settings(myrank)
        implicit none
        integer, intent(in) :: myrank
        integer             :: ierr
    
        if (myrank == 0) then

            !===============================================================================
            !                        MPM-STD_CUDA : Multi-GPU-based Fluid 
            !                Thermal / Scalar solver - Banner & Basic Information
            !===============================================================================
            write(*,*)
            write(*, '(A)') "======  ****     **** *******  ****     ****                    ******** ********** *******   ======"
            write(*, '(A)') "====== /**/**   **/**/**////**/**/**   **/**                   **////// /////**/// /**////**  ======"
            write(*, '(A)') "====== /**//** ** /**/**   /**/**//** ** /**                  /**           /**    /**    /** ======"
            write(*, '(A)') "====== /** //***  /**/******* /** //***  /**       *****      /*********    /**    /**    /** ======"
            write(*, '(A)') "====== /**  //*   /**/**////  /**  //*   /**      /////       ////////**    /**    /**    /** ======"
            write(*, '(A)') "====== /**   /    /**/**      /**   /    /**                         /**    /**    /**    **  ======"
            write(*, '(A)') "====== /**        /**/**      /**        /**                   ********     /**    /*******   ======"
            write(*, '(A)') "====== //         // //       //         //                   ////////      //     ///////    ======"
            write(*,*)
            write(*, '(A)') '================== MPM-STD_CUDA : Multi-GPU-based Fluid / Thermal / Scalar solver =================='
            write(*,*)
          
            !===============================================================================
            !                        1. Domain Settings
            !===============================================================================
            write(*, '(A)') '1 - Domain Settings:'
            write(*, '(A, 3F12.2)') '  - Start (x1, x2, x3):', x1_start, x2_start, x3_start
            write(*, '(A, 3F12.2)') '  - End   (x1, x2, x3):', x1_end, x2_end, x3_end
            write(*, '(A, 3F12.2)') '  - Size  (L1, L2, L3):', L1, L2, L3
            write(*, '(A, F12.2)')  '  - Volume:', Volume
            write(*,*)
          
            !===============================================================================
            !                        2. Mesh Settings
            !===============================================================================
            write(*, '(A)') '2 - Mesh Settings:'
            write(*, '(A, 3I12)') '  - Grid Points (n1m, n2m, n3m):', n1m, n2m, n3m
            write(*, '(4A)') '2 - Mesh Settings:', trim(grid1), trim(grid2), trim(grid3)
            write(*, '(A, 3I12)') '  - Plus Points (n1p, n2p, n3p):', n1p, n2p, n3p
            write(*,*)
          
            !===============================================================================
            !                        3. Grid Style
            !===============================================================================
            write(*, '(A)') '3 - Grid Style:'
            write(*, '(A, 3L12)')   '  - PBC (pbc1, pbc2, pbc3):', pbc1, pbc2, pbc3
            write(*, '(A, 3F12.2)') '  - Gamma (gamma1, gamma2, gamma3):', gamma1, gamma2, gamma3
            write(*, '(A, F12.2, A, I12)') '  - H_base:', H_base, ', n3cut:', n3cut
            write(*,*)
          
            !===============================================================================
            !                        4. Parallel Settings
            !===============================================================================
            write(*, '(A)') '4 - Parallel Settings:'
            write(*, '(A, 3I12)') '  - MPI Procs (np1, np2, np3):', np1, np2, np3
            write(*, '(A, 3I12)') '  - CUDA Thread (x, y, z):', thread_in_x, thread_in_y, thread_in_z
            write(*, '(A, 3I12)') '  - CUDA Pascal TDMA Thread:', thread_in_x_pascal, thread_in_y_pascal, thread_in_fft_pascal
            write(*,*)
          
            !===============================================================================
            !                        5. Physical Settings
            !===============================================================================
            write(*, '(A)') '5 - Physical Settings:'
            write(*, '(A, A)')                    '  - Problem Type: ', trim(problem)
            write(*, '(A, L3, F12.5)')            '  - Momentum Eq. (momentum, Nu): ', momentum, Nu
            write(*, '(A, L3, F12.5, L3, F12.5, F12.5)') '  - Energy Eq. (energy, Alpha, Buoyancy, Beta, Ground_T): ', &
                    energy, Alpha, buoyancy, Beta, Ground_T 
            write(*, '(A, L3, I12, F12.5, F12.5)')  '  - Species Eq. (Species, Nps, Diffusivity, q_species): ', &
                    species, Nps, Diffusivity, q_species
            write(*, '(A, I5, F12.4, F12.4, I3, F12.4)') '  - Time Setting (timestepmax, tStart, dtStart, CFL_option, maxCFL): ', &
                    timestepmax, tStart, dtStart, CFL_option, maxCFL
            if (non_dimensional) then
                write(*, '(A, L3, A, F12.1, A, F12.2, A, F12.2, A, F12.1)') '  - Non_dimensional_form (non_dimensional, Re, Pr, Ri, Sc): ', &
                       non_dimensional, ' Re = ', Re, ' Pr = ', Pr, ' Ri = ', Ri, ' Sc = ', Sc
            end if
            write(*,*)
          
            !===============================================================================
            !                        6. Modeling Settings
            !===============================================================================
            write(*, '(A)') '6 - Modeling Settings:'
            write(*, '(A, F12.4)') '  - Turbulence (vper):', vper
            write(*, '(A, A20, 3F12.4)') '  - LES (les_model, Cs, Pr_t, Sc_t):', trim(les_model), Cs, Pr_t, Sc_t
            write(*, '(A, I3, A20)') '  - IBM (ib_model, geometry_name):', ib_model, trim(geometry_name)
            write(*, '(A, A20)') '  - Poisson Equation (Poisson_model):', trim(Poisson_model)
            write(*, '(A, A20, 4F12.4)') '  - Inflow (Inflow_model, sigma, eps, angle_COST, Uh_mean):', &
                   trim(Inflow_model), sigma, eps, angle_COST, Uh_mean
            write(*, '(A, A20, 4F12.4)') '  - Wall Function (wall_model, kappa, E_coeff, Spalding_B, Beta_T):', &
                   trim(wall_model), kappa, E_coeff, Spalding_B, Beta_T
            write(*,*)
          
            !===============================================================================
            !                        7. Statistical Settings
            !===============================================================================
            write(*, '(A)') '7 - Statistical Settings:'
            write(*, '(A, L12)') '  - 3D Field Fileout (instant2d):', instant2d
            write(*, '(A, L12)') '  - 3D Field Fileout (instant3d):', instant3d
            write(*, '(A, I12)') '  - Division: ', division
            write(*, '(A, I12)') '  - Stride in 3D Contour: ', stride_3D
            write(*, '(A, I12)') '  - Monitoring stride timestep: ', monitor_stride
            write(*,*)
          
            !===============================================================================
            !                        8. Post Options
            !===============================================================================
            write(*, '(A)') '8 - Post Options:'
            write(*, '(A, 2L12)') '  - Continue File in/out (ContinueFilein, ContinueFileout):', ContinueFilein, ContinueFileout
            write(*, '(A, 2I12)') '  - Start/Interval Step (print_start_step, print_interval_step):', print_start_step, print_interval_step
            write(*,*)
          
            !===============================================================================
            !                        9. Directories
            !===============================================================================
            write(*, '(A)') '9 - Directories:'
            write(*, '(A, A)') '  - Infile        : ', trim(dir_cont_filein)
            write(*, '(A, A)') '  - Outfile       : ', trim(dir_cont_fileout)
            write(*, '(A, A)') '  - Instant Field : ', trim(dir_instantfield)
            write(*, '(A, A)') '  - Statistics    : ', trim(dir_statistics)
            write(*, '(A, A)') '  - Surrogate     : ', trim(dir_surrogate)
            write(*, '(A, A)') '  - SEM Directory : ', trim(dir_Inflow)
            write(*, '(A, A)') '  - IBM Directory : ', trim(dir_IBM)
            write(*,*)
          
            write(*, '(A)') '================================================================================'
            
        endif
            
    end subroutine global_print_settings

end module global
