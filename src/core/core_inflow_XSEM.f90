module core_inflow_XSEM
  use global
  use nvtx
  use cudafor
  use mpi_subdomain , only : n1sub, n2sub, n3sub 
  use cuda_subdomain, only : x1_g_d, x2_g_d, x3_g_d
  implicit none

  real(rp), device, allocatable, dimension(:,:,:) :: XMBC_g_d, YMBC_g_d, U_comb, U_inlet
  real(rp), device, allocatable, dimension(:,:  ) :: XTBC_g_d, YTBC_g_d           
  real(rp), device, allocatable, dimension(:,:  ) :: XCBC_g_d, YCBC_g_d         

  real(rp), device, allocatable, dimension(:,:)   :: Eddy_int, Eddy_pos
  real(rp), device, allocatable, dimension(:)     :: Eddy_len
  
  ! Mean     1: U, 2: V, 3: W, 4: T
  ! Variance 1:UU, 2:VV, 3:WW, 4:UV, 5:UW, 6:VW, 7:UT, 8:VT, 9:WT, 10:TT
  real(rp), device, allocatable, dimension(:,:)   :: Mean    , RS
  real(rp)        , allocatable, dimension(:,:)   :: Mean_txt, RS_txt 
  real(rp)        , allocatable, dimension(:)     :: x3_txt

  ! For random number
  real(rp),         allocatable, dimension(:,:)   :: tmp  
  real(rp), device, allocatable, dimension(:,:)   :: tmp_d

  real(rp) :: S, V_b
  real(rp) :: Top_U, Top_V, Top_T
  integer  :: Neddy, direction, inlet, outlet, n3_inlet

  contains
  
  subroutine cuda_inflow_XSEM_BC_control ! Warning: This setting will override global BC setting.
    use mpi_topology,     only : myrank
    implicit none
    integer :: ierr

    if(trim(Inflow_model).ne.'OFF') then
      if(myrank == 0) then
        selectcase(trim(Inflow_model))
        case('XSEM-CSV')
          call cuda_inflow_XSEM_data_read()
        case('XSEM-COST')
        end select
        call cuda_inflow_XSEM_direction()
      endif

      call MPI_BCAST(direction, 1, MPI_INTEGER  , 0, MPI_COMM_WORLD, ierr)
      call MPI_BCAST(    inlet, 1, MPI_INTEGER  , 0, MPI_COMM_WORLD, ierr)
      call MPI_BCAST(   outlet, 1, MPI_INTEGER  , 0, MPI_COMM_WORLD, ierr)
      call MPI_BCAST(     pbc1, 1, MPI_LOGICAL  , 0, MPI_COMM_WORLD, ierr)
      call MPI_BCAST(     pbc2, 1, MPI_LOGICAL  , 0, MPI_COMM_WORLD, ierr)
      call MPI_BARRIER(mpi_comm_world,ierr)
    endif

  end subroutine cuda_inflow_XSEM_BC_control

  subroutine cuda_inflow_XSEM_init
    use mpi_topology,     only : myrank
    implicit none
    integer :: ierr

    call cuda_inflow_XSEM_memory('allocate', direction)
  
    if (myrank == 0) then
      selectcase(trim(Inflow_model))
      case('XSEM-CSV')
        call cuda_inflow_XSEM_data_spread()
      case('XSEM-COST')
        call cuda_inflow_XSEM_COST_data()
      end select
    endif

    call MPI_BCAST(Top_U, 1, MPI_REAL_TYPE, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Top_V, 1, MPI_REAL_TYPE, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Top_T, 1, MPI_REAL_TYPE, 0, MPI_COMM_WORLD, ierr)
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    
    if(trim(Inflow_model).ne.'OFF')  then
      if (myrank == 0)  then
        call cuda_momentum_XSEM_initial_Neddy(direction)
        call cuda_inflow_XSEM_eddy_memory('allocate', direction)
        call cuda_momentum_XSEM_initial_position(direction)
      endif
    endif
    
  end subroutine cuda_inflow_XSEM_init

  subroutine cuda_inflow_XSEM_clear
    use mpi_topology,     only : myrank
    implicit none

    if(trim(Inflow_model).ne.'OFF')  then
      call cuda_inflow_XSEM_memory('clear', direction)
      if (myrank == 0) call cuda_inflow_XSEM_eddy_memory('clear', direction)
    endif

  end subroutine cuda_inflow_XSEM_clear

  subroutine cuda_inflow_XSEM_memory(action, direction)
    use mpi_topology,     only : myrank
    implicit none
    integer,          intent(in) :: direction
    character(len=*), intent(in) :: action

    selectcase(action)
    case('allocate')

      select case(direction)
      case(1)
        allocate(XMBC_g_d(0:n2,0:n3, 1:3), XTBC_g_d(0:n2,0:n3), XCBC_g_d(0:n2,0:n3))
        XMBC_g_d=real(0.0,rp); XTBC_g_d=real(0.0,rp); XCBC_g_d=real(0.0,rp)
      case(2)
        allocate(YMBC_g_d(0:n1,0:n3, 1:3), YTBC_g_d(0:n1,0:n3), YCBC_g_d(0:n1,0:n3))
        YMBC_g_d=real(0.0,rp); YTBC_g_d=real(0.0,rp); YCBC_g_d=real(0.0,rp)

      end select

      if (myrank == 0) then
        select case(direction)
        case(1)
          allocate(U_inlet(0:n2, 0:n3, 1:4), U_comb (0:n2, 0:n3, 1:4))
          U_inlet = real(0.0,rp); U_comb  = real(0.0,rp)
        case(2)
          allocate(U_inlet(0:n1, 0:n3, 1:4), U_comb (0:n1, 0:n3, 1:4))
          U_inlet = real(0.0,rp); U_comb  = real(0.0,rp)
        end select

        allocate(Mean(0:n3, 1:4), RS( 0:n3, 1:10))
        Mean = real(0.0,rp); RS = real(0.0,rp)
      endif

    case('clear')
      select case(direction)
      case(1)
        deallocate(XMBC_g_d, XTBC_g_d, XCBC_g_d)
      case(2)
        deallocate(YMBC_g_d, YTBC_g_d, YCBC_g_d)
      end select
      
      if (myrank == 0) then
        deallocate(U_inlet, U_comb)
        deallocate(Mean, RS)
      endif
    end select

  end subroutine cuda_inflow_XSEM_memory

  subroutine cuda_inflow_XSEM_eddy_memory(action, direction)
    use mpi_topology,     only : myrank
    implicit none

    character(len=*), intent(in) :: action
    integer,          intent(in) :: direction

    selectcase(action)
    case('allocate')
      allocate(Eddy_int(1:Neddy,1:4), Eddy_pos(1:Neddy,1:3), Eddy_len(1:Neddy))
      allocate(tmp(1:Neddy,1:7), tmp_d(1:Neddy,1:7)) 
    case('clear')
      deallocate(Eddy_int, Eddy_pos, Eddy_len)
      deallocate(tmp, tmp_d)
    end select

  end subroutine cuda_inflow_XSEM_eddy_memory

  subroutine cuda_inflow_XSEM_main()
    use mpi_topology,     only : myrank
    implicit none
    integer :: ierr

    if (myrank == 0) then
      if (direction.eq.1) then
        call cuda_momentum_XSEM(direction)
        call cuda_inflow_XSEM_Grid2Staggered(XMBC_g_d, XTBC_g_d, direction)
        call cuda_inflow_XSEM_convection(direction)
      elseif(direction.eq.2) then
        call cuda_momentum_XSEM(direction)
        call cuda_inflow_XSEM_Grid2Staggered(YMBC_g_d, YTBC_g_d, direction)
        call cuda_inflow_XSEM_convection(direction)
      endif
    endif
    call mpi_barrier(mpi_comm_world,ierr)

  end subroutine cuda_inflow_XSEM_main

  subroutine cuda_inflow_XSEM_direction()
    use cuda_subdomain,  only : x3_g_d
    use mpi
    implicit none
    integer  :: i,j,k,ierr
    real(rp) :: U_avg, V_avg, num
    real(rp) :: angle, angle_degree

    U_avg = real(0.0,rp)
    V_avg = real(0.0,rp)
    num   = real(0.0,rp)

      if (trim(Inflow_model).eq.'XSEM-CSV') then

        !$acc parallel loop collapse(1) reduction(+:num, U_avg, V_avg)
        Do k = 1, n3_inlet
            num   = num + real(1.0,rp)
            U_avg = U_avg + Mean_txt(k,1)
            V_avg = V_avg + Mean_txt(k,2)
        enddo
        U_avg = U_avg / num
        V_avg = V_avg / num
        angle = atan2(-U_avg, -V_avg)

      elseif(trim(Inflow_model).eq.'XSEM-COST') then

        angle = angle_COST * PI / real(180.0,rp)
    
      endif

      if(angle .lt. real(0.0,rp)) then ! In case of theta > 180 degree.
        angle = angle + real(2.0) * PI
      endif

      angle_degree = angle / PI * real(180.0,rp)
      write(*,*) "SEM: Angle", angle_degree, " Degree"

      ! Warning! This setting overrides global domain setting!
      if (abs(cos(angle)) .ge. 1.0d0/sqrt(2.0)) then
        ! pbc1 = .false.;   pbc2 = .true.;
        if(pbc1.ne..true. .or. pbc2.ne. .false.) Write(*,*) "[Warning] PBC settings are not matched with XSEM. PBC will be adjusted."
        pbc1 = .true.;   pbc2 = .false.;
        write(*,*) "SEM: BC type 2 activated."
        direction=2
        if     (angle .ge. real(7.0d0/4.0d0*PI) .or.  angle .le. real(1.0d0/4.0d0*PI)) then
          inlet  = 2
          outlet = 1
        elseif (angle .ge. real(3.0d0/4.0d0*PI) .and. angle .le. real(5.0d0/4.0d0*PI)) then
          inlet  = 1
          outlet = 2
        endif
      endif
      if (abs(cos(angle)) .lt. 1.0d0/sqrt(2.0)) then
        ! pbc1 = .true.;   pbc2 = .false.;
        if(pbc1.ne. .false. .or. pbc2.ne..true.) Write(*,*) "[Warning] PBC settings are not matched with XSEM. PBC will be adjusted."
        pbc1 = .false.;   pbc2 = .true.;
        write(*,*) "SEM: BC type 1 activated."
        direction=1
        if     (angle .ge. real(1.0d0/4.0d0*PI) .and. angle .le. real(3.0d0/4.0d0*PI)) then
          inlet  = 2
          outlet = 1
        elseif (angle .ge. real(5.0d0/4.0d0*PI) .and. angle .le. real(7.0d0/4.0d0*PI)) then
          inlet  = 1
          outlet = 2
        endif
      endif

      write(*,*) "inlet, outlet direction", inlet, outlet

  end subroutine cuda_inflow_XSEM_direction

  subroutine cuda_inflow_XSEM_COST_data()
    use mpi
    use cuda_subdomain, only : x3_g_d
    implicit none
    integer :: k, vector, ierr
  
    real(rp) :: Ustar_ABL, kinetic, h, z0, Cmu
    real(rp) :: H_flux, rho_air, cp_air
    real(rp), device, allocatable, dimension(:,:) :: Mean_tmp, RS_tmp
  
    z0  = real(2.0,rp)  ! Roughness parameter (Based on Davenport-Wieringa classification)
    Cmu = real(0.09,rp) ! Constant of turbulence model
    h   = real(10.0,rp) ! Reference height h (Based on weather data)
    
    ! Additional parameters for the temperature profile
    H_flux  = real(10.0,rp)   ! Sensible heat flux [W/m²]
    rho_air = real(1.2,rp)    ! Density of air [kg/m³]
    cp_air  = real(1005.0,rp) ! Specific heat capacity of air [J/(kg·K)]
  
    allocate(Mean_tmp (0:n3, 1:4), RS_tmp( 0:n3, 1:10))
    Mean_tmp = real(0.0,rp); RS_tmp = real(0.0,rp)
  
    ! Calculate friction velocity (only once)
    Ustar_ABL = kappa * Uh_mean / DLOG((h+z0)/z0)

    !$acc parallel loop collapse(1) private(kinetic)
    do k=1,n3
      kinetic = Ustar_ABL**2 / DSQRT(Cmu)
  
      if(x3_g_d(k).le.1.0d-15) then
        Mean_tmp(k,1) = real(0.0,rp)
        Mean_tmp(k,4) = T_0  ! Temperature at the ground is set to the reference temperature
      else
        ! Velocity profile (Richards and Hoxey model)
        Mean_tmp(k,1) = Ustar_ABL / kappa * DLOG((x3_g_d(k)+z0)/z0)
        
        ! Simple logarithmic temperature profile
        ! θ(z) = θ₀ + (H/(ρ·Cp·u*)) * ln((z+z₀)/z₀)
        Mean_tmp(k,4) = T_0 + (H_flux/(rho_air*cp_air*Ustar_ABL)) * DLOG((x3_g_d(k) + z0) / z0)
      endif
  
      ! Reynolds stresses based on turbulent kinetic energy
      RS_tmp(k,1) = kinetic * real(2./3.,rp)
      RS_tmp(k,2) = kinetic * real(2./3.,rp)
      RS_tmp(k,3) = kinetic * real(2./3.,rp)
      RS_tmp(k,4) = real(0.0,rp)
      RS_tmp(k,5) = real(0.0,rp)
      RS_tmp(k,6) = real(0.0,rp)
    enddo
  
    !$acc parallel loop collapse(1) 
    do vector = 1, 4
      Mean_tmp(0,vector) = Mean_tmp(1,vector)  ! Set the ground values equal to the first cell
    enddo
    !$acc parallel loop collapse(1) 
    do vector = 1, 10
      RS_tmp(0,vector) = RS_tmp(1,vector)  ! Set the ground values equal to the first cell
    enddo
  
    ! Project velocity vectors according to wind direction
    !$acc parallel loop collapse(1) 
    do k=0,n3
      Mean(k,1) = Mean_tmp(k,1) * - DSIN(angle_COST * PI / real(180.0,rp))  ! u-component
      Mean(k,2) = Mean_tmp(k,1) * - DCOS(angle_COST * PI / real(180.0,rp))  ! v-component
      Mean(k,4) = Mean_tmp(k,4)  ! Temperature is scalar; no rotation needed
      RS(k,1) = RS_tmp(k,1)  ! Transfer Reynolds stresses
      RS(k,2) = RS_tmp(k,2)
      RS(k,3) = RS_tmp(k,3)
      RS(k,4) = RS_tmp(k,4)
      RS(k,5) = RS_tmp(k,5)
      RS(k,6) = RS_tmp(k,6)
    enddo
  
    ! Store top boundary values for boundary conditions
    Top_U = Mean(n3,1)
    Top_V = Mean(n3,2)
    Top_T = Mean(n3,4)  ! Store the temperature at the top boundary
  
    deallocate(Mean_tmp, RS_tmp)
  end subroutine cuda_inflow_XSEM_COST_data
    

  subroutine cuda_inflow_XSEM_data_read()
    use cuda_subdomain,  only : x2_g_d, x3_g_d, dx2_g_d, dx3_g_d, dmx2_g_d, dmx3_g_d
    use mpi_subdomain,  only : x2_g
    implicit none

    integer  :: i, j, k, vector, ios

    ! 텍스트 파일의 길이(데이터 개수) 확인
    open(unit=10, file=trim(dir_Inflow)//'Data.csv', status="old", action="read", iostat=ios)
    if (ios /= 0) then
        print *, "Error opening file Data.csv-check session"
        stop
    end if

    n3_inlet = 0
    read(10, *, iostat=ios)
    read(10, *, iostat=ios)
    do
        read(10, *, iostat=ios)
        if (ios /= 0) exit
        n3_inlet = n3_inlet + 1
    end do
    write(*,*) "n3_inlet", n3_inlet

    allocate( x3_txt(0:n3_inlet) )
    allocate( Mean_txt(0:n3_inlet, 1:4), RS_txt(0:n3_inlet, 1:10))

    rewind(10)

    ! ------------------------------- Mean file
    ! 텍스트 파일에서 데이터를 읽어 배열에 저장
    open(unit=10, file=trim(dir_Inflow)//'Data.csv', status="old", action="read", iostat=ios)
    if (ios /= 0) then
      print *, "Error opening file Data.csv-read session"
      write(*,*)
      stop
    end if

    read(10, *, iostat=ios)
    read(10, *, iostat=ios)
    if (ios /= 0) then
      print *, "Error reading first and second column"
      write(*,*)
      stop
    end if

    do k = 1, n3_inlet
        read(10, *, iostat=ios) x3_txt(k), (Mean_txt(k,vector), vector=1,4), (RS_txt(k,vector), vector=1,10)

        if (ios /= 0) then
            print *, "Error reading data at index", k
            stop
        end if
    end do
    close(10)

    x3_txt(0) =  x3_txt(1)
    do vector = 1, 4
      Mean_txt(0,vector) = Mean_txt(1,vector)
    enddo
    do vector = 1, 10
        RS_txt(0,vector) =   RS_txt(1,vector)
    enddo

  end subroutine cuda_inflow_XSEM_data_read 

  subroutine cuda_inflow_XSEM_data_spread
    use mpi
    implicit none

    integer :: vector, ierr

    allocate(Mean (0:n3, 1:4), RS( 0:n3, 1:10))
    Mean = real(0.0,rp); RS = real(0.0,rp)

    !! From naive data to fit solver grid.
    do vector = 1, 4
      call cuda_momentum_linear_interpolation(Mean_txt(:,vector), Mean(:,vector), n3_inlet)
    enddo
    do vector = 1, 10
      call cuda_momentum_linear_interpolation(  RS_txt(:,vector),   RS(:,vector), n3_inlet)
    enddo

    Top_U = Mean(n3,1)
    Top_V = Mean(n3,2)
    Top_T = Mean(n3,4)

    deallocate(x3_txt)
    deallocate(Mean_txt, RS_txt)
    
  end subroutine cuda_inflow_XSEM_data_spread

  subroutine cuda_momentum_linear_interpolation(U1, U2, n3_inlet)
    use mpi_subdomain,  only : x2_g, x3_g, dx2_g, dx3_g, dmx2_g, dmx3_g
    use cuda_subdomain,  only : x2_g_d, x3_g_d, dx2_g_d, dx3_g_d, dmx2_g_d, dmx3_g_d
    implicit none
    real(rp),         intent(in)  :: U1(0:)
    real(rp), device, intent(out) :: U2(0:)
    
    integer  :: k1, k, n3_inlet ! k1 is grid of X1, k is grid of X2
    real(rp) :: t, x3_g_temp

    k1 = 0
    do k = 0, n3
        x3_g_temp=x3_g_d(k)
        ! In case of X2 is outside of X1.
        if     (x3_g_temp <= x3_txt(0)) then
            U2(k) = U1(       0)
        elseif (x3_g_temp >= x3_txt(n3_inlet)) then
            U2(k) = U1(n3_inlet)
        else
          ! In case of X2 is inside of X1.
          do while (x3_g_temp > x3_txt(k1+1) .and. k1 < n3_inlet - 1)
            k1 = k1 + 1
          end do
          t = (x3_g_temp - x3_txt(k1)) / (x3_txt(k1+1) - x3_txt(k1))
          U2(k) = U1(k1) + t * (U1(k1+1) - U1(k1))
        end if
    end do

  end subroutine cuda_momentum_linear_interpolation

  subroutine cuda_momentum_XSEM_initial_Neddy(direction)
    use mpi_topology, only : myrank
    implicit none

    integer, intent(in) :: direction
  
    select case(direction)
    case(1)
      S = ( L2 + real(2.0,rp)*sigma ) * ( L3 + real(2.0,rp)*sigma )
    case(2)
      S = ( L1 + real(2.0,rp)*sigma ) * ( L3 + real(2.0,rp)*sigma )
    end select
  
    V_b = S *real(2.0,rp) *sigma
    Neddy = int(V_b / (sigma**real(3.0,rp)))

    if(myrank.eq.0) then
      write(*,*) "V_b", V_b, "Neddy", Neddy
      if(Neddy.le.100)   write(*,*) "Eddy number is too low. Please check a domain size or sigma length."
      if(Neddy.ge.10000) write(*,*) "Eddy number is too high. Please check a domain size or sigma length."
    endif

  end subroutine cuda_momentum_XSEM_initial_Neddy

  subroutine cuda_momentum_XSEM_initial_position(direction)
    !-------------------------------------------------------------------!
    !   initialization of eddies                                        !
    !   purpose : setup each eddys characteristic including eddy length !
    !             positions and intensities of each diretions.          !
    !-------------------------------------------------------------------!
    implicit none
    integer , intent(in)                            :: direction
    
    integer                                       :: idx, vector
    real(rp),         allocatable, dimension(:,:) :: Tmp_ini
    real(rp), device, allocatable, dimension(:,:) :: Tmp_ini_d

    allocate(Tmp_ini(1:Neddy,1:7),Tmp_ini_d(1:Neddy,1:7))
    call random_seed(); call random_number(Tmp_ini); Tmp_ini_d=Tmp_ini

    !$acc parallel loop
    do idx = 1, Neddy
      Eddy_len(idx)   = sigma

      select case(direction)
      case(1)
        Eddy_pos(idx,1) = (        -sigma) +       real(2.0,rp)*sigma  *Tmp_ini_d(idx,1)
        Eddy_pos(idx,2) = (x2_start-sigma) + (L2 + real(2.0,rp)*sigma) *Tmp_ini_d(idx,2)
      case(2)
        Eddy_pos(idx,1) = (x1_start-sigma) + (L1 + real(2.0,rp)*sigma) *Tmp_ini_d(idx,1)
        Eddy_pos(idx,2) = (        -sigma) +       real(2.0,rp)*sigma  *Tmp_ini_d(idx,2)
      end select
        Eddy_pos(idx,3) = (x3_start-sigma) + (L3 + real(2.0,rp)*sigma) *Tmp_ini_d(idx,3)
    enddo
    
    !$acc parallel loop collapse(2)
    do idx = 1, Neddy
    do vector = 1, 4
      Eddy_int(idx,vector) = intensity_det(Tmp_ini_d(idx,vector+3)-real(0.5,rp))
    enddo
    enddo

    deallocate(Tmp_ini, Tmp_ini_d)

  end subroutine cuda_momentum_XSEM_initial_position

  subroutine cuda_momentum_XSEM(direction)
    !------------------------------------------------------------------------------!
    !   Fluct_gen                                                                  !
    !   purpose : generate fluctuations without combining mean and rms data        !
    !------------------------------------------------------------------------------! 
    !------------------------------------------------------------------------------!
    !   program : Sem_combine_slice                                                !
    !   purpose : combine slice mean,rms data with generated fluctuation variables !
    !------------------------------------------------------------------------------!
    use cuda_subdomain, only : dx1_g_d, dx2_g_d, dx3_g_d, dmx1_g_d, dmx2_g_d
    implicit none

    integer , intent(in)                                 :: direction

    real(rp) :: r_loc(4,4), a(4,4)
    real(rp) :: U_mean(4), U_fluc(4), U_tmp(4)
    real(rp) :: U_inlet_tmp, V_inlet_tmp, W_inlet_tmp, T_inlet_tmp
  
    real(rp) :: x0, y0, z0, f, temp
    integer  :: it, idx, idx_end, k, ii,jj,kk, vector
    
    select case(direction)
    case(1)
      idx_end=n2
    case(2)
      idx_end=n1
    end select

    !$acc parallel loop collapse(2) firstprivate(U_inlet_tmp, V_inlet_tmp, W_inlet_tmp, T_inlet_tmp, x0, y0, z0, f)
    do k  = 1, n3
    do idx = 1, idx_end
      U_inlet_tmp = real(0.0,rp)
      V_inlet_tmp = real(0.0,rp)
      W_inlet_tmp = real(0.0,rp)
      T_inlet_tmp = real(0.0,rp)
  
      !$acc loop collapse(1) private(x0, y0, z0, f) reduction(+: U_inlet_tmp, V_inlet_tmp, W_inlet_tmp, T_inlet_tmp)
      do it = 1, Neddy
        select case(direction)
        case(1)
          x0 = (real(0.0,rp) - Eddy_pos(it,1))/Eddy_len(it) 
          y0 = (x2_g_d(idx)   - Eddy_pos(it,2))/Eddy_len(it)
        case(2)
          x0 = (x1_g_d(idx)   - Eddy_pos(it,1))/Eddy_len(it)
          y0 = (real(0.0,rp) - Eddy_pos(it,2))/Eddy_len(it) 
        end select
          z0 = (x3_g_d(k)    - Eddy_pos(it,3))/Eddy_len(it)
  
        ! Shape function
        if ( abs(x0).le. 1.0   .and. abs(y0).le. 1.0  .and. abs(z0).le. 1.0  ) then
          ! Gaussian function: Otherwise, You can use hat function. Please refer Oh et al. (2019).
          f = real(1.301,rp) * exp(-4.5*(x0**2.0)) * &
              real(1.301,rp) * exp(-4.5*(y0**2.0)) * &
              real(1.301,rp) * exp(-4.5*(z0**2.0))
  
          U_inlet_tmp = U_inlet_tmp + f * sqrt( V_b / (eddy_len(it)**3) ) * Eddy_int(it,1)  
          V_inlet_tmp = V_inlet_tmp + f * sqrt( V_b / (eddy_len(it)**3) ) * Eddy_int(it,2)  
          W_inlet_tmp = W_inlet_tmp + f * sqrt( V_b / (eddy_len(it)**3) ) * Eddy_int(it,3)  
          T_inlet_tmp = T_inlet_tmp + f * sqrt( V_b / (eddy_len(it)**3) ) * Eddy_int(it,4)
        endif
      enddo

      U_inlet(idx,k,1) = U_inlet_tmp / sqrt(real(Neddy,rp)) 
      U_inlet(idx,k,2) = V_inlet_tmp / sqrt(real(Neddy,rp)) 
      U_inlet(idx,k,3) = W_inlet_tmp / sqrt(real(Neddy,rp)) 
      U_inlet(idx,k,4) = T_inlet_tmp / sqrt(real(Neddy,rp)) 
    enddo
    enddo
  
    !$acc parallel loop collapse(2) private(x0, y0, z0, f) &
    !$acc private(a, r_loc, U_fluc, U_mean, U_tmp, r_loc)
    do k  = 1, n3
    do idx = 1, idx_end
          a (1:4,1:4) = real(0.0,rp)
      r_loc (1:4,1:4) = real(0.0,rp)
      U_fluc(1:4)     = real(0.0,rp)
  
      U_mean(1:4)   = (/ Mean(k,1), Mean(k,2), Mean(k,3), Mean(k,4)/)
      U_tmp (1:4)   = (/ U_inlet(idx,k,1), U_inlet(idx,k,2), U_inlet(idx,k,3), U_inlet(idx,k,4)/)
      r_loc (1,1:4) = (/ RS(k,1), RS(k,4), RS(k,5 ), RS(k,8 )/)
      r_loc (2,1:4) = (/ RS(k,4), RS(k,2), RS(k,6 ), RS(k,9 )/)
      r_loc (3,1:4) = (/ RS(k,5), RS(k,6), RS(k,3 ), RS(k,10)/)
      r_loc (4,1:4) = (/ RS(k,8), RS(k,9), RS(k,10), RS(k,7 )/)
  
      call Cholesky(a, r_loc, 4, eps)
  
      !$acc loop collapse(1)
      do ii = 1,4
      do kk = 1,4
        U_fluc(ii) = U_fluc(ii) + a(ii,kk) * U_tmp(kk)
      enddo
      enddo
  
      !$acc loop collapse(1)
      do vector = 1,4
        U_comb(idx,k,vector) = U_mean(vector) + U_fluc(vector)
      enddo
    enddo
    enddo
  
  end subroutine cuda_momentum_XSEM

  subroutine cuda_inflow_XSEM_Grid2Staggered(MBC_g_d, TBC_g_d, direction)
    !  use cuda_debug, only : cuda_InstantOutput_mass_2D
    use mpi_topology, only : myrank
    implicit none

    real(rp), intent(  out), device, dimension(0:,0:,1:) :: MBC_g_d
    real(rp), intent(inout), device, dimension(0:,0:)    :: TBC_g_d
    integer , intent(in) :: direction
    
    real(rp) :: u1, u2, t1, t2
    integer  :: k, idx, idx_end

    selectcase(direction)
    case(1)
      idx_end=n2

      !$acc parallel loop collapse(2) private(u1, u2) async(1)
      do k=1,n3m
      do idx=1,idx_end-1
        u2 = real(0.5,rp)*(U_comb(idx+1,k,1)+U_comb(idx+1,k+1,1))
        u1 = real(0.5,rp)*(U_comb(idx  ,k,1)+U_comb(idx  ,k+1,1))
        MBC_g_d(idx,k,1)=real(0.5,rp)*(u1+u2)
      enddo
      enddo
    
      !$acc parallel loop collapse(2) async(1)
      do k=1,n3m
      do idx=1,idx_end
        MBC_g_d(idx,k,2)=real(0.5,rp)*(U_comb(idx,k,2)+U_comb(idx,k+1,2))
      enddo
      enddo
    
      !$acc parallel loop collapse(2) async(1)
      do k=1,n3
      do idx=1,idx_end-1
        MBC_g_d(idx,k,3)=real(0.5,rp)*(U_comb(idx,k,3)+U_comb(idx+1,k,3))
      enddo
      enddo
    
      !$acc parallel loop collapse(2) private(t1, t2) async(1)
      do k=1,n3m
      do idx=1,idx_end-1
        t2 = real(0.5,rp)*(U_comb(idx+1,k,4)+U_comb(idx+1,k+1,4))
        t1 = real(0.5,rp)*(U_comb(idx  ,k,4)+U_comb(idx  ,k+1,4))
        TBC_g_d(idx,k)=real(0.5,rp)*(t1+t2)
      enddo
      enddo
      !$acc wait(1)

    !  if(myrank.eq.0) call cuda_InstantOutput_mass_2D(MBC_g_d(:,:,1),myrank)
    case(2)
      idx_end=n1

      !$acc parallel loop collapse(2) async(1)
      do k=1,n3m
      do idx=1,idx_end
        MBC_g_d(idx,k,1)=real(0.5,rp)*(U_comb(idx,k,1)+U_comb(idx,k+1,1))
      enddo
      enddo
    
      !$acc parallel loop collapse(2) private(u1, u2) async(1)
      do k=1,n3m
      do idx=1,idx_end-1
        u2 = real(0.5,rp)*(U_comb(idx+1,k,2)+U_comb(idx+1,k+1,2))
        u1 = real(0.5,rp)*(U_comb(idx  ,k,2)+U_comb(idx  ,k+1,2))
        MBC_g_d(idx,k,2)=real(0.5,rp)*(u1+u2)
      enddo
      enddo
    
      !$acc parallel loop collapse(2) async(1)
      do k=1,n3
      do idx=1,idx_end-1
        MBC_g_d(idx,k,3)=real(0.5,rp)*(U_comb(idx,k,3)+U_comb(idx+1,k,3))
      enddo
      enddo
    
      !$acc parallel loop collapse(2) private(t1, t2) async(1)
      do k=1,n3m
      do idx=1,idx_end-1
        t2 = real(0.5,rp)*(U_comb(idx+1,k,4)+U_comb(idx+1,k+1,4))
        t1 = real(0.5,rp)*(U_comb(idx  ,k,4)+U_comb(idx  ,k+1,4))
        TBC_g_d(idx,k)=real(0.5,rp)*(t1+t2)
      enddo
      enddo
      !$acc wait(1)
    end select

  end subroutine cuda_inflow_XSEM_Grid2Staggered

  subroutine cuda_inflow_XSEM_convection(direction)
    !------------------------------------------------------------------------------!
    !   program : Sem_convection                                                   !
    !   purpose : convect each eddies by convective velocity                       !
    !------------------------------------------------------------------------------!
    implicit none

    integer , intent(in)                                 :: direction

    real(rp) :: U_conv(4), tmp_sum
    integer  :: it, k, idx, idx_end, vector

    select case(direction)
    case(1)
      idx_end=n2
    case(2)
      idx_end=n1
    end select

    !$acc parallel loop collapse(1) private(tmp_sum)
    do vector = 1, 4
      tmp_sum = real(0.0,rp)
      !$acc loop collapse(2) reduction(+:tmp_sum)
      do k=0,n3
      do idx=0,idx_end
        tmp_sum = tmp_sum + U_comb(idx,k,vector)
      enddo
      enddo
      U_conv(vector)= tmp_sum / real(n2*n3, rp)
    enddo

      call random_number(tmp)
      tmp_d=tmp

    !$acc parallel loop collapse(1)
    do it = 1, Neddy
      !$acc loop collapse(1)
      do vector = 1, 3
        Eddy_pos(it,vector) = Eddy_pos(it,vector) + U_conv(vector)*dt
      enddo
  
      selectcase(direction)
      case(1)
        if ( (Eddy_pos(it,1) - (        -sigma)) * (Eddy_pos(it,1) - (       sigma)) .gt. real(0.0,rp)  .or.  &
             (Eddy_pos(it,2) - (x2_start-sigma)) * (Eddy_pos(it,2) - (x2_end+sigma)) .gt. real(0.0,rp)  .or.  &
             (Eddy_pos(it,3) - (x3_start-sigma)) * (Eddy_pos(it,3) - (x3_end+sigma)) .gt. real(0.0,rp)) then

          Eddy_len(it) = sigma

          selectcase(inlet)
          case(1)
            Eddy_pos(it,1) = (        -sigma) !+        real(2.0,rp)*sigma *tmp_d(it,1)
          case(2)
            Eddy_pos(it,1) = (        +sigma) !+        real(2.0,rp)*sigma *tmp_d(it,1)
          end select

          Eddy_pos(it,2) = (x2_start-sigma) + ( L2 + real(2.0,rp)*sigma)*tmp_d(it,2)
          Eddy_pos(it,3) = (x3_start-sigma) + ( L3 + real(2.0,rp)*sigma)*tmp_d(it,3)

          Eddy_int(it,1) = intensity_det(tmp_d(it,4)-real(0.5,rp))
          Eddy_int(it,2) = intensity_det(tmp_d(it,5)-real(0.5,rp))
          Eddy_int(it,3) = intensity_det(tmp_d(it,6)-real(0.5,rp))
          Eddy_int(it,4) = intensity_det(tmp_d(it,7)-real(0.5,rp))
        endif
      case(2)
        if ( (Eddy_pos(it,1) - (x1_start-sigma)) * (Eddy_pos(it,1) - (x1_end+sigma)) .gt. real(0.0,rp)  .or.  &
             (Eddy_pos(it,2) - (        -sigma)) * (Eddy_pos(it,2) - (       sigma)) .gt. real(0.0,rp)  .or.  &
             (Eddy_pos(it,3) - (x3_start-sigma)) * (Eddy_pos(it,3) - (x3_end+sigma)) .gt. real(0.0,rp)) then

          Eddy_len(it) = sigma

          Eddy_pos(it,1) = (x1_start-sigma) + ( L1 + real(2.0,rp)*sigma)*tmp_d(it,1)

          selectcase(inlet)
          case(1)
            Eddy_pos(it,2) = (        -sigma) !+        real(2.0,rp)*sigma *tmp_d(it,2)
          case(2)
            Eddy_pos(it,2) = (        +sigma) !+        real(2.0,rp)*sigma *tmp_d(it,2)
          end select
          
          Eddy_pos(it,3) = (x3_start-sigma) + ( L3 + real(2.0,rp)*sigma)*tmp_d(it,3)

          Eddy_int(it,1) = intensity_det(tmp_d(it,4)-real(0.5,rp))
          Eddy_int(it,2) = intensity_det(tmp_d(it,5)-real(0.5,rp))
          Eddy_int(it,3) = intensity_det(tmp_d(it,6)-real(0.5,rp))
          Eddy_int(it,4) = intensity_det(tmp_d(it,7)-real(0.5,rp))

        endif
      endselect
      
    enddo

  end subroutine cuda_inflow_XSEM_convection

  subroutine Cholesky(a, r, n, eps) ! Cholesky decomposition subroutine 
    implicit none
    !$acc routine seq
    integer, intent(in) :: n
    real(rp), intent(inout) :: a(n,n)
    real(rp), intent(in) :: r(n,n)
    real(rp), intent(in) :: eps
    integer :: i, j, k
  
    a(1:n,1:n) = real(0.0,rp)
    do i = 1, n
    do j = 1, i
      a(i,j) = r(i,j)

      if (i.eq.j) then
        do k = 1, j-1
          a(i,j) = a(i,j) - a(j,k)**real(2.0,rp)
        enddo
        a(i,j) = sqrt(dabs(a(i,j)))
      else
        do k = 1, j-1
          a(i,j) = a(i,j) - a(i,k)*a(j,k)
        enddo
        a(i,j) = a(i,j)/(a(j,j) + eps)
      end if
    enddo
    enddo
  
  end subroutine Cholesky

  real(rp) function intensity_det(x_int) result(intensity)
    implicit none
    !$acc routine seq
    real(rp), intent(in) :: x_int
    real(rp) :: intensity
  
    if ( x_int .gt. 0.0 ) then
      intensity = real(1.0,rp)
    else
      intensity = real(-1.0,rp)
    end if 
  end function intensity_det

end module

    ! variation of sigma in y
    ! if(eypos(it).gt.0.1) then
    !   tmplen = 1.0/0.4*dlog((eypos(it)+0.003)/0.003)*0.07
    ! else
    !   tmplen = 1.0/0.4*dlog((0.1+0.003)/0.003)*0.07
    ! endif
    ! eddy_len(it) = dmax1(tmplen,1.0/dx3(1))

    !----------------------------------------------------------------!
    !                 periodic boundary conditions                   !
    !----------------------------------------------------------------!
    ! if ( ezpos(it) .lt. start_z ) then
    !   tmp_z = start_z - ezpos(it)
    !   ezpos(it) = end_z   - tmp_z
    ! end if

    ! if ( ezpos(it) .gt. end_z   ) then
    !   tmp_z = ezpos(it) - end_z
    !   ezpos(it) = start_z + tmp_z
    ! end if