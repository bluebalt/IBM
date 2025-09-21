module cuda_post_stat
    ! use debug
    use global
    use mpi_subdomain
    use cuda_subdomain
    use mpi_subdomain, only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    use cuda_post, only: xyzrank, calc_Ug_d, calc_Vg_d, calc_Wg_d, calc_C2g_d
    use cuda_post     , only : firstprint_2d_xy_stat, firstprint_2d_xz_stat
    implicit none  

    real(rp) :: Time_statistic
	!Mean       1:Um , 2:Vm , 3:Wm , 4:Tm , 5:Pm , 6:Mum, 7:U^2m, 8:V^2m, 9:W^2m, 10:T^2m
    !Variance   1:UU , 2:VV , 3:WW , 4:UV , 5:UW , 6:VW , 7:UT  , 8:VT  , 9:WT  , 10:TT
    !C_stat     1:Cm , 2:CC , 3:CU , 4:CV , 5:CW
    !budget1    1:UU , 2:VV , 3:WW , 4:UV , 5:UW , 6:VW  ,7:TT  , 8:UT
    !budget2    1:UUU, 2:VVV, 3:WWW, 4:UUV, 5:UUW, 6:UVV, 7:UWW , 8:VVW , 9:VWW , 10:UVW
    !budget3    1:DUU, 2:DVV, 3:DWW, 4:DUV, 5:DUW, 6:DVW
    !budget4    1:PUX, 2:PVY, 3:PWZ, 4:PUY, 5:PUZ, 6:PVZ
    ! Output File =======
    real(rp), allocatable, target, dimension(:,:)     :: Mean_y  , Mean_z  , Variance_y  , Variance_z  
    real(rp), allocatable, device, dimension(:,:)     :: Mean_y_d, Mean_z_d, Variance_y_d, Variance_z_d
    real(rp), allocatable, target, dimension(:,:,:)   :: C_stat_y  , C_stat_z  
    real(rp), allocatable, device, dimension(:,:,:)   :: C_stat_y_d, C_stat_z_d

    real(rp), allocatable, target, dimension(:,:)     :: budget1  , budget2  , budget3  , budget4
    real(rp), allocatable, device, dimension(:,:)     :: budget1_d, budget2_d, budget3_d, budget4_d

    real(rp), allocatable, target, dimension(:,:,:)   :: XY_stat   , XZ_stat
    real(rp), allocatable, device, dimension(:,:,:)   :: XY_stat_d , XZ_stat_d

    real(rp), allocatable, target, dimension(:,:,:,:) :: XY_C_stat   , XZ_C_stat
    real(rp), allocatable, device, dimension(:,:,:,:) :: XY_C_stat_d , XZ_C_stat_d
    integer                                           :: Z_location, Y_location
    integer                                           :: xy_avg_out_rank

    !Mean       1: Um, 2:Vm, 3:Wm, 4:Tm, 5:Pm, 6:Mum, 7:U^2m, 8:V^2m, 9:W^2m, 10:T^2m
    !Concent    1: Cm , 2:CC
    real(rp), allocatable, target, dimension(:,:,:,:) :: XYZ_Mean  
    real(rp), allocatable, device, dimension(:,:,:,:) :: XYZ_Mean_d

    real(rp), allocatable, target, dimension(:,:,:,:,:) :: XYZ_C_Mean  
    real(rp), allocatable, device, dimension(:,:,:,:,:) :: XYZ_C_Mean_d

    ! Skin friction coefficient
    real(rp), allocatable, target, dimension(:) :: Cf
    real(rp), allocatable, device, dimension(:) :: Cf_d

    integer :: num_profile_points
    real(rp), allocatable, dimension(:) :: profile_points_x, profile_points_y
    integer, allocatable, dimension(:) :: profile_points_ix, profile_points_iy

    real(rp), allocatable, target, dimension(:,:,:) :: Mean_z_points, Variance_z_points
    real(rp), allocatable, device, dimension(:,:,:) :: Mean_z_points_d, Variance_z_points_d

contains

    subroutine cuda_post_stat_init
        implicit none

        Time_statistic = real(0.0, rp)

        call cuda_post_stat_allocation()

    end subroutine cuda_post_stat_init

    subroutine cuda_post_stat_allocation()
        implicit none
        integer :: i

        allocate( Mean_y  (1:n2sub,1:10), Mean_z  (1:n3sub,1:10), Variance_y  (1:n2sub,1:10), Variance_z  (1:n3sub,1:10))
        allocate( Mean_y_d(1:n2sub,1:10), Mean_z_d(1:n3sub,1:10), Variance_y_d(1:n2sub,1:10), Variance_z_d(1:n3sub,1:10))
        
        allocate( budget1  (1:n3sub,1:8), budget2  (1:n3sub,1:10), budget3  (1:n3sub,1:6), budget4  (1:n3sub,1:6))
        allocate( budget1_d(1:n3sub,1:8), budget2_d(1:n3sub,1:10), budget3_d(1:n3sub,1:6), budget4_d(1:n3sub,1:6))
        allocate( XY_stat  (1:n1sub,1:n2sub,1:10), XZ_stat  (1:n1sub,1:n3sub,1:10))
        allocate( XY_stat_d(1:n1sub,1:n2sub,1:10), XZ_stat_d(1:n1sub,1:n3sub,1:10))

        allocate( XYZ_Mean  (1:n1sub,1:n2sub,1:n3sub,1:20))
        allocate( XYZ_Mean_d(1:n1sub,1:n2sub,1:n3sub,1:20))

        if(species.eqv..true.) then
            allocate( C_stat_y  (1:n2sub,1:Nps,1:5), C_stat_z  (1:n3sub,1:Nps,1:5) )
            allocate( C_stat_y_d(1:n2sub,1:Nps,1:5), C_stat_z_d(1:n3sub,1:Nps,1:5) )
            allocate( XY_C_stat  (1:n1sub,1:n2sub,1:Nps,1:2), XZ_C_stat  (1:n1sub,1:n3sub,1:Nps,1:2) )
            allocate( XY_C_stat_d(1:n1sub,1:n2sub,1:Nps,1:2), XZ_C_stat_d(1:n1sub,1:n3sub,1:Nps,1:2) )
            allocate( XYZ_C_Mean  (1:n1sub,1:n2sub,1:n3sub,1:Nps,1:2) )
            allocate( XYZ_C_Mean_d(1:n1sub,1:n2sub,1:n3sub,1:Nps,1:2) )
        endif

        allocate(Cf  (1:n1sub))
        allocate(Cf_d(1:n1sub))

        if(ib_model.eq.1 .and. geometry_name.eq.'AIJ_CaseH') then
            num_profile_points = 5
            allocate(profile_points_x(num_profile_points))
            allocate(profile_points_y(num_profile_points))
            allocate(profile_points_ix(num_profile_points))
            allocate(profile_points_iy(num_profile_points))
            allocate( Mean_z_points(1:n3sub, 1:10, 1:num_profile_points), Variance_z_points(1:n3sub, 1:10, 1:num_profile_points) )
            allocate( Mean_z_points_d(1:n3sub, 1:10, 1:num_profile_points), Variance_z_points_d(1:n3sub, 1:10, 1:num_profile_points) )
        endif  
    
        Mean_y   = real(0.0,rp); Mean_z   = real(0.0,rp);  Variance_y   = real(0.0,rp); Variance_z   = real(0.0,rp);
        Mean_y_d = real(0.0,rp); Mean_z_d = real(0.0,rp);  Variance_y_d = real(0.0,rp); Variance_z_d = real(0.0,rp);

        budget1   = real(0.0,rp); budget2   = real(0.0,rp); budget3   = real(0.0,rp); budget4   = real(0.0,rp);
        budget1_d = real(0.0,rp); budget2_d = real(0.0,rp); budget3_d = real(0.0,rp); budget4_d = real(0.0,rp);

        XY_stat   = real(0.0,rp); XZ_stat   = real(0.0,rp);
        XY_stat_d = real(0.0,rp); XZ_stat_d = real(0.0,rp);

        XYZ_Mean   = real(0.0,rp);
        XYZ_Mean_d = real(0.0,rp);
       
        if(species.eqv..true.) then
            C_stat_y   = real(0.0,rp); C_stat_z   = real(0.0,rp);  
            C_stat_y_d = real(0.0,rp); C_stat_z_d = real(0.0,rp);

            XY_C_stat   = real(0.0,rp);  XZ_C_stat   = real(0.0,rp);
            XY_C_stat_d = real(0.0,rp);  XZ_C_stat_d = real(0.0,rp);

            XYZ_C_Mean   = real(0.0,rp);
            XYZ_C_Mean_d = real(0.0,rp);
        endif

        Cf   = real(0.0,rp);
        Cf_d = real(0.0,rp);

        if(ib_model.eq.1 .and. geometry_name.eq.'AIJ_CaseH') then
            profile_points_x = [real(10.0, rp), real(10.5, rp), real(11.0, rp), real(11.5, rp), real(12.0, rp)]
            profile_points_y = [real( 3.0, rp), real( 3.0, rp), real( 3.0, rp), real( 3.0, rp), real( 3.0, rp)]

            do i = 1, num_profile_points
                profile_points_ix(i) = int(resolution_x * profile_points_x(i)) + 1
                profile_points_iy(i) = int(resolution_y * profile_points_y(i)) + 1
            end do

            Mean_y   = real(0.0,rp); Mean_z   = real(0.0,rp);  Variance_y   = real(0.0,rp); Variance_z   = real(0.0,rp);
            Mean_y_d = real(0.0,rp); Mean_z_d = real(0.0,rp);  Variance_y_d = real(0.0,rp); Variance_z_d = real(0.0,rp);
    
            Mean_z_points     = real(0.0, rp)
            Variance_z_points = real(0.0, rp)
            Mean_z_points_d   = real(0.0, rp)
            Variance_z_points_d = real(0.0, rp)
        endif 

    end subroutine cuda_post_stat_allocation
    
    subroutine cuda_post_stat_data_DtoH
        implicit none

        Mean_y=Mean_y_d; Variance_y=Variance_y_d;
        Mean_z=Mean_z_d; Variance_z=Variance_z_d;

        budget1=budget1_d; budget2=budget2_d; budget3=budget3_d; budget4=budget4_d;

        XY_stat = XY_stat_d;
        XZ_stat = XZ_stat_d;

        XYZ_Mean = XYZ_Mean_d;
        
        if(species.eqv..true.) then
            C_stat_y=C_stat_y_d
            C_stat_z=C_stat_z_d
            XY_C_stat=XY_C_stat_d
            XZ_C_stat=XZ_C_stat_d
            XYZ_C_Mean   = XYZ_C_Mean_d
        endif

        Cf=Cf_d

        if(ib_model.eq.1 .and. geometry_name.eq.'AIJ_CaseH') then
            Mean_z_points = Mean_z_points_d
            Variance_z_points = Variance_z_points_d
        endif

    end subroutine cuda_post_stat_data_DtoH

    subroutine cuda_post_stat_clear
        implicit none

        deallocate( Mean_y  , Mean_z  , Variance_y  , Variance_z   )
        deallocate( Mean_y_d, Mean_z_d, Variance_y_d, Variance_z_d )

        deallocate( budget1  , budget2  , budget3  , budget4   )
        deallocate( budget1_d, budget2_d, budget3_d, budget4_d )

        ! For 2D mean
        deallocate(XY_stat  , XZ_stat  )
        deallocate(XY_stat_d, XZ_stat_d)

        ! For 3D mean
        deallocate(XYZ_Mean  )
        deallocate(XYZ_Mean_d)

        if(species.eqv..true.) then
            deallocate( C_stat_y  , C_stat_z   )
            deallocate( C_stat_y_d, C_stat_z_d )
            deallocate(XY_C_stat  , XZ_C_stat  )
            deallocate(XY_C_stat_d, XZ_C_stat_d)
            deallocate(XYZ_C_Mean  )
            deallocate(XYZ_C_Mean_d)
        endif

        ! For skin friction coefficient
        deallocate(Cf  )
        deallocate(Cf_d)

        if(ib_model.eq.1 .and. geometry_name.eq.'AIJ_CaseH') then
            deallocate(Mean_z_points  , Variance_z_points   )
            deallocate(Mean_z_points_d, Variance_z_points_d )
            
            deallocate(profile_points_x,  profile_points_y )
            deallocate(profile_points_ix, profile_points_iy)
        endif

    end subroutine cuda_post_stat_clear

    subroutine cuda_post_stat_main(U_d,V_d,W_d,P_d,T_d, Mu_d, H_d, C_d)
        use mpi
        implicit none
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: U_d,V_d,W_d,P_d,T_d, Mu_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d
        real(rp), device, dimension( 0:n1sub, 0:n2sub, 0:n3sub, 1:Nps), intent(in) :: C_d

        if(stat_1d.eqv..true.) then
            call cuda_post_stat_1d_y_avg(U_d,V_d,W_d,P_d,T_d, Mu_d, H_d)
            call cuda_post_stat_1d_z_avg(U_d,V_d,W_d,P_d,T_d, Mu_d, H_d)
            ! call cuda_post_stat_1d_z_budget(U_d,V_d,W_d,P_d,T_d)
            call cuda_post_stat_1d_z_points_avg(U_d,V_d,W_d,P_d,T_d, Mu_d, H_d)

            if(species.eqv..true.) then
                call cuda_post_stat_1d_y_avg_c(U_d,V_d,W_d,C_d)
                call cuda_post_stat_1d_z_avg_c(U_d,V_d,W_d,C_d)
            endif
        endif

        if(stat_2d.eqv..true.) then
            call cuda_post_stat_2d_xy_avg(U_d,V_d,W_d,P_d,T_d,Mu_d)
            call cuda_post_stat_2d_xz_avg(U_d,V_d,W_d,P_d,T_d,Mu_d)

            if(species.eqv..true.) then
                call cuda_post_stat_2d_xz_avg_c(C_d)
            endif
        endif

        if(stat_3d.eqv..true.) then
            call cuda_post_stat_3d_avg(U_d,V_d,W_d,P_d,T_d,Mu_d)

            if(species.eqv..true.) then
                call cuda_post_stat_3d_avg_c(C_d)
            endif
        endif

        Time_statistic=Time_statistic+dt

    end subroutine cuda_post_stat_main

    subroutine cuda_post_stat_fileout()

        call cuda_post_stat_data_dtoh

        if(stat_1d.eqv..true.) then
            call cuda_post_stat_1d_y_avg_fileout()
            call cuda_post_stat_1d_z_avg_fileout()
            ! call cuda_post_stat_fileout_budget_Z()
            call cuda_post_stat_1d_z_points_avg_fileout()
            if(species.eqv..true.) then
                call cuda_post_stat_1d_y_avg_c_fileout()
                call cuda_post_stat_1d_z_avg_c_fileout()
            endif
        endif

        if(stat_2d.eqv..true.) then
            call cuda_post_stat_2d_xy_avg_fileout()
            call cuda_post_stat_2d_xz_avg_fileout()

            if(species.eqv..true.) then
               !   call cuda_post_stat_2d_xz_avg_c_fileout()
            endif
        endif

        if(stat_3d.eqv..true.) then
                ! call cuda_Post_fileout_avg_3D()
        endif

    end subroutine cuda_post_stat_fileout

    subroutine cuda_post_stat_Cf_avg(U_d)
        use MPI
        use mpi_topology,     only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        implicit none
        real(rp), device, dimension(0:n1sub,0:n2sub,0:n3sub), intent(in) :: U_d
        real(rp), device, dimension(0:n1sub ):: Cf
        real(rp) :: temp
        
        integer :: i,j,k, ierr
    
        Cf = real(0.0,rp)
    
        !$acc parallel loop collapse(1) private(temp)
        do i=1,n1sub
            temp = real(0.0,rp)
                if(comm_1d_x2%myrank==0) then
                    !$acc loop collapse(1) reduction(+: temp)
                    do k=1,n3sub
                        temp = temp +( U_d(i,2,k)       - U_d(i,1,k)    )/(dx2_d(1)*real(0.5,rp))
                    enddo
                endif

            ! Upper plate
            selectcase(problem_num)
            case(0)
                if(comm_1d_x2%myrank==comm_1d_x2%nprocs-1) then
                    !$acc loop collapse(1) reduction(+: temp)
                    do k=1,n3sub
                        temp = temp +( U_d(i,n2sub-1,k) - U_d(i,n2sub,k))/(dx2_d(n2sub-1)*real(0.5,rp))
                    enddo
                endif
            case(1)
                if(comm_1d_x2%myrank==comm_1d_x2%nprocs-1) then
                    !$acc loop collapse(1) reduction(+: temp)
                    do k=1,n3sub
                        temp = temp +( U_d(i,n2sub-1,k) - U_d(i,n2sub,k))/(dx2_d(n2sub-1)*real(0.5,rp))
                    enddo
                endif
            end select

            Cf(i)=temp/real(n3sub,rp)
        enddo

        !$acc parallel loop collapse(1)
        do i=1,n1sub
    
            selectcase(problem_num)
            case (0)
                Cf(i) =  ( Cf(i) ) / real(0.5,rp) * Nu
            case (1)
                Cf(i) =  ( Cf(i) ) / real(0.5,rp) * Nu
            case (2)
                Cf(i) =  ( Cf(i) ) / real(0.5,rp) * Nu
            end select
    
            Cf_d(i) = ( Cf_d(i)*Time_statistic + Cf(i)*dt ) / (Time_statistic+dt)
        enddo
    
    end subroutine cuda_post_stat_Cf_avg

    subroutine cuda_post_stat_1d_y_avg(U_d, V_d, W_d, P_d, T_d, Mu_d, H_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use mpi_topology  ,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        implicit none
    
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: U_d, V_d, W_d, P_d, T_d, Mu_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d
    
        ! <<< 공간 평균을 담을 임시 변수들
        real(rp) :: U_m, V_m, W_m, T_m, P_m, Mu_m
        real(rp) :: U2_m, V2_m, W2_m, T2_m
        real(rp) :: UV_m, UW_m, VW_m, UT_m, VT_m, WT_m
    
        real(rp) :: Ug, Vg, Wg, Tg, Pg, Mug
        integer  :: n1s, n1e, n3s, n3e
        real(rp) :: NumPoints
        integer  :: i, im, j, jm, k, km
    
        n1s=n1msub/2 ; n3s=1
        n1e=n1sub    ; n3e=n3sub
        NumPoints = real((n3e-n3s+1)*(n1e-n1s+1),rp)
    
        ! <<< 루프 통합: 1, 2차 모멘트를 한 번에 계산
        !$acc parallel loop collapse(1) &
        !$acc& private(jm, Ug, Vg, Wg, Tg, Pg, Mug) &
        !$acc& private(U_m, V_m, W_m, T_m, P_m, Mu_m, U2_m, V2_m, W2_m, T2_m) &
        !$acc& private(UV_m, UW_m, VW_m, UT_m, VT_m, WT_m)
        Do j= 1, n2sub
            jm=j-1
            ! 임시 변수 초기화
            U_m =real(0.0,rp); V_m =real(0.0,rp); W_m =real(0.0,rp); T_m =real(0.0,rp); P_m =real(0.0,rp); Mu_m=real(0.0,rp)
            U2_m=real(0.0,rp); V2_m=real(0.0,rp); W2_m=real(0.0,rp); T2_m=real(0.0,rp)
            UV_m=real(0.0,rp); UW_m=real(0.0,rp); VW_m=real(0.0,rp); UT_m=real(0.0,rp); VT_m=real(0.0,rp); WT_m=real(0.0,rp)
    
            !$acc loop collapse(2) &
            !$acc& reduction(+:U_m, V_m, W_m, T_m, P_m, Mu_m, U2_m, V2_m, W2_m, T2_m) &
            !$acc& reduction(+:UV_m, UW_m, VW_m, UT_m, VT_m, WT_m) &
            !$acc& private(im, km, Ug, Vg, Wg, Tg, Pg, Mug)
            do k= n3s, n3e
            do i= n1s, n1e
                km=k-1;  im=i-1
    
                Ug   = calc_Ug_d ( U_d, i, j, k, jm, km)
                Vg   = calc_Vg_d ( V_d, i, j, k, km, im)
                Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
                Tg   = calc_C2g_d( T_d, i, j, k, im, jm, km)
                Pg   = calc_C2g_d( P_d, i, j, k, im, jm, km)
                Mug  = calc_C2g_d(Mu_d, i, j, k, im, jm, km)
    
                ! 1차 모멘트 (평균의 재료)
                U_m  = U_m  + Ug
                V_m  = V_m  + Vg
                W_m  = W_m  + Wg
                T_m  = T_m  + Tg
                P_m  = P_m  + Pg
                Mu_m = Mu_m + Mug
    
                ! 2차 모멘트 (대각 성분 - 제곱의 평균 재료)
                U2_m = U2_m + Ug*Ug
                V2_m = V2_m + Vg*Vg
                W2_m = W2_m + Wg*Wg
                T2_m = T2_m + Tg*Tg
    
                ! 2차 모멘트 (비대각 성분 - 곱의 평균 재료)
                UV_m = UV_m + Ug*Vg
                UW_m = UW_m + Ug*Wg
                VW_m = VW_m + Vg*Wg
                UT_m = UT_m + Ug*Tg
                VT_m = VT_m + Vg*Tg
                WT_m = WT_m + Wg*Wg
            enddo
            enddo
            
            ! 공간 합계를 공간 평균으로 변환
            U_m=U_m/NumPoints; V_m=V_m/NumPoints; W_m=W_m/NumPoints; T_m=T_m/NumPoints; P_m=P_m/NumPoints; Mu_m=Mu_m/NumPoints
            U2_m=U2_m/NumPoints; V2_m=V2_m/NumPoints; W2_m=W2_m/NumPoints; T2_m=T2_m/NumPoints
            UV_m=UV_m/NumPoints; UW_m=UW_m/NumPoints; VW_m=VW_m/NumPoints; UT_m=UT_m/NumPoints; VT_m=VT_m/NumPoints; WT_m=WT_m/NumPoints
    
            ! <<< 시간 누적 평균 업데이트
            ! Mean_y_d는 1차 모멘트와 대각 2차 모멘트(<u^2>) 저장
            Mean_y_d(j,1) = ( Mean_y_d(j,1) * Time_statistic +  U_m  * dt) / (Time_statistic+dt)
            Mean_y_d(j,2) = ( Mean_y_d(j,2) * Time_statistic +  V_m  * dt) / (Time_statistic+dt)
            Mean_y_d(j,3) = ( Mean_y_d(j,3) * Time_statistic +  W_m  * dt) / (Time_statistic+dt)
            Mean_y_d(j,4) = ( Mean_y_d(j,4) * Time_statistic +  T_m  * dt) / (Time_statistic+dt)
            Mean_y_d(j,5) = ( Mean_y_d(j,5) * Time_statistic +  P_m  * dt) / (Time_statistic+dt)
            Mean_y_d(j,6) = ( Mean_y_d(j,6) * Time_statistic +  Mu_m * dt) / (Time_statistic+dt)
            Mean_y_d(j,7) = ( Mean_y_d(j,7) * Time_statistic +  U2_m * dt) / (Time_statistic+dt)
            Mean_y_d(j,8) = ( Mean_y_d(j,8) * Time_statistic +  V2_m * dt) / (Time_statistic+dt)
            Mean_y_d(j,9) = ( Mean_y_d(j,9) * Time_statistic +  W2_m * dt) / (Time_statistic+dt)
            Mean_y_d(j,10)= ( Mean_y_d(j,10)* Time_statistic +  T2_m * dt) / (Time_statistic+dt)
    
            ! <<< Variance_y_d는 비대각 2차 모멘트(<uv>) 저장 (배열의 역할 재정의)
            Variance_y_d(j,1) = real(0.0,rp) ! 사용 안 함
            Variance_y_d(j,2) = real(0.0,rp) ! 사용 안 함
            Variance_y_d(j,3) = real(0.0,rp) ! 사용 안 함
            Variance_y_d(j,4) = ( Variance_y_d(j,4) * Time_statistic + UV_m * dt) / (Time_statistic+dt)
            Variance_y_d(j,5) = ( Variance_y_d(j,5) * Time_statistic + UW_m * dt) / (Time_statistic+dt)
            Variance_y_d(j,6) = ( Variance_y_d(j,6) * Time_statistic + VW_m * dt) / (Time_statistic+dt)
            Variance_y_d(j,7) = ( Variance_y_d(j,7) * Time_statistic + UT_m * dt) / (Time_statistic+dt)
            Variance_y_d(j,8) = ( Variance_y_d(j,8) * Time_statistic + VT_m * dt) / (Time_statistic+dt)
            Variance_y_d(j,9) = ( Variance_y_d(j,9) * Time_statistic + WT_m * dt) / (Time_statistic+dt)
            Variance_y_d(j,10)= real(0.0,rp) ! T2m은 Mean_y_d(j,10)에 저장
        enddo
    
    end subroutine cuda_post_stat_1d_y_avg

    subroutine cuda_post_stat_1d_z_avg(U_d, V_d, W_d, P_d, T_d, Mu_d, H_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use mpi_topology  ,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        implicit none
    
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: U_d, V_d, W_d, P_d, T_d, Mu_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d
    
        ! <<< 공간 평균을 담을 임시 변수들
        real(rp) :: U_m, V_m, W_m, T_m, P_m, Mu_m
        real(rp) :: U2_m, V2_m, W2_m, T2_m
        real(rp) :: UV_m, UW_m, VW_m, UT_m, VT_m, WT_m
    
        real(rp) :: Ug, Vg, Wg, Tg, Pg, Mug
        integer  :: n1s, n1e, n2s, n2e
        real(rp) :: NumPoints
        integer  :: i, im, j, jm, k, km
    
        ! ! AIJ-case L
        n1s=int(resolution_x*real(20.0,rp))+1  ; n2s=int(resolution_y*real(10.0,rp))+1
        n1e=int(resolution_x*real(20.0,rp))+1  ; n2e=int(resolution_y*real(10.0,rp))+1
        NumPoints = real((n2e-n2s+1)*(n1e-n1s+1),rp)
    
        ! <<< 루프 통합: 1, 2차 모멘트를 한 번에 계산
        !$acc parallel loop collapse(1) &
        !$acc& private(km, Ug, Vg, Wg, Tg, Pg, Mug) &
        !$acc& private(U_m, V_m, W_m, T_m, P_m, Mu_m, U2_m, V2_m, W2_m, T2_m) &
        !$acc& private(UV_m, UW_m, VW_m, UT_m, VT_m, WT_m)
        Do k= 1, n3sub
            km=k-1
            ! 임시 변수 초기화
            U_m =real(0.0,rp); V_m =real(0.0,rp); W_m =real(0.0,rp); T_m =real(0.0,rp); P_m =real(0.0,rp); Mu_m=real(0.0,rp)
            U2_m=real(0.0,rp); V2_m=real(0.0,rp); W2_m=real(0.0,rp); T2_m=real(0.0,rp)
            UV_m=real(0.0,rp); UW_m=real(0.0,rp); VW_m=real(0.0,rp); UT_m=real(0.0,rp); VT_m=real(0.0,rp); WT_m=real(0.0,rp)
    
            !$acc loop collapse(2) &
            !$acc& reduction(+:U_m, V_m, W_m, T_m, P_m, Mu_m, U2_m, V2_m, W2_m, T2_m) &
            !$acc& reduction(+:UV_m, UW_m, VW_m, UT_m, VT_m, WT_m) &
            !$acc& private(im, jm, Ug, Vg, Wg, Tg, Pg, Mug)
            do j= n2s, n2e
            do i= n1s, n1e
                jm=j-1; im=i-1
    
                Ug   = calc_Ug_d ( U_d, i, j, k, jm, km)
                Vg   = calc_Vg_d ( V_d, i, j, k, km, im)
                Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
                Tg   = calc_C2g_d( T_d, i, j, k, im, jm, km)
                Pg   = calc_C2g_d( P_d, i, j, k, im, jm, km)
                Mug  = calc_C2g_d(Mu_d, i, j, k, im, jm, km)
    
                ! 1차 모멘트 (평균의 재료)
                U_m  = U_m  + Ug
                V_m  = V_m  + Vg
                W_m  = W_m  + Wg
                T_m  = T_m  + Tg
                P_m  = P_m  + Pg
                Mu_m = Mu_m + Mug
    
                ! 2차 모멘트 (대각 성분 - 제곱의 평균 재료)
                U2_m = U2_m + Ug*Ug
                V2_m = V2_m + Vg*Vg
                W2_m = W2_m + Wg*Wg
                T2_m = T2_m + Tg*Tg
    
                ! 2차 모멘트 (비대각 성분 - 곱의 평균 재료)
                UV_m = UV_m + Ug*Vg
                UW_m = UW_m + Ug*Wg
                VW_m = VW_m + Vg*Wg
                UT_m = UT_m + Ug*Tg
                VT_m = VT_m + Vg*Tg
                WT_m = WT_m + Wg*Wg
            enddo
            enddo
    
            ! 공간 합계를 공간 평균으로 변환
            U_m=U_m/NumPoints; V_m=V_m/NumPoints; W_m=W_m/NumPoints; T_m=T_m/NumPoints; P_m=P_m/NumPoints; Mu_m=Mu_m/NumPoints
            U2_m=U2_m/NumPoints; V2_m=V2_m/NumPoints; W2_m=W2_m/NumPoints; T2_m=T2_m/NumPoints
            UV_m=UV_m/NumPoints; UW_m=UW_m/NumPoints; VW_m=VW_m/NumPoints; UT_m=UT_m/NumPoints; VT_m=VT_m/NumPoints; WT_m=WT_m/NumPoints
    
            ! <<< 시간 누적 평균 업데이트
            ! Mean_z_d는 1차 모멘트와 대각 2차 모멘트(<u^2>) 저장
            Mean_z_d(k,1) = ( Mean_z_d(k,1) * Time_statistic +  U_m  * dt) / (Time_statistic+dt)
            Mean_z_d(k,2) = ( Mean_z_d(k,2) * Time_statistic +  V_m  * dt) / (Time_statistic+dt)
            Mean_z_d(k,3) = ( Mean_z_d(k,3) * Time_statistic +  W_m  * dt) / (Time_statistic+dt)
            Mean_z_d(k,4) = ( Mean_z_d(k,4) * Time_statistic +  T_m  * dt) / (Time_statistic+dt)
            Mean_z_d(k,5) = ( Mean_z_d(k,5) * Time_statistic +  P_m  * dt) / (Time_statistic+dt)
            Mean_z_d(k,6) = ( Mean_z_d(k,6) * Time_statistic +  Mu_m * dt) / (Time_statistic+dt)
            Mean_z_d(k,7) = ( Mean_z_d(k,7) * Time_statistic +  U2_m * dt) / (Time_statistic+dt)
            Mean_z_d(k,8) = ( Mean_z_d(k,8) * Time_statistic +  V2_m * dt) / (Time_statistic+dt)
            Mean_z_d(k,9) = ( Mean_z_d(k,9) * Time_statistic +  W2_m * dt) / (Time_statistic+dt)
            Mean_z_d(k,10)= ( Mean_z_d(k,10)* Time_statistic +  T2_m * dt) / (Time_statistic+dt)
    
            ! <<< Variance_z_d는 비대각 2차 모멘트(<uv>) 저장 (배열의 역할 재정의)
            Variance_z_d(k,1) = real(0.0,rp) ! 사용 안 함
            Variance_z_d(k,2) = real(0.0,rp) ! 사용 안 함
            Variance_z_d(k,3) = real(0.0,rp) ! 사용 안 함
            Variance_z_d(k,4) = ( Variance_z_d(k,4) * Time_statistic + UV_m * dt) / (Time_statistic+dt)
            Variance_z_d(k,5) = ( Variance_z_d(k,5) * Time_statistic + UW_m * dt) / (Time_statistic+dt)
            Variance_z_d(k,6) = ( Variance_z_d(k,6) * Time_statistic + VW_m * dt) / (Time_statistic+dt)
            Variance_z_d(k,7) = ( Variance_z_d(k,7) * Time_statistic + UT_m * dt) / (Time_statistic+dt)
            Variance_z_d(k,8) = ( Variance_z_d(k,8) * Time_statistic + VT_m * dt) / (Time_statistic+dt)
            Variance_z_d(k,9) = ( Variance_z_d(k,9) * Time_statistic + WT_m * dt) / (Time_statistic+dt)
            Variance_z_d(k,10)= real(0.0,rp) ! T2m은 Mean_z_d(k,10)에 저장
        enddo
    
    end subroutine cuda_post_stat_1d_z_avg

    subroutine cuda_post_stat_1d_z_points_avg(U_d, V_d, W_d, P_d, T_d, Mu_d, H_d)
        use cudafor
        implicit none
    
        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: U_d, V_d, W_d, P_d, T_d, Mu_d
        integer , device, dimension(-1:,-1:,-1:), intent(in) :: H_d

        real(rp) :: Ug, Vg, Wg, Tg, Pg, Mug
        integer :: i, im, j, jm, k, km, p

        !$acc parallel loop collapse(2) &
        !$acc& private(i, j, im, jm, km, Ug, Vg, Wg, Tg, Pg, Mug)
        do p = 1, num_profile_points
        do k = 1, n3sub
            km = k - 1
            i = profile_points_ix(p)
            j = profile_points_iy(p)
            im = i - 1
            jm = j - 1

            Ug  = calc_Ug_d ( U_d, i, j, k, jm, km)
            Vg  = calc_Vg_d ( V_d, i, j, k, km, im)
            Wg  = calc_Wg_d ( W_d, i, j, k, im, jm)
            Tg  = calc_C2g_d( T_d, i, j, k, im, jm, km)
            Pg  = calc_C2g_d( P_d, i, j, k, im, jm, km)
            Mug = calc_C2g_d(Mu_d, i, j, k, im, jm, km)

            ! 시간 누적 평균 업데이트
            Mean_z_points_d(k, 1, p) = ( Mean_z_points_d(k, 1, p) * Time_statistic +  Ug       * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 2, p) = ( Mean_z_points_d(k, 2, p) * Time_statistic +  Vg       * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 3, p) = ( Mean_z_points_d(k, 3, p) * Time_statistic +  Wg       * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 4, p) = ( Mean_z_points_d(k, 4, p) * Time_statistic +  Tg       * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 5, p) = ( Mean_z_points_d(k, 5, p) * Time_statistic +  Pg       * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 6, p) = ( Mean_z_points_d(k, 6, p) * Time_statistic +  Mug      * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 7, p) = ( Mean_z_points_d(k, 7, p) * Time_statistic +  Ug*Ug    * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 8, p) = ( Mean_z_points_d(k, 8, p) * Time_statistic +  Vg*Vg    * dt) / (Time_statistic+dt)
            Mean_z_points_d(k, 9, p) = ( Mean_z_points_d(k, 9, p) * Time_statistic +  Wg*Wg    * dt) / (Time_statistic+dt)
            Mean_z_points_d(k,10, p) = ( Mean_z_points_d(k,10, p) * Time_statistic +  Tg*Tg    * dt) / (Time_statistic+dt)

            Variance_z_points_d(k, 4, p) = ( Variance_z_points_d(k, 4, p) * Time_statistic + Ug*Vg * dt) / (Time_statistic+dt)
            Variance_z_points_d(k, 5, p) = ( Variance_z_points_d(k, 5, p) * Time_statistic + Ug*Wg * dt) / (Time_statistic+dt)
            Variance_z_points_d(k, 6, p) = ( Variance_z_points_d(k, 6, p) * Time_statistic + Vg*Wg * dt) / (Time_statistic+dt)
            Variance_z_points_d(k, 7, p) = ( Variance_z_points_d(k, 7, p) * Time_statistic + Ug*Tg * dt) / (Time_statistic+dt)
            Variance_z_points_d(k, 8, p) = ( Variance_z_points_d(k, 8, p) * Time_statistic + Vg*Tg * dt) / (Time_statistic+dt)
            Variance_z_points_d(k, 9, p) = ( Variance_z_points_d(k, 9, p) * Time_statistic + Wg*Tg * dt) / (Time_statistic+dt)
        end do
        end do

    end subroutine cuda_post_stat_1d_z_points_avg

    subroutine cuda_post_stat_1d_z_budget(U_d,V_d,W_d,P_d,T_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use mpi_topology  ,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: U_d, V_d, W_d, P_d, T_d

        real(rp) :: UUavg_tmp, VVavg_tmp, WWavg_tmp, UVavg_tmp, UWavg_tmp, VWavg_tmp, UTavg_tmp, TTavg_tmp
        real(rp) :: UUUavg_tmp, VVVavg_tmp, WWWavg_tmp, UUVavg_tmp, UUWavg_tmp, UVVavg_tmp, UWWavg_tmp, VVWavg_tmp, VWWavg_tmp, UVWavg_tmp
        real(rp) :: DUUavg_tmp, DVVavg_tmp, DWWavg_tmp, DUVavg_tmp, DUWavg_tmp, DVWavg_tmp
        real(rp) :: PUXavg_tmp, PVYavg_tmp, PWZavg_tmp, PUYavg_tmp, PUZavg_tmp, PVZavg_tmp
        real(rp) :: Ug, Vg, Wg, Tg, Pg, Mug
        real(rp) :: Ugp, Ugm, Vgp, Vgm, Wgp, Wgm, U1, U2, V1, V2, W1, W2
        real(rp) :: dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz
        real(rp) :: dudx1, dudx2, dvdy1, dvdy2, dwdz1, dwdz2
        real(rp) :: P1, P2, P3, P4, P12, P34
        real(rp) :: dpdx, dpdy, dpdz

        integer  :: n1s, n1e, n2s, n2e
        real(rp) :: NumPoints
        integer  :: i, im, j, jm, k, km

        n1s=int(resolution_x*real(0.0,rp))+1 ; n2s=int(resolution_y*real(0.0,rp))+1
        n1e=int(resolution_x*real(L1,rp))    ; n2e=int(resolution_y*real(L2,rp))

        NumPoints = real((n2e-n2s+1)*(n1e-n1s+1),rp)

        !Standard deviation profile
        !$acc parallel loop collapse(1) private(km, UUavg_tmp, VVavg_tmp, WWavg_tmp, UVavg_tmp, UWavg_tmp, VWavg_tmp, UTavg_tmp, TTavg_tmp)
        Do k= 1, n3sub
            km=k-1
            UUavg_tmp =real(0.0,rp)
            VVavg_tmp =real(0.0,rp)
            WWavg_tmp =real(0.0,rp)
            UVavg_tmp =real(0.0,rp)
            UWavg_tmp =real(0.0,rp)
            VWavg_tmp =real(0.0,rp)
            UTavg_tmp =real(0.0,rp)
            TTavg_tmp =real(0.0,rp)

            !$acc loop collapse(2) reduction(+:UUavg_tmp, VVavg_tmp, WWavg_tmp, UVavg_tmp, UWavg_tmp, VWavg_tmp, UTavg_tmp, TTavg_tmp) &
            !$acc private(im, jm, Ug, Vg, Wg, Tg)
            do j= n2s, n2e
            do i= n1s, n1e
                jm=j-1; im=i-1

                Ug   = calc_Ug_d ( U_d, i, j, k, jm, km) 
                Vg   = calc_Vg_d ( V_d, i, j, k, km, im) 
                Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
                Tg   = calc_C2g_d( T_d, i, j, k, im, jm, km)

                UUavg_tmp = UUavg_tmp + (Ug)*(Ug) / NumPoints
                VVavg_tmp = VVavg_tmp + (Vg)*(Vg) / NumPoints
                WWavg_tmp = WWavg_tmp + (Wg)*(Wg) / NumPoints
                UVavg_tmp = UVavg_tmp + (Ug)*(Vg) / NumPoints
                UWavg_tmp = UWavg_tmp + (Ug)*(Wg) / NumPoints
                VWavg_tmp = VWavg_tmp + (Vg)*(Wg) / NumPoints
                UTavg_tmp = UTavg_tmp + (Ug)*(Tg) / NumPoints
                TTavg_tmp = TTavg_tmp + (Tg)*(Tg) / NumPoints
            enddo
            enddo

            budget1_d(k,1) = ( budget1_d(k,1) * Time_statistic + UUavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,2) = ( budget1_d(k,2) * Time_statistic + VVavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,3) = ( budget1_d(k,3) * Time_statistic + WWavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,4) = ( budget1_d(k,4) * Time_statistic + UVavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,5) = ( budget1_d(k,5) * Time_statistic + UWavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,6) = ( budget1_d(k,6) * Time_statistic + VWavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,7) = ( budget1_d(k,7) * Time_statistic + UTavg_tmp * dt) / (Time_statistic+dt)
            budget1_d(k,8) = ( budget1_d(k,8) * Time_statistic + TTavg_tmp * dt) / (Time_statistic+dt)
        enddo

        !UUU average
        !$acc parallel loop collapse(1) private(km, UUUavg_tmp, VVVavg_tmp, WWWavg_tmp, UUVavg_tmp, UUWavg_tmp, UVVavg_tmp, UWWavg_tmp, VVWavg_tmp, VWWavg_tmp, UVWavg_tmp)
        Do k= 1, n3sub
            km=k-1
            UUUavg_tmp =real(0.0,rp)
            VVVavg_tmp =real(0.0,rp)
            WWWavg_tmp =real(0.0,rp)
            UUVavg_tmp =real(0.0,rp)
            UUWavg_tmp =real(0.0,rp)
            UVVavg_tmp =real(0.0,rp)
            UWWavg_tmp =real(0.0,rp)
            VVWavg_tmp =real(0.0,rp)
            VWWavg_tmp =real(0.0,rp)
            UVWavg_tmp =real(0.0,rp)

            !$acc loop collapse(2) reduction(+:UUUavg_tmp, VVVavg_tmp, WWWavg_tmp, UUVavg_tmp, UUWavg_tmp, UVVavg_tmp, UWWavg_tmp, VVWavg_tmp, VWWavg_tmp, UVWavg_tmp) &
            !$acc private(im, jm, Ug, Vg, Wg)
            do j= n2s, n2e
            do i= n1s, n1e
                jm=j-1; im=i-1

                Ug   = calc_Ug_d ( U_d, i, j, k, jm, km) 
                Vg   = calc_Vg_d ( V_d, i, j, k, km, im) 
                Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)

                UUUavg_tmp = UUUavg_tmp + Ug*Ug*Ug / NumPoints
                VVVavg_tmp = VVVavg_tmp + Vg*Vg*Vg / NumPoints
                WWWavg_tmp = WWWavg_tmp + Wg*Wg*Wg / NumPoints
                UUVavg_tmp = UUVavg_tmp + Ug*Ug*Vg / NumPoints
                UUWavg_tmp = UUWavg_tmp + Ug*Ug*Wg / NumPoints
                UVVavg_tmp = UVVavg_tmp + Ug*Vg*Vg / NumPoints
                UWWavg_tmp = UWWavg_tmp + Ug*Wg*Wg / NumPoints
                VVWavg_tmp = VVWavg_tmp + Vg*Vg*Wg / NumPoints
                VWWavg_tmp = VWWavg_tmp + Vg*Wg*Wg / NumPoints
                UVWavg_tmp = UVWavg_tmp + Ug*Vg*Wg / NumPoints
            enddo
            enddo

            budget2_d(k, 1) = ( budget2_d(k, 1) * Time_statistic + UUUavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 2) = ( budget2_d(k, 2) * Time_statistic + VVVavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 3) = ( budget2_d(k, 3) * Time_statistic + WWWavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 4) = ( budget2_d(k, 4) * Time_statistic + UUVavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 5) = ( budget2_d(k, 5) * Time_statistic + UUWavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 6) = ( budget2_d(k, 6) * Time_statistic + UVVavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 7) = ( budget2_d(k, 7) * Time_statistic + UWWavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 8) = ( budget2_d(k, 8) * Time_statistic + VVWavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k, 9) = ( budget2_d(k, 9) * Time_statistic + VWWavg_tmp * dt) / (Time_statistic+dt)
            budget2_d(k,10) = ( budget2_d(k,10) * Time_statistic + UVWavg_tmp * dt) / (Time_statistic+dt)
        enddo

        !DUDX**2 average
        !$acc parallel loop collapse(1) private(km, DUUavg_tmp, DVVavg_tmp, DWWavg_tmp, DUVavg_tmp, DUWavg_tmp, DVWavg_tmp)
        Do k= 1, n3sub
            km=k-1
            DUUavg_tmp =real(0.0,rp)
            DVVavg_tmp =real(0.0,rp)
            DWWavg_tmp =real(0.0,rp)
            DUVavg_tmp =real(0.0,rp)
            DUWavg_tmp =real(0.0,rp)
            DVWavg_tmp =real(0.0,rp)

            !$acc loop collapse(2) reduction(+:DUUavg_tmp, DVVavg_tmp, DWWavg_tmp, DUVavg_tmp, DUWavg_tmp, DVWavg_tmp) &
            !$acc private(im, jm, Ug, Vg, Wg, Ugp, Vgp, Wgp, Ugm, Vgm, Wgm) &
            !$acc private(dudx1, dudx2, U1, U2) &
            !$acc private(dvdy1, dvdy2, V1, V2) &
            !$acc private(dwdz1, dwdz2, W1, W2) &
            !$acc private(dudx, dudy, dudz) &
            !$acc private(dvdx, dvdy, dvdz) &
            !$acc private(dwdx, dwdy, dwdz)
            do j= n2s, n2e
            do i= n1s, n1e
                jm=j-1; im=i-1

                Ugp  = calc_Ug_d(U_d, i+1, j, k, jm, km)
                Ug   = calc_Ug_d(U_d, i  , j, k, jm, km)
                Ugm  = calc_Ug_d(U_d, i-1, j, k, jm, km)
                Vgp  = calc_Vg_d(V_d, i, j+1, k, km, im) 
                Vg   = calc_Vg_d(V_d, i, j  , k, km, im) 
                Vgm  = calc_Vg_d(V_d, i, j-1, k, km, im) 
                Wgp  = calc_Wg_d(W_d, i, j, k+1, im, jm)
                Wg   = calc_Wg_d(W_d, i, j, k  , im, jm)
                Wgm  = calc_Wg_d(W_d, i, j, k-1, im, jm)
    
                dudx1 = (Ugp-Ug)/dx1_d(i); dudx2 = (Ug-Ugm)/dx1_d(im)
                dudx = (dx1_d(im)*dudx1 + dx1_d(i)*dudx2)/2/dmx1_d(i)

                U1 = (U_d(i,j ,k)*dx3_d(km) + U_d(i,j ,km)*dx3_d(k))/2/dmx3_d(k)
                U2 = (U_d(i,jm,k)*dx3_d(km) + U_d(i,jm,km)*dx3_d(k))/2/dmx3_d(k)
                dudy = (U1-U2)/dmx2_d(j)

                U1 = (U_d(i,j,k )*dx2_d(jm) + U_d(i,jm,k )*dx2_d(j))/2/dmx2_d(j)
                U2 = (U_d(i,j,km)*dx2_d(jm) + U_d(i,jm,km)*dx2_d(j))/2/dmx2_d(j)
                dudz = (U1-U2)/dmx3_d(k)
    

                V1 = (V_d(i ,j,k)*dx3_d(km) + V_d(i ,j,km)*dx3_d(k))/2/dmx3_d(k)
                V2 = (V_d(im,j,k)*dx3_d(km) + V_d(im,j,km)*dx3_d(k))/2/dmx3_d(k)
                dvdx = (V1-V2)/dmx1_d(i)

                dvdy1 = (Vgp-Vg)/dx2_d(j); dvdy2 = (Vg-Vgm)/dx2_d(jm);
                dvdy = (dx2_d(jm)*dvdy1 + dx2_d(j)*dvdy2)/2/dmx2_d(j)

                V1 = (V_d(i,j,k )*dx1_d(im) + V_d(im,j,k )*dx1_d(i))/2/dmx1_d(i)
                V2 = (V_d(i,j,km)*dx1_d(im) + V_d(im,j,km)*dx1_d(i))/2/dmx1_d(i)
                dvdz = (V1-V2)/dmx3_d(k)
    

                W1 = (W_d(i ,j,k)*dx2_d(jm) + W_d(i ,jm,k)*dx2_d(j))/2/dmx2_d(j)
                W2 = (W_d(im,j,k)*dx2_d(jm) + W_d(im,jm,k)*dx2_d(j))/2/dmx2_d(j)
                dwdx = (W1-W2)/dmx1_d(i)

                W1 = (W_d(i,j ,k)*dx1_d(im) + W_d(im,j ,k)*dx1_d(i))/2/dmx1_d(i)
                W2 = (W_d(i,jm,k)*dx1_d(im) + W_d(im,jm,k)*dx1_d(i))/2/dmx1_d(i)
                dwdy = (W1-W2)/dmx2_d(j)

                dwdz1 = (Wgp-Wg)/dx3_d(k); dwdz2 = (Wg-Wgm)/dx3_d(km);
                dwdz = (dx3_d(km)*dwdz1 + dx3_d(k)*dwdz2)/2/dmx3_d(k)

                DUUavg_tmp = DUUavg_tmp + (dudx*dudx + dudy*dudy + dudz*dudz) / NumPoints
                DVVavg_tmp = DVVavg_tmp + (dvdx*dvdx + dvdy*dvdy + dvdz*dvdz) / NumPoints
                DWWavg_tmp = DWWavg_tmp + (dwdx*dwdx + dwdy*dwdy + dwdz*dwdz) / NumPoints
                DUVavg_tmp = DUVavg_tmp + (dudx*dvdx + dudy*dvdy + dudz*dvdz) / NumPoints
                DUWavg_tmp = DUWavg_tmp + (dudx*dwdx + dudy*dwdy + dudz*dwdz) / NumPoints
                DVWavg_tmp = DVWavg_tmp + (dvdx*dwdx + dvdy*dwdy + dvdz*dwdz) / NumPoints
            enddo
            enddo

            budget3_d(k,1) = ( budget3_d(k,1) * Time_statistic + DUUavg_tmp * dt) / (Time_statistic+dt)
            budget3_d(k,2) = ( budget3_d(k,2) * Time_statistic + DVVavg_tmp * dt) / (Time_statistic+dt)
            budget3_d(k,3) = ( budget3_d(k,3) * Time_statistic + DWWavg_tmp * dt) / (Time_statistic+dt)
            budget3_d(k,4) = ( budget3_d(k,4) * Time_statistic + DUVavg_tmp * dt) / (Time_statistic+dt)
            budget3_d(k,5) = ( budget3_d(k,5) * Time_statistic + DUWavg_tmp * dt) / (Time_statistic+dt)
            budget3_d(k,6) = ( budget3_d(k,6) * Time_statistic + DVWavg_tmp * dt) / (Time_statistic+dt)
        enddo

        !udpdx average
        !$acc parallel loop collapse(1) private(km, PUXavg_tmp, PVYavg_tmp, PWZavg_tmp, PUYavg_tmp, PUZavg_tmp, PVZavg_tmp)
        Do k= 1, n3sub
            km=k-1
            PUXavg_tmp =real(0.0,rp)
            PVYavg_tmp =real(0.0,rp)
            PWZavg_tmp =real(0.0,rp)
            PUYavg_tmp =real(0.0,rp)
            PUZavg_tmp =real(0.0,rp)
            PVZavg_tmp =real(0.0,rp)

            !$acc loop collapse(2) reduction(+:PUXavg_tmp, PVYavg_tmp, PWZavg_tmp, PUYavg_tmp, PUZavg_tmp, PVZavg_tmp) &
            !$acc private(im, jm, Ug, Vg, Wg, P1, P2, P3, P4, P12, P34, dpdx, dpdy, dpdz)
            do j= n2s, n2e
            do i= n1s, n1e
                jm=j-1; im=i-1

                Ug   = calc_Ug_d(U_d, i, j, k, jm, km) 
                Vg   = calc_Vg_d(V_d, i, j, k, km, im) 
                Wg   = calc_Wg_d(W_d, i, j, k, im, jm)
    
                P1   = (P_d(im,j ,k)*dx3_d(km) + P_d(im,j ,km)*dx3_d(k))/2/dmx3_d(k)
                P2   = (P_d(im,jm,k)*dx3_d(km) + P_d(im,jm,km)*dx3_d(k))/2/dmx3_d(k)
                P3   = (P_d(i ,j ,k)*dx3_d(km) + P_d(i ,j ,km)*dx3_d(k))/2/dmx3_d(k)
                P4   = (P_d(i ,jm,k)*dx3_d(km) + P_d(i ,jm,km)*dx3_d(k))/2/dmx3_d(k)
                P12  = (P1*dx2_d(jm) + P2*dx2_d(j))/2/dmx2_d(j)
                P34  = (P3*dx2_d(jm) + P4*dx2_d(j))/2/dmx2_d(j)
                dpdx = (P34-P12)/dmx1_d(i)
    
                P1   = (P_d(i ,jm,k)*dx3_d(km) + P_d(i ,jm,km)*dx3_d(k))/2/dmx3_d(k)
                P2   = (P_d(im,jm,k)*dx3_d(km) + P_d(im,jm,km)*dx3_d(k))/2/dmx3_d(k)
                P3   = (P_d(i ,j ,k)*dx3_d(km) + P_d(i ,j ,km)*dx3_d(k))/2/dmx3_d(k)
                P4   = (P_d(im,j ,k)*dx3_d(km) + P_d(im,j ,km)*dx3_d(k))/2/dmx3_d(k)
                P12  = (P1*dx1_d(im) + P2*dx1_d(i))/2/dmx1_d(i)
                P34  = (P3*dx1_d(im) + P4*dx1_d(i))/2/dmx1_d(i)
                dpdy = (P34-P12)/dmx2_d(j)
    
                P1   = (P_d(i,j ,km)*dx1_d(im) + P_d(im,j ,km)*dx1_d(i))/2/dmx1_d(i)
                P2   = (P_d(i,jm,km)*dx1_d(im) + P_d(im,jm,km)*dx1_d(i))/2/dmx1_d(i)
                P3   = (P_d(i,j ,k )*dx1_d(im) + P_d(im,j ,k )*dx1_d(i))/2/dmx1_d(i)
                P4   = (P_d(i,jm,k )*dx1_d(im) + P_d(im,jm,k )*dx1_d(i))/2/dmx1_d(i)
                P12  = (P1*dx2_d(jm) + P2*dx2_d(j))/2/dmx2_d(j)
                P34  = (P3*dx2_d(jm) + P4*dx2_d(j))/2/dmx2_d(j)
                dpdz = (P34-P12)/dmx3_d(k)

                PUXavg_tmp = PUXavg_tmp + (Ug*dpdx + Ug*dpdx) / NumPoints
                PVYavg_tmp = PVYavg_tmp + (Vg*dpdy + Vg*dpdy) / NumPoints
                PWZavg_tmp = PWZavg_tmp + (Wg*dpdz + Wg*dpdz) / NumPoints
                PUYavg_tmp = PUYavg_tmp + (Ug*dpdy + Vg*dpdx) / NumPoints
                PUZavg_tmp = PUZavg_tmp + (Ug*dpdz + Wg*dpdx) / NumPoints
                PVZavg_tmp = PVZavg_tmp + (Vg*dpdz + Wg*dpdx) / NumPoints
            enddo
            enddo

            budget4_d(k,1) = ( budget4_d(k,1) * Time_statistic + PUXavg_tmp * dt) / (Time_statistic+dt)
            budget4_d(k,2) = ( budget4_d(k,2) * Time_statistic + PVYavg_tmp * dt) / (Time_statistic+dt)
            budget4_d(k,3) = ( budget4_d(k,3) * Time_statistic + PWZavg_tmp * dt) / (Time_statistic+dt)
            budget4_d(k,4) = ( budget4_d(k,4) * Time_statistic + PUYavg_tmp * dt) / (Time_statistic+dt)
            budget4_d(k,5) = ( budget4_d(k,5) * Time_statistic + PUZavg_tmp * dt) / (Time_statistic+dt)
            budget4_d(k,6) = ( budget4_d(k,6) * Time_statistic + PVZavg_tmp * dt) / (Time_statistic+dt)
        enddo

    end subroutine cuda_post_stat_1d_z_budget

    subroutine cuda_post_stat_2d_xy_avg(U_d,V_d,W_d,P_d,T_d,Mu_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use mpi_topology  ,  only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        implicit none
        real(rp), device, dimension( 0:n1sub  , 0:n2sub  , 0:n3sub  ), intent(in) :: U_d,V_d,W_d,P_d,T_d,Mu_d

        integer  :: i, im, j, jm, k, km, Z_location_g, k_start_g, k_end_g
        real(rp) :: Ug, Vg, Wg, Pg, Tg, Mug

        Z_location_g = 12
        z_location   = 1
        xy_avg_out_rank = 999

        k_start_g = n3msub * (comm_1d_x3%myrank) + 1
        k_end_g   = n3msub * (comm_1d_x3%myrank) + n3msub

        if((z_location_g.ge.k_start_g).and.(z_location_g.le.k_end_g)) then
            Z_location = z_location_g - comm_1d_x3%myrank*n3msub
            xy_avg_out_rank = myrank
        endif

        k = Z_location

        !Mean profile
        !$acc parallel loop collapse(2) private(Ug, Vg, Wg, Tg, Pg, Mug, km, jm, im)
        Do j= 1, n2sub
        Do i= 1, n1sub
            km = k-1
            jm = j-1
            im = i-1

            Ug   = calc_Ug_d ( U_d, i, j, k, jm, km) 
            Vg   = calc_Vg_d ( V_d, i, j, k, km, im) 
            Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
            Pg   = calc_C2g_d( P_d, i, j, k, im, jm, km)
            Tg   = calc_C2g_d( T_d, i, j, k, im, jm, km)
            Mug  = calc_C2g_d(Mu_d, i, j, k, im, jm, km)

            XY_stat_d(i,j,1) = ( XY_stat_d(i,j,1) * Time_statistic + Ug  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,2) = ( XY_stat_d(i,j,2) * Time_statistic + Vg  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,3) = ( XY_stat_d(i,j,3) * Time_statistic + Wg  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,4) = ( XY_stat_d(i,j,4) * Time_statistic + Pg  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,5) = ( XY_stat_d(i,j,5) * Time_statistic + Tg  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,6) = ( XY_stat_d(i,j,6) * Time_statistic + Mug  * dt) / (Time_statistic+dt)
        
            XY_stat_d(i,j,7) = ( XY_stat_d(i,j,7) * Time_statistic + Ug*Ug  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,8) = ( XY_stat_d(i,j,8) * Time_statistic + Vg*Vg  * dt) / (Time_statistic+dt)
            XY_stat_d(i,j,9) = ( XY_stat_d(i,j,9) * Time_statistic + Wg*Wg  * dt) / (Time_statistic+dt)
        enddo
        enddo

    end subroutine cuda_post_stat_2d_xy_avg

    subroutine cuda_post_stat_2d_xz_avg(U_d,V_d,W_d,P_d,T_d,Mu_d)
        use cuda_subdomain,  only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none
        real(rp), device, dimension( 0:n1sub  , 0:n2sub  , 0:n3sub  ), intent(in) :: U_d,V_d,W_d,P_d,T_d,Mu_d

        integer  :: i, im, j, jm, k, km
        real(rp) :: Ug, Vg, Wg, Pg, Tg, Mug

        Y_location = n2msub/2 + 1
        j = Y_location

        !$acc parallel loop collapse(2) private(Ug, Vg, Wg, Tg, Pg, Mug, km, jm, im)
        Do k= 1, n3sub
        Do i= 1, n1sub
            km = k-1
            jm = j-1
            im = i-1

            Ug   = calc_Ug_d ( U_d, i, j, k, jm, km) 
            Vg   = calc_Vg_d ( V_d, i, j, k, km, im) 
            Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
            Pg   = calc_C2g_d( P_d, i, j, k, im, jm, km)
            Tg   = calc_C2g_d( T_d, i, j, k, im, jm, km)
            Mug = calc_C2g_d(Mu_d, i, j, k, im, jm, km)

            !Mean profile
            XZ_stat_d(i,k,1) = ( XZ_stat_d(i,k,1) * Time_statistic + Ug  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,2) = ( XZ_stat_d(i,k,2) * Time_statistic + Vg  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,3) = ( XZ_stat_d(i,k,3) * Time_statistic + Wg  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,4) = ( XZ_stat_d(i,k,4) * Time_statistic + Pg  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,5) = ( XZ_stat_d(i,k,5) * Time_statistic + Tg  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,6) = ( XZ_stat_d(i,k,6) * Time_statistic + Mug  * dt) / (Time_statistic+dt)
            !Varaiance profile
            XZ_stat_d(i,k,7) = ( XZ_stat_d(i,k,7) * Time_statistic + Ug*Ug  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,8) = ( XZ_stat_d(i,k,8) * Time_statistic + Vg*Vg  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,9) = ( XZ_stat_d(i,k,9) * Time_statistic + Wg*Wg  * dt) / (Time_statistic+dt)
            XZ_stat_d(i,k,10) = ( XZ_stat_d(i,k,10) * Time_statistic + Tg*Tg  * dt) / (Time_statistic+dt)
        enddo
        enddo

    end subroutine cuda_post_stat_2d_xz_avg

    subroutine cuda_post_stat_3d_avg(U_d,V_d,W_d,P_d,T_d,Mu_d)
        implicit none

        real(rp), device, dimension(0:n1sub, 0:n2sub, 0:n3sub), intent(in) :: U_d,V_d,W_d,P_d,T_d,Mu_d

        integer  :: i, im, j, jm, k, km,ip, jp, kp
        real(rp) :: Ug, Vg, Wg, Pg, Tg, Mug, Usqg, Vsqg, Wsqg, Tsqg, edr_temp
        real(rp) :: Ugp, Ugm, Vgp, Vgm, Wgp, Wgm, U1, U2, V1, V2, W1, W2
        real(rp) :: dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz
        real(rp) :: dudx1, dudx2, dvdy1, dvdy2, dwdz1, dwdz2

        !Mean profile
        !$acc parallel loop collapse(3) private(Ug, Vg, Wg, Pg, Tg, Mug, Usqg, Vsqg, Wsqg, Tsqg, edr_temp, im, jm, km, ip, jp, kp) &
        !$acc private(Ugp, Vgp, Wgp, Ugm, Vgm, Wgm) &
        !$acc private(dudx1, dudx2, U1, U2) &
        !$acc private(dvdy1, dvdy2, V1, V2) &
        !$acc private(dwdz1, dwdz2, W1, W2) &
        !$acc private(dudx, dudy, dudz) &
        !$acc private(dvdx, dvdy, dvdz) &
        !$acc private(dwdx, dwdy, dwdz)
        Do k= 1, n3msub
        Do j= 1, n2msub
        Do i= 1, n1msub
            km = k-1; kp = k+1;
            jm = j-1; jp = j+1;
            im = i-1; ip = i+1;

            Ug  = calc_Ug_d ( U_d, i, j, k, jm, km) 
            Vg  = calc_Vg_d ( V_d, i, j, k, km, im) 
            Wg  = calc_Wg_d ( W_d, i, j, k, im, jm)
            Pg  = calc_C2g_d( P_d, i, j, k, im, jm, km)
            Tg  = calc_C2g_d( T_d, i, j, k, im, jm, km)
            Mug = calc_C2g_d(Mu_d, i, j, k, im, jm, km)
            Usqg = Ug*Ug
            Vsqg = Vg*Vg
            Wsqg = Wg*Wg
            Tsqg = Tg*Tg

            Ugp  = calc_Ug_d(U_d, ip, j, k, jm, km)
            Ugm  = calc_Ug_d(U_d, im, j, k, jm, km)
            Vgp  = calc_Vg_d(V_d, i, jp, k, km, im) 
            Vgm  = calc_Vg_d(V_d, i, jm, k, km, im) 
            Wgp  = calc_Wg_d(W_d, i, j, kp, im, jm)
            Wgm  = calc_Wg_d(W_d, i, j, km, im, jm)

            dudx1 = (Ugp-Ug)/dx1_d(i); dudx2 = (Ug-Ugm)/dx1_d(im)
            dudx = (dx1_d(im)*dudx1 + dx1_d(i)*dudx2)/2/dmx1_d(i)

            U1 = (U_d(i,j ,k)*dx3_d(km) + U_d(i,j ,km)*dx3_d(k))/2/dmx3_d(k)
            U2 = (U_d(i,jm,k)*dx3_d(km) + U_d(i,jm,km)*dx3_d(k))/2/dmx3_d(k)
            dudy = (U1-U2)/dmx2_d(j)

            U1 = (U_d(i,j,k )*dx2_d(jm) + U_d(i,jm,k )*dx2_d(j))/2/dmx2_d(j)
            U2 = (U_d(i,j,km)*dx2_d(jm) + U_d(i,jm,km)*dx2_d(j))/2/dmx2_d(j)
            dudz = (U1-U2)/dmx3_d(k)


            V1 = (V_d(i ,j,k)*dx3_d(km) + V_d(i ,j,km)*dx3_d(k))/2/dmx3_d(k)
            V2 = (V_d(im,j,k)*dx3_d(km) + V_d(im,j,km)*dx3_d(k))/2/dmx3_d(k)
            dvdx = (V1-V2)/dmx1_d(i)

            dvdy1 = (Vgp-Vg)/dx2_d(j); dvdy2 = (Vg-Vgm)/dx2_d(jm);
            dvdy = (dx2_d(jm)*dvdy1 + dx2_d(j)*dvdy2)/2/dmx2_d(j)

            V1 = (V_d(i,j,k )*dx1_d(im) + V_d(im,j,k )*dx1_d(i))/2/dmx1_d(i)
            V2 = (V_d(i,j,km)*dx1_d(im) + V_d(im,j,km)*dx1_d(i))/2/dmx1_d(i)
            dvdz = (V1-V2)/dmx3_d(k)


            W1 = (W_d(i ,j,k)*dx2_d(jm) + W_d(i ,jm,k)*dx2_d(j))/2/dmx2_d(j)
            W2 = (W_d(im,j,k)*dx2_d(jm) + W_d(im,jm,k)*dx2_d(j))/2/dmx2_d(j)
            dwdx = (W1-W2)/dmx1_d(i)

            W1 = (W_d(i,j ,k)*dx1_d(im) + W_d(im,j ,k)*dx1_d(i))/2/dmx1_d(i)
            W2 = (W_d(i,jm,k)*dx1_d(im) + W_d(im,jm,k)*dx1_d(i))/2/dmx1_d(i)
            dwdy = (W1-W2)/dmx2_d(j)

            dwdz1 = (Wgp-Wg)/dx3_d(k); dwdz2 = (Wg-Wgm)/dx3_d(km);
            dwdz = (dx3_d(km)*dwdz1 + dx3_d(k)*dwdz2)/2/dmx3_d(k)

            edr_temp = dudx**2 + dvdy**2 + dwdz**2 + 0.5*(dudy + dvdx)**2 + 0.5*(dudz + dwdx)**2 + 0.5*(dvdz + dwdy)**2

            XYZ_Mean_d(i,j,k,1 ) = ( XYZ_Mean_d(i,j,k,1 ) * Time_statistic + Ug   * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,2 ) = ( XYZ_Mean_d(i,j,k,2 ) * Time_statistic + Vg   * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,3 ) = ( XYZ_Mean_d(i,j,k,3 ) * Time_statistic + Wg   * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,4 ) = ( XYZ_Mean_d(i,j,k,4 ) * Time_statistic + Tg   * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,5 ) = ( XYZ_Mean_d(i,j,k,5 ) * Time_statistic + Pg   * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,6 ) = ( XYZ_Mean_d(i,j,k,6 ) * Time_statistic + Mug  * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,7 ) = ( XYZ_Mean_d(i,j,k,7 ) * Time_statistic + Usqg * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,8 ) = ( XYZ_Mean_d(i,j,k,8 ) * Time_statistic + Vsqg * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,9 ) = ( XYZ_Mean_d(i,j,k,9 ) * Time_statistic + Wsqg * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,10) = ( XYZ_Mean_d(i,j,k,10) * Time_statistic + Tsqg * dt) / (Time_statistic+dt)

            XYZ_Mean_d(i,j,k,11) = ( XYZ_Mean_d(i,j,k,11) * Time_statistic + dudx * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,12) = ( XYZ_Mean_d(i,j,k,12) * Time_statistic + dudy * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,13) = ( XYZ_Mean_d(i,j,k,13) * Time_statistic + dudz * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,14) = ( XYZ_Mean_d(i,j,k,14) * Time_statistic + dvdx * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,15) = ( XYZ_Mean_d(i,j,k,15) * Time_statistic + dvdy * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,16) = ( XYZ_Mean_d(i,j,k,16) * Time_statistic + dvdz * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,17) = ( XYZ_Mean_d(i,j,k,17) * Time_statistic + dwdx * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,18) = ( XYZ_Mean_d(i,j,k,18) * Time_statistic + dwdy * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,19) = ( XYZ_Mean_d(i,j,k,19) * Time_statistic + dwdz * dt) / (Time_statistic+dt)
            XYZ_Mean_d(i,j,k,20) = ( XYZ_Mean_d(i,j,k,20) * Time_statistic + edr_temp  * dt) / (Time_statistic+dt)
        enddo
        enddo
        enddo

    end subroutine cuda_post_stat_3d_avg

    subroutine cuda_post_stat_1d_y_avg_c(U_d, V_d, W_d, C_d)
        implicit none
    
        real(rp), device, dimension( 0:n1sub, 0:n2sub, 0:n3sub       ), intent(in) :: U_d, V_d, W_d
        real(rp), device, dimension( 0:n1sub, 0:n2sub, 0:n3sub, 1:Nps), intent(in) :: C_d
    
        real(rp) :: Cmean_tmp, C2mean_tmp, CUmean_tmp, CVmean_tmp, CWmean_tmp
        real(rp) :: Ug, Vg, Wg, Cg
    
        integer  :: n1s, n1e, n3s, n3e
        real(rp) :: NumPoints
        integer  :: i, im, j, jm, k, km, sp
    
        n1s=n1msub/2 ; n3s=1
        n1e=n1sub    ; n3e=n3sub
    
        NumPoints = real((n3e-n3s+1)*(n1e-n1s+1),rp)
    
        !Mean profile
        do sp= 1,Nps
        !$acc parallel loop collapse(1) private(jm, Cmean_tmp, C2mean_tmp, CUmean_tmp, CVmean_tmp, CWmean_tmp)
        Do j= 1, n2sub
            jm=j-1
    
            Cmean_tmp = real(0.0,rp)
            C2mean_tmp= real(0.0,rp)
            CUmean_tmp= real(0.0,rp)
            CVmean_tmp= real(0.0,rp)
            CWmean_tmp= real(0.0,rp)
    
            !$acc loop collapse(2) reduction(+:Cmean_tmp, C2mean_tmp, CUmean_tmp, CVmean_tmp, CWmean_tmp) &
            !$acc private(im, km, Ug, Vg, Wg, Cg)
            do k= n3s, n3e
            do i= n1s, n1e
                km=k-1;  im=i-1   
            
                Ug   = calc_Ug_d ( U_d, i, j, k, jm, km) 
                Vg   = calc_Vg_d ( V_d, i, j, k, km, im) 
                Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
                Cg   = calc_C2g_d( C_d(:,:,:,sp), i, j, k, im, jm, km)
    
                Cmean_tmp  =  Cmean_tmp + Cg    / NumPoints
                C2mean_tmp =  C2mean_tmp+ Cg*Cg / NumPoints
                CUmean_tmp =  CUmean_tmp+ Cg*Ug / NumPoints
                CVmean_tmp =  CVmean_tmp+ Cg*Vg / NumPoints
                CWmean_tmp =  CWmean_tmp+ Cg*Wg / NumPoints
            enddo
            enddo
    
            C_stat_y_d(j,sp,1) = ( C_stat_y_d(j,sp,1) * Time_statistic +  Cmean_tmp  * dt) / (Time_statistic+dt)
            C_stat_y_d(j,sp,2) = ( C_stat_y_d(j,sp,2) * Time_statistic +  C2mean_tmp * dt) / (Time_statistic+dt)
            C_stat_y_d(j,sp,3) = ( C_stat_y_d(j,sp,3) * Time_statistic +  CUmean_tmp * dt) / (Time_statistic+dt)
            C_stat_y_d(j,sp,4) = ( C_stat_y_d(j,sp,4) * Time_statistic +  CVmean_tmp * dt) / (Time_statistic+dt)
            C_stat_y_d(j,sp,5) = ( C_stat_y_d(j,sp,5) * Time_statistic +  CWmean_tmp * dt) / (Time_statistic+dt)
        enddo
        enddo
    
    end subroutine cuda_post_stat_1d_y_avg_c

    subroutine cuda_post_stat_1d_z_avg_c(U_d, V_d, W_d, C_d)
        implicit none
    
        real(rp), device, dimension( 0:n1sub, 0:n2sub, 0:n3sub       ), intent(in) :: U_d, V_d, W_d
        real(rp), device, dimension( 0:n1sub, 0:n2sub, 0:n3sub, 1:Nps), intent(in) :: C_d
    
        real(rp) :: Cmean_tmp, C2mean_tmp, CUmean_tmp, CVmean_tmp, CWmean_tmp
        real(rp) :: Ug, Vg, Wg, Cg
    
        integer  :: n1s, n1e, n2s, n2e
        real(rp) :: NumPoints
        integer  :: i, im, j, jm, k, km, sp
    
        n1s=n1msub/2 ; n2s=1
        n1e=n1sub    ; n2e=n2sub
    
        NumPoints = real((n2e-n2s+1)*(n1e-n1s+1),rp)
    
        !Mean profile
        do sp= 1,Nps
        !$acc parallel loop collapse(1) private(km, Cmean_tmp, C2mean_tmp, CUmean_tmp, CVmean_tmp, CWmean_tmp)
        Do k= 1, n3sub
            km=k-1
    
            Cmean_tmp = real(0.0,rp)
            C2mean_tmp= real(0.0,rp)
            CUmean_tmp= real(0.0,rp)
            CVmean_tmp= real(0.0,rp)
            CWmean_tmp= real(0.0,rp)
    
            !$acc loop collapse(2) reduction(+:Cmean_tmp, C2mean_tmp, CUmean_tmp, CVmean_tmp, CWmean_tmp) &
            !$acc private(im, jm, Ug, Vg, Wg, Cg)
            do j= n2s, n2e
            do i= n1s, n1e
                jm=j-1;  im=i-1   
            
                Ug   = calc_Ug_d ( U_d, i, j, k, jm, km) 
                Vg   = calc_Vg_d ( V_d, i, j, k, km, im) 
                Wg   = calc_Wg_d ( W_d, i, j, k, im, jm)
                Cg   = calc_C2g_d( C_d(:,:,:,sp), i, j, k, im, jm, km)
    
                Cmean_tmp  =  Cmean_tmp + Cg    / NumPoints
                C2mean_tmp =  C2mean_tmp+ Cg*Cg / NumPoints
                CUmean_tmp =  CUmean_tmp+ Cg*Ug / NumPoints
                CVmean_tmp =  CVmean_tmp+ Cg*Vg / NumPoints
                CWmean_tmp =  CWmean_tmp+ Cg*Wg / NumPoints
            enddo
            enddo
    
            C_stat_z_d(k,sp,1) = ( C_stat_z_d(k,sp,1) * Time_statistic +  Cmean_tmp  * dt) / (Time_statistic+dt)
            C_stat_z_d(k,sp,2) = ( C_stat_z_d(k,sp,2) * Time_statistic +  C2mean_tmp * dt) / (Time_statistic+dt)
            C_stat_z_d(k,sp,3) = ( C_stat_z_d(k,sp,3) * Time_statistic +  CUmean_tmp * dt) / (Time_statistic+dt)
            C_stat_z_d(k,sp,4) = ( C_stat_z_d(k,sp,4) * Time_statistic +  CVmean_tmp * dt) / (Time_statistic+dt)
            C_stat_z_d(k,sp,5) = ( C_stat_z_d(k,sp,5) * Time_statistic +  CWmean_tmp * dt) / (Time_statistic+dt)
        enddo
        enddo
    
    end subroutine cuda_post_stat_1d_z_avg_c

    subroutine cuda_post_stat_2d_xy_avg_c(C_d)
        implicit none
        real(rp), device, dimension( 0:n1sub  , 0:n2sub  , 0:n3sub , 1:Nps  ), intent(in) :: C_d
    
        integer  :: i, im, j, jm, k, km, sp
        real(rp) :: Cg
    
        ! Z_location = n3msub/2
        k = Z_location
    
        !Mean profile
        do sp= 1, Nps
        !$acc parallel loop collapse(2) private(Cg, km, jm, im)
        Do j= 1, n2sub
        Do i= 1, n1sub
            km = k-1
            jm = j-1
            im = i-1
    
            Cg   = calc_C2g_d( C_d(:,:,:,sp), i, j, k, im, jm, km)
    
            XY_C_stat_d(i,j,sp,1) = ( XY_C_stat_d(i,j,sp,1) * Time_statistic + Cg    * dt) / (Time_statistic+dt)
            XY_C_stat_d(i,j,sp,2) = ( XY_C_stat_d(i,j,sp,2) * Time_statistic + Cg*Cg * dt) / (Time_statistic+dt)
        enddo
        enddo
        enddo
    
    end subroutine cuda_post_stat_2d_xy_avg_c
    
    subroutine cuda_post_stat_2d_xz_avg_c(C_d)
        implicit none
        real(rp), device, dimension( 0:n1sub  , 0:n2sub  , 0:n3sub , 1:Nps  ), intent(in) :: C_d
    
        integer  :: i, im, j, jm, k, km, sp
        real(rp) :: Cg
    
        Y_location = n2msub/2 + 1
        j = Y_location
    
        do sp= 1, Nps
        !Mean profile
        !$acc parallel loop collapse(2) private(Cg, km, jm, im)
        Do k= 1, n3sub
        Do i= 1, n1sub
            km = k-1
            jm = j-1
            im = i-1
    
            Cg   = calc_C2g_d( C_d(:,:,:,sp), i, j, k, im, jm, km)
    
            XZ_C_stat_d(i,k,sp,1) = ( XZ_C_stat_d(i,k,sp,1) * Time_statistic + Cg    * dt) / (Time_statistic+dt)
            XZ_C_stat_d(i,k,sp,2) = ( XZ_C_stat_d(i,k,sp,2) * Time_statistic + Cg*Cg * dt) / (Time_statistic+dt)
        enddo
        enddo
        enddo
    
    end subroutine cuda_post_stat_2d_xz_avg_c
    
    subroutine cuda_post_stat_3d_avg_c(C_d)
        implicit none
    
        real(rp), device, dimension( 0:n1sub  , 0:n2sub  , 0:n3sub , 1:Nps  ), intent(in) :: C_d
    
        integer  :: i, im, j, jm, k, km, sp
        real(rp) :: Cg, Csqg
    
        !Mean profile
        do sp= 1, Nps
        !$acc parallel loop collapse(3) private(Cg, Csqg, im, jm, km)
        Do k= 1, n3msub
        Do j= 1, n2msub
        Do i= 1, n1msub
            km = k-1
            jm = j-1
            im = i-1
    
            Cg   = calc_C2g_d( C_d(:,:,:,sp), i, j, k, im, jm, km)
            Csqg = Cg*Cg
    
            XYZ_C_Mean_d(i,j,k,sp,1 ) = ( XYZ_C_Mean_d(i,j,k,sp,1 ) * Time_statistic + Cg   * dt) / (Time_statistic+dt)
            XYZ_C_Mean_d(i,j,k,sp,2 ) = ( XYZ_C_Mean_d(i,j,k,sp,2 ) * Time_statistic + Csqg * dt) / (Time_statistic+dt)
          
        enddo
        enddo
        enddo
        enddo
    
    end subroutine cuda_post_stat_3d_avg_c

    subroutine cuda_post_stat_Cf_avg_fileout()
        use mpi_subdomain,  only : x1
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi
        implicit none
        integer :: i,j,k
        integer :: ierr

        integer :: var
        character(len=10) :: varname
        real(rp), dimension(1:n1sub), pointer :: varmean(:)
        real(rp), dimension(1:n1sub)          :: varmean_z, varmean_y
        real(rp), dimension(1:n1   )          :: varmean_all
        integer , dimension( : ), allocatable :: sendcounts, displs

        character(len=128) :: filename_skinfriction

        ! 각 프로세스에서 보낼 데이터의 개수를 지정
        allocate(sendcounts(comm_1d_x1%nprocs))
        sendcounts = n1sub

        ! 각 프로세스에서 수집될 데이터의 변위를 계산
        allocate(displs(comm_1d_x1%nprocs))
        displs(1) = 0
        do i = 2, comm_1d_x1%mpi_comm
            displs(i) = displs(i-1) + sendcounts(i-1) - 1 ! 'N1' in former core and  '1' in the next core is same grid 
        end do

        varname = 'Cf'
        varmean => Cf

        call MPI_Allreduce(varmean  , varmean_y, n1sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        call MPI_Allreduce(varmean_y, varmean_z, n1sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x3%mpi_comm, ierr)
        nullify(varmean)
        varmean_z(:) = varmean_z(:)/real(comm_1d_x3%nprocs,rp)

        selectcase (trim(problem))
        case ('RBC')
            varmean_z(:) =  ( varmean_z(:) ) / real(2.0,rp)
        case ('Channel-periodic')
            varmean_z(:) =  ( varmean_z(:) ) / real(2.0,rp)
        case ('UBL')
            varmean_z(:) =  ( varmean_z(:) ) / real(1.0,rp)
        end select

        call MPI_Gatherv(varmean_z, n1sub, MPI_REAL_TYPE, varmean_all, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x1%mpi_comm, ierr)
        varmean_all(1) = varmean_all(2)
        varmean_all(n1)= varmean_all(n1m)

        if(myrank==0) then
            filename_skinfriction='Cf_coefficient'
            open(unit=myrank,file=trim(dir_statistics)//trim(filename_skinfriction)//'.plt')
            write(myrank,*) 'VARIABLES="x","Cf"'
            do i=1,n1
                write(myrank,'(2E18.10)') x1_g(i), varmean_all(i)
            enddo
            close(myrank)
        endif

    end subroutine cuda_post_stat_Cf_avg_fileout

    subroutine cuda_post_stat_1d_y_avg_fileout()
        use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi_subdomain,   only : x2_g, n2
        use mpi
        implicit none
        integer, parameter :: FILE_UNIT_OFFSET = 20 ! <<< 안전한 파일 유닛을 위한 오프셋
        integer :: j,l,ierr
    
        real(rp), dimension(1:n2sub) :: Var
        real(rp), dimension(1:n2sub) :: Var_x, Var_z
        real(rp), dimension(1:n2   ) :: Var_Mean_Recv, Var_Variance_Recv
        real(rp), allocatable, dimension(:,:) :: Var_Mean_all, Var_Variance_all
        integer , allocatable, dimension(:)   :: sendcounts, displs
    
        ! <<< '제평평제' 계산을 위한 변수들
        real(rp) :: Um, Vm, Wm, Tm, Pm, Mum
        real(rp) :: U2m, V2m, W2m, T2m
        real(rp) :: Urms, Vrms, Wrms, Trms
        real(rp) :: UVm, UWm, VWm, UTm, VTm, WTm
        real(rp) :: uv_cov, uw_cov, vw_cov, ut_cov, vt_cov, wt_cov
    
        ! --- MPI 통신 파트 (기존과 거의 동일) ---
        allocate(sendcounts(comm_1d_x2%nprocs))
        sendcounts = n2sub
        allocate(displs(comm_1d_x2%nprocs))
        displs(1) = 0
        do j = 2, comm_1d_x2%nprocs
            displs(j) = displs(j-1) + sendcounts(j-1) - 1
        end do
    
        ! 1. Mean_y (1차 모멘트 + 대각 2차 모멘트) 취합
        allocate(Var_Mean_all(1:n2,1:10))
        do l=1,10
            Var(1:n2sub) = Mean_y(1:n2sub,l)
            call MPI_Allreduce(Var  , Var_x, n2sub, MPI_REAL8, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_z, n2sub, MPI_REAL8, MPI_SUM, comm_1d_x3%mpi_comm, ierr)
            Var_z(1:n2sub) = Var_z(1:n2sub) / real(comm_1d_x1%nprocs*comm_1d_x3%nprocs,rp)
            call MPI_Gatherv(Var_z, n2sub, MPI_REAL8, Var_Mean_Recv, sendcounts, displs, MPI_REAL8, 0, comm_1d_x2%mpi_comm, ierr)
            if (myrank == 0) Var_Mean_all(1:n2,l) = Var_Mean_Recv(1:n2)
        enddo
    
        ! 2. Variance_y (비대각 2차 모멘트) 취합
        allocate(Var_Variance_all(1:n2,1:10))
        do l=1,10
            Var(1:n2sub) = Variance_y(1:n2sub,l)
            call MPI_Allreduce(Var  , Var_x, n2sub, MPI_REAL8, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_z, n2sub, MPI_REAL8, MPI_SUM, comm_1d_x3%mpi_comm, ierr)
            Var_z(1:n2sub) = Var_z(1:n2sub) / real(comm_1d_x1%nprocs*comm_1d_x3%nprocs,rp)
            call MPI_Gatherv(Var_z, n2sub, MPI_REAL8, Var_Variance_Recv, sendcounts, displs, MPI_REAL8, 0, comm_1d_x2%mpi_comm, ierr)
            if (myrank == 0) Var_Variance_all(1:n2,l) = Var_Variance_Recv(1:n2)
        enddo
        
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
    
        ! --- 최종 계산 및 파일 출력 (rank 0에서만 수행) ---
        if(comm_1d_x2%myrank == 0) then ! <<< y축 방향의 root rank에서만 출력
            ! <<< 안전한 파일 유닛 사용 및 변수명 헤더 수정
            open(FILE_UNIT_OFFSET + myrank, file=trim(dir_statistics)//'03_1D_Y_profiles.plt')
            write(FILE_UNIT_OFFSET + myrank,'(A)') 'variables="y", "Um", "Vm", "Wm", "Tm", "Pm", "Mum", "Urms", "Vrms", "Wrms", "Trms", "uv_cov", "uw_cov", "vw_cov", "ut_cov", "vt_cov", "wt_cov"'
            
            do j = 1, n2
                ! 1. 저장된 최종 모멘트 값들을 가져오기
                Um = Var_Mean_all(j, 1); Vm = Var_Mean_all(j, 2); Wm = Var_Mean_all(j, 3)
                Tm = Var_Mean_all(j, 4); Pm = Var_Mean_all(j, 5); Mum= Var_Mean_all(j, 6)
                U2m= Var_Mean_all(j, 7); V2m= Var_Mean_all(j, 8); W2m= Var_Mean_all(j, 9); T2m= Var_Mean_all(j, 10)
    
                UVm = Var_Variance_all(j, 4); UWm = Var_Variance_all(j, 5); VWm = Var_Variance_all(j, 6)
                UTm = Var_Variance_all(j, 7); VTm = Var_Variance_all(j, 8); WTm = Var_Variance_all(j, 9)
    
                ! 2. '제평평제' 공식으로 최종 통계량 계산
                Urms = sqrt(max(real(0.0,rp), U2m - Um*Um))
                Vrms = sqrt(max(real(0.0,rp), V2m - Vm*Vm))
                Wrms = sqrt(max(real(0.0,rp), W2m - Wm*Wm))
                Trms = sqrt(max(real(0.0,rp), T2m - Tm*Tm))
    
                uv_cov = UVm - Um*Vm
                uw_cov = UWm - Um*Wm
                vw_cov = VWm - Vm*Wm
                ut_cov = UTm - Um*Tm
                vt_cov = VTm - Vm*Tm
                wt_cov = WTm - Wm*Tm
                
                ! 3. 파일에 최종 결과 쓰기
                write(FILE_UNIT_OFFSET + myrank, '(17E16.8)') x2_g(j), Um, Vm, Wm, Tm, Pm, Mum, Urms, Vrms, Wrms, Trms, uv_cov, uw_cov, vw_cov, ut_cov, vt_cov, wt_cov
            enddo
            close(FILE_UNIT_OFFSET + myrank)
        endif
    
        deallocate(Var_Mean_all, Var_Variance_all, sendcounts, displs)
    end subroutine cuda_post_stat_1d_y_avg_fileout

    subroutine cuda_post_stat_1d_z_avg_fileout()
        use mpi_topology,    only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi_subdomain,   only : x3_g, n3
        use mpi
        implicit none
        integer, parameter :: FILE_UNIT_OFFSET = 20 ! <<< 안전한 파일 유닛을 위한 오프셋
        integer :: k,l,ierr
    
        real(rp), dimension(1:n3sub) :: Var
        real(rp), dimension(1:n3sub) :: Var_x, Var_y
        real(rp), dimension(1:n3   ) :: Var_Mean_Recv, Var_Variance_Recv
        real(rp), allocatable, dimension(:,:) :: Var_Mean_all, Var_Variance_all
        integer , allocatable, dimension(:)   :: sendcounts, displs
        
        ! <<< '제평평제' 계산을 위한 변수들
        real(rp) :: Um, Vm, Wm, Tm, Pm, Mum
        real(rp) :: U2m, V2m, W2m, T2m
        real(rp) :: Urms, Vrms, Wrms, Trms
        real(rp) :: UVm, UWm, VWm, UTm, VTm, WTm
        real(rp) :: uv_cov, uw_cov, vw_cov, ut_cov, vt_cov, wt_cov
    
        ! --- MPI 통신 파트 (기존과 거의 동일) ---
        allocate(sendcounts(comm_1d_x3%nprocs))
        sendcounts = n3sub
        allocate(displs(comm_1d_x3%nprocs))
        displs(1) = 0
        do k = 2, comm_1d_x3%nprocs
            displs(k) = displs(k-1) + sendcounts(k-1) - 1
        end do
    
        ! 1. Mean_z (1차 모멘트 + 대각 2차 모멘트) 취합
        allocate(Var_Mean_all(1:n3,1:10))
        do l=1,10
            Var(1:n3sub) = Mean_z(1:n3sub,l)
            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
            Var_y(1:n3sub) = Var_y(1:n3sub) / real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            call MPI_Gatherv(Var_y, n3sub, MPI_REAL8, Var_Mean_Recv, sendcounts, displs, MPI_REAL8, 0, comm_1d_x3%mpi_comm, ierr)
            if (myrank == 0) Var_Mean_all(1:n3,l) = Var_Mean_Recv(1:n3)
        enddo
    
        ! 2. Variance_z (비대각 2차 모멘트) 취합
        allocate(Var_Variance_all(1:n3,1:10))
        do l=1,10
            Var(1:n3sub) = Variance_z(1:n3sub,l)
            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
            Var_y(1:n3sub) = Var_y(1:n3sub) / real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            call MPI_Gatherv(Var_y, n3sub, MPI_REAL8, Var_Variance_Recv, sendcounts, displs, MPI_REAL8, 0, comm_1d_x3%mpi_comm, ierr)
            if (myrank == 0) Var_Variance_all(1:n3,l) = Var_Variance_Recv(1:n3)
        enddo
        
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
    
        ! --- 최종 계산 및 파일 출력 (rank 0에서만 수행) ---
        if(myrank == 0) then
            open(FILE_UNIT_OFFSET + myrank, file=trim(dir_statistics)//'03_1D_Z_profiles.plt',position='append')
            write(FILE_UNIT_OFFSET + myrank,'(A)') 'variables="z", "Um", "Vm", "Wm", "Tm", "Pm", "Mum", "Urms", "Vrms", "Wrms", "Trms", "uv_cov", "uw_cov", "vw_cov", "ut_cov", "vt_cov", "wt_cov"'
            write(FILE_UNIT_OFFSET + myrank,'(A,I0,A)') 'zone t="',timestep,'"'
            
            do k = 1, n3
                ! 1. 저장된 최종 모멘트 값들을 가져오기
                Um = Var_Mean_all(k, 1); Vm = Var_Mean_all(k, 2); Wm = Var_Mean_all(k, 3)
                Tm = Var_Mean_all(k, 4); Pm = Var_Mean_all(k, 5); Mum= Var_Mean_all(k, 6)
                U2m= Var_Mean_all(k, 7); V2m= Var_Mean_all(k, 8); W2m= Var_Mean_all(k, 9); T2m= Var_Mean_all(k, 10)
    
                UVm = Var_Variance_all(k, 4); UWm = Var_Variance_all(k, 5); VWm = Var_Variance_all(k, 6)
                UTm = Var_Variance_all(k, 7); VTm = Var_Variance_all(k, 8); WTm = Var_Variance_all(k, 9)
    
                ! 2. '제평평제' 공식으로 최종 통계량 계산
                Urms = sqrt(max(real(0.0,rp), U2m - Um*Um))
                Vrms = sqrt(max(real(0.0,rp), V2m - Vm*Vm))
                Wrms = sqrt(max(real(0.0,rp), W2m - Wm*Wm))
                Trms = sqrt(max(real(0.0,rp), T2m - Tm*Tm))
    
                uv_cov = UVm - Um*Vm
                uw_cov = UWm - Um*Wm
                vw_cov = VWm - Vm*Wm
                ut_cov = UTm - Um*Tm
                vt_cov = VTm - Vm*Tm
                wt_cov = WTm - Wm*Tm
                
                ! 3. 파일에 최종 결과 쓰기
                write(FILE_UNIT_OFFSET + myrank, '(17E16.8)') x3_g(k), Um, Vm, Wm, Tm, Pm, Mum, Urms, Vrms, Wrms, Trms, uv_cov, uw_cov, vw_cov, ut_cov, vt_cov, wt_cov
            enddo
            close(FILE_UNIT_OFFSET + myrank)
        endif
    
        deallocate(Var_Mean_all, Var_Variance_all, sendcounts, displs)
    end subroutine cuda_post_stat_1d_z_avg_fileout

    subroutine cuda_post_stat_1d_z_points_avg_fileout()
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi_subdomain,  only : x3_g, n3
    
        implicit none
        integer, parameter :: FILE_UNIT_OFFSET = 20
        integer :: k, l, p, ierr_mpi
        character(len=256) :: filename
        character(len=10) :: x_str, y_str
    
        ! MPI 통신을 위한 변수들
        real(rp), dimension(1:n3sub) :: Var
        real(rp), dimension(1:n3sub) :: Var_x, Var_y
        real(rp), dimension(1:n3)    :: Var_Recv
        real(rp), allocatable, dimension(:,:) :: Var_Mean_all, Var_Variance_all
        integer , allocatable, dimension(:)   :: sendcounts, displs
    
        ! 최종 통계량 계산을 위한 변수들
        real(rp) :: Um, Vm, Wm, Tm, Pm, Mum
        real(rp) :: U2m, V2m, W2m, T2m
        real(rp) :: Urms, Vrms, Wrms, Trms
        real(rp) :: UVm, UWm, VWm, UTm, VTm, WTm
        real(rp) :: uv_cov, uw_cov, vw_cov, ut_cov, vt_cov, wt_cov
    
        ! --- MPI Gatherv를 위한 설정 (p 루프 밖에서 한 번만 수행) ---
        allocate(sendcounts(comm_1d_x3%nprocs))
        sendcounts = n3sub
        allocate(displs(comm_1d_x3%nprocs))
        if (comm_1d_x3%nprocs > 0) then
            displs(1) = 0
            do k = 2, comm_1d_x3%nprocs
                displs(k) = displs(k-1) + n3sub ! 원본의 -1은 버그 가능성이 있으므로 n3sub로 수정
            end do
        endif
    
        ! <<< CHANGED: 각 프로파일 지점(p)에 대해 루프를 돕니다.
        do p = 1, num_profile_points
            
            ! --- 각 지점의 데이터를 모든 프로세스에서 취합 ---
            allocate(Var_Mean_all(1:n3, 1:10))
            allocate(Var_Variance_all(1:n3, 1:10))
    
            ! 1. Mean_z_points (1차 모멘트 + 대각 2차 모멘트) 취합
            do l = 1, 10
                Var(1:n3sub) = Mean_z_points(1:n3sub, l, p)
                ! x, y 방향으로 합산 (사실상 Broadcast 효과)
                call MPI_Allreduce(Var,   Var_x, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x1%mpi_comm, ierr_mpi)
                call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x2%mpi_comm, ierr_mpi)
                ! z 방향으로 취합
                call MPI_Gatherv(Var_y, n3sub, MPI_REAL8, Var_Recv, sendcounts, displs, MPI_REAL8, 0, comm_1d_x3%mpi_comm, ierr_mpi)
                if (myrank == 0) Var_Mean_all(1:n3, l) = Var_Recv(1:n3)
            enddo
            
            ! 2. Variance_z_points (비대각 2차 모멘트) 취합
            do l = 1, 10
                Var(1:n3sub) = Variance_z_points(1:n3sub, l, p)
                call MPI_Allreduce(Var,   Var_x, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x1%mpi_comm, ierr_mpi)
                call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL8, MPI_SUM, comm_1d_x2%mpi_comm, ierr_mpi)
                call MPI_Gatherv(Var_y, n3sub, MPI_REAL8, Var_Recv, sendcounts, displs, MPI_REAL8, 0, comm_1d_x3%mpi_comm, ierr_mpi)
                if (myrank == 0) Var_Variance_all(1:n3, l) = Var_Recv(1:n3)
            enddo
    
            ! --- 최종 계산 및 파일 출력 (myrank == 0 에서만 수행) ---
            if (myrank == 0) then
                write(x_str, '(F5.1)') profile_points_x(p)
                write(y_str, '(F5.1)') profile_points_y(p)
                write(filename, '(A,A,A,A,A,A)') trim(dir_statistics), '03_1D_Z_profile_X', &
                                                 trim(adjustl(x_str)), '_Y', trim(adjustl(y_str)), '.plt'
    
                open(FILE_UNIT_OFFSET + p, file=trim(filename), status='replace')
                write(FILE_UNIT_OFFSET + p,'(A)') 'variables="z", "Um", "Vm", "Wm", "Tm", "Pm", "Mum", "Urms", "Vrms", "Wrms", "Trms", "uv_cov", "uw_cov", "vw_cov", "ut_cov", "vt_cov", "wt_cov"'
                write(FILE_UNIT_OFFSET + p,'(A,I0,A)') 'zone t="', timestep, '"'
                
                do k = 1, n3
                    Um = Var_Mean_all(k, 1); Vm = Var_Mean_all(k, 2); Wm = Var_Mean_all(k, 3)
                    Tm = Var_Mean_all(k, 4); Pm = Var_Mean_all(k, 5); Mum= Var_Mean_all(k, 6)
                    U2m= Var_Mean_all(k, 7); V2m= Var_Mean_all(k, 8); W2m= Var_Mean_all(k, 9); T2m= Var_Mean_all(k,10)
    
                    UVm = Var_Variance_all(k, 4); UWm = Var_Variance_all(k, 5); VWm = Var_Variance_all(k, 6)
                    UTm = Var_Variance_all(k, 7); VTm = Var_Variance_all(k, 8); WTm = Var_Variance_all(k, 9)
    
                    Urms = sqrt(max(real(0.0,rp), U2m - Um*Um))
                    Vrms = sqrt(max(real(0.0,rp), V2m - Vm*Vm))
                    Wrms = sqrt(max(real(0.0,rp), W2m - Wm*Wm))
                    Trms = sqrt(max(real(0.0,rp), T2m - Tm*Tm))
    
                    uv_cov = UVm - Um*Vm
                    uw_cov = UWm - Um*Wm
                    vw_cov = VWm - Vm*Wm
                    ut_cov = UTm - Um*Tm
                    vt_cov = VTm - Vm*Tm
                    wt_cov = WTm - Wm*Tm
                    
                    write(FILE_UNIT_OFFSET + p, '(17E16.8)') x3_g(k), Um, Vm, Wm, Tm, Pm, Mum, Urms, Vrms, Wrms, Trms, uv_cov, uw_cov, vw_cov, ut_cov, vt_cov, wt_cov
                enddo
                close(FILE_UNIT_OFFSET + p)
            endif
    
            deallocate(Var_Mean_all, Var_Variance_all)
        enddo
        
        deallocate(sendcounts, displs)
        call MPI_Barrier(MPI_COMM_WORLD, ierr_mpi)
    
    end subroutine cuda_post_stat_1d_z_points_avg_fileout

    subroutine cuda_post_stat_1d_y_avg_c_fileout()
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi_subdomain,  only : x2_g
        use mpi
        implicit none
        integer :: j,l,sp
        integer :: onebyone,ierr
        character*50        ::  species_num
    
        real(rp),              dimension(1:n2sub) :: Var
        real(rp),              dimension(1:n2sub) :: Var_x, Var_z
        real(rp),              dimension(1:n2   ) :: Var_Mean
        real(rp), allocatable, dimension(:,:)     :: Var_Mean_all
        integer , allocatable, dimension(:  )     :: sendcounts, displs
    
        ! 각 프로세스에서 보낼 데이터의 개수를 지정
        allocate(sendcounts(comm_1d_x2%nprocs))
        do j = 1, comm_1d_x2%nprocs
            sendcounts(j) = n2sub
        end do
    
        ! 각 프로세스에서 수집될 데이터의 변위를 계산
        allocate(displs(comm_1d_x2%nprocs))
        displs(1) = 0
        do j = 2, comm_1d_x2%nprocs
            displs(j) = displs(j-1) + sendcounts(j-1) - 1 ! 'N1' in former core and  '1' in the next core is same grid 
        end do
    
        allocate(Var_Mean_all(1:n2,1:5))
    
        do sp=1,Nps
        Var_Mean_all = real(0.0,rp)
        do l=1,5
            do j=1,n2sub
                Var(j)=C_stat_y(j,sp,l)
            enddo
    
            call MPI_Allreduce(Var  , Var_x, n2sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_z, n2sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x3%mpi_comm, ierr)
    
            do j=1,n2sub
                Var_z(j) = Var_z(j)/real(comm_1d_x1%nprocs*comm_1d_x3%nprocs,rp)
            enddo
    
            call MPI_Gatherv(Var_z, n2sub, MPI_REAL_TYPE, Var_Mean, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x2%mpi_comm, ierr)
    
            do j=1,n2
                Var_Mean_all(j,l)=Var_Mean(j)
            enddo
        enddo
    
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
    
        if(comm_1d_x2%myrank == 0) then
            write(species_num,'(I1)') sp
            open(myrank, file=trim(dir_statistics)//'03_1D_C_'//trim(adjustl(species_num))//'_Y_profiles.plt')
            write(myrank,*) 'variables="y", "Cm", "Crms", "CU", "CV", "CW"'
            do j = 1, n2
                write(myrank, '(6E16.8)') x2_g(j), (Var_Mean_all(j, l), l=1,5)
            enddo
            close(myrank)
        endif
    
        enddo!for sp
    
        deallocate(Var_Mean_all)
        deallocate(sendcounts, displs)
    
    end subroutine cuda_post_stat_1d_y_avg_c_fileout

    subroutine cuda_post_stat_1d_z_avg_c_fileout()
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi_subdomain,  only : x3_g
        use mpi
        implicit none
        integer :: k,l,sp
        integer :: onebyone,ierr
        character(len=50)   ::  species_num
    
        real(rp),              dimension(1:n3sub) :: Var
        real(rp),              dimension(1:n3sub) :: Var_x, Var_y
        real(rp),              dimension(1:n3   ) :: Var_Mean
        real(rp), allocatable, dimension(:,:)     :: Var_Mean_all
        integer , allocatable, dimension(:  )     :: sendcounts, displs
    
        Var_Mean = real(0.0,rp);

        ! 각 프로세스에서 보낼 데이터의 개수를 지정
        allocate(sendcounts(comm_1d_x3%nprocs))
        do k = 1, comm_1d_x3%nprocs
            sendcounts(k) = n3sub
        end do

        ! 각 프로세스에서 수집될 데이터의 변위를 계산
        allocate(displs(comm_1d_x3%nprocs))
        displs(1) = 0
        do k = 2, comm_1d_x3%nprocs
            displs(k) = displs(k-1) + sendcounts(k-1) - 1 ! 'N1' in former core and  '1' in the next core is same grid 
        end do
    
        allocate(Var_Mean_all(1:n3,1:5))
    
        do sp=1,Nps
            Var_Mean_all = real(0.0,rp)
            do l=1,5
                do k=1,n3sub
                    Var(k)=C_stat_z(k,sp,l)
                enddo
        
                call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
                call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)
        
                do k=1,n3sub
                    Var_y(k) = Var_y(k)/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
                enddo
        
                call MPI_Gatherv(Var_y, n3sub, MPI_REAL_TYPE, Var_Mean, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm, ierr)
        
                do k=1,n3
                    Var_Mean_all(k,l)=Var_Mean(k)
                enddo
            enddo    
        
            call MPI_Barrier(MPI_COMM_WORLD,ierr)
        
            if(comm_1d_x3%myrank == 0) then
                write(species_num,*) sp
                open(myrank, file=trim(dir_statistics)//'03_1D_C_'//trim(adjustl(species_num))//'_Z_profiles.plt')
                write(myrank,*) 'variables="z", "Cm", "Crms", "CU", "CV", "CW"'
                do k = 1, n3
                    write(myrank, '(6E16.8)') x3_g(k), (Var_Mean_all(k, l), l=1,5)
                enddo
                close(myrank)
            endif
    
        enddo!for sp
    
        deallocate(Var_Mean_all)
        deallocate(sendcounts, displs)
    
    end subroutine cuda_post_stat_1d_z_avg_c_fileout

    subroutine cuda_post_stat_fileout_budget_Z()
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3, myrank
        use mpi_subdomain,  only : x3_g
        use mpi
        implicit none
        integer :: k,l
        integer :: onebyone,ierr

        real(rp),              dimension(1:n3sub) :: Var
        real(rp),              dimension(1:n3sub) :: Var_x, Var_y
        real(rp),              dimension(1:n3   ) :: Var_Mean    , Var_budget1    , Var_budget2    , Var_budget3    , Var_budget4    
        real(rp), allocatable, dimension(:,:)     :: Var_Mean_all, Var_budget1_all, Var_budget2_all, Var_budget3_all, Var_budget4_all
        integer , allocatable, dimension(:  )     :: sendcounts, displs

        Var_Mean = real(0.0,rp)

        ! 각 프로세스에서 보낼 데이터의 개수를 지정
        allocate(sendcounts(comm_1d_x3%nprocs))
        do k = 1, comm_1d_x3%nprocs
            sendcounts(k) = n3sub
        end do

        ! 각 프로세스에서 수집될 데이터의 변위를 계산
        allocate(displs(comm_1d_x3%nprocs))
        displs(1) = 0
        do k = 2, comm_1d_x3%nprocs
            displs(k) = displs(k-1) + sendcounts(k-1) - 1 ! 'N1' in former core and  '1' in the next core is same grid 
        end do

        allocate(Var_Mean_all(1:n3,1:5))
        Var_Mean_all = real(0.0,rp);

        do l=1,5
            do k=1,n3sub
                Var(k)=Mean_z(k,l)
            enddo

            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)

            do k=1,n3sub
                Var_y(k) = Var_y(k)/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            enddo

            call MPI_Gatherv(Var_y, n3sub, MPI_REAL_TYPE, Var_Mean, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm, ierr)

            do k=1,n3
                Var_Mean_all(k,l)=Var_Mean(k)
            enddo
        enddo

        allocate(Var_budget1_all(1:n3,1:8))
        Var_budget1_all = real(0.0,rp);
        do l=1,8
            do k=1,n3sub
                Var(k)=budget1(k,l)
            enddo

            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)

            do k=1,n3sub
                Var_y(k) = Var_y(k)/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            enddo

            call MPI_Gatherv(Var_y, n3sub, MPI_REAL_TYPE, Var_budget1, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm, ierr)

            do k=1,n3
                Var_budget1_all(k,l)=Var_budget1(k)
            enddo
        enddo

        allocate(Var_budget2_all(1:n3,1:10))
        Var_budget2_all = real(0.0,rp);
        do l=1,10
            do k=1,n3sub
                Var(k)=budget2(k,l)
            enddo

            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)

            do k=1,n3sub
                Var_y(k) = Var_y(k)/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            enddo

            call MPI_Gatherv(Var_y, n3sub, MPI_REAL_TYPE, Var_budget2, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm, ierr)

            do k=1,n3
                Var_budget2_all(k,l)=Var_budget2(k)
            enddo
        enddo

        allocate(Var_budget3_all(1:n3,1:6))
        Var_budget3_all = real(0.0,rp);
        do l=1,6
            do k=1,n3sub
                Var(k)=budget3(k,l)
            enddo

            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)

            do k=1,n3sub
                Var_y(k) = Var_y(k)/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            enddo

            call MPI_Gatherv(Var_y, n3sub, MPI_REAL_TYPE, Var_budget3, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm, ierr)

            do k=1,n3
                Var_budget3_all(k,l)=Var_budget3(k)
            enddo
        enddo

        allocate(Var_budget4_all(1:n3,1:6))
        Var_budget4_all = real(0.0,rp);
        do l=1,6
            do k=1,n3sub
                Var(k)=budget4(k,l)
            enddo

            call MPI_Allreduce(Var  , Var_x, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x1%mpi_comm, ierr)
            call MPI_Allreduce(Var_x, Var_y, n3sub, MPI_REAL_TYPE, MPI_SUM, comm_1d_x2%mpi_comm, ierr)

            do k=1,n3sub
                Var_y(k) = Var_y(k)/real(comm_1d_x1%nprocs*comm_1d_x2%nprocs,rp)
            enddo

            call MPI_Gatherv(Var_y, n3sub, MPI_REAL_TYPE, Var_budget4, sendcounts, displs, MPI_REAL_TYPE, 0, comm_1d_x3%mpi_comm, ierr)

            do k=1,n3
                Var_budget4_all(k,l)=Var_budget4(k)
            enddo
        enddo
        
        call MPI_Barrier(MPI_COMM_WORLD,ierr)

        if(comm_1d_x3%myrank == 0) then
            open(myrank, file=trim(dir_statistics)//'04_Mean_profiles.plt',position='append')
            write(myrank,*) 'variables="z", "Um", "Vm", "Wm", "Tm", "Pm"'
            write(myrank,*) 'zone t="',timestep,'"'
            do k = 1, n3
                write(myrank, '(6E16.8)') x3_g(k), (Var_Mean_all(k, l), l=1,5)
            enddo
            close(myrank)
        endif

        if(comm_1d_x3%myrank == 0) then
            open(myrank, file=trim(dir_statistics)//'04_sdev_profiles.plt',position='append')
            write(myrank,*) 'variables="z", "UU", "VV", "WW", "UV", "UW", "VW", "UT", "TT"'
            write(myrank,*) 'zone t="',timestep,'"'
            do k = 1, n3
                write(myrank, '(9E16.8)') x3_g(k), (Var_budget1_all(k, l), l=1,8)
            enddo
            close(myrank)
        endif

        if(comm_1d_x3%myrank == 0) then
            open(myrank, file=trim(dir_statistics)//'04_for_Turbulent_Diffusion_profiles.plt',position='append')
            write(myrank,*) 'variables="z", "UUU", "VVV", "WWW", "UUV", "UUW", "UVV", "UWW", "VVW", "VWW", "UVW"'
            write(myrank,*) 'zone t="',timestep,'"'
            do k = 1, n3
                write(myrank, '(11E16.8)') x3_g(k), (Var_budget2_all(k, l), l=1,10)
            enddo
            close(myrank)
        endif

        if(comm_1d_x3%myrank == 0) then
            open(myrank, file=trim(dir_statistics)//'04_for_Dissipation_profiles.plt',position='append')
            write(myrank,*) 'variables="z", "DUU", "DVV", "DWW", "DUV", "DUW", "DVW"'
            write(myrank,*) 'zone t="',timestep,'"'
            do k = 1, n3
                write(myrank, '(7E16.8)') x3_g(k), (Var_budget3_all(k, l), l=1,6)
            enddo
            close(myrank)
        endif

        if(comm_1d_x3%myrank == 0) then
            open(myrank, file=trim(dir_statistics)//'04_for_Pressure_gradient_profiles.plt',position='append')
            write(myrank,*) 'variables="z", "PUX", "PVY", "PWZ", "PUY", "PUZ", "PVZ"'
            write(myrank,*) 'zone t="',timestep,'"'
            do k = 1, n3
                write(myrank, '(7E16.8)') x3_g(k), (Var_budget4_all(k, l), l=1,6)
            enddo
            close(myrank)
        endif

        deallocate(Var_Mean_all, Var_budget1_all, Var_budget2_all, Var_budget3_all, Var_budget4_all)
        deallocate(sendcounts, displs)
    end subroutine cuda_post_stat_fileout_budget_Z
    
    subroutine cuda_post_stat_2d_xy_avg_fileout()
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank, comm_1d_x3
        use core_IBM     , only : H
        implicit none

        !> @{ File name
        character(len=512) :: filename_fileout_stat_2D_XY
        !> @}

        integer  :: i,im,j,jm,k,km,Hg
        real(rp) :: ug,vg,wg,tg,pg,qg,urmsg,vrmsg,wrmsg,nut

        ! Define range
        filename_fileout_stat_2D_XY='Output_2D_XY_stat'
        ! Write field variables in X-Z plane
            if(comm_1d_x3%myrank==xy_avg_out_rank) then
                 k = Z_location
                open(unit=myrank,file=trim(dir_statistics)//trim(filename_fileout_stat_2D_XY)//xyzrank//'.plt', position='append')
                    if(firstprint_2d_xy_stat) then
                        write(myrank,*) 'VARIABLES="X","Y","Z","C","U","V","W","P","T","Urms","Vrms","Wrms","Nut"'  !--
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',n2sub,'k=',1
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        
                        do j=1,n2sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Ug = XY_stat(i,j,1)
                            Vg = XY_stat(i,j,2)
                            Wg = XY_stat(i,j,3)
                            Pg = XY_stat(i,j,4)
                            Tg = XY_stat(i,j,5)
                            nut= XY_stat(i,j,6)-1.0d0
                            Hg = H(i,j,k)

                            Urmsg = XY_stat(i,j,7) - Ug*Ug
                            Vrmsg = XY_stat(i,j,8) - Vg*Vg
                            Wrmsg = XY_stat(i,j,9) - Wg*Wg

                            write(myrank,'(3(E16.9,1x),I2,1x,8(E16.9,1x),E16.9)') x1(i),x2(j),x3(k), Hg    &
                                                           &, Ug, Vg, Wg, Pg, Tg, Urmsg,Vrmsg,Wrmsg, nut
                        enddo
                        enddo
                        firstprint_2d_xy_stat=.false.
                    else
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',n2sub,'k=',1
                        write(myrank,*) 'VARSHARELIST= ([1-4]=1)'
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        do j=1,n2sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Ug = XY_stat(i,j,1)
                            Vg = XY_stat(i,j,2)
                            Wg = XY_stat(i,j,3)
                            Pg = XY_stat(i,j,4)
                            Tg = XY_stat(i,j,5)
                            nut= XY_stat(i,j,6)-1.0d0

                            Urmsg = XY_stat(i,j,7) - Ug*Ug
                            Vrmsg = XY_stat(i,j,8) - Vg*Vg
                            Wrmsg = XY_stat(i,j,9) - Wg*Wg
                            
                            write(myrank,'(8(E16.9,1x),E16.9)') Ug, Vg, Wg, Pg, Tg, Urmsg,Vrmsg,Wrmsg, nut
                        enddo
                        enddo
                    endif
                close(myrank)
            endif

    end subroutine cuda_post_stat_2d_xy_avg_fileout

    subroutine cuda_post_stat_2d_xz_avg_fileout()
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank, comm_1d_x2
        use core_IBM     , only : H
        use mpi
        implicit none

        !> @{ File name
        character(len=512) :: filename_fileout_stat_2D_XZ
        !> @}

        integer  :: i,im,j,jm,k,km,Hg
        real(rp) :: ug,vg,wg,tg,pg,qg, Urmsg,Vrmsg,Wrmsg, Trmsg, nut

        ! Define range
        filename_fileout_stat_2D_XZ='Output_2D_XZ_stat'
        ! Write field variables in X-Z plane
            if(comm_1d_x2%myrank==0) then
                 j = Y_location
                open(unit=myrank,file=trim(dir_statistics)//trim(filename_fileout_stat_2D_XZ)//xyzrank//'.plt', position='append')
                    if(firstprint_2d_xz_stat) then
                        write(myrank,*) 'VARIABLES="X","Y","Z","C","U","V","W","P","T","Urms","Vrms","Wrms","Trms","Nut"'  !--
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',1,'k=',n3sub
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        
                        do k=1,n3sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Ug = XZ_stat(i,k,1)
                            Vg = XZ_stat(i,k,2)
                            Wg = XZ_stat(i,k,3)
                            Pg = XZ_stat(i,k,4)
                            Tg = XZ_stat(i,k,5)
                            nut= XZ_stat(i,k,6)-1.0d0
                            Hg = H(i,j,k)

                            Urmsg = XZ_stat(i,k,7) - Ug*Ug
                            Vrmsg = XZ_stat(i,k,8) - Vg*Vg
                            Wrmsg = XZ_stat(i,k,9) - Wg*Wg
                            Trmsg = XZ_stat(i,k,10) - Tg*Tg

                            write(myrank,'(3(E16.9,1x),I2,1x,9(E16.9,1x),E16.9)') x1(i),x2(j),x3(k), Hg    &
                                                           &, Ug, Vg, Wg, Pg, Tg, Urmsg,Vrmsg,Wrmsg, Trmsg, nut
                        enddo
                        enddo
                        firstprint_2d_xz_stat=.false.
                    else
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',1,'k=',n3sub
                        write(myrank,*) 'VARSHARELIST= ([1-4]=1)'
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        do k=1,n3sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Ug = XZ_stat(i,k,1)
                            Vg = XZ_stat(i,k,2)
                            Wg = XZ_stat(i,k,3)
                            Pg = XZ_stat(i,k,4)
                            Tg = XZ_stat(i,k,5)
                            nut= XZ_stat(i,k,6)-1.0d0

                            Urmsg = XZ_stat(i,k,7) - Ug*Ug
                            Vrmsg = XZ_stat(i,k,8) - Vg*Vg
                            Wrmsg = XZ_stat(i,k,9) - Wg*Wg
                            Trmsg = XZ_stat(i,k,10) - Tg*Tg
                            
                            write(myrank,'(9(E16.9,1x),E16.9)') Ug, Vg, Wg, Pg, Tg, Urmsg,Vrmsg,Wrmsg, Trmsg,nut
                        enddo
                        enddo
                    endif
                close(myrank)
            endif

    end subroutine cuda_post_stat_2d_xz_avg_fileout

    subroutine cuda_post_stat_2d_xy_avg_c_fileout()
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank, comm_1d_x3
        implicit none
    
        !> @{ File name
        character(len=512) :: filename_fileout_stat_2D_XY
        character(len=100) :: species_num
        !> @}
    
        integer  :: i,im,j,jm,k,km,sp
        real(rp) :: Cg, Csqg
    
        ! Define range
        filename_fileout_stat_2D_XY='Output_2D_XY_C_stat_'
        do sp=1,Nps
            write(species_num,*) sp
        ! Write field variables in X-Y plane
            if(comm_1d_x3%myrank==xy_avg_out_rank) then
                 k = Z_location
                open(unit=myrank,file=trim(dir_statistics)//trim(filename_fileout_stat_2D_XY)//trim(species_num)//'_'//xyzrank//'.plt', position='append')
                    if(firstprint_2d_xy_stat) then
                        write(myrank,*) 'VARIABLES="X","Y","Z","C","C2"'  !--
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',n2sub,'k=',1
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        
                        do j=1,n2sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Cg   = XY_C_stat(i,j,sp,1)
                            Csqg = XY_C_stat(i,j,sp,2)
    
                            write(myrank,'(5(E16.9,1x))') x1(i),x2(j),x3(k), Cg, Csqg
                        enddo
                        enddo
                        firstprint_2d_xy_stat=.false.
                    else
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',n2sub,'k=',1
                        write(myrank,*) 'VARSHARELIST= ([1-3]=1)'
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        do j=1,n2sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Cg   = XY_C_stat(i,j,sp,1)
                            Csqg = XY_C_stat(i,j,sp,2)
                            
                            write(myrank,'(2(E16.9,1x))') Cg, Csqg
                        enddo
                        enddo
                    endif
                close(myrank)
            endif
        enddo
    end subroutine cuda_post_stat_2d_xy_avg_c_fileout
    
    subroutine cuda_post_stat_2d_xz_avg_c_fileout()
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank, comm_1d_x2
        use mpi
        implicit none
    
        !> @{ File name
        character(len=512) :: filename_fileout_stat_2D_XZ
        character(len=100) :: species_num
        !> @}
    
        integer  :: i,im,j,jm,k,km,sp
        real(rp) :: Cg, Csqg
    
        ! Define range
        filename_fileout_stat_2D_XZ='Output_2D_XZ_C_stat'
        do sp=1,Nps
        ! Write field variables in X-Z plane
            write(species_num,*) sp
            if(comm_1d_x2%myrank==0) then
                 j = Y_location
                open(unit=myrank,file=trim(dir_statistics)//trim(filename_fileout_stat_2D_XZ)//trim(species_num)//'_'//xyzrank//'.plt', position='append')
                    if(firstprint_2d_xz_stat) then
                        write(myrank,*) 'VARIABLES="X","Y","Z","C","C2"'  !--
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',1,'k=',n3sub
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        
                        do k=1,n3sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Cg   = XZ_C_stat(i,k,sp,1)
                            Csqg = XZ_C_stat(i,k,sp,2)
                            
                            write(myrank,'(5(E16.9,1x))') x1(i),x2(j),x3(k), Cg, Csqg
                        enddo
                        enddo
                        firstprint_2d_xz_stat=.false.
                    else
                        write(myrank,*) 'zone t="',timestep,'"','i=',n1sub,'j=',1,'k=',n3sub
                        write(myrank,*) 'VARSHARELIST= ([1-3]=1)'
                        write(myrank,*) 'STRANDID=', timestep
                        write(myrank,*) 'SOLUTIONTIME=', time
                        do k=1,n3sub
                        do i=1,n1sub
                            im = i-1 ; jm = j-1; km = k-1;
                            Cg   = XZ_C_stat(i,k,sp,1)
                            Csqg = XZ_C_stat(i,k,sp,2)
                            
                            write(myrank,'(2(E16.9,1x))') Cg, Csqg
                        enddo
                        enddo
                    endif
                close(myrank)
            endif
        enddo
    
    end subroutine cuda_post_stat_2d_xz_avg_c_fileout

end module cuda_post_stat