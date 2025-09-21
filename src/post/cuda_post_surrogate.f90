module cuda_post_surrogate
    ! use debug
    use global
    use mpi_subdomain
    use cuda_subdomain
    use mpi_subdomain , only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    use cuda_post     , only : xyzrank, calc_Ug_d, calc_Vg_d, calc_Wg_d, calc_C2g_d
    use cuda_post     , only : firstprint_grid
    use cuda_post_stat, only : XYZ_mean, cuda_post_stat_data_DtoH
    implicit none  

contains

    subroutine cuda_post_surrogate_portal()
        use mpi_topology   , only : myrank
        use mpi_subdomain  , only : x1_g, x2_g, x3_g
        implicit none

        if(surrogate.eq..true.) then
            call cuda_post_stat_data_DtoH()
            
            if(firstprint_grid.eq..true.) then
                call  cuda_post_surrogate_grid_fileout(x1_g,'Grid_X')
                call  cuda_post_surrogate_grid_fileout(x2_g,'Grid_Y')
                call  cuda_post_surrogate_grid_fileout(x3_g,'Grid_Z')
                firstprint_grid=.false.
            endif

            call cuda_post_surrogate_2d_portal()
            ! call cuda_post_surrogate_3d_portal()
        endif

    end subroutine cuda_post_surrogate_portal

    subroutine cuda_post_surrogate_2d_portal()
        use mpi_topology   , only : myrank
        implicit none

        real(rp)        ::  Ws

        Ws = real(7.5,rp)
        ! Ws= real(0.0,rp)

        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,1), '/2d_Um')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,2), '/2d_Vm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,3), '/2d_Wm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,4), '/2d_Tm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,5), '/2d_Pm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,6), '/2d_Mum')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,7), '/2d_Usqm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,8), '/2d_Vsqm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,9), '/2d_Wsqm')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,10),'/2d_Tsqm')

        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,1), '/2d_Um',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,2), '/2d_Vm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,3), '/2d_Wm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,4), '/2d_Tm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,5), '/2d_Pm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,6), '/2d_Mum',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,7), '/2d_Usqm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,8), '/2d_Vsqm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,9), '/2d_Wsqm',Ws)
        call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,10),'/2d_Tsqm',Ws)
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,11), '2d_dudx')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,12), '2d_dudy')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,13), '2d_dudz')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,14), '2d_dvdx')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,15), '2d_dvdy')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,16), '2d_dvdz')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,17), '2d_dwdx')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,18), '2d_dwdy')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,19), '2d_dwdz')
        ! call  cuda_post_surrogate_2d_height_fileout(XYZ_mean(:,:,:,20),'2d_sqshear')

        ! call  cuda_post_surrogate_2d_fileout_edr(XYZ_mean(:,:,:,11:20))
        call  cuda_post_surrogate_2d_fileout_edr(XYZ_mean(:,:,:,11:20),Ws)

    end subroutine cuda_post_surrogate_2d_portal

    subroutine cuda_post_surrogate_3d_portal()
        use mpi_topology   , only : myrank
        implicit none

        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,1), '3d_Um')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,2), '3d_Vm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,3), '3d_Wm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,4), '3d_Tm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,5), '3d_Pm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,6), '3d_Mum')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,7), '3d_Usqm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,8), '3d_Vsqm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,9), '3d_Wsqm')
        call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,10),'3d_Tsqm')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,11), '3d_dudx')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,12), '3d_dudy')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,13), '3d_dudz')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,14), '3d_dvdx')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,15), '3d_dvdy')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,16), '3d_dvdz')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,17), '3d_dwdx')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,18), '3d_dwdy')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,19), '3d_dwdz')
        ! call  cuda_post_surrogate_3d_fileout(XYZ_mean(:,:,:,20),'3d_edr')

        call  cuda_post_surrogate_3d_fileout_edr(XYZ_mean(:,:,:,11:20))

    end subroutine cuda_post_surrogate_3d_portal

    subroutine cuda_post_surrogate_grid_fileout(x_g, Filename)
        use mpi
        use mpi_topology, only : myrank
        implicit none

        real(rp), dimension(0:) :: x_g
        character(len=*) :: Filename

        integer :: ierr, i

        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_surrogate)//'/'//trim(Filename)//'.plt', FORM='FORMATTED', &
                STATUS='REPLACE', ACTION='WRITE')
            do i = 2, ubound(x_g,1)-1
                write(myrank, *) x_g(i)
            end do
            close(myrank)
        endif

    end subroutine cuda_post_surrogate_grid_fileout

    subroutine cuda_post_surrogate_2d_height_fileout(XYZ_Data_in, Filename, thickness)
        use cuda_post,       only : ddtype_inner_domain_surrogate, ddtype_global_domain_surrogate, cnts_surrogate, disp_surrogate
        use mpi_subdomain  , only : x1_g, x2_g, x3_g
        use core_IBM,        only : H_terr_g, H_g
        use mpi
        use mpi_topology   , only : myrank

        implicit none

        real(rp), dimension(1:n1sub, 1:n2sub, 1:n3sub) :: XYZ_Data_in
        real(rp), optional               :: thickness
        real(rp)                         :: thickness_l
        integer                         :: n1s, n1e, n2s, n2e
        integer :: height(1:5)
        character(len=*) :: Filename

        real(rp), allocatable, dimension(:,:,:) :: XYZ_Mean_all
        integer, allocatable, dimension(:,:)   :: ground_k
        real(rp), allocatable, dimension(:,:)   :: roof_z
        integer :: ierr, i, j, k, h
        real(rp) :: target_z
        real(rp) :: start_z, end_z, z_prev, z_next, val_prev, val_cur, integral, val_avg
        integer :: k_start, k_cur

        thickness_l = 0.0_rp
        if (present(thickness)) thickness_l = thickness

        n1s=int(resolution_x*real(600.0,rp))+1 ; n2s=int(resolution_y*real(600.0,rp))+1
        n1e=int(resolution_x*real(2100.0,rp))  ; n2e=int(resolution_y*real(2100.0,rp))

        ! Rank 0 allocates chunk array which have all field array data
        if(myrank.eq.0) allocate( XYZ_Mean_all( 1:n1, 1:n2, 1:n3) )

        ! Rank 0 gathers U using the defined DDT
        call MPI_Gatherv(XYZ_Data_in, 1, ddtype_inner_domain_surrogate, XYZ_Mean_all, cnts_surrogate, disp_surrogate, ddtype_global_domain_surrogate, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then

            height = [40, 100, 200, 300, 450]

            open(height(1), FILE=trim(dir_surrogate)//trim(Filename)//'_40m.plt'  , FORM='FORMATTED', STATUS='REPLACE', ACTION='WRITE')
            open(height(2), FILE=trim(dir_surrogate)//trim(Filename)//'_100m.plt' , FORM='FORMATTED', STATUS='REPLACE', ACTION='WRITE')
            open(height(3), FILE=trim(dir_surrogate)//trim(Filename)//'_200m.plt', FORM='FORMATTED', STATUS='REPLACE', ACTION='WRITE')
            open(height(4), FILE=trim(dir_surrogate)//trim(Filename)//'_300m.plt', FORM='FORMATTED', STATUS='REPLACE', ACTION='WRITE')
            open(height(5), FILE=trim(dir_surrogate)//trim(Filename)//'_450m.plt', FORM='FORMATTED', STATUS='REPLACE', ACTION='WRITE')

            allocate(ground_k(n1s:n1e, n2s:n2e))
            allocate(roof_z(n1s:n1e, n2s:n2e))

            ground_k = 1
            do j = n2s, n2e
            do i = n1s, n1e
                ground_k(i,j) = 1
                do k = 2, n3m
                    if(H_terr_g(i,j,k) == 0) then
                        ground_k(i,j) = k
                    else
                        exit
                    endif
                end do
                k = ground_k(i,j)
                do while(k < n3m .and. H_g(i,j,k+1) == 0)
                    k = k + 1
                end do
                roof_z(i,j) = x3_g(k)
            end do
            end do

            do i=1,ubound(height,1)
                write(height(i),*) 'VARIABLES="X","Y","Z","Var"'
                write(height(i),*) 'zone t="',timestep,'"','i=',n1e-n1s+1,'j=',n2e-n2s+1,' k=',1
            enddo
            
            do h=1,ubound(height,1)
                do j = n2s, n2e
                do i = n1s, n1e
                    target_z = x3_g(ground_k(i,j)) + real(height(h), rp)
                    if (thickness_l <= 0.0_rp) then
                        ! --- 수정된 부분 시작 ---
                        ! if (target_z <= roof_z(i,j)) then
                        !     write(height(h), '(3(E21.14,1x),1(E21.14,1x))') x1_g(i), x2_g(j), target_z, 0.0_rp
                        ! else
                            k_start = ground_k(i,j) + 1
                            do while(k_start < n3m .and. x3_g(k_start+1) <= target_z)
                                k_start = k_start + 1
                            end do
                            if (k_start >= n3m) k_start = n3m-1
                            val_prev = XYZ_Mean_all(i,j,k_start)
                            val_cur  = XYZ_Mean_all(i,j,k_start+1)
                            z_prev   = x3_g(k_start)
                            z_next   = x3_g(k_start+1)
                            if (target_z > z_next) target_z = z_next
    
                            if (z_next - z_prev > 1.0e-9_rp) then
                               val_avg = val_prev + (val_cur - val_prev) * (target_z - z_prev)/(z_next - z_prev)
                            else
                               val_avg = val_prev
                            endif
                            write(height(h), '(3(E21.14,1x),1(E21.14,1x))') x1_g(i), x2_g(j), target_z, val_avg
                        ! endif
                        ! --- 수정된 부분 끝 ---
                    else
                        start_z = target_z - thickness_l
                        end_z   = target_z + thickness_l
    
                        ! --- 수정된 부분 시작 ---
                        ! if (target_z <= roof_z(i,j)) then
                        !     write(height(h), '(3(E21.14,1x),1(E21.14,1x))') x1_g(i), x2_g(j), target_z, 0.0_rp
                        ! else
                            if (start_z < roof_z(i,j)) start_z = roof_z(i,j)
                            if (start_z < x3_g(ground_k(i,j))) start_z = x3_g(ground_k(i,j))
                            if (end_z > x3_g(n3m)) end_z = x3_g(n3m)
                            if (end_z <= start_z) then
                                write(height(h), '(3(E21.14,1x),1(E21.14,1x))') x1_g(i), x2_g(j), target_z, 0.0_rp
                            else
                                k_start = ground_k(i,j) + 1
                                do while(k_start < n3m .and. x3_g(k_start+1) <= start_z)
                                    k_start = k_start + 1
                                end do
                                z_prev = start_z
                                val_prev = XYZ_Mean_all(i,j,k_start) + (XYZ_Mean_all(i,j,k_start+1)-XYZ_Mean_all(i,j,k_start)) * &
                                           (start_z - x3_g(k_start))/(x3_g(k_start+1)-x3_g(k_start))
                                integral = 0.0_rp
                                k_cur = k_start + 1
                                do while(k_cur <= n3m .and. x3_g(k_cur) < end_z)
                                    val_cur = XYZ_Mean_all(i,j,k_cur)
                                    integral = integral + 0.5_rp*(val_prev+val_cur)*(x3_g(k_cur)-z_prev)
                                    z_prev = x3_g(k_cur)
                                    val_prev = val_cur
                                    k_cur = k_cur + 1
                                end do
                                if (k_cur > n3m) k_cur = n3m
                                val_cur = XYZ_Mean_all(i,j,k_cur-1) + (XYZ_Mean_all(i,j,k_cur)-XYZ_Mean_all(i,j,k_cur-1)) * &
                                           (end_z - x3_g(k_cur-1))/(x3_g(k_cur)-x3_g(k_cur-1))
                                integral = integral + 0.5_rp*(val_prev+val_cur)*(end_z - z_prev)
                                val_avg = integral/(end_z - start_z)
                                write(height(h), '(3(E21.14,1x),1(E21.14,1x))') x1_g(i), x2_g(j), target_z, val_avg
                            endif
                        ! endif
                    endif
                end do
                end do
            end do

            do h=1,ubound(height,1)
                close(height(h))
            enddo

            deallocate(ground_k)
            deallocate(roof_z)
        endif

        ! Rank 0 deallocates chunk array
        if(myrank.eq.0) deallocate(XYZ_Mean_all)

    end subroutine cuda_post_surrogate_2d_height_fileout

    subroutine cuda_post_surrogate_2d_fileout_edr(XYZ_Data_in, thickness)
        use mpi_topology   , only : myrank

        implicit none

        real(rp), dimension(1:n1sub, 1:n2sub, 1:n3sub, 1:10) :: XYZ_Data_in
        real(rp), optional               :: thickness

        real(rp), allocatable, dimension(:,:,:) :: XYZ_Mean_temp
        real(rp)                                :: sqmean, meansq, local_edr
        integer :: i, j, k

        allocate( XYZ_Mean_temp(1:n1sub, 1:n2sub, 1:n3sub) )

        !----- EDR -----
        Do k=1,n3sub
        Do j=1,n2sub
        Do i=1,n1sub
            sqmean = XYZ_Data_in(i,j,k,10)
            meansq = XYZ_Data_in(i,j,k,1)**2 + XYZ_Data_in(i,j,k,5)**2 + XYZ_Data_in(i,j,k,9)**2 &
                   + 0.5*(XYZ_Data_in(i,j,k,2) + XYZ_Data_in(i,j,k,4))**2 &
                   + 0.5*(XYZ_Data_in(i,j,k,3) + XYZ_Data_in(i,j,k,7))**2 &
                   + 0.5*(XYZ_Data_in(i,j,k,6) + XYZ_Data_in(i,j,k,8))**2
            local_edr = (Cmu*( sqmean - meansq ))
            if (local_edr.gt.0.0d0) then
                XYZ_Mean_temp(i,j,k) = local_edr**(1.0d0/3.0d0)
            else
                XYZ_Mean_temp(i,j,k) = 0.0d0
            endif
        enddo
        enddo
        enddo

        if (present(thickness)) then
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_EDR', thickness)
        else
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_EDR')
        endif

        !----- VWS -----
        Do k=1,n3sub
        Do j=1,n2sub
        Do i=1,n1sub
            XYZ_Mean_temp(i,j,k) = sqrt(XYZ_Data_in(i,j,k,3)**2 + XYZ_Data_in(i,j,k,6)**2)
        enddo
        enddo
        enddo
        
        if (present(thickness)) then
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_VWS', thickness)
        else
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_VWS')
        endif

        !----- HWS -----
        Do k=1,n3sub
        Do j=1,n2sub
        Do i=1,n1sub
            XYZ_Mean_temp(i,j,k) = sqrt(XYZ_Data_in(i,j,k,1)**2 + XYZ_Data_in(i,j,k,2)**2 + &
                                       XYZ_Data_in(i,j,k,4)**2 + XYZ_Data_in(i,j,k,5)**2)
        enddo
        enddo
        enddo

        if (present(thickness)) then
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_HWS', thickness)
        else
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_HWS')
        endif

        !----- VOR -----
        Do k=1,n3sub
        Do j=1,n2sub
        Do i=1,n1sub
            XYZ_Mean_temp(i,j,k) = XYZ_Data_in(i,j,k,4) + XYZ_Data_in(i,j,k,2)
        enddo
        enddo
        enddo

        if (present(thickness)) then
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_VOR', thickness)
        else
            call cuda_post_surrogate_2d_height_fileout(XYZ_Mean_temp, '/2d_VOR')
        endif

        deallocate(XYZ_Mean_temp)

    end subroutine cuda_post_surrogate_2d_fileout_edr

    subroutine cuda_post_surrogate_3d_fileout(XYZ_Data_in, Filename)
        use cuda_post,       only : ddtype_inner_domain_surrogate, ddtype_global_domain_surrogate, cnts_surrogate, disp_surrogate
        use mpi_subdomain  , only : x1_g, x2_g, x3_g
        use mpi
        use mpi_topology   , only : myrank

        implicit none

        real(rp), dimension(1:n1sub, 1:n2sub, 1:n3sub) :: XYZ_Data_in
        character(len=*) :: Filename

        real(rp), allocatable, dimension(:,:,:) :: XYZ_Mean_all
        integer :: ierr, i, j, k, Var

        ! Rank 0 allocates chunk array which have all field array data
        if(myrank.eq.0) allocate( XYZ_Mean_all(1:n1, 1:n2, 1:n3) )
        call MPI_Gatherv(XYZ_Data_in, 1, ddtype_inner_domain_surrogate, XYZ_Mean_all, cnts_surrogate, disp_surrogate, ddtype_global_domain_surrogate, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_surrogate)//'/'//trim(Filename)//'.plt', FORM='FORMATTED', &
                STATUS='REPLACE', ACTION='WRITE')
            write(myrank,*) 'VARIABLES="X","Y","Z","Var"'  !--
            write(myrank,*) 'zone t="',timestep,'"','i=',n1m-1,'j=',n2m-1,'k=',n3m-1
            do k = 2, n3m
            do j = 2, n2m
            do i = 2, n1m
                write(myrank, '(3(E11.4,1x),1(E11.4,1x))') x1_g(i), x2_g(j), x3_g(k), XYZ_Mean_all(i,j,k)
            end do
            end do
            end do
            close(myrank)
        endif

        ! Rank 0 deallocates chunk array
        if(myrank.eq.0) deallocate(XYZ_Mean_all)

    end subroutine cuda_post_surrogate_3d_fileout
    
    subroutine cuda_post_surrogate_3d_fileout_edr(XYZ_Data_in)
        use cuda_post,       only : ddtype_inner_domain_surrogate, ddtype_global_domain_surrogate, cnts_surrogate, disp_surrogate
        use mpi_subdomain  , only : x1_g, x2_g, x3_g
        use mpi
        use mpi_topology   , only : myrank

        implicit none

        real(rp), dimension(1:n1sub, 1:n2sub, 1:n3sub, 1:10) :: XYZ_Data_in

        real(rp), allocatable, dimension(:,:,:) :: XYZ_Mean_all
        real(rp), allocatable, dimension(:,:,:) :: XYZ_Mean_temp
        real(rp)                                :: sqmean, meansq, local_edr
        integer :: ierr, i, j, k
            
        ! Rank 0 allocates chunk array which have all field array data
        if(myrank.eq.0) allocate( XYZ_Mean_all(1:n1, 1:n2, 1:n3))
        allocate( XYZ_Mean_temp(1:n1sub, 1:n2sub, 1:n3sub) )
                
        Do k= 1, n3sub
        Do j= 1, n2sub
        Do i= 1, n1sub
            sqmean = XYZ_Data_in(i,j,k,10)
            meansq = XYZ_Data_in(i,j,k,1)**2 + XYZ_Data_in(i,j,k,5)**2 + XYZ_Data_in(i,j,k,9)**2 &
                   + 0.5*(XYZ_Data_in(i,j,k,2) + XYZ_Data_in(i,j,k,4))**2 &
                   + 0.5*(XYZ_Data_in(i,j,k,3) + XYZ_Data_in(i,j,k,7))**2 &
                   + 0.5*(XYZ_Data_in(i,j,k,6) + XYZ_Data_in(i,j,k,8))**2
            local_edr = (Cmu*( sqmean - meansq ))
            if (local_edr.gt.0.0d0) then
                XYZ_Mean_temp(i,j,k) = local_edr**(1.0d0/3.0d0)
            else
                XYZ_Mean_temp(i,j,k) = 0.0d0
            endif
        enddo
        enddo
        enddo

        call MPI_Gatherv(XYZ_Mean_temp, 1, ddtype_inner_domain_surrogate, XYZ_Mean_all, cnts_surrogate, disp_surrogate, ddtype_global_domain_surrogate, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_surrogate)//'/3d_EDR.plt', FORM='FORMATTED', &
                STATUS='REPLACE', ACTION='WRITE')
            write(myrank,*) 'VARIABLES="X","Y","Z","Var"'  !--
            write(myrank,*) 'zone t="',timestep,'"','i=',n1m-1,'j=',n2m-1,'k=',n3m-1
            do k = 2, n3m
            do j = 2, n2m
            do i = 2, n1m
                write(myrank, '(3(E11.4,1x),1(E11.4,1x))') x1_g(i), x2_g(j), x3_g(k), XYZ_Mean_all(i,j,k)
            end do
            end do
            end do
            close(myrank)
        endif

        if(myrank.eq.0) XYZ_Mean_all=0.0d0
        XYZ_Mean_temp=0.0d0

        Do k= 1, n3sub
        Do j= 1, n2sub
        Do i= 1, n1sub
            XYZ_Mean_temp(i,j,k) = sqrt(XYZ_Data_in(i,j,k,3)**2 + XYZ_Data_in(i,j,k,6)**2)
        enddo
        enddo
        enddo

        call MPI_Gatherv(XYZ_Mean_temp, 1, ddtype_inner_domain_surrogate, XYZ_Mean_all, cnts_surrogate, disp_surrogate, ddtype_global_domain_surrogate, 0, MPI_COMM_WORLD, ierr)
        
        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_surrogate)//'/3d_VWS.plt', FORM='FORMATTED', &
                STATUS='REPLACE', ACTION='WRITE')
            write(myrank,*) 'VARIABLES="X","Y","Z","Var"'  !--
            write(myrank,*) 'zone t="',timestep,'"','i=',n1m-1,'j=',n2m-1,'k=',n3m-1
            do k = 2, n3m
            do j = 2, n2m
            do i = 2, n1m
                write(myrank, '(3(E11.4,1x),1(E11.4,1x))') x1_g(i), x2_g(j), x3_g(k), XYZ_Mean_all(i,j,k)
            end do
            end do
            end do
            close(myrank)
        endif
    
        if(myrank.eq.0) XYZ_Mean_all=0.0d0
        XYZ_Mean_temp=0.0d0

        Do k= 1, n3sub
        Do j= 1, n2sub
        Do i= 1, n1sub
            XYZ_Mean_temp(i,j,k) = sqrt(XYZ_Data_in(i,j,k,1)**2 + XYZ_Data_in(i,j,k,2)**2 + XYZ_Data_in(i,j,k,4)**2 + XYZ_Data_in(i,j,k,5)**2)
        enddo
        enddo
        enddo

        call MPI_Gatherv(XYZ_Mean_temp, 1, ddtype_inner_domain_surrogate, XYZ_Mean_all, cnts_surrogate, disp_surrogate, ddtype_global_domain_surrogate, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_surrogate)//'/3d_HWS.plt', FORM='FORMATTED', &
                STATUS='REPLACE', ACTION='WRITE')
            write(myrank,*) 'VARIABLES="X","Y","Z","Var"'  !--
            write(myrank,*) 'zone t="',timestep,'"','i=',n1m-1,'j=',n2m-1,'k=',n3m-1
            do k = 2, n3m
            do j = 2, n2m
            do i = 2, n1m
                write(myrank, '(3(E11.4,1x),1(E11.4,1x))') x1_g(i), x2_g(j), x3_g(k), XYZ_Mean_all(i,j,k)
            end do
            end do
            end do
            close(myrank)
        endif

        if(myrank.eq.0) XYZ_Mean_all=0.0d0
        XYZ_Mean_temp=0.0d0

        Do k= 1, n3sub
        Do j= 1, n2sub
        Do i= 1, n1sub
            XYZ_Mean_temp(i,j,k) = XYZ_Data_in(i,j,k,4) + XYZ_Data_in(i,j,k,2)
        enddo
        enddo
        enddo
        
        call MPI_Gatherv(XYZ_Mean_temp, 1, ddtype_inner_domain_surrogate, XYZ_Mean_all, cnts_surrogate, disp_surrogate, ddtype_global_domain_surrogate, 0, MPI_COMM_WORLD, ierr)

        ! Rank 0 writes Data to a single file in ASCII format
        if(myrank.eq.0) then
            open(myrank, FILE=trim(dir_surrogate)//'/3d_VOR.plt', FORM='FORMATTED', &
                STATUS='REPLACE', ACTION='WRITE')
            write(myrank,*) 'VARIABLES="X","Y","Z","Var"'  !--
            write(myrank,*) 'zone t="',timestep,'"','i=',n1m-1,'j=',n2m-1,'k=',n3m-1
            do k = 2, n3m
            do j = 2, n2m
            do i = 2, n1m
                write(myrank, '(3(E11.4,1x),1(E11.4,1x))') x1_g(i), x2_g(j), x3_g(k), XYZ_Mean_all(i,j,k)
            end do
            end do
            end do
            close(myrank)
        endif

        ! Rank 0 deallocates chunk array
        deallocate(XYZ_Mean_temp)
        if(myrank.eq.0) deallocate(XYZ_Mean_all)




    end subroutine cuda_post_surrogate_3d_fileout_edr

end module cuda_post_surrogate