module cuda_debug
    use global
    use cuda_subdomain, only : n1sub, n2sub, n3sub
    use ieee_arithmetic

    contains

    subroutine cuda_subdomain_Nan_check(Devicedata, myrank)     
        real(rp),      device, dimension(:, :, :), intent(inout)  :: Devicedata
        real(rp), allocatable, dimension(:, :, :)                 :: temp
        integer :: n1s, n2s, n3s, n1e, n2e, n3e
        integer :: i,j,k, ierr, myrank

        n1s = lbound(Devicedata,1); n1e = ubound(Devicedata,1)
        n2s = lbound(Devicedata,2); n2e = ubound(Devicedata,2)
        n3s = lbound(Devicedata,3); n3e = ubound(Devicedata,3)
        allocate(temp(n1s:n1e,n2s:n2e,n3s:n3e))

        temp=Devicedata

        do k=n3s ,n3e
        do j=n2s ,n2e
        do i=n1s ,n1e
               if(ieee_is_nan(temp(i,j,k))) then
                    write(*,*) myrank, i,j,k,"!!!!!!Error!!!!!!!: Nan value, CKECK IT"
                    call mpi_finalize(ierr)
               endif
            ! write(*,*) myrank, i,j,k, temp(i,j,k)
        enddo
        enddo
        enddo

        deallocate(temp)

    end subroutine cuda_subdomain_NaN_check

    subroutine cuda_subdomain_Nan_check_imag(Devicedata, myrank)     
        complex(rp),      device, dimension(:, :, :), intent(inout)  :: Devicedata
        complex(rp), allocatable, dimension(:, :, :)                 :: temp
        integer :: n1s, n2s, n3s, n1e, n2e, n3e
        integer :: i,j,k, ierr, myrank

        n1s = lbound(Devicedata,1); n1e = ubound(Devicedata,1)
        n2s = lbound(Devicedata,2); n2e = ubound(Devicedata,2)
        n3s = lbound(Devicedata,3); n3e = ubound(Devicedata,3)
        allocate(temp(n1s:n1e,n2s:n2e,n3s:n3e))

        temp=Devicedata

        do k=n3s ,n3e
        do j=n2s ,n2e
        do i=n1s ,n1e
                if(ieee_is_nan(real(temp(i,j,k),rp))) then
                    write(*,*) myrank, i,j,k,"!!!!!!Error!!!!!!!: Nan value, CKECK IT"
                    call mpi_finalize(ierr)
                endif
                if(ieee_is_nan(dimag(temp(i,j,k)))) then
                    write(*,*) myrank, i,j,k,"!!!!!!Error!!!!!!!: Nan value, CKECK IT"
                    call mpi_finalize(ierr)
                endif
            ! write(*,*) myrank, i,j,k, temp(i,j,k)
        enddo
        enddo
        enddo

        deallocate(temp)

    end subroutine cuda_subdomain_Nan_check_imag

    subroutine cuda_InstantOutput_mass(myrank, Value1, Value2, Value3, Value4, Value5, Value6, Value7, Value8, Value9, Value10)
        use mpi
        implicit none
        integer :: myrank
        real(rp), device, dimension(1:n1sub-1, 1:n2sub-1, 1:n3sub-1) :: Value1, Value2, Value3, Value4, Value5, Value6, Value7, Value8, Value9, Value10
        character(len=22) :: filename_instantfield3D
    
        integer :: i,j,k,onebyone,ierr
        integer :: print_rankj_wall,print_rankj_bulk,print_rankk
        real(rp) :: temp, temp1, temp2, temp3, temp4, temp5, temp6, temp7, temp8, temp9, temp10, findmax
    
        filename_instantfield3D='Temp_instantfield_mass'
    
            open(unit=myrank,file=dir_instantfield//filename_instantfield3D//'.plt', position='append')
            write(myrank,*) 'VARIABLES="X","Y","Z","Value1","Value2","Value3","Value4","Value5","Value6","Value7","Value8","Value9","Value10"'  !--
            write(myrank,*) 'ZONE   i=',n1sub-1,'j=',n2sub-1,'k=',n3sub-1
    
            findmax=-99999.0d0
            do k=1,n1sub-1
            do j=1,n2sub-1
            do i=1,n1sub-1
                temp=Value4(i,j,k)
                findmax=max(findmax,temp)
            enddo
            enddo
            enddo
    
            do i=1,n1sub-1
            do j=1,n2sub-1
            do k=1,n3sub-1
                temp1=Value1(i,j,k)
                temp2=Value2(i,j,k)
                temp3=Value3(i,j,k)
                temp4=Value4(i,j,k)
                temp5=Value5(j,k,i)
                temp6=Value6(j,k,i)
                temp7=Value7(j,k,i)
                temp8=Value8(k,i,j)
                temp9=Value9(k,i,j)
                temp10=Value10(k,i,j)
                write(myrank,'(3I5,10E30.20)') i,j,k, temp1, temp2, temp3, temp4, temp5, temp6, temp7, temp8, temp9, temp10
            enddo
            enddo
            enddo
           ! call cuda_InstantOutput_mass(1, RHS1_d, AMK_d, ACK_d, APK_d, AMI_d, ACI_d, API_d, AMJ_d, ACJ_d, APJ_d)   
    end subroutine
    
    subroutine cuda_InstantOutput_mass_2D(Devicedata, myrank) ! Example : call cuda_InstantOutput_mass_2D(YMBC_d(:,:,1,outlet),1)
        use mpi
        use mpi_subdomain, only : x2, x3
        implicit none
        real(rp),      device, dimension(:, :), intent(inout)  :: Devicedata
        real(rp), allocatable, dimension(:, :)                 :: temp
        integer :: n1s, n2s, n1e, n2e
        integer :: i,j, myrank
        character(len=512) :: filename_instantfield_2D

        n1s = lbound(Devicedata,1); n1e = ubound(Devicedata,1)
        n2s = lbound(Devicedata,2); n2e = ubound(Devicedata,2)
        allocate(temp(n1s:n1e,n2s:n2e))
    
        temp=Devicedata

        filename_instantfield_2D='Temp_instantfield_2D'
    
        open(unit= myrank, file=trim(dir_instantfield)//trim(filename_instantfield_2D)//'.plt', position='append')
        write(myrank,*) 'VARIABLES="X","Y","Value1"'  !--
        write(myrank,*) 'ZONE   i=',n1e-n1s+1,'j=',n2e-n2s+1
    
        do j=n2s ,n2e
        do i=n1s ,n1e
            write(myrank,'(3E15.6)') x2(i-1),x3(j-1),temp(i,j)
        enddo
        enddo

        deallocate(temp)

    end subroutine cuda_InstantOutput_mass_2D

    subroutine cuda_InstantOutput_mass_3D(Devicedata, myrank) ! Example : call cuda_InstantOutput_mass_2D(YMBC_d(:,:,1,outlet),1)
        use mpi
        use mpi_subdomain, only : x1, x2, x3
        implicit none
        real(rp),      device, dimension(:, :, :), intent(inout)  :: Devicedata
        real(rp), allocatable, dimension(:, :, :)                 :: temp
        integer :: n1s, n2s, n3s, n1e, n2e, n3e
        integer :: i,j,k, myrank
        character(len=512) :: filename_instantfield_3D

        n1s = lbound(Devicedata,1); n1e = ubound(Devicedata,1)
        n2s = lbound(Devicedata,2); n2e = ubound(Devicedata,2)
        n3s = lbound(Devicedata,3); n3e = ubound(Devicedata,3)
        allocate(temp(n1s:n1e,n2s:n2e,n3s:n3e))
    
        temp=Devicedata

        filename_instantfield_3D='Temp_instantfield_3D'
    
        open(unit= myrank, file=trim(dir_instantfield)//trim(filename_instantfield_3D)//'.plt', position='append')
        write(myrank,*) 'VARIABLES="X","Y","Z","Value1"'  !--
        write(myrank,*) 'ZONE   i=',n1e-n1s+1,'j=',n2e-n2s+1,'k=',n3e-n3s+1
    
        do k=n3s ,n3e
        do j=n2s ,n2e
        do i=n1s ,n1e
            write(myrank,'(4E15.6)') x1(i-1),x2(j-1),x3(k-1),temp(i,j,k)
        enddo
        enddo
        enddo

        deallocate(temp)

    end subroutine cuda_InstantOutput_mass_3D

end module cuda_debug

! do i = 0, nprocs-1
!     if (myrank == i) then
!         if (myrank == 0) then
!         write(*,*) "comm_1d_x1", myrank, pbc1, comm_1d_x1%myrank, comm_1d_x1%west_rank, comm_1d_x1%east_rank
!         write(*,*) "comm_1d_x2", myrank, pbc2, comm_1d_x2%myrank, comm_1d_x2%west_rank, comm_1d_x2%east_rank
!         write(*,*) "comm_1d_x3", myrank, pbc3, comm_1d_x3%myrank, comm_1d_x3%west_rank, comm_1d_x3%east_rank
!         print *, "Number of elements in sbuf_0_d:", size(sbuf_0_d), size(sbuf_1_d), size(rbuf_0_d), size(rbuf_1_d), nsub_a, nsub_b, nsub_c,
!         write(*,*) "Real", myrank, comm_1d%myrank, comm_1d%west_rank, comm_1d%east_rank
!         else if (myrank == 1) then
!         write(*,*) "comm_1d_x1", myrank, pbc1, comm_1d_x1%myrank, comm_1d_x1%west_rank, comm_1d_x1%east_rank
!         write(*,*) "comm_1d_x2", myrank, pbc2, comm_1d_x2%myrank, comm_1d_x2%west_rank, comm_1d_x2%east_rank
!         write(*,*) "comm_1d_x3", myrank, pbc3, comm_1d_x3%myrank, comm_1d_x3%west_rank, comm_1d_x3%east_rank
!         print *, "Number of elements in sbuf_0_d:", size(sbuf_0_d), size(sbuf_1_d), size(rbuf_0_d), size(rbuf_1_d)
!         write(*,*) "Real", myrank, comm_1d%myrank, comm_1d%west_rank, comm_1d%east_rank
!         endif
!     endif
!     call MPI_Barrier(MPI_COMM_WORLD, ierr)
! end do
! write(*,*) "=================================================================="