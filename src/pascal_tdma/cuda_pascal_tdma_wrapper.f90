module cuda_PaScaL_TDMA_wrapper
    use global
    use mpi_subdomain   , only : n1msub, n2msub, n3msub
    use PaScaL_TDMA_cuda, only : ptdma_plan_many_cuda
    implicit none

    type(ptdma_plan_many_cuda)  :: ptdma_plan_cuda_x1, ptdma_plan_cuda_x2, ptdma_plan_cuda_x3, ptdma_plan_cuda_fft

    contains

    subroutine cuda_PaScaL_TDMA_wrapper_init  
        implicit none

        call cuda_PaScaL_TDMA_plan_many_memory('allocate')

    end subroutine cuda_PaScaL_TDMA_wrapper_init

    subroutine cuda_PaScaL_TDMA_wrapper_clear
        implicit none

        call cuda_PaScaL_TDMA_plan_many_memory('clear')

    end subroutine cuda_PaScaL_TDMA_wrapper_clear

    subroutine cuda_PaScaL_TDMA_plan_many_memory(action)
        use mpi_topology,   only : comm_1d_x1, comm_1d_x2, comm_1d_x3
        use cuda_subdomain,   only : threads_tdma, threads_fft
        use PaScaL_TDMA_cuda, only : PaScaL_TDMA_plan_many_create_cuda, PaScaL_TDMA_plan_many_destroy_cuda
        implicit none

        character(len=*), intent(in) :: action
        character(len=1) :: BCtype(3)
        ! For Viscous term
        selectcase(action)
        case('allocate')
            call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_x1, n2msub, n3msub, n1msub, comm_1d_x1%myrank, comm_1d_x1%nprocs, comm_1d_x1%mpi_comm, threads_tdma)
            call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_x2, n3msub, n1msub, n2msub, comm_1d_x2%myrank, comm_1d_x2%nprocs, comm_1d_x2%mpi_comm, threads_tdma)
            call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_x3, n1msub, n2msub, n3msub, comm_1d_x3%myrank, comm_1d_x3%nprocs, comm_1d_x3%mpi_comm, threads_tdma)
        case('clear')
            call PaScaL_TDMA_plan_many_destroy_cuda(ptdma_plan_cuda_x1)
            call PaScaL_TDMA_plan_many_destroy_cuda(ptdma_plan_cuda_x2)
            call PaScaL_TDMA_plan_many_destroy_cuda(ptdma_plan_cuda_x3)
        endselect
        
        ! For Poisson equation-FFT
        select case(trim(Poisson_model))
        case('FFT')
            selectcase(action)
            case('allocate')
                if    ((pbc1.eqv..false.).and.(pbc2.eqv..false.)) then !N-N
                    call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_fft, n1msub, n2msub    , n3msub, comm_1d_x3%myrank, comm_1d_x3%nprocs, comm_1d_x3%mpi_comm, threads_tdma)
                elseif((pbc1.eqv..false.).and.(pbc2.eqv..true.) ) then !N-P
                    call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_fft, n1msub, n2msub/2+1, n3msub, comm_1d_x3%myrank, comm_1d_x3%nprocs, comm_1d_x3%mpi_comm, threads_fft )
                elseif((pbc1.eqv..true. ).and.(pbc2.eqv..false.)) then !P-N
                    call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_fft, n2msub, n1msub/2+1, n3msub, comm_1d_x3%myrank, comm_1d_x3%nprocs, comm_1d_x3%mpi_comm, threads_fft )
                elseif((pbc1.eqv..true. ).and.(pbc2.eqv..true. )) then !P-P
                    call PaScaL_TDMA_plan_many_create_cuda(ptdma_plan_cuda_fft, n2msub, n1msub/2+1, n3msub, comm_1d_x3%myrank, comm_1d_x3%nprocs, comm_1d_x3%mpi_comm, threads_fft )
                endif
            case('clear')
                call PaScaL_TDMA_plan_many_destroy_cuda(ptdma_plan_cuda_fft)
            end select
        end select

    end subroutine cuda_PaScaL_TDMA_plan_many_memory

    subroutine cuda_ptdma_core(plan, A_d, B_d, C_d, D_d, pbc)
        use PaScaL_TDMA_Cuda, only : PaScaL_TDMA_many_solve_cycle_cuda, PaScaL_TDMA_many_solve_cuda, ptdma_plan_many_cuda
        implicit none

        type(ptdma_plan_many_cuda)        , intent(inout) :: plan 
        real(rp), device, dimension(:,:,:), intent(inout) :: A_d, B_d, C_d, D_d
        logical                           , intent(in   ) :: pbc

        selectcase(pbc)
        case(.True.)
            call PaScaL_TDMA_many_solve_cycle_cuda(plan, A_d, B_d, C_d, D_d)
        case(.False.)
            call       PaScaL_TDMA_many_solve_cuda(plan, A_d, B_d, C_d, D_d)
        end select

    end subroutine cuda_ptdma_core

end module cuda_PaScaL_TDMA_wrapper