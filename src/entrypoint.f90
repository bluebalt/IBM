program mpm_std
        use submodule
        implicit none
        integer :: ierr

        double precision :: timer(2)

        call mpi_init(ierr)

        call initial
        call continue_fileIO('in')
        
        call print_message("[[[=========== main simulation starts! ============]]]")

        timer(1)=mpi_wtime()

        call run_simulation

        timer(2)=mpi_wtime()
        if(myrank==0) write(*,*) "Total calculation time: ", timer(2)-timer(1)

        call continue_fileIO('out')
        call clear
        call mpi_finalize(ierr)
end program
