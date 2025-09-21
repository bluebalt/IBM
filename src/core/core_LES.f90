module core_LES
    ! use debug
    use global
    use nvtx
    use mpi_subdomain
    use cudafor

    implicit none

contains    

    subroutine LES_select()
#ifndef _cuda
        use cuda_subdomain, only : cuda_subdomain_ghostcell_update
        use cuda_subdomain, only : thread_in_x, thread_in_y, thread_in_z, block_in_x, block_in_y, block_in_z, threads, blocks
        use core_momentum,  only : u_d, v_d, w_d, Mu_d
        use core_IBM,  only : H_d
        use core_energy,   only : KPP_d
        use core_species,   only : Dm_d
        implicit none
    
        blocks  = dim3(block_in_x, block_in_y, block_in_z)
        threads = dim3(thread_in_x, thread_in_y, thread_in_z)

        selectcase (trim(les_model))
        case('Const-Smagorinsky')
            call LES_const_smagorinsky_cuda<<<blocks, threads>>>(u_d, v_d, w_d, mu_d, KPP_d, Dm_d, problem_num, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, momentum, energy, species, n1msub, n2msub, n3msub)
        case('Const-Vreman')
            call LES_const_vreman_cuda<<<blocks, threads>>>(u_d, v_d, w_d, mu_d, KPP_d, Dm_d, H_d, problem_num, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, momentum, energy, species, n1msub, n2msub, n3msub)
        case('Dynamic-Smagorinsky')   
        case('Dynamic-Vreman')
        endselect

        if(momentum.eqv..true.) then
            call cuda_subdomain_ghostcell_update(mu_d)
        endif
        if(energy.eqv..true.) then
            call cuda_subdomain_ghostcell_update(KPP_d)
        endif
        if(Species.eqv..true.)  then
            if (Nps.ne.0) call cuda_subdomain_ghostcell_update(Dm_d)
        endif
#else
        use mpi_subdomain, only : mpi_subdomain_ghostcell_update
        use core_momentum,  only : u_d, v_d, w_d, Mu_d
        use core_energy,   only : KPP_d
        use core_species,   only : Dm_d
        implicit none
        
        selectcase (trim(les_model))
        case('Const-Smagorinsky')
            call LES_const_smagorinsky_cpu(u, v, w, mu, KPP, Dm, problem_num, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, momentum, energy, species, n1msub, n2msub, n3msub)
        case('Const-Vreman')
            call LES_const_vreman_cpu(u, v, w, mu, KPP, Dm, problem_num, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, momentum, energy, species, n1msub, n2msub, n3msub)
        case('Dynamic-Smagorinsky') 
        case('Dynamic-Vreman')   
        endselect

        if(momentum.eqv..true.) then
            call mpi_subdomain_ghostcell_update(md)
        endif
        if(energy.eqv..true.) then
            call mpi_subdomain_ghostcell_update(KPP)
        endif
        if(Species.eqv..true.)  then
            if (Nps.ne.0) call mpi_subdomain_ghostcell_update(Dm)
        endif
#endif

    end subroutine LES_select

    ! 1 Constant Smagorinsky model ========================================================================================================!
    attributes(global) subroutine LES_const_smagorinsky_cuda(u_d, v_d, w_d, Mu_d, KPP_d, Dm_d, problem, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, momentum, energy, species, n1, n2, n3)
        use cuda_subdomain,  only : x2_d, dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none

        real(rp), device, intent(in),  dimension(0:,0:,0:)    :: u_d, v_d, w_d
        real(rp), device, intent(out), dimension(0:,0:,0:)    :: Mu_d, KPP_d
        real(rp), device, intent(out), dimension(0:,0:,0:,1:) :: Dm_d

        integer,  value, intent(in) :: problem, Nps
        real(rp), value, intent(in) :: Cs, Cmu, Ct, Cc, Pr_t, Sc_t, x2_start, x2_end
        logical,  value, intent(in)  :: momentum, energy, species
        integer,  value, intent(in) :: n1, n2, n3

        integer :: i,j,k,l, im,jm,km, ip,jp,kp
        integer :: jup,jum

        real(rp) :: delta, damping, abs_strain
        real(rp) :: SR11, SR22, SR33, SR12, SR13, SR23
        real(rp) :: u1,u2,v1,v2,w1,w2
        real(rp) :: dis1,dis2
        real(rp) :: Es_Retau, Ap

        real(rp) :: Nu_t

        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            kp=k+1; km=k-1;
            jp=j+1; jm=j-1;
            ip=i+1; im=i-1;

            Es_Retau=(2.0/Cmu)**real(0.88,rp)*real(0.09,rp)
            Ap  = 0.100000

            delta = (dx1_d(i)*dx2_d(j)*dx3_d(k))**(real(1.0,rp)/real(3.0,rp))
            damping = real(1.0,rp)

            dis1=abs(x2_d(j)-x2_start)
            dis2=abs(x2_d(j)-x2_end)

            selectcase (problem)
            case (0)
                if(dis1.gt.dis2) damping=real(1.0,rp)-exp(-(x2_end-x2_d(j))*real(Es_Retau/Ap,rp))
                if(dis1.le.dis2) damping=real(1.0,rp)-exp(-x2_d(j)*real(Es_Retau/Ap,rp))
            case (1)
                if(dis1.gt.dis2) damping=real(1.0,rp)-exp(-(x2_end-x2_d(j))*real(Es_Retau/Ap,rp))
                if(dis1.le.dis2) damping=real(1.0,rp)-exp(-x2_d(j)*real(Es_Retau/Ap,rp))
            case (2)
                if(dis1.le.dis2) damping=real(1.0,rp)-exp(-x2_d(j)*real(Es_Retau/Ap,rp))
            end select

            SR11= ( u_d(ip,j ,k )-u_d(i ,j ,k ) )/dx1_d(i)
            SR22= ( v_d(i ,jp,k )-v_d(i ,j ,k ) )/dx2_d(j)
            SR33= ( w_d(i ,j ,kp)-w_d(i ,j ,k ) )/dx3_d(k)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j ,k) + dmx1_d(ip)*u_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,jm,k) + dmx1_d(ip)*u_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,jp,k) + dmx1_d(ip)*u_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j ,k) + dmx1_d(ip)*u_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i ,jp,k) + dmx2_d(jp)*v_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(im,jp,k) + dmx2_d(jp)*v_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(ip,jp,k) + dmx2_d(jp)*v_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i ,jp,k) + dmx2_d(jp)*v_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)
            SR12= real(0.5,rp)*( (u2-u1)/dx2_d(j) + (v2-v1)/dx1_d(i) )

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,k ) + dmx1_d(ip)*u_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,km) + dmx1_d(ip)*u_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,kp) + dmx1_d(ip)*u_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,k ) + dmx1_d(ip)*u_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i ,j,kp) + dmx3_d(kp)*w_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(im,j,kp) + dmx3_d(kp)*w_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(ip,j,kp) + dmx3_d(kp)*w_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i ,j,kp) + dmx3_d(kp)*w_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)
            SR13= real(0.5,rp)*( (u2-u1)/dx3_d(k) + (w2-w1)/dx1_d(i) )

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,k ) + dmx2_d(jp)*v_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,km) + dmx2_d(jp)*v_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,kp) + dmx2_d(jp)*v_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,k ) + dmx2_d(jp)*v_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,j ,kp) + dmx3_d(kp)*w_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,jm,kp) + dmx3_d(kp)*w_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,jp,kp) + dmx3_d(kp)*w_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,j ,kp) + dmx3_d(kp)*w_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            SR23= real(0.5,rp)*( (v2-v1)/dx3_d(k) + (w2-w1)/dx2_d(j) )

            abs_strain= sqrt( real(2.0,rp)*SR11**real(2.0,rp) + real(2.0,rp)*SR22**real(2.0,rp) + real(2.0,rp)*SR33**real(2.0,rp) + &
                            real(4.0,rp)*SR12**real(2.0,rp) + real(4.0,rp)*SR13**real(2.0,rp) + real(4.0,rp)*SR23**real(2.0,rp) )

            Nu_t = Cs**real(2.0,rp)*((delta*damping)**real(2.0,rp))*abs_strain

            !invRho_d(:,j,k) = real(1.0,rp)
            if(momentum.eqv..true.) then
                Mu_d(i,j,k)    = Nu_t/Cmu + real(1.0,rp)
            endif
            if(energy.eqv..true.) then
                KPP_d(i,j,k)   = Nu_t/Pr_t/Ct + real(1.0,rp)
            endif
            if(Species.eqv..true.)  then
                Dm_d(i,j,k,1)  = Nu_t/Sc_t/Cc + real(1.0,rp)
            endif
        endif

    end subroutine LES_const_smagorinsky_cuda

    ! 2 Constant Verman model =============================================================================================================!
    attributes(global) subroutine LES_const_vreman_cuda(u_d, v_d, w_d, Mu_d, KPP_d, Dm_d, H_d, problem, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, momentum, energy, species, n1, n2, n3)
        use cuda_subdomain,  only : x2_d, dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        implicit none

        real(rp), device, intent(in),  dimension(0:,0:,0:)    :: u_d, v_d, w_d
        real(rp), device, intent(out), dimension(0:,0:,0:)    :: Mu_d, KPP_d
        real(rp), device, intent(out), dimension(0:,0:,0:,1:) :: Dm_d
        integer , device, dimension(-1:,-1:,-1:), intent(in)   :: H_d

        integer,  value, intent(in) :: problem, Nps
        real(rp), value, intent(in) :: Cs, Cmu, Ct, Cc, Pr_t, Sc_t, x2_start, x2_end
        logical,  value, intent(in)  :: momentum, energy, species
        integer,  value, intent(in) :: n1, n2, n3

        integer :: i,j,k,l, im,jm,km, ip,jp,kp
        integer :: jup,jum, H

        real(rp) :: BB11, BB22, BB33, BB12, BB13, BB23, BB, AIJAIJ
        real(rp) :: u1,u2,v1,v2,w1,w2
        real(rp) :: delta, Cv, Es_Retau, Ap, temp
        real(rp) :: DV1DX1, DV1DX2, DV1DX3, DV2DX1, DV2DX2, DV2DX3, DV3DX1, DV3DX2, DV3DX3
        real(rp) :: damping, dis1, dis2, damping_delta_square

        real(rp) :: Nu_t

        i = (blockidx%x-1) * blockdim%x + threadidx%x
        j = (blockidx%y-1) * blockdim%y + threadidx%y
        k = (blockidx%z-1) * blockdim%z + threadidx%z

        if (i <= n1 .and. j <= n2 .and. k <= n3) then

            kp=k+1; km=k-1;
            jp=j+1; jm=j-1;
            ip=i+1; im=i-1;

            Es_Retau=(2.0/Cmu)**real(0.88,rp)*real(0.09,rp)
            Ap  = real(0.1,rp)

            Cv=real(2.5,rp)*Cs*Cs

            delta = (dx1_d(i)*dx2_d(j)*dx3_d(k))**(real(1.0,rp)/real(3.0,rp))

            dis1=abs(x2_d(j)-x2_start)
            dis2=abs(x2_d(j)-x2_end  )

            damping = real(1.0,rp)
            ! selectcase (problem)
            ! case (0)
            !     if(dis1.gt.dis2) damping=real(1.0,rp)-exp(-(x2_end-x2_d(j))*real(Es_Retau/Ap,rp))
            !     if(dis1.le.dis2) damping=real(1.0,rp)-exp(-        x2_d(j) *real(Es_Retau/Ap,rp))
            ! case (1)
            !     if(dis1.gt.dis2) damping=real(1.0,rp)-exp(-(x2_end-x2_d(j))*real(Es_Retau/Ap,rp))
            !     if(dis1.le.dis2) damping=real(1.0,rp)-exp(-        x2_d(j) *real(Es_Retau/Ap,rp))
            ! case (2)
            !    if(dis1.le.dis2) damping=real(1.0,rp)-exp(-x2_d(j)*real(Es_Retau/Ap,rp))
            ! end select

            damping_delta_square=(damping*delta)**real(2.0,rp)

            ! YMG
            DV1DX1 = ( u_d(ip,j ,k )-u_d(i ,j ,k ) )/dx1_d(i)
            DV2DX2 = ( v_d(i ,jp,k )-v_d(i ,j ,k ) )/dx2_d(j)
            DV3DX3 = ( w_d(i ,j ,kp)-w_d(i ,j ,k ) )/dx3_d(k)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j ,k) + dmx1_d(ip)*u_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,jm,k) + dmx1_d(ip)*u_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,jp,k) + dmx1_d(ip)*u_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j ,k) + dmx1_d(ip)*u_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            DV1DX2= (u2-u1)/dx2_d(j)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,k ) + dmx1_d(ip)*u_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,km) + dmx1_d(ip)*u_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,kp) + dmx1_d(ip)*u_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*u_d(ip,j,k ) + dmx1_d(ip)*u_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            DV1DX3= (u2-u1)/dx3_d(k)

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i ,jp,k) + dmx2_d(jp)*v_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(im,jp,k) + dmx2_d(jp)*v_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(ip,jp,k) + dmx2_d(jp)*v_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i ,jp,k) + dmx2_d(jp)*v_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)
            DV2DX1= (v2-v1)/dx1_d(i)

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,k ) + dmx2_d(jp)*v_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,km) + dmx2_d(jp)*v_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,kp) + dmx2_d(jp)*v_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*v_d(i,jp,k ) + dmx2_d(jp)*v_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            DV2DX3= (v2-v1)/dx3_d(k)

            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i ,j,kp) + dmx3_d(kp)*w_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(im,j,kp) + dmx3_d(kp)*w_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(ip,j,kp) + dmx3_d(kp)*w_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i ,j,kp) + dmx3_d(kp)*w_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)             
            DV3DX1= (w2-w1)/dx1_d(i)

            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,j ,kp) + dmx3_d(kp)*w_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,jm,kp) + dmx3_d(kp)*w_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,jp,kp) + dmx3_d(kp)*w_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*w_d(i,j ,kp) + dmx3_d(kp)*w_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp) 
            DV3DX2= (w2-w1)/dx2_d(j)

            BB11 = DV1DX1*DV1DX1*((damping*dx1_d(i))**real(2.0,rp)) + DV1DX2*DV1DX2*((damping*dx2_d(j))**real(2.0,rp)) + DV1DX3*DV1DX3*((damping*dx3_d(k))**real(2.0,rp))
            BB22 = DV2DX1*DV2DX1*((damping*dx1_d(i))**real(2.0,rp)) + DV2DX2*DV2DX2*((damping*dx2_d(j))**real(2.0,rp)) + DV2DX3*DV2DX3*((damping*dx3_d(k))**real(2.0,rp))
            BB33 = DV3DX1*DV3DX1*((damping*dx1_d(i))**real(2.0,rp)) + DV3DX2*DV3DX2*((damping*dx2_d(j))**real(2.0,rp)) + DV3DX3*DV3DX3*((damping*dx3_d(k))**real(2.0,rp))
            BB12 = DV1DX1*DV2DX1*((damping*dx1_d(i))**real(2.0,rp)) + DV1DX2*DV2DX2*((damping*dx2_d(j))**real(2.0,rp)) + DV1DX3*DV2DX3*((damping*dx3_d(k))**real(2.0,rp))
            BB13 = DV1DX1*DV3DX1*((damping*dx1_d(i))**real(2.0,rp)) + DV1DX2*DV3DX2*((damping*dx2_d(j))**real(2.0,rp)) + DV1DX3*DV3DX3*((damping*dx3_d(k))**real(2.0,rp))
            BB23 = DV2DX1*DV3DX1*((damping*dx1_d(i))**real(2.0,rp)) + DV2DX2*DV3DX2*((damping*dx2_d(j))**real(2.0,rp)) + DV2DX3*DV3DX3*((damping*dx3_d(k))**real(2.0,rp))

            BB = BB11*BB22 - BB12*BB12 + BB11*BB33 - BB13*BB13 + BB22*BB33 - BB23*BB23

            AIJAIJ = DV1DX1*DV1DX1 + DV2DX1*DV2DX1 + DV3DX1*DV3DX1    &
                   + DV1DX2*DV1DX2 + DV2DX2*DV2DX2 + DV3DX2*DV3DX2    & 
                   + DV1DX3*DV1DX3 + DV2DX3*DV2DX3 + DV3DX3*DV3DX3    

            ! For Single Precision
            temp = BB / AIJAIJ

            if(DABS(AIJAIJ).lt.real(1e-14,rp)) then ! If AijAij equals zero, then turbulent viscosity will goes 0 (it is defined in Vreman model. please check Vreman, PoF 2004.)
                temp = real(0.0,rp)
            endif

            Nu_t = Cv * SQRT (DABS(temp))

            H  = H_d(i ,j,k)+H_d(i ,jp,k)+H_d(i,j ,kp)+H_d(i ,jp,kp) + &
                 H_d(ip,j,k)+H_d(ip,jp,k)+H_d(ip,j,kp)+H_d(ip,jp,kp)

            ! if(  Mod(H,10) .ge. 2 .and. Mod(H,10) .lt. 8  ) Nu_t = real(0.1,rp) * Nu_t

            if(momentum.eqv..true.) then
                Mu_d(i,j,k)    = Nu_t/Cmu + real(1.0,rp)
            endif
            if(energy.eqv..true.) then
                KPP_d(i,j,k)   = Nu_t/Pr_t/Ct + real(1.0,rp)
            endif
            if(Species.eqv..true.)  then
                Dm_d(i,j,k,1)  = nu_T/Sc_t/Cc + real(1.0,rp)
            endif
        endif

    end subroutine LES_const_vreman_cuda

    !--------------------------------------------------------------------
    ! CPU 모드: Constant Smagorinsky 모델
    subroutine LES_const_smagorinsky_cpu(u, v, w, Mu, KPP, Dm, &
        problem, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, &
        momentum, energy, species, n1, n2, n3)
        use mpi_subdomain,  only : x2, dx1, dx2, dx3, dmx1, dmx2, dmx3     
        implicit none

        integer, intent(in) :: problem, Nps, n1, n2, n3
        real(rp), intent(in) :: Cs, Cmu, Ct, Cc, Pr_t, Sc_t, x2_start, x2_end
        logical, intent(in) :: momentum, energy, species
        real(rp), intent(in),  dimension(0:,0:,0:)    :: u, v, w
        real(rp), intent(out), dimension(0:,0:,0:)    :: Mu, KPP
        real(rp), intent(out), dimension(0:,0:,0:,1:) :: Dm
        integer :: i, j, k, ip, im, jp, jm, kp, km
        real(rp) :: delta, damping, abs_strain
        real(rp) :: SR11, SR22, SR33, SR12, SR13, SR23
        real(rp) :: u1, u2, v1, v2
        real(rp) :: dis1, dis2, Es_Retau, Ap, Nu_t

        do k = 1, n3
        do j = 1, n2
        do i = 1, n1
            ip = i + 1
            im = i - 1
            jp = j + 1
            jm = j - 1
            kp = k + 1
            km = k - 1

            Es_Retau = (real(2.0, rp)/Cmu)**real(0.88, rp)*real(0.09, rp)
            Ap = real(0.100000, rp)
            delta = ( dx1(i)*dx2(j)*dx3(k) )**( real(1.0, rp) / real(3.0, rp) )
            damping = real(1.0, rp)
            dis1 = abs( x2(j) - x2_start )
            dis2 = abs( x2(j) - x2_end )
            select case (problem)
            case (0)
            if (dis1 > dis2) then
                    damping = real(1.0, rp) - exp( - (x2_end - x2(j)) * real(Es_Retau/Ap, rp) )
            else
                    damping = real(1.0, rp) - exp( - x2(j) * real(Es_Retau/Ap, rp) )
            end if
            case (1)
            if (dis1 > dis2) then
                    damping = real(1.0, rp) - exp( - (x2_end - x2(j)) * real(Es_Retau/Ap, rp) )
            else
                    damping = real(1.0, rp) - exp( - x2(j) * real(Es_Retau/Ap, rp) )
            end if
            case (2)
            if (dis1 <= dis2) then
                    damping = real(1.0, rp) - exp( - x2(j) * real(Es_Retau/Ap, rp) )
            end if
            end select

            SR11 = ( u(ip,j,k) - u(i,j,k) ) / dx1(i)
            SR22 = ( v(i,jp,k) - v(i,j,k) ) / dx2(j)
            SR33 = ( w(i,j,kp) - w(i,j,k) ) / dx3(k)

            u1 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx2(jm) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,jm,k) + dmx1(ip)*u(i,jm,k) ) * ( real(0.5, rp)*dx2(j) ) ) / dmx2(j)
            u2 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,jp,k) + dmx1(ip)*u(i,jp,k) ) * ( real(0.5, rp)*dx2(j) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx2(jp) ) ) / dmx2(jp)
            SR12 = real(0.5, rp) * ( (u2 - u1) / dx2(j) )

            u1 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx3(km) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,km) + dmx1(ip)*u(i,j,km) ) * ( real(0.5, rp)*dx3(k) ) ) / dmx3(k)
            u2 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,kp) + dmx1(ip)*u(i,j,kp) ) * ( real(0.5, rp)*dx3(k) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx3(kp) ) ) / dmx3(kp)
            SR13 = real(0.5, rp) * ( (u2 - u1) / dx3(k) )

            v1 = ( real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx1(im) ) + &
                    real(0.5, rp)/dx2(j) * ( dmx2(j)*v(im,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx1(i) ) ) / dmx1(i)
            v2 = ( real(0.5, rp)/dx2(j) * ( dmx2(j)*v(ip,jp,k) + dmx2(jp)*v(ip,j,k) ) * ( real(0.5, rp)*dx1(i) ) + &
                    real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx1(ip) ) ) / dmx1(ip)
            SR23 = real(0.5, rp) * ( (v2 - v1) / dx1(i) )

            abs_strain = sqrt( real(2.0, rp)*SR11**2 + real(2.0, rp)*SR22**2 + real(2.0, rp)*SR33**2 + &
                            real(4.0, rp)*SR12**2 + real(4.0, rp)*SR13**2 + real(4.0, rp)*SR23**2 )
            Nu_t = Cs**2 * ((delta*damping)**2) * abs_strain

            if (momentum) then
            Mu(i,j,k) = Nu_t/Cmu + real(1.0, rp)
            endif
            if (energy) then
            KPP(i,j,k) = Nu_t/Pr_t/Ct + real(1.0, rp)
            endif
            if (species) then
            Dm(i,j,k,1) = Nu_t/Sc_t/Cc + real(1.0, rp)
            endif
        end do
        end do
        end do
    end subroutine LES_const_smagorinsky_cpu

    !--------------------------------------------------------------------
    ! CPU 모드: Constant Vreman 모델
    subroutine LES_const_vreman_cpu(u, v, w, Mu, KPP, Dm, &
        problem, Cmu, Ct, Cc, Cs, Pr_t, Sc_t, x2_start, x2_end, Nps, &
        momentum, energy, species, n1, n2, n3)
        use mpi_subdomain,  only : x2, dx1, dx2, dx3, dmx1, dmx2, dmx3 
        implicit none
        integer, intent(in) :: problem, Nps, n1, n2, n3
        real(rp), intent(in) :: Cs, Cmu, Ct, Cc, Pr_t, Sc_t, x2_start, x2_end
        logical, intent(in) :: momentum, energy, species
        real(rp), intent(in),  dimension(0:,0:,0:)    :: u, v, w
        real(rp), intent(out), dimension(0:,0:,0:)    :: Mu, KPP
        real(rp), intent(out), dimension(0:,0:,0:,1:) :: Dm
        integer :: i, j, k, ip, im, jp, jm, kp, km
        real(rp) :: BB11, BB22, BB33, BB12, BB13, BB23, BB, AIJAIJ
        real(rp) :: u1, u2, v1, v2, w1, w2
        real(rp) :: delta, Cv, Es_Retau, Ap, temp
        real(rp) :: DV1DX1, DV1DX2, DV1DX3, DV2DX1, DV2DX2, DV2DX3, DV3DX1, DV3DX2, DV3DX3
        real(rp) :: damping, dis1, dis2, damping_delta_square, Nu_t

        do k = 1, n3
        do j = 1, n2
        do i = 1, n1
            ip = i + 1
            im = i - 1
            jp = j + 1
            jm = j - 1
            kp = k + 1
            km = k - 1

            Es_Retau = (real(2.0, rp)/Cmu)**real(0.88, rp)*real(0.09, rp)
            Ap = real(0.1, rp)
            Cv = real(2.5, rp)*Cs**2
            delta = ( dx1(i)*dx2(j)*dx3(k) )**( real(1.0, rp) / real(3.0, rp) )
            dis1 = abs( x2(j) - x2_start )
            dis2 = abs( x2(j) - x2_end )
            damping = real(1.0, rp)
            damping_delta_square = (damping*delta)**2

            DV1DX1 = ( u(ip,j,k) - u(i,j,k) ) / dx1(i)
            DV2DX2 = ( v(i,jp,k) - v(i,j,k) ) / dx2(j)
            DV3DX3 = ( w(i,j,kp) - w(i,j,k) ) / dx3(k)

            u1 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx2(jm) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,jm,k) + dmx1(ip)*u(i,jm,k) ) * ( real(0.5, rp)*dx2(j) ) ) / dmx2(j)
            u2 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,jp,k) + dmx1(ip)*u(i,jp,k) ) * ( real(0.5, rp)*dx2(j) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx2(jp) ) ) / dmx2(jp)
            DV1DX2 = (u2 - u1) / dx2(j)

            u1 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx3(km) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,km) + dmx1(ip)*u(i,j,km) ) * ( real(0.5, rp)*dx3(k) ) ) / dmx3(k)
            u2 = ( real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,kp) + dmx1(ip)*u(i,j,kp) ) * ( real(0.5, rp)*dx3(k) ) + &
                    real(0.5, rp)/dx1(i) * ( dmx1(i)*u(ip,j,k) + dmx1(ip)*u(i,j,k) ) * ( real(0.5, rp)*dx3(kp) ) ) / dmx3(kp)
            DV1DX3 = (u2 - u1) / dx3(k)

            v1 = ( real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx1(im) ) + &
                    real(0.5, rp)/dx2(j) * ( dmx2(j)*v(im,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx1(i) ) ) / dmx1(i)
            v2 = ( real(0.5, rp)/dx2(j) * ( dmx2(j)*v(ip,jp,k) + dmx2(jp)*v(ip,j,k) ) * ( real(0.5, rp)*dx1(i) ) + &
                    real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx1(ip) ) ) / dmx1(ip)
            DV2DX1 = (v2 - v1) / dx1(i)

            v1 = ( real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx3(km) ) + &
                    real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,km) + dmx2(jp)*v(i,j,km) ) * ( real(0.5, rp)*dx3(k) ) ) / dmx3(k)
            v2 = ( real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,kp) + dmx2(jp)*v(i,j,kp) ) * ( real(0.5, rp)*dx3(k) ) + &
                    real(0.5, rp)/dx2(j) * ( dmx2(j)*v(i,jp,k) + dmx2(jp)*v(i,j,k) ) * ( real(0.5, rp)*dx3(kp) ) ) / dmx3(kp)
            DV2DX3 = (v2 - v1) / dx3(k)

            w1 = ( real(0.5, rp)/dx3(k) * ( dmx3(k)*w(i,j,kp) + dmx3(kp)*w(i,j,k) ) * ( real(0.5, rp)*dx1(im) ) + &
                    real(0.5, rp)/dx3(k) * ( dmx3(k)*w(im,j,kp) + dmx3(kp)*w(im,j,k) ) * ( real(0.5, rp)*dx1(i) ) ) / dmx1(i)
            w2 = ( real(0.5, rp)/dx3(k) * ( dmx3(k)*w(ip,j,kp) + dmx3(kp)*w(ip,j,k) ) * ( real(0.5, rp)*dx1(i) ) + &
                    real(0.5, rp)/dx3(k) * ( dmx3(k)*w(i,j,kp) + dmx3(kp)*w(i,j,k) ) * ( real(0.5, rp)*dx1(ip) ) ) / dmx1(ip)
            DV3DX1 = (w2 - w1) / dx1(i)

            w1 = ( real(0.5, rp)/dx3(k) * ( dmx3(k)*w(i,j,kp) + dmx3(kp)*w(i,j,k) ) * ( real(0.5, rp)*dx2(jm) ) + &
                    real(0.5, rp)/dx3(k) * ( dmx3(k)*w(i,jm,kp) + dmx3(kp)*w(i,jm,k) ) * ( real(0.5, rp)*dx2(j) ) ) / dmx2(j)
            w2 = ( real(0.5, rp)/dx3(k) * ( dmx3(k)*w(i,jp,kp) + dmx3(kp)*w(i,jp,k) ) * ( real(0.5, rp)*dx2(j) ) + &
                    real(0.5, rp)/dx3(k) * ( dmx3(k)*w(i,j,kp) + dmx3(kp)*w(i,j,k) ) * ( real(0.5, rp)*dx2(jp) ) ) / dmx2(jp)
            DV3DX2 = (w2 - w1) / dx2(j)

            BB11 = (DV1DX1**2) * ((damping*dx1(i))**2)
            BB22 = (DV2DX1**2) * ((damping*dx1(i))**2)
            BB33 = (DV3DX1**2) * ((damping*dx1(i))**2)
            BB12 = DV1DX1*DV2DX1 * ((damping*dx1(i))**2)
            BB13 = DV1DX1*DV3DX1 * ((damping*dx1(i))**2)
            BB23 = DV2DX1*DV3DX1 * ((damping*dx1(i))**2)

            BB = BB11*BB22 - BB12*BB12 + BB11*BB33 - BB13*BB13 + BB22*BB33 - BB23*BB23
            AIJAIJ = DV1DX1**2 + DV2DX1**2 + DV3DX1**2 + DV1DX2**2 + DV2DX2**2 + DV3DX2**2 + &
                        DV1DX3**2 + DV2DX3**2 + DV3DX3**2

            temp = BB / AIJAIJ
            if (dabs(AIJAIJ) < real(1.0e-14, rp)) then
                temp = real(0.0, rp)
            endif

            Nu_t = Cv * sqrt(dabs(temp))

            if (momentum) then
                Mu(i,j,k) = Nu_t/Cmu + real(1.0, rp)
            endif
            if (energy) then
                KPP(i,j,k) = Nu_t/Pr_t/Ct + real(1.0, rp)
            endif
            if (species) then
                Dm(i,j,k,1) = Nu_t/Sc_t/Cc + real(1.0, rp)
            endif

        end do
        end do
        end do
    end subroutine LES_const_vreman_cpu

end module core_LES
